"""Parser for Antimony-style model text. Errors carry line numbers.

Supported (a practical subset of Tellurium's Antimony, enough to paste most reaction models):
  * reactions  `J1: A + B -> C; rate`, `=>` (irreversible), `$X` boundary. A rate `forward - reverse`
    on `->` (or `<->`) is a reversible reaction and becomes two reactions, J1 and J1_rev
  * `species`, `var species`, `const species`, `$X`, `species A in comp`, `is "display name"`
  * values `A = 100`, `k = 0.1*2`, `species A = 10`, `const k = 1`; assignment rules `x := expr`
    (substituted wherever `x` is used), `function f(a, b) ... end`, `model name() ... end`
  * `compartment c = 1` (volume must be 1), comments `#`, `//`, `/* ... */`
  * rate laws: any arithmetic expression of species, constants and functions (Michaelis-Menten,
    Hill, ...). A bare constant `k` is mass action by default (`bare_rate="mass_action"`) or exactly
    `k` as in Tellurium (`bare_rate="antimony"`).
Not supported (clear error): events, rate rules `x' = ...`, units, imports, submodels, non-unit compartments.
"""
import ast
import copy
import random
import re

from .errors import SimulationError
from .model import Model, Reaction, propensity
from .ratelaw import CONSTANTS, FUNCS, compile_rate, ordered_names, to_function, validate

NAME = r"[A-Za-z_][A-Za-z0-9_]*"
ARROW = re.compile(r"<->|<=>|->|=>")
BAD_ARROW = re.compile(r"<-|<=|=<")
TERM = re.compile(rf"^(?:(\d+)\s*\*?\s*)?(\$?{NAME})$")
LABEL = re.compile(rf"^({NAME})\s*:\s*(.*)$")
ASSIGN = re.compile(rf"^\$?({NAME})\s*(:=|=)\s*(.+)$")
DECL = re.compile(r"^(?:(const|var)\s+)?(?:(species|compartment)\s+)?(.+)$", re.S)
ITEM = re.compile(rf"^(\$?{NAME})(?:\s+in\s+{NAME})?(?:\s*(:=|=)\s*(.+))?$", re.S)
IN_COMP = re.compile(rf"^(\$?{NAME})\s+in\s+{NAME}$")
BOUNDARY_ONLY = re.compile(rf"^\$?{NAME}(?:\s*,\s*\$?{NAME})*$")
DISPLAY_NAME = re.compile(rf'^{NAME}\s+is\s+"[^"]*"$')
FUNCTION = re.compile(rf"^function\s+({NAME})\s*\(([^)]*)\)\s*(.*)$", re.S)
UNSUPPORTED = re.compile(r"^(import|unit|at|event|DNA|operator|gene|interaction|submodel|formula)\b")
RATE_RULE = re.compile(rf"^{NAME}'\s*=")


class ParseError(ValueError):
    def __init__(self, line, message):
        self.line = line
        self.message = message
        super().__init__(f"Line {line}: {message}")


def _syntax(line, text, reason=None):
    extra = f" ({reason})" if reason else ""
    return ParseError(line, f"syntax error: {text}{extra}")


def _strip_comments(text):
    """Remove #, // and /* */ comments (but not inside "strings"), keeping line breaks."""
    out, i, n, in_str = [], 0, len(text), False
    while i < n:
        ch = text[i]
        if in_str:
            out.append(ch)
            in_str = ch != '"'
            i += 1
        elif ch == '"':
            in_str = True
            out.append(ch)
            i += 1
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            if j == -1:
                raise ParseError(text.count("\n", 0, i) + 1, "syntax error: comment /* is never closed")
            out.append("".join(c if c == "\n" else " " for c in text[i:j + 2]))
            i = j + 2
        elif ch == "#" or text.startswith("//", i):
            while i < n and text[i] != "\n":
                i += 1
        else:
            out.append(ch)
            i += 1
    return "".join(out)


def _split_top(text, sep=","):
    """Split on `sep` outside parentheses."""
    parts, depth, cur = [], 0, []
    for ch in text:
        depth += (ch == "(") - (ch == ")")
        if ch == sep and depth == 0:
            parts.append("".join(cur))
            cur = []
        else:
            cur.append(ch)
    parts.append("".join(cur))
    return parts


def _parse_side(text, lineno, stmt):
    """'2 A + $X' -> {'A': 2, '$X': 1}; empty -> {}. Keys keep a leading $ if present."""
    side = {}
    if text.strip() == "":
        return side
    for term in text.split("+"):
        m = TERM.match(term.strip())
        if not m:
            raise _syntax(lineno, stmt, f"cannot read '{term.strip()}'")
        n = int(m.group(1)) if m.group(1) else 1
        if n < 1:
            raise _syntax(lineno, stmt, "stoichiometry must be a positive integer")
        side[m.group(2)] = side.get(m.group(2), 0) + n
    return side


def _parse_expr(text, lineno, stmt, user_funcs=()):
    src = text.replace("$", "").replace("^", "**").strip()
    try:
        tree = ast.parse(src, mode="eval")
    except SyntaxError:
        raise _syntax(lineno, stmt, "cannot read the expression")
    reason = validate(tree, user_funcs)
    if reason:
        raise _syntax(lineno, stmt, reason)
    return tree


class _Substitute(ast.NodeTransformer):
    """Replace Names by given ASTs (function arguments)."""

    def __init__(self, mapping):
        self.mapping = mapping

    def visit_Name(self, node):
        return copy.deepcopy(self.mapping[node.id]) if node.id in self.mapping else node


class _Inline(ast.NodeTransformer):
    """Expand user functions and `:=` macros so only plain arithmetic remains."""

    def __init__(self, funcs, macros, lineno):
        self.funcs, self.macros, self.lineno, self.depth = funcs, macros, lineno, 0

    def _enter(self, what):
        self.depth += 1
        if self.depth > 40:
            raise _syntax(self.lineno, what, "circular definition")

    def visit_Name(self, node):
        if node.id in self.macros:
            self._enter(node.id)
            out = self.visit(copy.deepcopy(self.macros[node.id].body))
            self.depth -= 1
            return out
        return node

    def visit_Call(self, node):
        args = [self.visit(a) for a in node.args]
        name = node.func.id
        if name in self.funcs:
            params, body = self.funcs[name]
            if len(params) != len(args):
                raise _syntax(self.lineno, name, f"function takes {len(params)} argument(s), got {len(args)}")
            self._enter(name)
            out = self.visit(_Substitute(dict(zip(params, args))).visit(copy.deepcopy(body.body)))
            self.depth -= 1
            return out
        return ast.Call(func=node.func, args=args, keywords=[])


def parse_model(text, bare_rate="mass_action"):
    if bare_rate not in ("mass_action", "antimony"):
        raise ValueError("bare_rate must be 'mass_action' or 'antimony'")
    lines = _strip_comments(text).splitlines()

    species, first_line, boundary = [], {}, set()
    raw_reactions = []     # dicts: name, left, right, rate, line, stmt, reversible
    defs = {}              # name -> (ast.Expression, line)   value definitions (`=`)
    macros = {}            # name -> ast.Expression           assignment rules (`:=`)
    macro_lines = {}
    funcs = {}             # name -> (param names, ast.Expression)
    compartments = {}      # name -> line
    state = {"auto": 0, "in_model": False, "model_done": False}
    fn = None              # function block being read: [name, params, body pieces, start line]

    def add_species(name, lineno):
        if name.startswith("$"):
            name = name[1:]
            boundary.add(name)
        if name not in species:
            species.append(name)
            first_line[name] = lineno
        return name

    def define(name, op, expr, lineno, stmt):
        tree = _parse_expr(expr, lineno, stmt, funcs)
        if op == ":=":
            macros[name] = tree
            macro_lines[name] = lineno
            defs[name] = (tree, lineno)
        else:
            defs[name] = (tree, lineno)
            macros.pop(name, None)

    for lineno, raw in enumerate(lines, start=1):
        pieces = [p.strip() for p in raw.split(";")]
        pieces = [p for p in pieces if p]
        i = 0
        while i < len(pieces):
            stmt = pieces[i]
            i += 1
            if fn is not None:                       # inside `function ... end`
                if stmt == "end":
                    name, params, body, start = fn
                    fn = None
                    if not body:
                        raise _syntax(start, f"function {name}", "empty function body")
                    expr = body[-1]
                    expr = re.sub(r"^return\s+", "", expr)
                    funcs[name] = (params, _parse_expr(expr, start, f"function {name}", funcs))
                else:
                    fn[2].append(stmt)
                continue
            m = FUNCTION.match(stmt)
            if m:
                params = [p.strip() for p in m.group(2).split(",") if p.strip()]
                if not all(re.fullmatch(NAME, p) for p in params):
                    raise _syntax(lineno, stmt, "cannot read the function arguments")
                fn = [m.group(1), params, [], lineno]
                rest = m.group(3).strip()
                closes = re.search(r"(^|\s)end$", rest) is not None   # one-line `function f(x) x*2 end`
                if closes:
                    rest = rest[:-3].strip()
                if rest:
                    fn[2].append(rest)
                if closes:
                    pieces.insert(i, "end")
                continue
            if re.match(r"^model\b", stmt):
                if state["in_model"] or state["model_done"]:
                    raise _syntax(lineno, stmt, "only one model per text is supported")
                state["in_model"] = True
                continue
            if stmt == "end":
                if not state["in_model"]:
                    raise _syntax(lineno, stmt, "unexpected 'end'")
                state["in_model"], state["model_done"] = False, True
                continue
            if state["model_done"]:
                raise _syntax(lineno, stmt, "text after the end of the model")
            if UNSUPPORTED.match(stmt) or RATE_RULE.match(stmt):
                raise _syntax(lineno, stmt, "this Antimony feature is not supported")
            if DISPLAY_NAME.match(stmt):
                continue
            am = ARROW.search(stmt)
            if not am and BAD_ARROW.search(stmt):
                raise _syntax(lineno, stmt, "cannot read the arrow")
            if am:
                if i >= len(pieces):
                    raise _syntax(lineno, stmt, "reaction has no rate")
                rate = pieces[i]
                i += 1
                lm = LABEL.match(stmt)
                name, body = (lm.group(1), lm.group(2)) if lm else (None, stmt)
                parts = ARROW.split(body)
                if len(parts) != 2:
                    raise _syntax(lineno, stmt, "one arrow per reaction")
                left = _parse_side(parts[0], lineno, stmt)
                right = _parse_side(parts[1], lineno, stmt)
                state["auto"] += 1
                if name is None:
                    name = f"J{state['auto']}"
                if any(r["name"] == name for r in raw_reactions):
                    raise _syntax(lineno, stmt, f"duplicate reaction name '{name}'")
                clean_left, clean_right = {}, {}
                for d, out in ((left, clean_left), (right, clean_right)):
                    for sp, n in d.items():
                        c = add_species(sp, lineno)
                        out[c] = out.get(c, 0) + n
                raw_reactions.append({"name": name, "left": clean_left, "right": clean_right, "rate": rate,
                                      "line": lineno, "stmt": stmt, "arrow": am.group()})
                continue
            im = IN_COMP.match(stmt)
            if im:                                   # `S1 in cell`: declares S1 as a species in a compartment
                add_species(im.group(1), lineno)
                continue
            if BOUNDARY_ONLY.match(stmt) and "$" in stmt:
                for item in stmt.split(","):
                    add_species(item.strip(), lineno)
                continue
            m = ASSIGN.match(stmt)
            dm = DECL.match(stmt)
            if dm and (dm.group(1) or dm.group(2)):  # const / var / species / compartment declarations
                const, kind, body = dm.group(1) == "const", dm.group(2), dm.group(3)
                for item in _split_top(body):
                    item = re.sub(r'\s+is\s+"[^"]*"', "", item.strip())
                    im = ITEM.match(item)
                    if not im:
                        raise _syntax(lineno, stmt, f"cannot read '{item}'")
                    raw_name, op, expr = im.group(1), im.group(2), im.group(3)
                    name = raw_name.lstrip("$")
                    if kind == "species":
                        add_species(raw_name, lineno)
                        if const:
                            boundary.add(name)
                    elif kind == "compartment":
                        compartments[name] = lineno
                        defs.setdefault(name, (ast.parse("1", mode="eval"), lineno))
                    if op:
                        define(name, op, expr, lineno, stmt)
                continue
            if m:
                define(m.group(1), m.group(2), m.group(3).strip(), lineno, stmt)
                if stmt.startswith("$"):
                    boundary.add(m.group(1))
                continue
            raise _syntax(lineno, stmt)

    if fn is not None:
        raise _syntax(fn[3], f"function {fn[0]}", "missing 'end'")
    if state["in_model"]:
        raise ParseError(len(lines) or 1, "syntax error: missing 'end' for the model")
    if not raw_reactions:
        raise ParseError(1, "syntax error: the model has no reactions")

    species_set = set(species)
    boundary &= species_set
    for s in species_set & set(macros):
        raise _syntax(macro_lines[s], s, "assignment rules on species are not supported")

    def inline(tree, lineno):
        return ast.Expression(_Inline(funcs, macros, lineno).visit(copy.deepcopy(tree.body)))

    # ---- numeric values of constants and initial counts ----
    cache = {}

    def evaluate(name, tree, dline, stack):
        class Fold(ast.NodeTransformer):
            def visit_Name(self, node):
                return ast.Constant(value_of(node.id, dline, stack + (name,)))

            def visit_Call(self, node):
                return ast.Call(func=node.func, args=[self.visit(a) for a in node.args], keywords=[])

            def visit_BinOp(self, node):
                left, right = self.visit(node.left), self.visit(node.right)
                if isinstance(node.op, ast.Pow):
                    return ast.Call(func=ast.Name("_pow", ast.Load()), args=[left, right], keywords=[])
                return ast.BinOp(left=left, op=node.op, right=right)

        folded = Fold().visit(copy.deepcopy(inline(tree, dline).body))
        try:
            v = to_function(folded)(None)
        except (ZeroDivisionError, ValueError, OverflowError) as e:
            raise _syntax(dline, name, f"cannot compute the value ({e})")
        if isinstance(v, complex):
            raise _syntax(dline, name, "the value is not a real number")
        return float(v)

    def value_of(name, ctx_line, stack=()):
        if name in cache:
            return cache[name]
        if name in species_set:
            raise _syntax(ctx_line, name, "a constant cannot depend on a species count")
        if name not in defs:
            if name in CONSTANTS:
                return CONSTANTS[name]
            raise ParseError(ctx_line, f"no value given for '{name}'")
        if name in stack:
            raise _syntax(defs[name][1], name, "circular definition")
        tree, dline = defs[name]
        cache[name] = evaluate(name, tree, dline, stack)
        return cache[name]

    # ---- rate laws ----
    reactions = []
    constants = {}
    needed = []   # (constant name, line) in order of first appearance
    index = {s: i for i, s in enumerate(species)}

    def mass_action_equivalent(tree, reactants):
        names = [n for n in ordered_names(tree) if n not in species_set and n not in CONSTANTS]
        if len(names) != 1:
            return None
        k = names[0]
        pairs = [(index[s], n) for s, n in reactants.items()]
        rng = random.Random(1)
        try:
            f = compile_rate(tree, index, {k: 1.7}, "check")
            for _ in range(8):
                counts = [rng.randint(0, 9) for _ in species]
                expected = propensity(1.7, pairs, counts)
                if abs(f(counts) - expected) > 1e-9 * max(1.0, abs(expected)):
                    return None
        except SimulationError:
            return None
        return k

    def add_reaction(name, left, right, tree, lineno, stmt):
        if (isinstance(tree.body, ast.Name) and tree.body.id not in species_set
                and bare_rate == "mass_action"):
            k = tree.body.id
        elif isinstance(tree.body, ast.Constant) and bare_rate == "mass_action":
            k = f"k_{name}"
            defs[k] = (tree, lineno)
        else:
            k = mass_action_equivalent(tree, left)
        if k is not None:
            reactions.append(Reaction(name, left, right, k, lineno))
            needed.append((k, lineno))
        else:
            reactions.append(Reaction(name, left, right, "", lineno, tree))
            for n in ordered_names(tree):
                if n not in species_set:
                    needed.append((n, lineno))

    for r in raw_reactions:
        tree = inline(_parse_expr(r["rate"], r["line"], r["stmt"], funcs), r["line"])
        body = tree.body
        net_rate = isinstance(body, ast.BinOp) and isinstance(body.op, ast.Sub)
        flagged = r["arrow"] in ("<->", "<=>")
        # Antimony writes a reversible reaction as `A -> B; forward - reverse` (`=>` means irreversible).
        if flagged and not net_rate:
            raise _syntax(r["line"], r["stmt"], "a reversible reaction needs the rate 'forward - reverse'")
        if net_rate and (flagged or r["arrow"] == "->"):
            add_reaction(r["name"], r["left"], r["right"], ast.Expression(body.left), r["line"], r["stmt"])
            add_reaction(r["name"] + "_rev", r["right"], r["left"], ast.Expression(body.right), r["line"],
                         r["stmt"])
        else:
            add_reaction(r["name"], r["left"], r["right"], tree, r["line"], r["stmt"])

    # ---- initial counts ----
    initial = {}
    for s in species:
        if s not in defs:
            raise ParseError(first_line[s], f"no value given for '{s}'")
        tree, dline = defs[s]
        v = evaluate(s, tree, dline, (s,))
        if v < 0 or v != int(v):
            raise _syntax(dline, f"{s} = {v:g}", f"'{s}' needs a non-negative integer")
        initial[s] = int(v)

    # ---- constants ----
    mass_action_names = {r.rate_name for r in reactions if r.rate_ast is None}
    for k, lineno in needed:
        if k in constants:
            continue
        v = value_of(k, lineno)
        dline = defs[k][1] if k in defs else lineno
        if k in mass_action_names and not (v >= 0 and v != float("inf")):
            raise _syntax(dline, f"{k} = {v:g}", f"'{k}' needs a number >= 0")
        constants[k] = v
    for c, cline in compartments.items():
        if value_of(c, cline) != 1.0:
            raise _syntax(cline, f"compartment {c}", "compartment volumes other than 1 are not supported")

    return Model(species, initial, boundary, reactions, constants)
