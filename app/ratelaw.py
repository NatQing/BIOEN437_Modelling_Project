"""General rate laws (e.g. Michaelis-Menten  Vmax*S/(Km+S)): validation, compiling, printing.

A rate law is a Python `ast` expression over species counts, constants and a few functions.
It is checked so that only arithmetic and the functions below are possible, then compiled to a
small function  f(counts) -> propensity.
"""
import ast
import copy
import math

from .errors import SimulationError

FUNCS = {
    "exp": math.exp, "ln": math.log, "log10": math.log10, "log2": math.log2, "sqrt": math.sqrt,
    "abs": abs, "pow": math.pow, "floor": math.floor, "ceil": math.ceil,
    "sin": math.sin, "cos": math.cos, "tan": math.tan, "asin": math.asin, "acos": math.acos,
    "atan": math.atan, "sinh": math.sinh, "cosh": math.cosh, "tanh": math.tanh,
    "min": min, "max": max,
}
CONSTANTS = {"pi": math.pi, "exponentiale": math.e}
_GLOBALS = {"__builtins__": {}, "_pow": math.pow, **FUNCS}


def validate(node, user_funcs=()):
    """Return None if `node` only uses arithmetic, numbers, names and known functions; else a reason."""
    if isinstance(node, ast.Expression):
        return validate(node.body, user_funcs)
    if isinstance(node, ast.BinOp):
        if not isinstance(node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)):
            return "only + - * / ^ are allowed"
        return validate(node.left, user_funcs) or validate(node.right, user_funcs)
    if isinstance(node, ast.UnaryOp):
        if not isinstance(node.op, (ast.USub, ast.UAdd)):
            return "unsupported operator"
        return validate(node.operand, user_funcs)
    if isinstance(node, ast.Constant):
        if isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
            return None
        return "only numbers are allowed"
    if isinstance(node, ast.Name):
        return None
    if isinstance(node, ast.Call):
        if not isinstance(node.func, ast.Name) or node.keywords:
            return "unsupported function call"
        fname = node.func.id
        if fname == "log":
            return "'log' is ambiguous: use ln (natural log) or log10"
        if fname not in FUNCS and fname not in user_funcs:
            return f"unknown function '{fname}'"
        for a in node.args:
            reason = validate(a, user_funcs)
            if reason:
                return reason
        return None
    return "unsupported expression"


def ordered_names(tree):
    """Variable names (not function names) in order of appearance, without repeats."""
    seen = []

    class V(ast.NodeVisitor):
        def visit_Call(self, node):
            for a in node.args:
                self.visit(a)

        def visit_Name(self, node):
            if node.id not in seen:
                seen.append(node.id)

    V().visit(tree)
    return seen


class _Compile(ast.NodeTransformer):
    def __init__(self, index, constants):
        self.index, self.constants = index, constants

    def visit_Name(self, node):
        if node.id in self.index:
            return ast.Subscript(value=ast.Name("c", ast.Load()), slice=ast.Constant(self.index[node.id]),
                                 ctx=ast.Load())
        if node.id in self.constants:
            return ast.Constant(float(self.constants[node.id]))
        if node.id in CONSTANTS:
            return ast.Constant(CONSTANTS[node.id])
        raise KeyError(node.id)

    def visit_Call(self, node):
        return ast.Call(func=node.func, args=[self.visit(a) for a in node.args], keywords=[])

    def visit_BinOp(self, node):
        left, right = self.visit(node.left), self.visit(node.right)
        if isinstance(node.op, ast.Pow):
            return ast.Call(func=ast.Name("_pow", ast.Load()), args=[left, right], keywords=[])
        return ast.BinOp(left=left, op=node.op, right=right)


def to_function(tree):
    """Compile an expression whose Names are already Subscript/Constant into a plain function of `c`."""
    args = ast.arguments(posonlyargs=[], args=[ast.arg("c")], kwonlyargs=[], kw_defaults=[], defaults=[])
    lam = ast.Expression(ast.Lambda(args=args, body=tree))
    ast.fix_missing_locations(lam)
    return eval(compile(lam, "<rate>", "eval"), _GLOBALS)


def compile_rate(tree, index, constants, reaction_name):
    """f(counts) -> propensity (float >= 0). Raises SimulationError for impossible values."""
    body = _Compile(index, constants).visit(copy.deepcopy(tree.body))
    f = to_function(body)

    def propensity_fn(c):
        try:
            a = f(c)
        except (ZeroDivisionError, ValueError, OverflowError) as e:
            raise SimulationError(f"Rate of reaction {reaction_name} cannot be evaluated ({e}) "
                                  f"at counts {list(c)}.")
        if isinstance(a, complex) or a != a or a in (math.inf, -math.inf) or a < 0:
            raise SimulationError(f"Rate of reaction {reaction_name} is {a} at counts {list(c)}; "
                                  "a rate must be a finite number >= 0.")
        return a

    return propensity_fn


def to_antimony_text(tree):
    """Antimony text of a rate law (`^` for powers)."""
    body = tree.body if isinstance(tree, ast.Expression) else tree
    return ast.unparse(body).replace("**", "^")
