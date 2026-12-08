"""Model data structures, propensities and the stoichiometry matrix."""
from dataclasses import dataclass
from math import factorial

import numpy as np

from .ratelaw import compile_rate


@dataclass
class Reaction:
    name: str
    reactants: dict  # species name -> positive integer stoichiometry
    products: dict
    rate_name: str = ""    # mass action: name of the rate constant ("" for a general rate law)
    line: int = 0          # source line (for error messages)
    rate_ast: object = None  # general rate law: ast.Expression over species and constants (None = mass action)


@dataclass
class Model:
    species: list      # species names in order of first appearance
    initial: dict      # species name -> initial count (int)
    boundary: set      # species that never change
    reactions: list    # list of Reaction
    constants: dict    # rate constant name -> value (float >= 0)

    def initial_counts(self):
        return [self.initial[s] for s in self.species]

    def stoichiometry_matrix(self):
        """Integer matrix (species x reactions): products minus reactants. Boundary rows are 0."""
        index = {s: i for i, s in enumerate(self.species)}
        N = np.zeros((len(self.species), len(self.reactions)), dtype=np.int64)
        for j, r in enumerate(self.reactions):
            for s, n in r.reactants.items():
                if s not in self.boundary:
                    N[index[s], j] -= n
            for s, n in r.products.items():
                if s not in self.boundary:
                    N[index[s], j] += n
        return N

    def propensities(self, counts):
        """Propensity of every reaction for `counts` (list/array in species order)."""
        return [f(counts) for f, _ in self.compile()]

    def compile(self):
        """Plain lists used by the simulation loop: (propensity_function, [(species_idx, delta)])."""
        index = {s: i for i, s in enumerate(self.species)}
        N = self.stoichiometry_matrix()
        compiled = []
        for j, r in enumerate(self.reactions):
            changes = [(i, int(N[i, j])) for i in range(len(self.species)) if N[i, j] != 0]
            if r.rate_ast is not None:
                f = compile_rate(r.rate_ast, index, self.constants, r.name)
            else:
                f = mass_action_fn(self.constants[r.rate_name], [(index[s], n) for s, n in r.reactants.items()])
            compiled.append((f, changes))
        return compiled


def ways(n, s):
    """Number of distinct ways to pick s molecules out of n: n(n-1)...(n-s+1)/s!.
    s=1 -> n;  s=2 -> n(n-1)/2.  Zero whenever n < s."""
    v = 1.0
    for i in range(s):
        v *= n - i
    return v / factorial(s)


def propensity(k, reactant_pairs, counts):
    """Mass-action propensity: k times the product of ways(count, stoich) over reactants."""
    a = k
    for i, s in reactant_pairs:
        a *= ways(counts[i], s)
    return a


def mass_action_fn(k, pairs):
    """Function counts -> mass-action propensity for one reaction."""
    if not pairs:
        return lambda c: k
    if len(pairs) == 1 and pairs[0][1] == 1:
        i = pairs[0][0]
        return lambda c: k * c[i]
    return lambda c: propensity(k, pairs, c)


def mass_action_text(rate_name, reactants):
    """Explicit mass-action expression, e.g. k3*A*(A-1)/2 (used by the Antimony export)."""
    factors = []
    denom = 1
    for s, n in reactants.items():
        factors.append(s)
        for i in range(1, n):
            factors.append(f"({s}-{i})")
        denom *= factorial(n)
    expr = "*".join([rate_name] + factors)
    return f"{expr}/{denom}" if denom > 1 else expr
