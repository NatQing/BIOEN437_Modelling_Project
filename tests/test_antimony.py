"""Antimony syntax compatibility (copy-and-paste models)."""
import pytest

from app.export import to_antimony
from app.parser import ParseError, parse_model


def test_model_wrapper_block_comments_and_trailing_semicolons():
    m = parse_model("""
    /* a block
       comment */
    model decay()
      J0: A -> B; k*A;   // explicit rate, trailing semicolon
      A = 10; B = 0; k = 0.5;
    end
    """)
    assert [r.name for r in m.reactions] == ["J0"] and m.initial == {"A": 10, "B": 0}


def test_declarations_and_initialisers():
    m = parse_model("""
    var species A = 5, B
    const species C in comp
    compartment comp = 1
    $D
    B = 0; C = 2; D = 7
    A -> B; k
    C -> D; k
    k = 1
    A is "first"
    """)
    assert m.initial == {"A": 5, "B": 0, "C": 2, "D": 7}
    assert m.boundary == {"C", "D"}


def test_parameter_expressions_and_functions_of_constants():
    m = parse_model("A -> ; kd*A\nA = 2*50\nkd = ln(2)/t_half\nt_half = 10\n")
    assert m.initial["A"] == 100
    assert m.constants["kd"] == pytest.approx(0.0693147)


def test_stoichiometry_spellings():
    m = parse_model("2 A + 3*B -> 2C; k\nA=4;B=3;C=0;k=1")
    assert m.reactions[0].reactants == {"A": 2, "B": 3} and m.reactions[0].products == {"C": 2}


def test_reversible_reaction_splits_into_forward_and_reverse():
    m = parse_model("J1: A <-> B; kf*A - kr*B\nA=10;B=5;kf=2;kr=3")
    assert [r.name for r in m.reactions] == ["J1", "J1_rev"]
    assert m.propensities([10, 5]) == [20.0, 15.0]
    assert m.stoichiometry_matrix().tolist() == [[-1, 1], [1, -1]]


def test_net_rate_on_plain_arrow_is_reversible_but_fat_arrow_is_not():
    """Antimony writes reversible reactions as `->` with a net rate; `=>` is irreversible."""
    m = parse_model("J1: A -> B; kf*A - kr*B\nA=10;B=5;kf=2;kr=3")
    assert [r.name for r in m.reactions] == ["J1", "J1_rev"]
    n = parse_model("J1: A => B; kf*A - kr*B\nA=10;B=5;kf=2;kr=3")
    assert [r.name for r in n.reactions] == ["J1"]


def test_reversible_without_forward_minus_reverse_rejected():
    with pytest.raises(ParseError) as e:
        parse_model("A <-> B; k*A\nA=1;B=0;k=1")
    assert e.value.line == 1


def test_assignment_rule_is_substituted_and_follows_species():
    m = parse_model("A + B -> C; rate\nrate := k*(A+B)\nA=3;B=4;C=0;k=2")
    assert m.propensities([3, 4, 0]) == [14.0]


def test_user_function_and_nested_function():
    m = parse_model("""
    function sq(x)
      x*x
    end
    function cube(x) sq(x)*x end
    A -> ; cube(A)*k
    A = 3; k = 2
    """)
    assert m.propensities([3]) == [54.0]


def test_power_operator_and_pi():
    m = parse_model("-> A; k*A^2 + pi\nA=3;k=1")
    assert m.propensities([3]) == [pytest.approx(9 + 3.14159265)]


def test_bare_rate_modes():
    text = "A -> B; k\nA=10;B=0;k=0.5"
    assert parse_model(text).propensities([10, 0]) == [5.0]                         # mass action
    assert parse_model(text, bare_rate="antimony").propensities([10, 0]) == [0.5]   # exactly k (Tellurium)
    # a numeric literal behaves like a bare constant
    assert parse_model("A -> B; 0.5\nA=10;B=0").propensities([10, 0]) == [5.0]


def test_explicit_mass_action_expression_identical_in_both_modes():
    text = "A + B -> C; k*A*B\nA=2;B=3;C=0;k=0.5"
    assert parse_model(text).propensities([2, 3, 0]) == parse_model(text, "antimony").propensities([2, 3, 0]) == [3.0]


@pytest.mark.parametrize("text,line", [
    ("A=1;B=0;k=1\nA -> B; k\nat (time > 5): k = 2", 3),            # event
    ("A=1;B=0;k=1\nA' = -k*A\nA -> B; k", 2),                        # rate rule
    ("A=1;B=0;k=1\nunit volume = litre\nA -> B; k", 2),
    ("A=1;B=0;k=1\nA -> B; k\ncompartment c = 5", 3),                # volume != 1
    ("A=1;B=0;k=1\n/* never closed\nA -> B; k", 2),
    ("function f(x)\n x*2\nA -> B; f(k)\nA=1;B=0;k=1", 1),         # missing end
    ("A -> B; f(k,2)\nA=1;B=0;k=1", 1),                              # unknown function
    ("A=1;B=0;k=1\nA -> B; k\nB -> A; k*", 3),                       # unreadable expression
])
def test_unsupported_or_broken_antimony_reports_line(text, line):
    with pytest.raises(ParseError) as e:
        parse_model(text)
    assert e.value.line == line, str(e.value)


def test_circular_definitions_detected():
    with pytest.raises(ParseError):
        parse_model("A -> B; k\nA=1;B=0;k=j;j=k")
    with pytest.raises(ParseError):
        parse_model("A -> B; r\nr := s\ns := r\nA=1;B=0")


def test_export_is_antimony_that_reimports_identically():
    src = """
    function MM(S, V, K) V*S/(K+S) end
    J1: S -> P; MM(S, Vmax, Km)
    J2: P <-> Q; kf*P - kr*Q
    S = 100; P = 0; Q = 0; Vmax = 4; Km = 30; kf = 1; kr = 2
    """
    m = parse_model(src)
    m2 = parse_model(to_antimony(m), bare_rate="antimony")
    counts = [80, 10, 5]
    assert m2.propensities(counts) == pytest.approx(m.propensities(counts))
    assert [r.name for r in m2.reactions] == [r.name for r in m.reactions]


def test_in_compartment_statements_and_boundary_species_with_dollar():
    """A typical Tellurium export: standalone `S1 in cell;` lines, $-boundary species, parenthesised MM rates."""
    m = parse_model("""
    model MM_Pathway()
      compartment cell = 1.0;
      species $X0, S1, S2, $X1;
      $X0 in cell; S1 in cell; S2 in cell; $X1 in cell;
      J1: $X0 -> S1; (Vmax1 * X0) / (Km1 + X0);
      J2: S1  -> S2; (Vmax2 * S1) / (Km2 + S1);
      J3: S2  -> $X1; (Vmax3 * S2) / (Km3 + S2);
      X0 = 10.0; S1 = 0.0; S2 = 0.0; X1 = 0.0;
      Vmax1 = 1.5;  Km1 = 2.0;  Vmax2 = 2.0;  Km2 = 1.5;  Vmax3 = 1.2;  Km3 = 1.0;
    end
    """)
    assert m.species == ["X0", "S1", "S2", "X1"] and m.boundary == {"X0", "X1"}
    assert m.propensities([10, 0, 0, 0])[0] == pytest.approx(1.5 * 10 / 12)
