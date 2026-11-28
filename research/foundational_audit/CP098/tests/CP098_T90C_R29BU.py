import sympy as S
from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BU ===", flush=True)
print("GENERAL RESTRICTED PRESERVATION RESIDUAL")

folder = Path(__file__).parent
path = folder / "CP098_T90C_R29BO.py"

source = path.read_text()
marker = 'print("STAGE 1: verify family"'

assert source.count(marker) == 1

env = {
    "__name__": "r29bu_definitions",
    "__file__": str(path)
}

exec(
    compile(source.split(marker)[0], str(path), "exec"),
    env
)

ns = env["ns"]
pairs = env["pairs"]
point = env["point"]

w, rho, z, b = (
    env[k] for k in ("w", "rho", "z", "b")
)

H = ns["H"]
B = ns["B"]

variables = [
    v for pair in pairs for v in pair
]

assert len(variables) == 22
assert len(set(variables)) == 22

@lru_cache(maxsize=None)
def at(expr):
    if expr == 0:
        return S.Integer(0)

    return S.cancel(
        expr.subs(point, simultaneous=True)
    )

@lru_cache(maxsize=None)
def diff(expr, variable):
    return S.diff(expr, variable)

@lru_cache(maxsize=None)
def diff_at(expr, variable):
    return at(diff(expr, variable))

def pb_at(f, g):

    terms = []

    for x, p in pairs:

        terms.append(
            diff_at(f, x)*diff_at(g, p)
            - diff_at(f, p)*diff_at(g, x)
        )

    return S.cancel(sum(terms))

print("\nSTAGE 1: canonical family", flush=True)

required = (
    "phi1", "phi2", "chi", "psi",
    "theta", "A", "B", "Q", "H"
)

for name in required:

    residual = S.factor(at(ns[name]))

    print(name, "=", residual, flush=True)

    assert residual == 0, (
        "STOP: general family condition failed",
        name
    )

print("PASS: nine general family conditions")

print("\nSTAGE 2: reconstruct D", flush=True)

D = S.factor(pb_at(B, H))

print("D =", D, flush=True)

ND = (
    3694084*b**2*w**4
    + 7626496*b*rho*w**4*z
    + 802816*rho**4*w**4
    + 476656*rho**2*w**6
    + 41330688*rho**2*w**2
    + 3813248*w**4*z**2
    + 19393941*w**4
    + 531948096
)

D_reference = ND/(14776336*w**2)

assert S.cancel(D-D_reference) == 0

print("PASS: general D agrees with R29BO")

print("\nSTAGE 3: Hamiltonian vector field", flush=True)

X = {}

for v in variables:

    value = S.factor(pb_at(v, H))

    if value != 0:
        X[v] = value

        print(
            v, ":", value,
            flush=True
        )

print(
    "Active family components:",
    len(X),
    flush=True
)

print("\nSTAGE 4: exact canonical D gradient", flush=True)

terms = []

for i, (v, velocity) in enumerate(X.items(), 1):

    gradient = S.cancel(
        pb_at(diff(B, v), H)
        + pb_at(B, diff(H, v))
    )

    contribution = S.cancel(
        gradient*velocity
    )

    terms.append(contribution)

    print(
        "Component", i, "of", len(X),
        "|", v,
        "| complete",
        flush=True
    )

print("\nSTAGE 5: general preservation residual", flush=True)

J = S.factor(S.cancel(sum(terms)))

print("J =", J, flush=True)

NJ, DJ = S.fraction(J)

print("Numerator =", S.factor(NJ), flush=True)
print("Denominator =", S.factor(DJ), flush=True)

assert J.free_symbols <= {w, rho, z, b}

assert J != 0

print("PASS: exact rational family expression")

print("\nSTAGE 6: recover certified witness", flush=True)

a = S.Integer(18322656640)
c = S.Integer(-3540779105575)
d = S.Integer(140523219354001)

disc = c**2-4*a*d
assert disc > 0

t = (-c+S.sqrt(disc))/(2*a)

assert t.is_positive is True
assert S.simplify(a*t**2+c*t+d) == 0

rv = S.sqrt(5)
zv = S.sqrt(t)

bv = -(
    12544*rv**4
    + 645792*rv**2
    + 8311689
)/(59582*rv*zv)

witness = {
    w: S.Integer(1),
    rho: rv,
    z: zv,
    b: bv
}

assert S.simplify(
    D.subs(witness, simultaneous=True)
) == 0

J_witness = S.simplify(
    J.subs(witness, simultaneous=True)
)

J_reference = (
    -1069650958172500815*S.sqrt(31)
    + 581881489*S.sqrt(1533185876431277535)
)/(
    35500147240*S.sqrt(
        7*S.sqrt(49457608917137985)
        + 3684473575
    )
)

difference = S.simplify(
    J_witness-J_reference
)

print("Witness J =", J_witness, flush=True)
print("Reference difference =", difference)

assert difference == 0

print("PASS: exact agreement with R29BS/R29BT")

print("\nSTAGE 7: polynomial structure", flush=True)

P = S.Poly(NJ, b, z, rho, w)

print("Total degree =", P.total_degree())
print("Degree in b =", P.degree(b))
print("Degree in z =", P.degree(z))
print("Degree in rho =", P.degree(rho))
print("Degree in w =", P.degree(w))
print("Monomial count =", len(P.terms()))

print("\nNumerator factorization:")

constant, factors = S.factor_list(NJ)

print("Constant =", constant)

for factor, multiplicity in factors:

    print(
        "Factor:", factor,
        "| multiplicity:", multiplicity,
        flush=True
    )

print("\n===== R29BU SUMMARY =====")
print("GENERAL FAMILY CONDITIONS: PASS")
print("GENERAL D RECONSTRUCTION: PASS")
print("GENERAL J RECONSTRUCTION: PASS")
print("EXACT WITNESS AGREEMENT: PASS")
print("DEGENERATE CONSISTENCY LOCUS: OPEN")
print("FULL DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start, 3),
    flush=True
)
