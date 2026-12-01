import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EL =====")
print("RANK-ONE CUBIC COMPATIBILITY CLASSIFICATION")
print("SymPy:", S.__version__)


def red(expr):
    return S.factor(S.cancel(expr))


def check(label, expr):
    t = perf_counter()
    result = red(expr)

    assert result == 0, (label, result)

    print(
        f"PASS: {label} "
        f"({perf_counter()-t:.3f}s)",
        flush=True
    )


print("\nSTAGE 1: verified EK reconstruction")

source = Path(__file__).resolve().with_name(
    "CP098_T90C_R29EK.py"
)

raw = source.read_bytes()

assert hashlib.sha256(raw).hexdigest() == (
    "a2224634130febd41e0369259d608e837"
    "611e01f1b3865138d2bbceea3afba5b"
)

print("PASS: EK source integrity")

marker = (
    'print("\\nSTAGE 9: '
    'exact rational regression")'
)

code = raw.decode()

assert code.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

with contextlib.redirect_stdout(io.StringIO()):
    exec(
        compile(
            code.split(marker, 1)[0],
            str(source),
            "exec"
        ),
        env
    )

k, n, s, w, ps, pw = (
    env[x] for x in
    ("k", "n", "s", "w", "ps", "pw")
)

alpha = env["alpha"]
beta = env["beta"]

c = env["c"]
m = env["m"]
T = env["T"]
F = env["F"]

E1 = env["E1"]
D1 = env["D1"]

Q = env["Q"]

Srequired = env["Srequired"]
beta_star = env["beta_star"]

compatibility = env["compatibility"]

independent = env["independent"]
reduced_rates = env["reduced_rates"]

rate8 = dict(
    zip(independent, reduced_rates)
)

print("PASS: rank-one scalar field reconstructed")


print("\nSTAGE 2: six-variable reconstruction")

variables = [k, n, alpha, w, ps, pw]


def embed(expr):
    expr = S.sympify(expr)

    return expr.subs(
        beta, beta_star
    ).subs(
        s, Srequired
    )


rates = [
    red(embed(rate8[x]))
    for x in variables
]


def direction(expr):
    return sum(
        S.diff(expr, x)*dx
        for x, dx in zip(variables, rates)
    )


for x, dx in zip(variables, rates):
    assert dx.free_symbols <= set(variables)

    print(
        f"PASS: six-variable rate {x}"
    )

check("normal-force reconstruction", embed(Q))

check("geometric reconstruction", embed(D1))

check(
    "IS reconstruction tangency",
    direction(Srequired)-ps
)

H = red(embed(compatibility))

check(
    "beta reconstruction defect",
    embed(rate8[beta])
    -direction(embed(beta_star))
    -H
)

print("PASS: exact six-variable field")


print("\nSTAGE 3: conservation defect")

E6 = red(embed(E1))

# E1 depends on beta and IS.
# The IS reconstruction is tangent.
# The beta reconstruction has defect H.

expected = -embed(
    S.diff(E1, beta)
)*H

check(
    "six-variable conservation defect",
    direction(E6)-expected
)

check(
    "compact conservation defect",
    direction(E6)
    +2*n*embed(beta_star)*H
)

print("E6' = -2*N*beta_star*H")
print("H=0 implies E6'=0.")


print("\nSTAGE 4: cubic polynomial structure")

numerator, denominator = S.fraction(H)

assert not denominator.has(alpha)

P = S.Poly(numerator, alpha)

degree = P.degree()

assert degree == 3

print("Compatibility degree:", degree)

for j in range(3, -1, -1):

    coeff = red(P.nth(j))

    print(
        f"Coefficient alpha^{j}:",
        coeff
    )

check(
    "polynomial reconstruction",
    H-P.as_expr()/denominator
)

print(
    "Denominator:",
    S.factor(denominator)
)

# Verify the denominator is a monomial
# in the positive variables K, N, IW,
# and/or a positive polynomial.

den_poly = S.Poly(
    denominator,
    k, n, w
)

den_coeffs = den_poly.coeffs()

assert (
    all(x > 0 for x in den_coeffs)
    or
    all(x < 0 for x in den_coeffs)
)

print("PASS: denominator nonzero on positive domain")


print("\nSTAGE 5: reversing symmetry")

reflection = {
    alpha: -alpha,
    ps: -ps,
    pw: -pw
}


def reverse(expr):
    return S.sympify(expr).xreplace(
        reflection
    )


check(
    "compatibility odd parity",
    reverse(H)+H
)

check(
    "reconstructed beta even parity",
    reverse(embed(beta_star))
    -embed(beta_star)
)

check(
    "reconstructed E even parity",
    reverse(E6)-E6
)

for x, dx in zip(variables, rates):

    sign = -1 if x in reflection else 1

    check(
        f"reduced reversing symmetry {x}",
        reverse(dx)+sign*dx
    )

print("PASS: six-variable reversibility")


print("\nSTAGE 6: symmetric cubic reduction")

symmetric = {
    ps: S.Integer(0),
    pw: S.Integer(0)
}

Hs = red(H.subs(symmetric))

num_s, den_s = S.fraction(Hs)

Ps = S.Poly(num_s, alpha)

check(
    "symmetric cubic odd parity",
    Hs.subs(alpha, -alpha)+Hs
)

assert Ps.degree() <= 3

assert Ps.nth(0) == 0
assert Ps.nth(2) == 0

A3 = red(Ps.nth(3))
A1 = red(Ps.nth(1))

print("Symmetric cubic coefficient:", A3)
print("Symmetric linear coefficient:", A1)

check(
    "symmetric cubic factorization",
    num_s-alpha*(A3*alpha**2+A1)
)

print(
    "Symmetric compatibility factors "
    "into alpha and a quadratic."
)


print("\nSTAGE 7: differentiated compatibility")

# On H=0, differentiation of its
# numerator is sufficient because
# the denominator is nonzero.

Pdot = direction(P.as_expr())

Hdot = direction(H)

check(
    "compatibility quotient rule",
    Hdot
    -Pdot/denominator
    +P.as_expr()
    *direction(denominator)
    /denominator**2
)

print(
    "Necessary conditions: P=0, Pdot=0"
)

print(
    "Pdot operation count:",
    S.count_ops(Pdot)
)

# Keep differentiation before
# imposing reflection symmetry.

Pdot_s = Pdot.subs(
    symmetric,
    simultaneous=True
)

check(
    "symmetric derivative even parity",
    Pdot_s.subs(alpha, -alpha)-Pdot_s
)

print("PASS: differentiated parity")


print("\nSTAGE 8: exact rational slices")

K_values = [
    S.Rational(1, 2),
    S.Integer(1),
    S.Integer(3),
    S.Integer(8)
]

N_values = [
    S.Rational(1, 4),
    S.Integer(1),
    S.Integer(4),
    S.Integer(16)
]

W_values = [
    S.Rational(1, 2),
    S.Integer(1),
    S.Integer(2)
]

momentum_values = [
    (0, 0),
    (1, 0),
    (-1, 0),
    (0, 1),
    (0, -1)
]

counts = {
    "slices": 0,
    "real_roots": 0,
    "first_derivative_exclusions": 0,
    "surviving_roots": 0,
    "coprime_slices": 0,
    "zero_compatibility_polynomials": 0
}

survivors = []

for K in K_values:
    for N in N_values:
        for W in W_values:
            for PS, PW in momentum_values:

                case = {
                    k: K,
                    n: N,
                    w: W,
                    ps: S.Integer(PS),
                    pw: S.Integer(PW)
                }

                counts["slices"] += 1

                p = S.Poly(
                    P.as_expr().subs(
                        case,
                        simultaneous=True
                    ),
                    alpha,
                    domain=S.QQ
                )

                qexpr = S.cancel(
                    Pdot.subs(
                        case,
                        simultaneous=True
                    )
                )

                qnum, qden = S.fraction(qexpr)

                assert not qden.has(alpha)

                q = S.Poly(
                    qnum,
                    alpha,
                    domain=S.QQ
                )

                if p.is_zero:

                    counts[
                        "zero_compatibility_polynomials"
                    ] += 1

                    survivors.append(
                        ("zero polynomial", case)
                    )

                    continue

                roots = p.sqf_part().real_roots()

                counts["real_roots"] += len(roots)

                gcd = p.gcd(q).monic()

                if gcd.degree() == 0:

                    counts["coprime_slices"] += 1

                    counts[
                        "first_derivative_exclusions"
                    ] += len(roots)

                else:

                    common_roots = (
                        gcd.sqf_part().real_roots()
                    )

                    counts[
                        "surviving_roots"
                    ] += len(common_roots)

                    counts[
                        "first_derivative_exclusions"
                    ] += (
                        len(roots)-len(common_roots)
                    )

                    for root in common_roots:

                        survivors.append(
                            (case, root)
                        )

                if counts["slices"] % 20 == 0:

                    print(
                        "Completed",
                        counts["slices"],
                        "slices;",
                        "surviving roots:",
                        counts["surviving_roots"],
                        flush=True
                    )


print("\nSTAGE 9: classification audit")

for key, value in counts.items():
    print(f"{key}: {value}")

assert counts["slices"] == 240

assert (
    counts["first_derivative_exclusions"]
    +counts["surviving_roots"]
    ==counts["real_roots"]
)

print("\nSurviving compatibility records:")

for record in survivors:
    print(record)

if not survivors:

    print(
        "All tested real compatibility roots "
        "fail first differentiated compatibility."
    )

else:

    print(
        "Surviving records require "
        "higher preservation analysis."
    )


print("\nSTAGE 10: EK exact regression")

case = {
    k: S.Integer(3),
    n: S.Integer(4),
    alpha: S.Rational(1, 2),
    w: S.Integer(1),
    ps: S.Integer(0),
    pw: S.Integer(0)
}

check(
    "EK compatibility residual",
    H.subs(case)
    -S.Rational(
        5840304373,
        42982931456
    )
)


print("\nSTAGE 11: interpretation stop-gate")

print(
    "The six-variable field is an exact "
    "reconstruction with compatibility defect H."
)

print(
    "A persistent rank-one trajectory "
    "must preserve H=0."
)

print(
    "Finite rational slices do not exhaust "
    "the continuous parameter domain."
)

print("\n===== R29EL SUMMARY =====")

print("EK SOURCE INTEGRITY: PASS")
print("SIX-VARIABLE RECONSTRUCTION: PASS")
print("NORMAL-FORCE TANGENCY: PASS")
print("GEOMETRIC COMPATIBILITY DEFECT: PASS")
print("CONSERVATION DEFECT IDENTITY: PASS")
print("CUBIC POLYNOMIAL STRUCTURE: PASS")
print("POSITIVE-DOMAIN DENOMINATOR: PASS")
print("REVERSING SYMMETRY: PASS")
print("SYMMETRIC CUBIC FACTORIZATION: PASS")
print("DIFFERENTIATED COMPATIBILITY: PASS")

print("RATIONAL SLICES:", counts["slices"])
print("REAL ROOTS:", counts["real_roots"])

print(
    "FIRST DERIVATIVE EXCLUSIONS:",
    counts["first_derivative_exclusions"]
)

print(
    "SURVIVING ROOTS:",
    counts["surviving_roots"]
)

print(
    "ZERO COMPATIBILITY POLYNOMIALS:",
    counts["zero_compatibility_polynomials"]
)

print("EK REGRESSION: PASS")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
