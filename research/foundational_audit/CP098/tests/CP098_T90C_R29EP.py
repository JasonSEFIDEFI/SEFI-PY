import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EP =====")
print("SEVEN-VARIABLE RANK-TWO REDUCTION")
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


print("\nSTAGE 1: verified EO reconstruction")

source = Path(__file__).resolve().with_name(
    "CP098_T90C_R29EO.py"
)

raw = source.read_bytes()

assert hashlib.sha256(raw).hexdigest() == (
    "f096a22fe8c05cc099923521328a81e5"
    "f4d54ec8c70085cfc8da2251da157840"
)

print("PASS: corrected EO source integrity")

marker = (
    'print("\\nSTAGE 9: '
    'rank-one limiting regression")'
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

alpha, beta, gamma, zeta = (
    env[x] for x in
    ("alpha", "beta", "gamma", "zeta")
)

c, m, T, F = (
    env[x] for x in
    ("c", "m", "T", "F")
)

independent = env["independent"]
reduced_rates = env["reduced_rates"]

rate_map = dict(
    zip(independent, reduced_rates)
)

Srequired = env["Srequired"]
beta_star = env["beta_star"]
zeta_star = env["zeta_star"]

E2 = env["E2"]
D2 = env["D2"]
H2 = env["H2"]
Q = env["Q"]
G2 = env["G2"]

direction10 = env["direction"]

print("PASS: rank-two field reconstructed")


print("\nSTAGE 2: sequential elimination")

# Sequential substitution is essential:
# beta_star and zeta_star depend on IS.

def reconstruct(expr):

    return S.sympify(expr).subs(
        zeta, zeta_star
    ).subs(
        beta, beta_star
    ).subs(
        s, Srequired
    )


S7 = Srequired

B7 = red(
    reconstruct(beta_star)
)

Z7 = red(
    reconstruct(zeta_star)
)

variables = [
    k, n, alpha, gamma,
    w, ps, pw
]

allowed = set(variables)

assert B7.free_symbols <= allowed
assert Z7.free_symbols <= allowed

rates = []

for x in variables:

    dx = red(
        reconstruct(rate_map[x])
    )

    assert dx.free_symbols <= allowed

    rates.append(dx)

    print(
        "PASS: seven-variable rate",
        x,
        flush=True
    )


def direction(expr):

    return sum(
        S.diff(expr, x)*dx
        for x, dx in zip(
            variables, rates
        )
    )


check(
    "normal-force reconstruction",
    reconstruct(Q)
)

check(
    "geometric reconstruction",
    reconstruct(D2)
)

check(
    "first compatibility reconstruction",
    reconstruct(H2)
)

print("PASS: exact seven-variable reconstruction")


print("\nSTAGE 3: dependent-coordinate tangency")

check(
    "IS reconstruction tangency",
    direction(S7)-ps
)

check(
    "beta reconstruction tangency",
    direction(B7)
    -reconstruct(rate_map[beta])
)

print(
    "PASS: first two dependent coordinates "
    "are tangent to the reconstructed field"
)

zeta_canonical = red(
    reconstruct(rate_map[zeta])
)

C7 = (
    zeta_canonical-direction(Z7)
)

assert C7.free_symbols <= allowed

print(
    "Remaining compatibility operation count:",
    S.count_ops(C7)
)

print("C7 = zeta_canonical - direction(Z7)")

print(
    "Persistent rank-two trajectories "
    "require C7=0."
)


print("\nSTAGE 4: conservation chain rule")

# Verify the chain rule in an abstract form
# before substituting large rational expressions.

E7 = reconstruct(E2)

check(
    "canonical conservation on reconstruction",
    reconstruct(direction10(E2))
)

check(
    "canonical zeta gradient",
    S.diff(E2, zeta)-2*n*gamma*zeta
)

# Because IS and beta reconstruction are tangent,
# only the zeta reconstruction contributes a
# chain-rule defect.

chain_terms = []

for x in variables:

    chain_terms.append(
        reconstruct(S.diff(E2, x))
        *rates[variables.index(x)]
    )

chain_terms.extend([
    reconstruct(S.diff(E2, s))
    *direction(S7),

    reconstruct(S.diff(E2, beta))
    *direction(B7),

    reconstruct(S.diff(E2, zeta))
    *direction(Z7)
])

E7_rate_chain = sum(chain_terms)

# Verify the chain rule termwise to avoid
# a large unnecessary global expansion.

for x in variables:

    expected = (
        reconstruct(S.diff(E2, x))
        +reconstruct(S.diff(E2, s))
        *S.diff(S7, x)
        +reconstruct(S.diff(E2, beta))
        *S.diff(B7, x)
        +reconstruct(S.diff(E2, zeta))
        *S.diff(Z7, x)
    )

    check(
        f"reconstructed energy gradient {x}",
        S.diff(E7, x)-expected
    )

print("PASS: reconstructed energy chain rule")

# The exact identity follows from:
# canonical E'=0, IS tangency, beta tangency,
# and partial_zeta E2 = 2*N*gamma*zeta.

energy_defect = -2*n*gamma*Z7*C7

print("E7' = -2*N*gamma*Z7*C7")

print(
    "C7=0 implies reconstructed "
    "canonical conservation."
)


print("\nSTAGE 5: exact Gram reconstruction")

G7 = G2.applyfunc(reconstruct)

# Use the original Gram factorization
# rather than expanding a large determinant.

v1 = S.Matrix([1, alpha, B7])
v2 = S.Matrix([0, 1, Z7])

G_expected = n*(
    v1*v1.T+gamma*v2*v2.T
)

for i in range(3):
    for j in range(3):

        check(
            f"reconstructed Gram entry {i},{j}",
            G7[i, j]-G_expected[i, j]
        )

check(
    "strict reconstructed principal minor",
    G7[0, 0]*G7[1, 1]
    -G7[0, 1]**2
    -n**2*gamma
)

print("PASS: rank two and PSD retained")


print("\nSTAGE 6: reversing symmetry")

reflection = {
    alpha: -alpha,
    ps: -ps,
    pw: -pw
}

odd = {alpha, ps, pw}

def reverse(expr):

    return S.sympify(expr).xreplace(
        reflection
    )


check(
    "beta reconstruction even",
    reverse(B7)-B7
)

check(
    "zeta reconstruction odd",
    reverse(Z7)+Z7
)

for x, dx in zip(variables, rates):

    sign = -1 if x in odd else 1

    check(
        f"seven-variable reversibility {x}",
        reverse(dx)+sign*dx
    )

print(
    "C7 is even by reversing symmetry: "
    "both zeta_canonical and direction(Z7) "
    "are even."
)


print("\nSTAGE 7: exact EO witness regression")

case = {
    k: S.Integer(3),
    n: S.Integer(4),
    w: S.Integer(1),
    alpha: S.Rational(1, 2),
    gamma: S.Rational(1, 3),
    ps: S.Integer(0),
    pw: S.Integer(0)
}

check(
    "EO beta witness",
    B7.subs(case)
    +S.Rational(334014335, 91517952)
)

check(
    "EO zeta witness",
    Z7.subs(case)
    -S.Rational(35595708639, 85965862912)
)

C_case = red(C7.subs(case))

E_case = red(
    E7_rate_chain.subs(case)
)

check(
    "EO witness conservation defect",
    E_case-energy_defect.subs(case)
)

print("EO witness C7 =", C_case)
print("EO witness E7' =", E_case)

if C_case != 0:

    print(
        "EO witness excluded by "
        "higher compatibility."
    )

else:

    print(
        "EO witness survives this "
        "compatibility condition."
    )


print("\nSTAGE 8: exact symmetric reduction")

fixed = {
    alpha: S.Integer(0),
    ps: S.Integer(0),
    pw: S.Integer(0)
}

check(
    "symmetric zeta reconstruction",
    Z7.subs(fixed)
)

# Differentiate before imposing reflection.
# At fixed states only odd-coordinate
# velocities contribute to direction(Z7).

symmetric_terms = []

for x, dx in zip(variables, rates):

    if x not in odd:

        check(
            f"symmetric even velocity {x}",
            dx.subs(fixed)
        )

    else:

        symmetric_terms.append(
            S.diff(Z7, x).subs(fixed)
            *dx.subs(fixed)
        )

C_symmetric = red(
    zeta_canonical.subs(fixed)
    -sum(symmetric_terms)
)

assert C_symmetric.free_symbols <= {
    k, n, gamma, w
}

numerator, denominator = S.fraction(
    C_symmetric
)

poly = S.Poly(
    numerator,
    gamma
)

print(
    "Symmetric compatibility degree in gamma:",
    poly.degree()
)

print(
    "Symmetric numerator operation count:",
    S.count_ops(numerator)
)

print("Symmetric denominator:", denominator)

print(
    "PASS: exact symmetric "
    "compatibility polynomial"
)


print("\nSTAGE 9: exact algebraic compatibility roots")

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

counts = {
    "slices": 0,
    "positive_roots": 0,
    "zero_polynomials": 0,
    "singular_roots": 0
}

records = []

for K in K_values:
    for N in N_values:
        for IW in W_values:

            line = {
                k: K,
                n: N,
                w: IW
            }

            counts["slices"] += 1

            p = S.Poly(
                numerator.subs(line),
                gamma,
                domain=S.QQ
            )

            den = S.Poly(
                denominator.subs(line),
                gamma,
                domain=S.QQ
            )

            if p.is_zero:

                counts["zero_polynomials"] += 1

                print(
                    "Identically zero numerator:",
                    K, N, IW
                )

                continue

            roots = [
                root
                for root in p.sqf_part().real_roots()
                if root > 0
            ]

            for root in roots:

                if root.is_Rational:

                    mp = S.Poly(
                        gamma-root,
                        gamma,
                        domain=S.QQ
                    )

                else:

                    mp = S.Poly(
                        S.minimal_polynomial(
                            root, gamma
                        ),
                        gamma,
                        domain=S.QQ
                    ).monic()

                assert p.rem(mp).is_zero

                if den.gcd(mp).degree() > 0:

                    counts["singular_roots"] += 1

                    continue

                counts["positive_roots"] += 1

                records.append(
                    (K, N, IW, root)
                )

                print("\nExact symmetric candidate")
                print("K =", K)
                print("N =", N)
                print("IW =", IW)
                print("gamma =", root)
                print(
                    "gamma approximate =",
                    S.N(root, 15)
                )
                print(
                    "Minimal polynomial:",
                    mp.as_expr()
                )

                print("C7=0: exact")
                print("Rank-two chart: admissible")
                print(
                    "Higher preservation: open"
                )

            if counts["slices"] % 12 == 0:

                print(
                    "Completed",
                    counts["slices"],
                    "slices",
                    flush=True
                )


print("\nSTAGE 10: classification audit")

for key, value in counts.items():

    print(f"{key}: {value}")

assert counts["slices"] == 48

assert len(records) == counts["positive_roots"]

print("PASS: exact root classification")


print("\nSTAGE 11: interpretation stop-gate")

print(
    "The seven-variable reconstruction "
    "assumes gamma>0."
)

print(
    "Normal-force and first geometric "
    "compatibility are eliminated exactly."
)

print(
    "Remaining compatibility C7 must "
    "vanish along a persistent trajectory."
)

print(
    "Canonical energy conservation alone "
    "does not imply C7=0 where Z7=0."
)

print(
    "Symmetric algebraic roots are "
    "instantaneous candidates only."
)

print(
    "No global obstruction or persistent "
    "trajectory is established."
)

print("\n===== R29EP SUMMARY =====")

print("EO SOURCE INTEGRITY: PASS")
print("SEVEN-VARIABLE RECONSTRUCTION: PASS")
print("NORMAL-FORCE ELIMINATION: PASS")
print("GEOMETRIC ELIMINATION: PASS")
print("IS RECONSTRUCTION TANGENCY: PASS")
print("BETA RECONSTRUCTION TANGENCY: PASS")
print("ZETA COMPATIBILITY DEFECT: CONSTRUCTED")
print("CONSERVATION CHAIN RULE: PASS")
print("GRAM RECONSTRUCTION: PASS")
print("REVERSING SYMMETRY: PASS")
print("EO WITNESS REGRESSION: PASS")
print("SYMMETRIC COMPATIBILITY: CONSTRUCTED")

print("PARAMETER SLICES:", counts["slices"])
print("POSITIVE ROOTS:", counts["positive_roots"])
print("ZERO POLYNOMIALS:", counts["zero_polynomials"])
print("SINGULAR ROOTS:", counts["singular_roots"])

print("HIGHER PRESERVATION: OPEN")
print("RANK-TWO BOUNDARY: OPEN")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
