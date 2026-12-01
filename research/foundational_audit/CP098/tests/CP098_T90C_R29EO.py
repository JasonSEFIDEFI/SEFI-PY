import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EO =====")
print("EXACT RANK-TWO GRAM REDUCTION")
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


print("\nSTAGE 1: verified source reconstruction")

directory = Path(__file__).resolve().parent

sources = {
    "EE": (
        "75b20126c8003cc935ecce95bc5b9b8ea"
        "807b1f96be73919d302208e304e5051"
    ),
    "EJ": (
        "015fefe9135f5c8592ed3d3a1d57142d"
        "096ef3a64fb8e34bdb52a25e0b68134b"
    ),
    "EN": (
        "c0ce47cf66e2c8cb3491e3677107ca219"
        "18894e769d3aa0b71f218b2ff26dab0"
    )
}

for name, expected in sources.items():

    path = directory / (
        f"CP098_T90C_R29{name}.py"
    )

    assert hashlib.sha256(
        path.read_bytes()
    ).hexdigest() == expected

    print(f"PASS: {name} source integrity")

source = directory / "CP098_T90C_R29EE.py"

code = source.read_text()

marker = 'print("\\nSTAGE 6: rank-deficient sector")'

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

k, n, s, w = (
    env[x] for x in
    ("k", "n", "s", "w")
)

r, z, y, h, e, ps, pw = (
    env[x] for x in
    ("r", "z", "y", "h", "e", "ps", "pw")
)

c, m, T, F, lam = (
    env[x] for x in
    ("c", "m", "T", "F", "l")
)

variables = env["variables"]
rates = env["rates"]

rate_map = dict(zip(variables, rates))

Ystar = env["Ystar"]

print("PASS: canonical scalar field reconstructed")


print("\nSTAGE 2: rank-two Gram parametrization")

alpha, beta, zeta = S.symbols(
    "alpha beta zeta",
    real=True
)

gamma = S.Symbol(
    "gamma",
    positive=True
)

v1 = S.Matrix([1, alpha, beta])
v2 = S.Matrix([0, 1, zeta])

G2 = n*(v1*v1.T+gamma*v2*v2.T)

check(
    "rank-two determinant",
    G2.det()
)

check(
    "strict principal minor",
    G2[0, 0]*G2[1, 1]
    -G2[0, 1]**2
    -n**2*gamma
)

a, b, d = S.symbols(
    "a b d",
    real=True
)

test_vector = S.Matrix([a, b, d])

check(
    "positive semidefinite quadratic form",
    (test_vector.T*G2*test_vector)[0]
    -n*(a+alpha*b+beta*d)**2
    -n*gamma*(b+zeta*d)**2
)

assert G2.rank() == 2

print("PASS: exact rank two")
print("PSD follows from N > 0 and gamma > 0.")


print("\nSTAGE 3: exact scalar embedding")

E2 = (
    n*(beta**2+gamma*zeta**2)
    -T**2
    +k*n**2*alpha**2/(4*c**2)
)

embedding = {
    r: n*alpha,
    z: n*(alpha**2+gamma),
    y: n*beta,
    h: n*(alpha*beta+gamma*zeta),
    e: E2
}


def restrict(expr):
    return S.sympify(expr).subs(
        embedding,
        simultaneous=True
    )


et = e+T**2-k*r**2/(4*c**2)

G = S.Matrix([
    [n, r, y],
    [r, z, h],
    [y, h, et]
])

for i in range(3):
    for j in range(3):

        check(
            f"Gram embedding ({i},{j})",
            restrict(G[i, j])-G2[i, j]
        )

delta = n*z-r**2
J = n*h-r*y

check(
    "Delta reconstruction",
    restrict(delta)-n**2*gamma
)

check(
    "J reconstruction",
    restrict(J)-n**2*gamma*zeta
)

check(
    "alpha inverse",
    restrict(r/n)-alpha
)

check(
    "beta inverse",
    restrict(y/n)-beta
)

check(
    "gamma inverse",
    restrict(delta/n**2)-gamma
)

check(
    "zeta inverse",
    restrict(J/delta)-zeta
)


print("\nSTAGE 4: exact coordinate evolution")

def canonical_direction(expr):

    return sum(
        S.diff(expr, x)*dx
        for x, dx in zip(
            variables, rates
        )
    )


lam2 = restrict(lam)

alpha_rate = red(
    restrict(
        canonical_direction(r/n)
    )
)

beta_rate = red(
    restrict(
        canonical_direction(y/n)
    )
)

gamma_rate = red(
    restrict(
        canonical_direction(delta/n**2)
    )
)

zeta_rate = red(
    restrict(
        canonical_direction(J/delta)
    )
)

alpha_expected = (
    alpha**2
    -gamma
    +lam2*alpha
    -beta
    -k
)

beta_expected = (
    (alpha+lam2)*beta
    -gamma*zeta
    -k*n*alpha/(4*c**2)
)

gamma_expected = (
    2*gamma
    *(2*alpha+lam2-zeta)
)

# Independent quotient-rule derivation from
# the previously verified EJ Gram identities.

minor = n*et-y**2

delta_rate_EJ = (
    -2*lam*delta-2*J
)

J_rate_EJ = (
    -minor
    +delta*y/n
    -(2*lam+r/n)*J
)

check(
    "EJ Delta evolution regression",
    canonical_direction(delta)-delta_rate_EJ
)

check(
    "EJ J evolution regression",
    canonical_direction(J)-J_rate_EJ
)

check(
    "rank-two Schur minor identity",
    restrict(minor-J**2/delta)
)

zeta_from_EJ = red(
    restrict(
        J_rate_EJ/delta
        -J*delta_rate_EJ/delta**2
    )
)

zeta_expected = (
    beta+zeta**2-alpha*zeta
)

check(
    "independent EJ quotient-rule evolution",
    zeta_from_EJ-zeta_expected
)

check(
    "alpha evolution",
    alpha_rate-alpha_expected
)

check(
    "beta evolution",
    beta_rate-beta_expected
)

check(
    "gamma evolution",
    gamma_rate-gamma_expected
)

check(
    "zeta evolution",
    zeta_rate-zeta_expected
)

print("alpha' =", alpha_rate)
print("beta'  =", beta_rate)
print("gamma' =", gamma_rate)
print("zeta'  =", zeta_rate)


print("\nSTAGE 5: ten-variable reduced field")

independent = [
    k, n, alpha, beta,
    gamma, zeta,
    s, w, ps, pw
]

reduced_rates = [
    2*lam2*k,
    -2*n*(alpha+lam2),
    alpha_rate,
    beta_rate,
    gamma_rate,
    zeta_rate,
    ps,
    pw,
    -s,
    -w-F
]


def direction(expr):

    return sum(
        S.diff(expr, x)*dx
        for x, dx in zip(
            independent, reduced_rates
        )
    )


for x, dx in zip(
    independent, reduced_rates
):

    if x in rate_map:

        check(
            f"reduced evolution {x}",
            restrict(rate_map[x])-dx
        )

for x in (r, z, y, h):

    check(
        f"embedding tangency {x}",
        direction(embedding[x])
        -restrict(rate_map[x])
    )

print("PASS: rank-two scalar tangency")


print("\nSTAGE 6: canonical conservation defect")

D2 = restrict(
    k*(y-Ystar)/c
)

E2_rate = direction(E2)

check(
    "rank-two conservation defect",
    E2_rate+n*alpha*D2/c
)

print("E2' = -N*alpha*D2/C")
print("D2=0 implies canonical E conservation.")


print("\nSTAGE 7: geometric reconstruction")

beta_star = (
    -c*m/n
    -k/4
    -(alpha**2+gamma)/2
    -pw*alpha/(2*w)
)

check(
    "rank-two beta reconstruction",
    restrict(Ystar)/n-beta_star
)

check(
    "rank-two D factorization",
    D2-k*n*(beta-beta_star)/c
)

Q = (
    S.Rational(3, 2)
    -2*k*s
    +56*k*n/(961*w)
)

Srequired = (
    S.Rational(3, 4)/k
    +28*n/(961*w)
)

check(
    "normal-force reconstruction",
    Q.subs(s, Srequired)
)

check(
    "normal-force tangency",
    direction(Q)
)

print("PASS: geometric and normal-force reconstruction")


print("\nSTAGE 8: rank-two compatibility defect")

H2 = red(
    (
        beta_rate
        -direction(beta_star)
    ).subs(beta, beta_star)
)

assert beta not in H2.free_symbols

print(
    "Compatibility operation count:",
    S.count_ops(H2)
)

numerator, denominator = S.fraction(H2)

assert not denominator.has(zeta)

degree_zeta = S.Poly(
    numerator,
    zeta
).degree()

print(
    "Compatibility numerator degree in zeta:",
    degree_zeta
)

# Derive the coefficient of zeta.
# The explicit beta rate contributes
# -gamma*zeta, while differentiation of
# beta_star contributes +gamma*zeta.

check(
    "compatibility zeta coefficient",
    S.diff(H2, zeta)+2*gamma
)

check(
    "compatibility affine structure",
    S.diff(H2, zeta, 2)
)

zeta_star = red(
    H2.subs(zeta, 0)/(2*gamma)
)

check(
    "exact zeta reconstruction",
    H2.subs(zeta, zeta_star)
)

check(
    "compatibility factorization",
    H2-2*gamma*(zeta_star-zeta)
)

print("H2 = 2*gamma*(zeta_star-zeta)")
print("H2=0 uniquely determines zeta for gamma>0.")


print("\nSTAGE 9: rank-one limiting regression")

check(
    "rank-one alpha limit",
    alpha_rate.subs(gamma, 0)
    -(
        alpha**2
        +lam2*alpha
        -beta-k
    )
)

check(
    "rank-one beta limit",
    beta_rate.subs(gamma, 0)
    -(
        (alpha+lam2)*beta
        -k*n*alpha/(4*c**2)
    )
)

check(
    "rank-one Gram limit",
    (
        G2.subs(gamma, 0)
        -n*v1*v1.T
    ).det()
)

for i in range(3):
    for j in range(3):

        check(
            f"rank-one matrix limit ({i},{j})",
            G2[i, j].subs(gamma, 0)
            -n*v1[i]*v1[j]
        )

check(
    "gamma boundary rate",
    gamma_rate.subs(gamma, 0)
)

print(
    "Rank-one limit is regular "
    "for bounded zeta."
)


print("\nSTAGE 10: exact rational witness")

case = {
    k: S.Integer(3),
    n: S.Integer(4),
    w: S.Integer(1),
    alpha: S.Rational(1, 2),
    gamma: S.Rational(1, 3),
    ps: S.Integer(0),
    pw: S.Integer(0)
}

case[s] = Srequired.subs(case)

case[beta] = beta_star.subs(case)

case[zeta] = zeta_star.subs(case)

G_case = G2.subs(case)

assert G_case.rank() == 2

check(
    "rational witness Gram determinant",
    G_case.det()
)

check(
    "rational witness normal force",
    Q.subs(case)
)

check(
    "rational witness geometric preservation",
    D2.subs(case)
)

check(
    "rational witness first compatibility",
    H2.subs(case)
)

check(
    "rational witness canonical conservation",
    E2_rate.subs(case)
)

print("alpha =", case[alpha])
print("beta =", case[beta])
print("gamma =", case[gamma])
print("zeta =", case[zeta])
print("Gram matrix:")
print(G_case)

print("PASS: instantaneous rank-two compatibility")


print("\nSTAGE 11: interpretation stop-gate")

print(
    "The rank-two chart assumes Delta > 0."
)

print(
    "Rank-two PSD geometry is built into "
    "the exact Gram representation."
)

print(
    "First compatibility uniquely "
    "determines zeta in this chart."
)

print(
    "Preservation of the reconstructed "
    "zeta remains to be tested."
)

print(
    "The Delta=0 rank-two boundary "
    "is not covered by this chart."
)

print(
    "No persistent trajectory has been "
    "constructed by this test."
)

print("\n===== R29EO SUMMARY =====")

print("SOURCE INTEGRITY: PASS")
print("RANK-TWO GRAM PARAMETRIZATION: PASS")
print("POSITIVE SEMIDEFINITE REPRESENTATION: PASS")
print("EXACT SCALAR EMBEDDING: PASS")
print("INVERSE COORDINATE MAP: PASS")
print("COORDINATE EVOLUTION: PASS")
print("REDUCED VECTOR FIELD: PASS")
print("EMBEDDING TANGENCY: PASS")
print("CONSERVATION DEFECT: PASS")
print("NORMAL-FORCE TANGENCY: PASS")
print("GEOMETRIC RECONSTRUCTION: PASS")
print("AFFINE COMPATIBILITY STRUCTURE: PASS")
print("EXACT ZETA ELIMINATION: PASS")
print("RANK-ONE LIMIT REGRESSION: PASS")
print("EXACT RATIONAL WITNESS: PASS")
print("HIGHER COMPATIBILITY: OPEN")
print("RANK-TWO BOUNDARY: OPEN")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
