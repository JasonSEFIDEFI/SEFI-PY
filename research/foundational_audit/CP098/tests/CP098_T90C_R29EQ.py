import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EQ =====")
print("REGULARIZED RANK-TWO BOUNDARY DYNAMICS")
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
    "EO": (
        "f096a22fe8c05cc099923521328a81e5"
        "f4d54ec8c70085cfc8da2251da157840"
    ),
    "EP": (
        "80fad6fc6e819b5ae78143da952adce"
        "766e6f64c32f7195f692ed215b6e80fa8"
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

source = directory / "CP098_T90C_R29EO.py"

code = source.read_text()

marker = (
    'print("\\nSTAGE 9: '
    'rank-one limiting regression")'
)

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

r, z, y, h, e = (
    env[x] for x in
    ("r", "z", "y", "h", "e")
)

alpha, beta, gamma, zeta = (
    env[x] for x in
    ("alpha", "beta", "gamma", "zeta")
)

c, T, F, lam2 = (
    env[x] for x in
    ("c", "T", "F", "lam2")
)

direction10 = env["direction"]
canonical_direction = env["canonical_direction"]

beta_star = env["beta_star"]
Srequired = env["Srequired"]
H2 = env["H2"]

rate_map = env["rate_map"]

print("PASS: verified rank-two field reconstructed")


print("\nSTAGE 2: regularized Gram coordinates")

b = S.Symbol("b_regular", real=True)

d = S.Symbol(
    "d_regular",
    nonnegative=True
)

G = n*S.Matrix([
    [1, alpha, beta],
    [
        alpha,
        alpha**2+gamma,
        alpha*beta+b
    ],
    [
        beta,
        alpha*beta+b,
        beta**2+d
    ]
])

R = gamma*d-b**2

check(
    "regularized Gram determinant",
    G.det()-n**3*R
)

L = S.Matrix([
    [1, 0, 0],
    [alpha, 1, 0],
    [beta, 0, 1]
])

G_schur = S.Matrix([
    [1, 0, 0],
    [0, gamma, b],
    [0, b, d]
])

check(
    "invertible Schur congruence",
    L.det()-1
)

for i in range(3):
    for j in range(3):

        check(
            f"Schur congruence ({i},{j})",
            G[i, j]
            -(n*L*G_schur*L.T)[i, j]
        )

open_chart = {
    b: gamma*zeta,
    d: gamma*zeta**2
}

G2 = env["G2"]

for i in range(3):
    for j in range(3):

        check(
            f"open-chart regression ({i},{j})",
            G[i, j].subs(open_chart)-G2[i, j]
        )

print(
    "PSD iff gamma >= 0, d >= 0, "
    "and gamma*d-b^2 >= 0."
)

print(
    "Rank <= 2 iff gamma*d-b^2 = 0."
)


print("\nSTAGE 3: regularized vector field")

alpha_rate = (
    alpha**2-gamma
    +lam2*alpha-beta-k
)

beta_rate = (
    (alpha+lam2)*beta
    -b
    -k*n*alpha/(4*c**2)
)

gamma_rate = (
    2*(2*alpha+lam2)*gamma
    -2*b
)

b_rate = (
    (3*alpha+2*lam2)*b
    +gamma*beta-d
)

d_rate = (
    2*(alpha+lam2)*d
    +2*beta*b
)

check(
    "regularized alpha evolution",
    alpha_rate-env["alpha_rate"]
)

check(
    "regularized beta evolution",
    beta_rate.subs(open_chart)
    -env["beta_rate"]
)

check(
    "regularized gamma evolution",
    gamma_rate.subs(open_chart)
    -env["gamma_rate"]
)

check(
    "regularized b evolution",
    b_rate.subs(open_chart)
    -direction10(gamma*zeta)
)

check(
    "regularized d evolution",
    d_rate.subs(open_chart)
    -direction10(gamma*zeta**2)
)

variables = [
    k, n, alpha, beta,
    gamma, b, d,
    s, w, ps, pw
]

rates = [
    2*lam2*k,
    -2*n*(alpha+lam2),
    alpha_rate,
    beta_rate,
    gamma_rate,
    b_rate,
    d_rate,
    ps,
    pw,
    -s,
    -w-F
]


def direction(expr):

    return sum(
        S.diff(expr, x)*dx
        for x, dx in zip(
            variables, rates
        )
    )


for x, dx in zip(variables, rates):

    denominator = S.fraction(
        S.cancel(dx)
    )[1]

    assert not denominator.has(
        gamma, b, d
    )

    print(
        "PASS: boundary-regular rate",
        x
    )

print("PASS: regularized field constructed")


print("\nSTAGE 4: exact determinant propagation")

check(
    "Schur determinant propagation",
    direction(R)
    -(6*alpha+4*lam2)*R
)

print(
    "R' = (6*alpha+4*lambda)*R"
)

print(
    "R=0 is invariant under "
    "the regularized scalar field."
)

A = S.Matrix([
    [
        2*alpha+lam2,
        -1
    ],
    [
        beta,
        alpha+lam2
    ]
])

Sblock = S.Matrix([
    [gamma, b],
    [b, d]
])

Sblock_rate = Sblock.applyfunc(direction)

expected = A*Sblock+Sblock*A.T

for i in range(2):
    for j in range(2):

        check(
            f"Schur block congruence ({i},{j})",
            Sblock_rate[i, j]
            -expected[i, j]
        )

print(
    "PSD and Schur-block rank propagate "
    "by invertible congruence."
)


print("\nSTAGE 5: canonical embedding audit")

Ereg = (
    n*(beta**2+d)
    -T**2
    +k*n**2*alpha**2/(4*c**2)
)

embedding = {
    r: n*alpha,
    z: n*(alpha**2+gamma),
    y: n*beta,
    h: n*(alpha*beta+b),
    e: Ereg
}


def embed(expr):

    return S.sympify(expr).subs(
        embedding,
        simultaneous=True
    )


for x in (r, z, y, h):

    check(
        f"canonical embedding tangency {x}",
        direction(embedding[x])
        -embed(rate_map[x])
    )

Dreg = (
    k*n*(beta-beta_star)/c
)

check(
    "regularized conservation defect",
    direction(Ereg)
    +n*alpha*Dreg/c
)

Q = env["Q"]

check(
    "normal-force tangency",
    direction(Q)
)

print("PASS: canonical scalar correspondence")


print("\nSTAGE 6: rank stratification")

boundary = {
    gamma: S.Integer(0),
    b: S.Integer(0)
}

G_boundary = G.subs(boundary)

v = S.Matrix([1, alpha, beta])
u = S.Matrix([0, 0, 1])

expected = n*(v*v.T+d*u*u.T)

for i in range(3):
    for j in range(3):

        check(
            f"boundary Gram entry ({i},{j})",
            G_boundary[i, j]
            -expected[i, j]
        )

check(
    "boundary strict minor",
    G_boundary[0, 0]*G_boundary[2, 2]
    -G_boundary[0, 2]**2
    -n**2*d
)

print(
    "At gamma=0, PSD requires b=0."
)

print(
    "At gamma=b=0, d>0 gives rank two."
)

print(
    "At gamma=b=d=0, full Gram rank is one."
)


print("\nSTAGE 7: quadratic boundary contact")

check(
    "boundary gamma velocity",
    gamma_rate.subs(boundary)
)

check(
    "boundary b velocity",
    b_rate.subs(boundary)+d
)

check(
    "boundary d velocity",
    d_rate.subs(boundary)
    -2*(alpha+lam2)*d
)

gamma_second = direction(gamma_rate)

check(
    "exact quadratic contact coefficient",
    gamma_second.subs(boundary)-2*d
)

b_second = direction(b_rate)

check(
    "rank-one boundary gamma acceleration",
    gamma_second.subs({
        **boundary,
        d: 0
    })
)

print("At rank-two boundary:")
print("gamma' = 0")
print("b' = -d")
print("gamma'' = 2*d > 0")

print(
    "For smooth local trajectories "
    "with d0>0:"
)

print("gamma(t) = d0*t^2 + O(t^3)")
print("b(t) = -d0*t + O(t^2)")

print(
    "Thus zeta=b/gamma has leading "
    "behavior -1/t."
)

print(
    "The zeta divergence is a coordinate "
    "singularity, not necessarily rank loss."
)


print("\nSTAGE 8: first compatibility at the boundary")

Hreg = red(
    (
        beta_rate
        -direction(beta_star)
    ).subs(beta, beta_star)
)

check(
    "regularized compatibility regression",
    Hreg.subs(open_chart)-H2
)

check(
    "regularized b coefficient",
    S.diff(Hreg, b)+2
)

check(
    "regularized d independence",
    S.diff(Hreg, d)
)

b_star = red(
    Hreg.subs(b, 0)/2
)

check(
    "regularized compatibility factorization",
    Hreg-2*(b_star-b)
)

check(
    "open-chart compatibility reconstruction",
    b_star-gamma*env["zeta_star"]
)

boundary_compatibility = red(
    b_star.subs(gamma, 0)
)

print(
    "Boundary compatibility operation count:",
    S.count_ops(boundary_compatibility)
)

print(
    "Hreg = 2*(b_star-b)"
)

print(
    "At gamma=b=0, persistent "
    "compatibility requires b_star=0."
)


print("\nSTAGE 9: exact boundary witness")

case = {
    k: S.Integer(3),
    n: S.Integer(4),
    w: S.Integer(1),
    alpha: S.Integer(0),
    gamma: S.Integer(0),
    b: S.Integer(0),
    d: S.Rational(1, 2),
    ps: S.Integer(0),
    pw: S.Integer(0)
}

case[s] = Srequired.subs(case)
case[beta] = beta_star.subs(case)

G_case = G.subs(case)

assert G_case.rank() == 2

check(
    "boundary witness determinant",
    G_case.det()
)

check(
    "boundary witness Schur relation",
    R.subs(case)
)

check(
    "boundary witness normal force",
    Q.subs(case)
)

check(
    "boundary witness geometric condition",
    Dreg.subs(case)
)

check(
    "boundary witness first compatibility",
    Hreg.subs(case)
)

check(
    "boundary witness gamma velocity",
    gamma_rate.subs(case)
)

check(
    "boundary witness gamma acceleration",
    gamma_second.subs(case)-1
)

check(
    "boundary witness b velocity",
    b_rate.subs(case)+S.Rational(1, 2)
)

print("Boundary witness Gram matrix:")
print(G_case)

print(
    "PASS: exact instantaneous "
    "rank-two boundary candidate"
)


print("\nSTAGE 10: interpretation stop-gate")

print(
    "The regularized scalar field extends "
    "through gamma=0."
)

print(
    "Rank-two boundary contact is quadratic "
    "when d>0."
)

print(
    "The regularized field does not by itself "
    "establish persistent D=0."
)

print(
    "The boundary witness requires "
    "higher compatibility testing."
)

print(
    "EP's seven algebraic open-chart "
    "candidates remain under investigation."
)

print("\n===== R29EQ SUMMARY =====")

print("SOURCE INTEGRITY: PASS")
print("REGULARIZED GRAM REPRESENTATION: PASS")
print("SCHUR CONGRUENCE: PASS")
print("OPEN-CHART REGRESSION: PASS")
print("REGULARIZED VECTOR FIELD: PASS")
print("BOUNDARY DENOMINATOR CONTROL: PASS")
print("DETERMINANT PROPAGATION: PASS")
print("PSD PROPAGATION: ESTABLISHED")
print("CANONICAL EMBEDDING: PASS")
print("CONSERVATION DEFECT: PASS")
print("RANK STRATIFICATION: PASS")
print("QUADRATIC BOUNDARY CONTACT: PASS")
print("REGULARIZED COMPATIBILITY: PASS")
print("EXACT BOUNDARY WITNESS: PASS")
print("HIGHER PRESERVATION: OPEN")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
