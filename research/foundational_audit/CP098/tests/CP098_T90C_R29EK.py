import sympy as S
import hashlib
import contextlib
import io
import time

from pathlib import Path

START = time.perf_counter()

print("===== CP098 R29EK =====")
print("EXACT RANK-ONE DYNAMICAL REDUCTION")
print("SymPy:", S.__version__)


def red(expr):
    return S.factor(S.cancel(expr))


def check(name, expr):
    t0 = time.perf_counter()
    result = red(expr)

    assert result == 0, (name, result)

    print(
        f"PASS: {name} "
        f"({time.perf_counter()-t0:.3f}s)"
    )


print("\nSTAGE 1: verified source reconstruction")

directory = Path(__file__).resolve().parent

source = directory / "CP098_T90C_R29EE.py"

expected = (
    "75b20126c8003cc935ecce95bc5b9b8ea"
    "807b1f96be73919d302208e304e5051"
)

assert hashlib.sha256(
    source.read_bytes()
).hexdigest() == expected

print("PASS: EE source integrity")

code = source.read_text()

marker = 'print("\\nSTAGE 6: rank-deficient sector")'

assert marker in code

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
    env[x] for x in ("k", "n", "s", "w")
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

Ystar = env["Ystar"]
Lstar = env["Lstar"]
E_dynamic = env["E_dynamic"]

rate_map = dict(zip(variables, rates))

print("PASS: canonical scalar system reconstructed")


print("\nSTAGE 2: rank-one Gram parametrization")

alpha, beta = S.symbols(
    "alpha beta", real=True
)

vector = S.Matrix([1, alpha, beta])

G1 = n * vector * vector.T

check("rank-one determinant", G1.det())

check(
    "first transverse minor",
    G1[0, 0]*G1[1, 1]-G1[0, 1]**2
)

check(
    "second transverse minor",
    G1[0, 0]*G1[2, 2]-G1[0, 2]**2
)

check(
    "off-diagonal minor",
    G1[0, 0]*G1[1, 2]
    -G1[0, 1]*G1[0, 2]
)

assert G1.rank() == 1

print("PASS: exact rank one")

a, b, d = S.symbols(
    "a b d", real=True
)

test_vector = S.Matrix([a, b, d])

check(
    "positive semidefinite quadratic form",
    (test_vector.T*G1*test_vector)[0]
    -n*(a+alpha*b+beta*d)**2
)

print("PSD follows from N > 0.")


print("\nSTAGE 3: exact scalar embedding")

E1 = (
    n*beta**2
    -T**2
    +k*n**2*alpha**2/(4*c**2)
)

embedding = {
    r: n*alpha,
    z: n*alpha**2,
    y: n*beta,
    h: n*alpha*beta,
    e: E1
}


def restrict(expr):
    return S.sympify(expr).subs(
        embedding, simultaneous=True
    )


et = e+T**2-k*r**2/(4*c**2)

check(
    "transverse momentum norm",
    restrict(et)-n*beta**2
)

G = S.Matrix([
    [n, r, y],
    [r, z, h],
    [y, h, et]
])

for i in range(3):
    for j in range(3):
        check(
            f"Gram embedding ({i},{j})",
            restrict(G[i, j])-G1[i, j]
        )


print("\nSTAGE 4: ratio evolution")

lam1 = restrict(lam)

n1 = restrict(rate_map[n])

alpha_rate = restrict(
    rate_map[r]/n
    -r*rate_map[n]/n**2
)

beta_rate = restrict(
    rate_map[y]/n
    -y*rate_map[n]/n**2
)

alpha_expected = (
    alpha**2+lam1*alpha-beta-k
)

beta_expected = (
    alpha*beta+lam1*beta
    -k*n*alpha/(4*c**2)
)

check(
    "N evolution",
    n1+2*n*(alpha+lam1)
)

check(
    "alpha evolution",
    alpha_rate-alpha_expected
)

check(
    "beta evolution",
    beta_rate-beta_expected
)

print("alpha' =", alpha_expected)
print("beta'  =", beta_expected)


print("\nSTAGE 5: eight-variable reduced field")

independent = [
    k, n, alpha, beta, s, w, ps, pw
]

reduced_rates = [
    2*lam1*k,
    -2*n*(alpha+lam1),
    alpha_expected,
    beta_expected,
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


print("\nSTAGE 6: rank-one conservation defect")

D1 = restrict(k*(y-Ystar)/c)

E1_rate = direction(E1)

check(
    "rank-one conservation identity",
    E1_rate+n*alpha*D1/c
)

print("E1' = -N*alpha*D1/C")
print("On D1=0, canonical E is conserved.")


print("\nSTAGE 7: normal-force preservation")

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
    "normal-force elimination",
    Q.subs(s, Srequired)
)

check(
    "normal-force tangency",
    direction(Q)
)

print("PASS: reduced normal-force surface invariant")


print("\nSTAGE 8: first geometric elimination")

beta_star = (
    -c*m/n
    -k/4
    -alpha**2/2
    -pw*alpha/(2*w)
)

check(
    "rank-one beta reconstruction",
    restrict(Ystar)/n-beta_star
)

check(
    "rank-one D factorization",
    D1-k*n*(beta-beta_star)/c
)

compatibility = red(
    (
        beta_expected
        -direction(beta_star)
    ).subs(beta, beta_star)
)

assert beta not in compatibility.free_symbols

print(
    "Rank-one compatibility operation count:",
    S.count_ops(compatibility)
)

print("Necessary condition:")
print("beta' - beta_star' = 0")

print(
    "Compatibility numerator degree in alpha:",
    S.Poly(
        S.fraction(compatibility)[0],
        alpha
    ).degree()
)


print("\nSTAGE 9: exact rational regression")

case = {
    k: S.Integer(3),
    n: S.Integer(4),
    alpha: S.Rational(1, 2),
    w: S.Integer(1),
    ps: S.Integer(0),
    pw: S.Integer(0)
}

case[s] = Srequired.subs(case)

case[beta] = beta_star.subs(case)

G_case = G1.subs(case)

assert G_case.rank() == 1

check(
    "rational witness normal force",
    Q.subs(case)
)

check(
    "rational witness D",
    D1.subs(case)
)

check(
    "rational witness E conservation",
    E1_rate.subs(case)
)

print("alpha =", case[alpha])
print("beta =", case[beta])
print("E =", E1.subs(case))

residual = red(
    compatibility.subs(case)
)

print("Higher compatibility residual =", residual)

if residual != 0:
    print(
        "Witness excluded by beta "
        "reconstruction tangency."
    )
else:
    print(
        "Witness requires higher "
        "compatibility analysis."
    )


print("\nSTAGE 10: interpretation stop-gate")

print(
    "Rank-one geometry has been reduced "
    "without dividing by Delta."
)

print(
    "The rank-one embedding is conditional "
    "on preservation of D=0."
)

print(
    "The beta reconstruction compatibility "
    "condition remains to be classified."
)

print(
    "No persistent trajectory has been "
    "constructed by this test."
)

print("\n===== R29EK SUMMARY =====")

print("SOURCE INTEGRITY: PASS")
print("RANK-ONE GRAM PARAMETRIZATION: PASS")
print("POSITIVE SEMIDEFINITE REPRESENTATION: PASS")
print("EXACT SCALAR EMBEDDING: PASS")
print("RATIO EVOLUTION: PASS")
print("REDUCED VECTOR FIELD: PASS")
print("EMBEDDING TANGENCY: PASS")
print("CONSERVATION DEFECT IDENTITY: PASS")
print("NORMAL-FORCE TANGENCY: PASS")
print("FIRST GEOMETRIC ELIMINATION: PASS")
print("EXACT RATIONAL REGRESSION: PASS")
print("HIGHER COMPATIBILITY: OPEN")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(time.perf_counter()-START, 3)
)
