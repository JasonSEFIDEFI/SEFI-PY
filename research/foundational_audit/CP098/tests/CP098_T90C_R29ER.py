import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29ER =====")
print("BOUNDARY-REGULAR HIGHER COMPATIBILITY")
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


print("\nSTAGE 1: verified EQ reconstruction")

source = Path(__file__).resolve().with_name(
    "CP098_T90C_R29EQ.py"
)

raw = source.read_bytes()

assert hashlib.sha256(raw).hexdigest() == (
    "7c7163a3e2b36c7ca0140d885a503c3"
    "fdb7a6dcdc82b13c589694aa85bc731ef"
)

print("PASS: EQ source integrity")

marker = 'print("\\nSTAGE 9: exact boundary witness")'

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

alpha, beta, gamma, b, d = (
    env[x] for x in
    ("alpha", "beta", "gamma", "b", "d")
)

c, T, F, lam = (
    env[x] for x in
    ("c", "T", "F", "lam2")
)

variables11 = env["variables"]
rates11 = env["rates"]

rate_map = dict(zip(variables11, rates11))

Srequired = env["Srequired"]
beta_star = env["beta_star"]
b_star = env["b_star"]

G = env["G"]
R = env["R"]
Ereg = env["Ereg"]
Q = env["Q"]
Dreg = env["Dreg"]
Hreg = env["Hreg"]

print("PASS: regularized scalar field reconstructed")


print("\nSTAGE 2: eight-variable reconstruction")

def reconstruct8(expr):

    return S.sympify(expr).subs(
        b, b_star
    ).subs(
        beta, beta_star
    ).subs(
        s, Srequired
    )


S8 = Srequired

B8 = red(
    reconstruct8(beta_star)
)

J8 = red(
    reconstruct8(b_star)
)

variables8 = [
    k, n, alpha, gamma,
    d, w, ps, pw
]

rates8 = [
    red(reconstruct8(rate_map[x]))
    for x in variables8
]


def direction8(expr):

    return sum(
        S.diff(expr, x)*dx
        for x, dx in zip(
            variables8, rates8
        )
    )


check(
    "normal-force elimination",
    reconstruct8(Q)
)

check(
    "geometric elimination",
    reconstruct8(Dreg)
)

check(
    "first compatibility elimination",
    reconstruct8(Hreg)
)

check(
    "IS tangency",
    direction8(S8)-ps
)

check(
    "beta tangency",
    direction8(B8)
    -reconstruct8(rate_map[beta])
)

assert d not in J8.free_symbols

for x, dx in zip(variables8, rates8):

    if x != d:

        assert d not in dx.free_symbols

print(
    "PASS: reconstructed b and its "
    "directional derivative independent of d"
)


print("\nSTAGE 3: exact d reconstruction")

b_canonical8 = reconstruct8(
    rate_map[b]
)

defect8 = (
    b_canonical8-direction8(J8)
)

check(
    "d coefficient",
    S.diff(defect8, d)+1
)

D8 = red(
    defect8.subs(d, 0)
)

assert d not in D8.free_symbols

check(
    "affine d compatibility",
    defect8-(D8-d)
)

check(
    "exact d elimination",
    defect8.subs(d, D8)
)

print("b compatibility defect = d_star - d")
print("d_star operation count:", S.count_ops(D8))


print("\nSTAGE 4: seven-variable regular field")

variables = [
    k, n, alpha, gamma,
    w, ps, pw
]

map8 = dict(zip(variables8, rates8))

rates = [
    map8[x]
    for x in variables
]


def direction(expr):

    return sum(
        S.diff(expr, x)*dx
        for x, dx in zip(
            variables, rates
        )
    )


def reconstruct(expr):

    return reconstruct8(expr).subs(
        d, D8
    )


for x, dx in zip(variables, rates):

    assert dx.free_symbols <= set(variables)

    denominator = S.fraction(
        S.cancel(dx)
    )[1]

    assert not denominator.has(gamma)

    print(
        "PASS: boundary-regular rate",
        x
    )

for label, expr in [
    ("beta", B8),
    ("b", J8),
    ("d", D8)
]:

    denominator = S.fraction(
        S.cancel(expr)
    )[1]

    assert not denominator.has(gamma)

    print(
        "PASS: boundary-regular reconstruction",
        label
    )

check(
    "b reconstruction tangency",
    direction(J8)
    -reconstruct(rate_map[b])
)

print(
    "PASS: seven-variable reconstruction "
    "without division by gamma"
)


print("\nSTAGE 5: final compatibility defects")

d_canonical = reconstruct(rate_map[d])

Creg = d_canonical-direction(D8)

assert Creg.free_symbols <= set(variables)

R7 = gamma*D8-J8**2

E7 = reconstruct(Ereg)

print("Creg = d_canonical - direction(d_star)")
print("Creg operation count:", S.count_ops(Creg))

print("R7 = gamma*d_star - b_star^2")

print(
    "Persistent PSD rank <= 2 requires "
    "R7=0, gamma>=0, d_star>=0."
)

print(
    "Persistent scalar compatibility "
    "requires Creg=0."
)


print("\nSTAGE 6: structural propagation identities")

# Prove the chain-rule identities before
# substituting the large reconstructed expressions.

a0, l0, b0, g0, d0, v0 = S.symbols(
    "a0 l0 b0 g0 d0 v0",
    real=True
)

C0 = S.Symbol("C0", real=True)

gdot = 2*(2*a0+l0)*g0-2*b0

bdot = (
    (3*a0+2*l0)*b0
    +g0*v0-d0
)

ddot_canonical = (
    2*(a0+l0)*d0
    +2*v0*b0
)

ddot_reconstructed = ddot_canonical-C0

R0 = g0*d0-b0**2

Rdot = (
    gdot*d0
    +g0*ddot_reconstructed
    -2*b0*bdot
)

check(
    "abstract reconstructed determinant identity",
    Rdot-(6*a0+4*l0)*R0+g0*C0
)

check(
    "canonical energy d gradient",
    S.diff(Ereg, d)-n
)

print(
    "R7' = (6*alpha+4*lambda)*R7 "
    "- gamma*Creg"
)

print("E7' = -N*Creg")

print(
    "The energy identity follows from "
    "canonical conservation and exact "
    "tangency of IS, beta and b."
)

print(
    "Unlike the open-chart energy defect, "
    "the coefficient N never vanishes "
    "on the admissible domain."
)


print("\nSTAGE 7: reversing symmetry")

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
    reverse(B8)-B8
)

check(
    "b reconstruction odd",
    reverse(J8)+J8
)

check(
    "d reconstruction even",
    reverse(D8)-D8
)

for x, dx in zip(variables, rates):

    sign = -1 if x in odd else 1

    check(
        f"regular field reversibility {x}",
        reverse(dx)+sign*dx
    )

print("Creg is odd by reversing symmetry.")


print("\nSTAGE 8: exact EQ boundary regression")

case = {
    k: S.Integer(3),
    n: S.Integer(4),
    w: S.Integer(1),
    alpha: S.Integer(0),
    gamma: S.Integer(0),
    ps: S.Integer(0),
    pw: S.Integer(0)
}

check(
    "boundary b reconstruction",
    J8.subs(case)
)

d_required = red(D8.subs(case))

print("EQ original d =", S.Rational(1, 2))
print("Higher compatibility d_star =", d_required)

original_defect = red(
    defect8.subs(case).subs(
        d, S.Rational(1, 2)
    )
)

print(
    "EQ original higher defect =",
    original_defect
)

if original_defect != 0:

    print(
        "Original EQ witness excluded "
        "by differentiated b compatibility."
    )

else:

    print(
        "Original EQ witness survives "
        "differentiated b compatibility."
    )

check(
    "reconstructed boundary determinant",
    R7.subs(case)
)

C_case = red(Creg.subs(case))

check(
    "symmetric final compatibility",
    C_case
)

if d_required > 0:

    print(
        "Reconstructed boundary state "
        "has exact rank two."
    )

elif d_required == 0:

    print(
        "Reconstructed boundary state "
        "has rank one."
    )

else:

    print(
        "Reconstructed boundary state "
        "is not PSD."
    )


print("\nSTAGE 9: direct rational chain-rule regressions")

cases = [
    case,
    {
        k: S.Integer(3),
        n: S.Integer(4),
        w: S.Integer(1),
        alpha: S.Rational(1, 2),
        gamma: S.Rational(1, 3),
        ps: S.Integer(0),
        pw: S.Integer(0)
    },
    {
        k: S.Integer(1),
        n: S.Integer(2),
        w: S.Integer(2),
        alpha: S.Rational(-1, 2),
        gamma: S.Rational(1, 4),
        ps: S.Rational(1, 3),
        pw: S.Rational(-1, 4)
    }
]

for index, point in enumerate(cases, 1):

    velocity = [
        red(dx.subs(point))
        for dx in rates
    ]

    def point_direction(expr):

        return red(sum(
            S.diff(expr, x).subs(point)*dx
            for x, dx in zip(
                variables, velocity
            )
        ))

    cp = red(Creg.subs(point))
    rp = red(R7.subs(point))

    lp = red(
        reconstruct(lam).subs(point)
    )

    check(
        f"determinant propagation case {index}",
        point_direction(R7)
        -(6*point[alpha]+4*lp)*rp
        +point[gamma]*cp
    )

    check(
        f"energy propagation case {index}",
        point_direction(E7)
        +point[n]*cp
    )

print("PASS: exact rational propagation regressions")


print("\nSTAGE 10: higher boundary preservation")

# Creg is odd, so its value vanishes at
# reflection-fixed states. Its first derivative
# is the next nontrivial compatibility test.

if d_required > 0:

    Cdot_case = red(sum(
        S.diff(Creg, x).subs(case)
        *dx.subs(case)
        for x, dx in zip(variables, rates)
        if x in odd
    ))

    print("Boundary Creg =", C_case)
    print("Boundary Creg' =", Cdot_case)

    if Cdot_case != 0:

        print(
            "Reconstructed rank-two boundary "
            "candidate excluded by higher preservation."
        )

    else:

        print(
            "Reconstructed boundary candidate "
            "requires further preservation."
        )

else:

    print(
        "Higher rank-two boundary test skipped: "
        "reconstructed d is not strictly positive."
    )


print("\nSTAGE 11: interpretation stop-gate")

print(
    "All reconstructed coordinates are "
    "regular at gamma=0 on the positive domain."
)

print(
    "The reconstructed field still requires "
    "Gram realizability and final compatibility."
)

print(
    "The rational boundary regression does "
    "not exhaust the continuous boundary locus."
)

print(
    "EP algebraic candidates require "
    "separate higher-order investigation."
)

print("\n===== R29ER SUMMARY =====")

print("EQ SOURCE INTEGRITY: PASS")
print("EIGHT-VARIABLE RECONSTRUCTION: PASS")
print("AFFINE D COMPATIBILITY: PASS")
print("EXACT D ELIMINATION: PASS")
print("SEVEN-VARIABLE REGULAR FIELD: PASS")
print("BOUNDARY DENOMINATOR CONTROL: PASS")
print("B RECONSTRUCTION TANGENCY: PASS")
print("FINAL COMPATIBILITY: CONSTRUCTED")
print("GRAM REALIZABILITY CONDITION: CONSTRUCTED")
print("STRUCTURAL PROPAGATION IDENTITIES: PASS")
print("REVERSING SYMMETRY: PASS")
print("EXACT BOUNDARY REGRESSION: PASS")
print("RATIONAL PROPAGATION REGRESSIONS: PASS")
print("HIGHER BOUNDARY TEST: COMPLETE")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
