"""
CP098 R29DH
All-order analytic multiplier recurrence.

Conditional on analytic V(x), D(x), V(0) != 0.

This checkpoint establishes the multiplier recurrence
along a phase-space trajectory. It does not independently
solve the coupled canonical trajectory.
"""

import sympy as S
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DH =====")
print("ALL-ORDER ANALYTIC MULTIPLIER RECURRENCE")
print("SymPy:", S.__version__)


def check(label, residual):
    value = S.factor(S.cancel(residual))
    if value != 0:
        raise AssertionError(f"{label}: {value}")
    print("PASS:", label, flush=True)


# ---------------------------------------------------
# STAGE 1: general coefficient structure
# ---------------------------------------------------

print("\nSTAGE 1: general coefficient structure")

n = S.Symbol("n", integer=True, positive=True)
j = S.Symbol("j", integer=True, nonnegative=True)

V0 = S.Symbol("V0", real=True, nonzero=True)
D0 = S.Symbol("D0", real=True)

# x*V*lambda' + 2*V*lambda
linear_weight = j + 2

# x*lambda**2 + 2*x**2*lambda*lambda'
nonlinear_weight = 1 + 2*j

# Symmetrize the convolution under j -> n-1-j.
reflected_weight = nonlinear_weight.subs(j, n-1-j)

check(
    "symmetric nonlinear convolution weight",
    (nonlinear_weight + reflected_weight)/2 - n
)

check(
    "highest-order linear coefficient",
    linear_weight.subs(j, n)*V0 - (n+2)*V0
)

assert ((n+2)*V0).is_nonzero is True

l0 = -D0/(2*V0)

check(
    "initial coefficient compatibility",
    D0 + 2*V0*l0
)

print("GENERAL LINEAR WEIGHT: j + 2")
print("GENERAL NONLINEAR WEIGHT: n")
print("RECURRENCE DENOMINATOR: (n + 2)*V0")
print("ALL POSITIVE ORDERS: NONSINGULAR")


# ---------------------------------------------------
# STAGE 2: independent symbolic coefficient extraction
# ---------------------------------------------------

print("\nSTAGE 2: symbolic coefficient extraction")

ORDER = 8

x = S.Symbol("x", real=True)

vs = [V0] + list(S.symbols("V1:9"))
ds = [D0] + list(S.symbols("D1:9"))
ls = list(S.symbols("l0:9"))

V = sum(vs[i]*x**i for i in range(ORDER+1))
D = sum(ds[i]*x**i for i in range(ORDER+1))
L = sum(ls[i]*x**i for i in range(ORDER+1))

equation = S.Poly(
    S.expand(
        x*(V+2*x*L)*S.diff(L, x)
        + D + 2*V*L + x*L**2
    ),
    x
)

check(
    "zeroth-order coefficient",
    equation.nth(0) - D0 - 2*V0*ls[0]
)

for m in range(1, ORDER+1):

    linear = sum(
        (i+2)*vs[m-i]*ls[i]
        for i in range(m)
    )

    nonlinear = m*sum(
        ls[i]*ls[m-1-i]
        for i in range(m)
    )

    expected = (
        (m+2)*V0*ls[m]
        + ds[m]
        + linear
        + nonlinear
    )

    check(
        f"independent coefficient order {m}",
        equation.nth(m) - expected
    )

    check(
        f"new unknown coefficient order {m}",
        S.diff(equation.nth(m), ls[m])
        - (m+2)*V0
    )

print("SYMBOLIC ORDERS VERIFIED:", ORDER)


# ---------------------------------------------------
# STAGE 3: explicit low-order recurrence
# ---------------------------------------------------

print("\nSTAGE 3: explicit low-order recurrence")

l1 = -(
    ds[1] + 2*vs[1]*l0 + l0**2
)/(3*V0)

l2 = -(
    ds[2] + 2*vs[2]*l0
    + 3*vs[1]*l1 + 4*l0*l1
)/(4*V0)

check(
    "first explicit recurrence",
    equation.nth(1).subs({
        ls[0]: l0,
        ls[1]: l1
    })
)

check(
    "second explicit recurrence",
    equation.nth(2).subs({
        ls[0]: l0,
        ls[1]: l1,
        ls[2]: l2
    })
)

print("l0 =", l0)
print("l1 =", S.factor(l1))
print("l2 =", S.factor(l2))


# ---------------------------------------------------
# STAGE 4: constructive exact recurrence
# ---------------------------------------------------

print("\nSTAGE 4: constructive exact recurrence")


def construct(v, d, order):

    assert len(v) >= order+1
    assert len(d) >= order+1
    assert v[0] != 0

    coeff = [-d[0]/(2*v[0])]

    for m in range(1, order+1):

        linear = sum(
            (i+2)*v[m-i]*coeff[i]
            for i in range(m)
        )

        nonlinear = m*sum(
            coeff[i]*coeff[m-1-i]
            for i in range(m)
        )

        new = -(
            d[m] + linear + nonlinear
        )/((m+2)*v[0])

        coeff.append(S.cancel(new))

    return coeff


def verify_series(label, v, d, coeff, order):

    VP = sum(v[i]*x**i for i in range(order+1))
    DP = sum(d[i]*x**i for i in range(order+1))
    LP = sum(coeff[i]*x**i for i in range(order+1))

    residual = S.Poly(
        S.expand(
            x*(VP+2*x*LP)*S.diff(LP, x)
            + DP + 2*VP*LP + x*LP**2
        ),
        x
    )

    for m in range(order+1):
        if residual.nth(m) != 0:
            raise AssertionError(
                f"{label}, order {m}: "
                f"{residual.nth(m)}"
            )

    print(
        f"PASS: {label}, orders 0-{order}",
        flush=True
    )


N = 32

# Synthetic analytic profiles.
# These are NOT canonical phase-space trajectories.

cases = [
    (
        "positive orientation",
        [S.Integer(1), S.Rational(2,3),
         -S.Rational(1,5)],
        [S.Rational(73,16), S.Rational(3,7),
         S.Rational(2,9)]
    ),
    (
        "negative orientation",
        [-S.Integer(1), S.Rational(4,5),
         S.Rational(1,7)],
        [S.Rational(73,16), -S.Rational(2,3),
         S.Rational(1,11)]
    ),
    (
        "zero initial D",
        [S.Rational(7,3), S.Rational(1,2)],
        [S.Integer(0), S.Rational(5,7)]
    )
]

for label, v, d in cases:

    v = v + [S.Integer(0)]*(N+1-len(v))
    d = d + [S.Integer(0)]*(N+1-len(d))

    coeff = construct(v, d, N)

    verify_series(label, v, d, coeff, N)

    print("INITIAL MULTIPLIER:", coeff[0])
    print("FIRST COEFFICIENT:", coeff[1])
    print("SECOND COEFFICIENT:", coeff[2])

    assert all(c.is_Rational for c in coeff)

    print("EXACT RATIONAL ARITHMETIC: PASS")


# ---------------------------------------------------
# STAGE 5: manufactured analytic solution
# ---------------------------------------------------

print("\nSTAGE 5: manufactured analytic solution")

target = (
    -S.Rational(73,32)
    + S.Rational(2,7)*x
    - S.Rational(3,11)*x**2
    + S.Rational(5,13)*x**3
)

Vtarget = 1 + x/3 - x**2/5

# Construct D independently from a known solution.

Dtarget = S.expand(
    -x*(Vtarget+2*x*target)*S.diff(target, x)
    -2*Vtarget*target
    -x*target**2
)

vp = S.Poly(Vtarget, x)
dp = S.Poly(Dtarget, x)
tp = S.Poly(target, x)

v = [vp.nth(i) for i in range(N+1)]
d = [dp.nth(i) for i in range(N+1)]

recovered = construct(v, d, N)

for m in range(N+1):

    if recovered[m] != tp.nth(m):
        raise AssertionError(
            f"manufactured coefficient {m}"
        )

print("MANUFACTURED SOLUTION:", target)
print("ALL 33 COEFFICIENTS RECOVERED EXACTLY")

verify_series(
    "manufactured analytic solution",
    v, d, recovered, N
)

assert all(
    recovered[m] == 0
    for m in range(4, N+1)
)

print("EXACT HIGHER-ORDER TERMINATION: PASS")


# ---------------------------------------------------
# STAGE 6: coupled recurrence structure
# ---------------------------------------------------

print("\nSTAGE 6: coupled recurrence structure")

# For z'=F(x,z,lambda), the coefficient z_n
# is determined by coefficients through order n-1.
#
# Therefore V_n and D_n can be computed before l_n,
# once the canonical phase recurrence is supplied.

a = S.Symbol("a_n")
b = S.Symbol("b_n")
ell = S.Symbol("l_n")

system = S.Matrix([
    n*a,
    (n+2)*V0*ell+b
])

jac = system.jacobian([a, ell])

check(
    "triangular recurrence determinant",
    jac.det() - n*(n+2)*V0
)

print("PHASE COEFFICIENT DENOMINATOR: n")
print("MULTIPLIER DENOMINATOR: (n+2)*V0")
print("COUPLED ORDERING: PHASE THEN MULTIPLIER")
print("ACTUAL CANONICAL COEFFICIENTS: NEXT CHECKPOINT")


print("\n===== R29DH SUMMARY =====")
print("GENERAL CONVOLUTION IDENTITY: PASS")
print("ALL-ORDER DENOMINATOR: PASS")
print("SYMBOLIC COEFFICIENT EXTRACTION: PASS")
print("EXPLICIT LOW-ORDER RECURRENCE: PASS")
print("EXACT ORDER-32 SERIES REGRESSION: PASS")
print("BOTH TRANSVERSE ORIENTATIONS: PASS")
print("ZERO INITIAL D REGRESSION: PASS")
print("MANUFACTURED SOLUTION RECOVERY: PASS")
print("EXACT HIGHER-ORDER TERMINATION: PASS")
print("TRIANGULAR RECURRENCE STRUCTURE: PASS")
print("FORMAL MULTIPLIER RECURRENCE: PASS")
print("SYNTHETIC PROFILES: NOT PHYSICAL TRAJECTORIES")
print("CANONICAL TRAJECTORY RECONSTRUCTION: OPEN")
print("ANALYTIC CONVERGENCE: EXTERNAL THEOREM")
print("GLOBAL EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

