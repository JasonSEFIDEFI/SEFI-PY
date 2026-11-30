"""
CP098 R29DM
Higher-order degeneracy classification.

Necessary compatibility conditions.
Finite analytic primary multipliers.
No division by g or V.

Abstract identities inherited from R29DD and R29DK.
No assumption of canonical witness existence.
"""

import sympy as S
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DM =====")
print("HIGHER-ORDER DEGENERACY CLASSIFICATION")
print("SymPy:", S.__version__)



def restrict_point(expr, conditions):

    derivatives = expr.atoms(S.Derivative)

    protected = {
        derivative: S.Dummy("protected")
        for derivative in derivatives
    }

    restore = {
        symbol: derivative
        for derivative, symbol in protected.items()
    }

    return (
        expr.xreplace(protected)
        .xreplace(conditions)
        .xreplace(restore)
    )


def check(label, residual):

    value = S.factor(S.cancel(residual))

    if value != 0:
        raise AssertionError(
            f"{label}: {value}"
        )

    print("PASS:", label, flush=True)


# ---------------------------------------------------
# STAGE 1: differentiated preservation equation
# ---------------------------------------------------

print("\nSTAGE 1: higher-order preservation")

t = S.Symbol("tau", real=True)

g = S.Function("g")(t)
V = S.Function("V")(t)
D = S.Function("D")(t)
a = S.Function("a")(t)
l = S.Function("l")(t)

E = (
    g*S.diff(l,t)
    +D+2*V*l
    +g*l**2-3*a*g
)

gdot = V+2*l*g

gddot = S.diff(gdot,t).subs(
    S.diff(g,t),gdot
)

base = {
    g:0,
    V:0
}

check(
    "zero-transversality preservation",
    restrict_point(E, base)-D
)

E1 = S.diff(E,t).subs(
    S.diff(g,t),gdot
)

check(
    "first differentiated compatibility",
    restrict_point(E1, base)
    -S.diff(D,t)
    -2*l*S.diff(V,t)
)

check(
    "second transverse derivative",
    restrict_point(gddot, base)-S.diff(V,t)
)

print("NECESSARY INITIAL CONDITIONS:")
print("g = B = V = D = 0")
print("Ddot + 2*l*Vdot = 0")


# ---------------------------------------------------
# STAGE 2: second differentiated compatibility
# ---------------------------------------------------

print("\nSTAGE 2: second differentiated compatibility")

E2 = S.diff(E,t,2)

E2 = E2.subs(
    S.diff(g,t,2),gddot
).subs(
    S.diff(g,t),gdot
)

expected = (
    S.diff(D,t,2)
    +2*l*S.diff(V,t,2)
    +5*S.diff(V,t)*S.diff(l,t)
    +(l**2-3*a)*S.diff(V,t)
)

check(
    "second differentiated multiplier equation",
    restrict_point(E2, base)-expected
)

print("SECOND COMPATIBILITY CONDITION:")
print(expected)

print("MULTIPLIER DERIVATIVE COEFFICIENT:")
print(5*S.diff(V,t))


# ---------------------------------------------------
# STAGE 3: canonical polynomial classification
# ---------------------------------------------------

print("\nSTAGE 3: canonical multiplier polynomial")

a0,l0 = S.symbols("a0 l0",real=True)

VH,V1,V2,DH,D1,D2 = S.symbols(
    "VH V1 V2 DH D1 D2",
    real=True
)

Vdot0 = VH+a0*V1+l0*V2
Ddot0 = DH+a0*D1+l0*D2

compatibility = S.expand(
    Ddot0+2*l0*Vdot0
)

c2 = 2*V2
c1 = D2+2*VH+2*a0*V1
c0 = DH+a0*D1

polynomial = c2*l0**2+c1*l0+c0

check(
    "canonical compatibility polynomial",
    compatibility-polynomial
)

disc = S.factor(c1**2-4*c2*c0)

print("QUADRATIC COEFFICIENT:",c2)
print("LINEAR COEFFICIENT:",c1)
print("CONSTANT COEFFICIENT:",c0)
print("DISCRIMINANT:",disc)

print("SECOND TRANSVERSE DERIVATIVE:",Vdot0)


# ---------------------------------------------------
# STAGE 4: exact polynomial branch regressions
# ---------------------------------------------------

print("\nSTAGE 4: polynomial branch classification")

ell = S.Symbol("ell",real=True)


def classify(A,B,C):

    A,B,C = map(S.sympify,(A,B,C))

    if A != 0:

        delta = B**2-4*A*C

        if delta < 0:
            return "NO_REAL_ROOT",[]

        if delta == 0:
            return "DOUBLE_ROOT",[-B/(2*A)]

        return "TWO_REAL_ROOTS",[
            (-B-S.sqrt(delta))/(2*A),
            (-B+S.sqrt(delta))/(2*A)
        ]

    if B != 0:
        return "LINEAR_ROOT",[-C/B]

    if C != 0:
        return "INCONSISTENT",[]

    return "ALL_REAL_VALUES",None


cases = [
    (1,0,-1,"TWO_REAL_ROOTS"),
    (1,-2,1,"DOUBLE_ROOT"),
    (1,0,1,"NO_REAL_ROOT"),
    (0,2,-3,"LINEAR_ROOT"),
    (0,0,1,"INCONSISTENT"),
    (0,0,0,"ALL_REAL_VALUES")
]

for A,B,C,expected_label in cases:

    label,roots = classify(A,B,C)

    assert label == expected_label

    if roots is not None:

        for root in roots:

            check(
                f"exact root {label}: {root}",
                A*root**2+B*root+C
            )

    print("PASS: branch",label)

print("ALL POLYNOMIAL BRANCHES VERIFIED")


# ---------------------------------------------------
# STAGE 5: second-order contact classification
# ---------------------------------------------------

print("\nSTAGE 5: second-order contact")

h = S.Symbol("h",real=True,nonzero=True)

c = S.Symbol("c",real=True,nonzero=True)

local = c*h**2/2

check(
    "even-order contact symmetry",
    local-local.subs(h,-h)
)

check(
    "second-order leading derivative",
    S.diff(local,h,2)-c
)

assert (local/c).is_positive is True

print("POSITIVE SECOND DERIVATIVE: LOCAL MINIMUM")
print("NEGATIVE SECOND DERIVATIVE: LOCAL MAXIMUM")
print("SECOND-ORDER CONTACT: NO SIGN CHANGE")


# ---------------------------------------------------
# STAGE 6: general contact-order recurrence
# ---------------------------------------------------

print("\nSTAGE 6: general contact-order recurrence")

ORDER = 12

gs = S.symbols("g0:14")
vs = S.symbols("v0:13")
ls = S.symbols("l0:13")

GP = sum(
    gs[i]*h**i
    for i in range(ORDER+2)
)

VP = sum(
    vs[i]*h**i
    for i in range(ORDER+1)
)

LP = sum(
    ls[i]*h**i
    for i in range(ORDER+1)
)

poly = S.Poly(
    S.expand(
        S.diff(GP,h)-VP-2*LP*GP
    ),
    h
)

for n in range(ORDER+1):

    expected = (
        (n+1)*gs[n+1]
        -vs[n]
        -2*sum(
            ls[j]*gs[n-j]
            for j in range(n+1)
        )
    )

    check(
        f"contact recurrence order {n}",
        poly.nth(n)-expected
    )

    vanish = {
        gs[j]:0
        for j in range(n+1)
    }

    check(
        f"first nonzero coefficient order {n+1}",
        poly.nth(n).subs(vanish)
        -((n+1)*gs[n+1]-vs[n])
    )

print("GENERAL CONTACT RECURRENCE:")
print("(n+1)*g[n+1] = V[n] + 2*(l*g)[n]")

print("IF g[0:n+1] = 0:")
print("g[n+1] = V[n]/(n+1)")


# ---------------------------------------------------
# STAGE 7: parity of the first nonzero derivative
# ---------------------------------------------------

print("\nSTAGE 7: contact parity")

for m in range(1,ORDER+1):

    leading = c*h**m

    expected_sign = (
        -1 if m % 2 else 1
    )

    check(
        f"contact parity order {m}",
        leading.subs(h,-h)
        -expected_sign*leading
    )

    label = (
        "CROSSING"
        if m % 2
        else "CONTACT"
    )

    print(
        f"ORDER {m}: {label}"
    )


# ---------------------------------------------------
# STAGE 8: multiplier leading-order compatibility
# ---------------------------------------------------

print("\nSTAGE 8: leading-order multiplier compatibility")

# Suppose g has first nonzero Taylor coefficient
# at order m >= 2.
#
# Then V begins at order m-1.
#
# For finite analytic multipliers, D must vanish
# through order m-2, and its coefficient at m-1
# is constrained by D[m-1]+2*l0*V[m-1]=0.

b0,b1 = S.symbols("b0 b1",real=True)
a_const = S.Symbol("a_const",real=True)

for m in range(2,ORDER+1):

    G = c*h**m

    L = b0+b1*h

    VV = S.diff(G,h)-2*L*G

    required_D = S.expand(
        -G*S.diff(L,h)
        -2*VV*L
        -G*L**2
        +3*a_const*G
    )

    DP = S.Poly(required_D,h)

    for k in range(m-1):

        check(
            f"order {m}: D coefficient {k}",
            DP.nth(k)
        )

    check(
        f"order {m}: leading D compatibility",
        DP.nth(m-1)+2*b0*m*c
    )

print("GENERAL LEADING COMPATIBILITY:")
print("D[m-1] + 2*l0*V[m-1] = 0")


print("\n===== R29DM SUMMARY =====")
print("ZERO-TRANSVERSALITY NECESSITY: PASS")
print("FIRST DIFFERENTIATED COMPATIBILITY: PASS")
print("SECOND DIFFERENTIATED COMPATIBILITY: PASS")
print("CANONICAL MULTIPLIER POLYNOMIAL: PASS")
print("ALL POLYNOMIAL BRANCHES: PASS")
print("SECOND-ORDER CONTACT CLASSIFICATION: PASS")
print("GENERAL CONTACT RECURRENCE: PASS")
print("CONTACT PARITY CLASSIFICATION: PASS")
print("LEADING MULTIPLIER COMPATIBILITY: PASS")
print("EXACT REGRESSION ORDERS: 1-12")
print("DIVISION BY g OR V: NOT REQUIRED")
print("HIGHER-ORDER CONDITIONS: NECESSARY")
print("CANONICAL HIGHER-ORDER WITNESS: OPEN")
print("HIGHER-ORDER ANALYTIC EXISTENCE: OPEN")
print("PERSISTENT DEGENERACY: NEXT CHECKPOINT")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

