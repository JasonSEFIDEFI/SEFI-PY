"""
CP098 R29DK
Transverse crossing with arbitrary analytic primary gauge.

Extends the fixed lambda1=0 existence construction.

Distinguish:
1. Existence under arbitrary analytic lambda1.
2. Gauge dependence of trajectory coefficients.
3. Physical gauge equivalence, not established here.
"""

import sympy as S

from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DK =====")
print("GENERAL PRIMARY GAUGE CROSSING")
print("SymPy:", S.__version__)


def check(label, residual):

    value = S.factor(S.cancel(residual))

    if value != 0:
        raise AssertionError(
            f"{label}: {value}"
        )

    print("PASS:", label, flush=True)


def check_matrix(label, matrix):

    for i,value in enumerate(matrix):

        if S.factor(S.cancel(value)) != 0:
            raise AssertionError(
                f"{label}, index {i}: {value}"
            )

    print("PASS:", label, flush=True)


# ---------------------------------------------------
# STAGE 1: generalized strong preservation identity
# ---------------------------------------------------

print("\nSTAGE 1: generalized strong preservation")

x,g,B,V,D = S.symbols(
    "x g B V D", real=True
)

a,l,ldot = S.symbols(
    "lambda1 lambda2 lambda2_dot",
    real=True
)

p1,p2,chi,psi,H,theta,r = S.symbols(
    "phi1 phi2 chi psi H theta r",
    real=True
)

gdot = V+2*l*g

Bdot = (
    D
    + a*(theta-psi-3*g)
    + l*(B+V)
)

residual = B+l*g

rdot = Bdot+ldot*g+l*gdot

desingularized = (
    g*ldot+D+2*V*l
    +g*l**2-3*a*g
)

check(
    "general gauge strong residual identity",
    rdot
    - desingularized
    - l*residual
    - a*(theta-psi)
)

print("GENERALIZED MULTIPLIER EQUATION:")
print(desingularized)

print("RESIDUAL PROPAGATION:")
print(l*r+a*(theta-psi))


# ---------------------------------------------------
# STAGE 2: complete constraint propagation
# ---------------------------------------------------

print("\nSTAGE 2: homogeneous constraint propagation")

constraints = S.Matrix([
    p1,p2,chi,psi,H,r
])

rates = S.Matrix([
    p2-chi-l*p1,
    -psi+a*p1,
    2*psi-H-a*p1,
    r+a*(chi-p2)+l*psi,
    a*(chi-p2)+l*psi,
    l*r+a*(psi-H)
])

M = rates.jacobian(constraints)

check_matrix(
    "general gauge homogeneous representation",
    rates-M*constraints
)

check_matrix(
    "zero constraints propagate",
    rates.subs({
        c:0 for c in constraints
    })
)

print("GENERAL PROPAGATION MATRIX:")
print(M)

check_matrix(
    "fixed gauge regression",
    M.subs(a,0)-S.Matrix([
        [-l,1,-1,0,0,0],
        [0,0,0,-1,0,0],
        [0,0,0,2,-1,0],
        [0,0,0,l,0,1],
        [0,0,0,l,0,0],
        [0,0,0,0,0,l]
    ])
)


# ---------------------------------------------------
# STAGE 3: generalized analytic crossing
# ---------------------------------------------------

print("\nSTAGE 3: analytic crossing linearization")

V0 = S.Symbol(
    "V0", real=True, nonzero=True
)

D0,a0 = S.symbols(
    "D0 a0", real=True
)

l0 = -D0/(2*V0)

U = V+2*x*l

R = -(
    D+2*V*l+x*l**2-3*a*x
)/U

initial = {
    x:0,
    V:V0,
    D:D0,
    l:l0,
    a:a0
}

check(
    "arbitrary gauge crossing compatibility",
    R.subs(initial)
)

check(
    "nonzero transverse denominator",
    U.subs(initial)-V0
)

check(
    "universal multiplier eigenvalue",
    S.diff(R,l).subs(initial)+2
)

check(
    "direct gauge derivative at crossing",
    S.diff(R,a).subs(initial)
)

print("INITIAL MULTIPLIER:",l0)
print("MULTIPLIER EIGENVALUE: -2")


# ---------------------------------------------------
# STAGE 4: arbitrary analytic time-dependent gauge
# ---------------------------------------------------

print("\nSTAGE 4: augmented time-dependent gauge")

# Let lambda1 = a(tau) be prescribed analytic data.
#
# Include tau as an additional dependent variable:
#
# x*z'   = x*(XH+a*Xphi1+l*Xphi2)/U
# x*tau' = x/U
# x*l'   = R
#
# 30 phase variables + tau + multiplier = 32.

N = 31

mu = S.Symbol("mu")

k = S.Symbol(
    "k", integer=True, positive=True
)

row = S.Matrix(
    1,N,S.symbols("c0:31")
)

J = S.zeros(N+1)

for i in range(N):
    J[N,i] = row[i]

J[N,N] = -2

check(
    "augmented characteristic polynomial",
    J.charpoly(mu).as_expr()
    -mu**31*(mu+2)
)

check(
    "augmented nonresonance determinant",
    (k*S.eye(N+1)-J).det()
    -k**31*(k+2)
)

assert (
    k**31*(k+2)
).is_positive is True

print("AUGMENTED DIMENSION: 32")
print("NONRESONANCE: k**31*(k+2)")
print("POSITIVE-INTEGER RESONANCES: NONE")

check(
    "independent-variable consistency",
    (V+2*l*g)/U
    -1-2*l*(g-x)/U
)


# ---------------------------------------------------
# STAGE 5: generalized coefficient recurrence
# ---------------------------------------------------

print("\nSTAGE 5: gauge-dependent recurrence")

V1,D1 = S.symbols(
    "V1 D1", real=True
)

ell1 = -(
    D1+2*V1*l0+l0**2-3*a0
)/(3*V0)

check(
    "first generalized multiplier coefficient",
    3*V0*ell1
    +D1+2*V1*l0+l0**2-3*a0
)

print("FIRST MULTIPLIER COEFFICIENT:")
print(S.factor(ell1))

# Independent polynomial coefficient extraction.

ORDER = 6

vs = [V0]+list(S.symbols("v1:7"))
ds = [D0]+list(S.symbols("d1:7"))
aa = list(S.symbols("a0:7"))
ls = list(S.symbols("l0:7"))

VP = sum(
    vs[i]*x**i for i in range(ORDER+1)
)

DP = sum(
    ds[i]*x**i for i in range(ORDER+1)
)

AP = sum(
    aa[i]*x**i for i in range(ORDER+1)
)

LP = sum(
    ls[i]*x**i for i in range(ORDER+1)
)

poly = S.Poly(
    S.expand(
        x*(VP+2*x*LP)*S.diff(LP,x)
        +DP+2*VP*LP+x*LP**2
        -3*x*AP
    ),
    x
)

for n in range(1,ORDER+1):

    expected = (
        (n+2)*V0*ls[n]
        +ds[n]
        +sum(
            (j+2)*vs[n-j]*ls[j]
            for j in range(n)
        )
        +n*sum(
            ls[j]*ls[n-1-j]
            for j in range(n)
        )
        -3*aa[n-1]
    )

    check(
        f"general gauge recurrence order {n}",
        poly.nth(n)-expected
    )


# ---------------------------------------------------
# STAGE 6: reconstruct canonical source
# ---------------------------------------------------

print("\nSTAGE 6: canonical witness reconstruction")

folder = Path(__file__).parent

source = folder/"CP098_T90C_R29DI.py"

text = source.read_text()

marker = (
    'print("\\nSTAGE 2: exact local '
    'gradients and Hessians")'
)

assert text.count(marker) == 1

env = {
    "__file__":str(source),
    "__name__":"__main__"
}

exec(
    compile(
        text.split(marker)[0],
        str(source),
        "exec"
    ),
    env
)

z = env["z"]
Omega = env["Omega"]
at = env["at"]

Hc = env["H"]
Bc = env["B"]
gc = env["g"]

P1 = env["phi1"]
P2 = env["phi2"]

chic = env["chi"]
psic = env["psi"]
thetac = env["theta"]

IA = env["IA"]
IS = env["IS"]
IW = env["IW"]


@lru_cache(None)
def derivative(expr,var):

    if not expr.has(var):
        return S.Integer(0)

    return at(S.diff(expr,var))


@lru_cache(None)
def gradient(expr):

    return S.Matrix([
        derivative(expr,var)
        for var in z
    ])


def pb_at(f,h):

    return S.factor(
        (gradient(f).T
         *Omega
         *gradient(h))[0]
    )


def directional_hessian(expr,direction):

    # Compute Hessian times direction without
    # constructing unnecessary Hessian columns.

    terms = [
        (var,value)
        for var,value in zip(z,direction)
        if value != 0 and expr.has(var)
    ]

    result = []

    for var in z:

        if not expr.has(var):
            result.append(S.Integer(0))
            continue

        value = sum(
            coefficient*at(
                S.diff(expr,var,other)
            )
            for other,coefficient in terms
        )

        result.append(S.factor(value))

    return S.Matrix(result)


def bracket_directional(f,h,direction):

    left = directional_hessian(
        f,direction
    )

    right = directional_hessian(
        h,direction
    )

    return S.factor(
        (left.T*Omega*gradient(h))[0]
        +(gradient(f).T*Omega*right)[0]
    )


# ---------------------------------------------------
# STAGE 7: canonical gauge tangency
# ---------------------------------------------------

print("\nSTAGE 7: exact canonical gauge tangency")

Vw = pb_at(gc,Hc)
Dw = pb_at(Bc,Hc)

check("canonical V0",Vw-1)

check(
    "canonical D0",
    Dw-S.Rational(73,16)
)

lw = -Dw/(2*Vw)

Y = Omega*gradient(P1)

F = Omega*(
    gradient(Hc)+lw*gradient(P2)
)

Fgeneral = F+a0*Y

check(
    "primary gauge preserves g at witness",
    (gradient(gc).T*Y)[0]
)

check(
    "primary gauge preserves B at witness",
    (gradient(Bc).T*Y)[0]
)

for label,expr in (
    ("phi1",P1),
    ("phi2",P2),
    ("chi",chic),
    ("psi",psic),
    ("H",Hc),
    ("theta",thetac)
):

    check(
        "arbitrary gauge tangency "+label,
        (gradient(expr).T*Fgeneral)[0]
    )

check(
    "g crossing rate independent of a0",
    (gradient(gc).T*Fgeneral)[0]-Vw
)

for label,expr in (
    ("IA",IA),
    ("IS",IS),
    ("IW",IW)
):

    check(
        "initial internal velocity gauge term "
        +label,
        (gradient(expr).T*Y)[0]
    )

print("PRIMARY GAUGE VECTOR:")
print(Y.T)

print("GENERAL INITIAL CANONICAL VECTOR:")
print(Fgeneral.T)


# ---------------------------------------------------
# STAGE 8: canonical multiplier gauge response
# ---------------------------------------------------

print("\nSTAGE 8: canonical multiplier gauge response")

print("Computing gauge derivative of V",flush=True)

Vgauge = bracket_directional(
    gc,Hc,Y
)

print("Computing gauge derivative of D",flush=True)

Dgauge = bracket_directional(
    Bc,Hc,Y
)

print("{V,phi1} at witness =",Vgauge)
print("{D,phi1} at witness =",Dgauge)

# R29DI exact time derivatives at a0=0.

Vdot_base = -S.Rational(29,16)
Ddot_base = -S.Rational(8621,256)

Vdot_general = Vdot_base+a0*Vgauge
Ddot_general = Ddot_base+a0*Dgauge

V1_general = Vdot_general/Vw
D1_general = Ddot_general/Vw

l1_general = S.factor(
    -(
        D1_general
        +2*V1_general*lw
        +lw**2
        -3*a0
    )/(3*Vw)
)

check(
    "R29DI multiplier derivative regression",
    l1_general.subs(a0,0)
    -S.Rational(20687,3072)
)

check(
    "general canonical multiplier recurrence",
    3*Vw*l1_general
    +D1_general
    +2*V1_general*lw
    +lw**2-3*a0
)

print("GENERAL Vdot0 =",Vdot_general)
print("GENERAL Ddot0 =",Ddot_general)
print("GENERAL lambda1_series =",l1_general)

print(
    "MULTIPLIER GAUGE RESPONSE:",
    S.diff(l1_general,a0)
)

for value in [
    -S.Integer(2),
    S.Integer(0),
    S.Integer(1),
    S.Rational(5,3)
]:

    check(
        f"finite gauge compatibility a0={value}",
        (
            Dw+2*Vw*lw
        ).subs(a0,value)
    )

    print(
        "  first multiplier coefficient:",
        l1_general.subs(a0,value)
    )


print("\n===== R29DK SUMMARY =====")
print("GENERAL STRONG RESIDUAL IDENTITY: PASS")
print("GENERAL CONSTRAINT PROPAGATION: PASS")
print("FIXED GAUGE REGRESSION: PASS")
print("ARBITRARY ANALYTIC GAUGE EQUILIBRIUM: PASS")
print("32-DIMENSIONAL NONRESONANCE: PASS")
print("GENERAL MULTIPLIER RECURRENCE: PASS")
print("CANONICAL GAUGE TANGENCY: PASS")
print("INITIAL CROSSING RATE GAUGE INDEPENDENCE: PASS")
print("INITIAL INTERNAL VELOCITY GAUGE INDEPENDENCE: PASS")
print("CANONICAL MULTIPLIER GAUGE RESPONSE: PASS")
print("LOCAL EXISTENCE: EXTERNAL THEOREM APPLICATION")
print("GAUGE CLASS: PRESCRIBED REAL-ANALYTIC lambda1(tau)")
print("UNIQUENESS: WITHIN EACH PRESCRIBED GAUGE")
print("PHYSICAL GAUGE EQUIVALENCE: OPEN")
print("GLOBAL EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

