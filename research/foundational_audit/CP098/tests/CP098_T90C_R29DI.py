"""
CP098 R29DI
Exact canonical crossing coefficients.

Gauge lambda1 = 0.
Actual R27U Hamiltonian.
Exact R29DE crossing witness.

Differentiate before imposing witness conditions.
Use local derivatives to avoid global expression growth.
"""

import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DI =====")
print("EXACT CANONICAL CROSSING COEFFICIENTS")
print("SymPy:", S.__version__)

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder/"CP098_T90C_R27U.py")
    )

u,q,P,p0,p1 = (
    ns[k] for k in ("u","q","P","p0","p1")
)

IA,IS,IW,pA,pS,pW = (
    ns[k] for k in
    ("IA","IS","IW","pA","pS","pW")
)

H,B,A,C,v,W = (
    ns[k] for k in ("H","B","A","C","v","W")
)

phi1,phi2,chi,psi,theta = (
    ns[k] for k in
    ("phi1","phi2","chi","psi","theta")
)

g = 2*A*W/v**3

X = S.Matrix(S.symbols("X0:4", real=True))

pairs = (
    list(zip(X,p0))
    + list(zip(u,p1))
    + list(zip(q,P))
    + [(IA,pA),(IS,pS),(IW,pW)]
)

coords = [a for a,b in pairs]
momenta = [b for a,b in pairs]

z = coords + momenta
n = len(z)

assert n == 30

Omega = S.zeros(n)

for i in range(15):
    Omega[i,i+15] = 1
    Omega[i+15,i] = -1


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
# STAGE 1: reconstruct the exact crossing witness
# ---------------------------------------------------

print("\nSTAGE 1: canonical crossing witness")

point = {}

for vec,values in (
    (X,[0,0,0,0]),
    (u,[2,0,0,0]),
    (q,[0,1,0,0]),
    (P,[0,0,0,0]),
    (p1,[0,0,0,0]),
    (p0,[-S.Rational(29,8),1,0,0])
):
    point.update(zip(vec,map(S.sympify,values)))

point.update({
    IA:-S.Rational(3,2),
    IS:S.Integer(1),
    IW:S.Integer(1),
    pA:S.Integer(1),
    pS:S.Integer(0),
    pW:S.Integer(0)
})


def at(expr):

    return S.factor(
        S.cancel(
            expr.subs(point, simultaneous=True)
        )
    )


for label,expr in (
    ("phi1",phi1),
    ("phi2",phi2),
    ("chi",chi),
    ("psi",psi),
    ("theta",theta),
    ("H",H),
    ("A",A),
    ("B",B),
    ("g",g)
):
    check("initial "+label, at(expr))

assert at(v).is_positive
assert at(W).is_positive
assert at(C).is_nonzero

print("v =", at(v))
print("W =", at(W))
print("C =", at(C))


# ---------------------------------------------------
# STAGE 2: local canonical derivatives
# ---------------------------------------------------

print("\nSTAGE 2: exact local gradients and Hessians")


@lru_cache(None)
def diff_at(expr, variable):

    if not expr.has(variable):
        return S.Integer(0)

    return at(S.diff(expr,variable))


@lru_cache(None)
def second_at(expr,a,b):

    if not expr.has(a) or not expr.has(b):
        return S.Integer(0)

    return at(S.diff(expr,a,b))


@lru_cache(None)
def gradient(expr):

    return S.Matrix([
        diff_at(expr,a) for a in z
    ])


@lru_cache(None)
def hessian(expr):

    result = S.zeros(n)

    for i in range(n):

        for j in range(i,n):

            value = second_at(expr,z[i],z[j])

            result[i,j] = value
            result[j,i] = value

    return result


def pb_at(f,h):

    return S.factor(
        (gradient(f).T*Omega*gradient(h))[0]
    )


def bracket_gradient(f,h):

    # Gradient of {f,h}.
    # Exact product rule, evaluated at witness.

    return (
        hessian(f)*Omega*gradient(h)
        - hessian(h)*Omega*gradient(f)
    )


V0 = pb_at(g,H)
D0 = pb_at(B,H)

check("canonical V0", V0-1)

check(
    "canonical D0",
    D0-S.Rational(73,16)
)

l0 = -D0/(2*V0)

check(
    "initial crossing multiplier",
    l0+S.Rational(73,32)
)

print("V0 =", V0)
print("D0 =", D0)
print("lambda0 =", l0)

hgrad = gradient(H)
pgrad = gradient(phi2)

F0 = Omega*(hgrad+l0*pgrad)

print("INITIAL CANONICAL VECTOR FIELD:")
print(F0.T)

check(
    "initial transverse derivative",
    (gradient(g).T*F0)[0]-V0
)


# ---------------------------------------------------
# STAGE 3: first exact multiplier coefficient
# ---------------------------------------------------

print("\nSTAGE 3: canonical multiplier derivative")

print("Computing gradient of V={g,H}",flush=True)

gradV = bracket_gradient(g,H)

print("Computing gradient of D={B,H}",flush=True)

gradD = bracket_gradient(B,H)

Vdot0 = S.factor((gradV.T*F0)[0])
Ddot0 = S.factor((gradD.T*F0)[0])

V1 = S.cancel(Vdot0/V0)
D1 = S.cancel(Ddot0/V0)

l1 = S.factor(
    -(D1+2*V1*l0+l0**2)/(3*V0)
)

ldot0 = S.factor(V0*l1)

check(
    "first multiplier recurrence",
    3*V0*l1+D1+2*V1*l0+l0**2
)

check(
    "differentiated time-domain multiplier equation",
    3*V0*ldot0
    + Ddot0
    + 2*Vdot0*l0
    + V0*l0**2
)

print("Vdot0 =", Vdot0)
print("Ddot0 =", Ddot0)
print("V1 =", V1)
print("D1 =", D1)
print("lambda1_series =", l1)
print("lambda_dot0 =", ldot0)

print(
    "lambda_dot0 numerical =",
    S.N(ldot0,15)
)


# ---------------------------------------------------
# STAGE 4: second-order phase-space trajectory
# ---------------------------------------------------

print("\nSTAGE 4: second-order canonical trajectory")

# z(x) = z0 + z1*x + z2*x**2 + ...

U0 = V0
U1 = V1+2*l0

z0 = S.Matrix([point[a] for a in z])

z1 = F0/U0

Fjac = Omega*(
    hessian(H)+l0*hessian(phi2)
)

F1 = Fjac*z1 + l1*Omega*pgrad

z2 = (
    F1-U1*z1
)/(2*U0)

z1 = z1.applyfunc(S.cancel)
z2 = z2.applyfunc(S.cancel)

check_matrix(
    "first-order phase recurrence",
    U0*z1-F0
)

check_matrix(
    "second-order phase recurrence",
    2*U0*z2+U1*z1-F1
)

print("PHASE COEFFICIENT z1:")
print(z1.T)

print("PHASE COEFFICIENT z2:")
print(z2.T)

assert all(
    value.is_Rational
    for value in list(z1)+list(z2)
)

print("EXACT RATIONAL TRAJECTORY JET: PASS")


# ---------------------------------------------------
# STAGE 5: independent time-domain reconstruction
# ---------------------------------------------------

print("\nSTAGE 5: independent time-domain reconstruction")

zdot0 = F0

zddot0 = (
    Fjac*F0
    + ldot0*Omega*pgrad
)

gddot0 = S.factor(
    (gradient(g).T*zddot0)[0]
    + (zdot0.T*hessian(g)*zdot0)[0]
)

check(
    "direct second transverse derivative",
    gddot0-Vdot0-2*l0*V0
)

check_matrix(
    "time-to-crossing first derivative",
    z1-zdot0/V0
)

check_matrix(
    "time-to-crossing second derivative",
    2*z2
    - zddot0/V0**2
    + zdot0*gddot0/V0**3
)

print("gdot0 =", V0)
print("gddot0 =", gddot0)

print("INDEPENDENT TIME-DOMAIN JET: PASS")


# ---------------------------------------------------
# STAGE 6: exact constraint Taylor coefficients
# ---------------------------------------------------

print("\nSTAGE 6: second-order constraint preservation")


def jet(expr):

    grad = gradient(expr)
    hess = hessian(expr)

    c0 = at(expr)

    c1 = (grad.T*z1)[0]

    c2 = (
        (grad.T*z2)[0]
        + (z1.T*hess*z1)[0]/2
    )

    return [
        S.factor(c0),
        S.factor(c1),
        S.factor(c2)
    ]


for label,expr in (
    ("phi1",phi1),
    ("phi2",phi2),
    ("chi",chi),
    ("psi",psi),
    ("H",H),
    ("theta",theta)
):

    print("Checking",label,flush=True)

    coeff = jet(expr)

    for order,value in enumerate(coeff):

        check(
            f"{label} coefficient order {order}",
            value
        )


gj = jet(g)
Bj = jet(B)

check("g constant coefficient",gj[0])
check("g linear coefficient",gj[1]-1)
check("g quadratic coefficient",gj[2])

check(
    "B+lambda*g constant coefficient",
    Bj[0]+l0*gj[0]
)

check(
    "B+lambda*g linear coefficient",
    Bj[1]+l0*gj[1]
)

check(
    "B+lambda*g quadratic coefficient",
    Bj[2]+l0*gj[2]+l1*gj[1]
)

print("g(x) coefficients:",gj)
print("B(x) coefficients:",Bj)


# ---------------------------------------------------
# STAGE 7: local crossing geometry
# ---------------------------------------------------

print("\nSTAGE 7: local crossing geometry")

idx_IA = z.index(IA)
idx_IS = z.index(IS)
idx_IW = z.index(IW)

print("IA(x) coefficients:",
      [z0[idx_IA],z1[idx_IA],z2[idx_IA]])

print("IS(x) coefficients:",
      [z0[idx_IS],z1[idx_IS],z2[idx_IS]])

print("IW(x) coefficients:",
      [z0[idx_IW],z1[idx_IW],z2[idx_IW]])

check(
    "internal crossing direction",
    z1[idx_IA]-2
)

print("TRANSVERSE CROSSING RATE:",V0)
print("INITIAL MULTIPLIER:",l0)
print("FIRST MULTIPLIER COEFFICIENT:",l1)


print("\n===== R29DI SUMMARY =====")
print("ORIGINAL CANONICAL HAMILTONIAN: PASS")
print("EXACT CROSSING WITNESS: PASS")
print("CANONICAL V0 AND D0: PASS")
print("LOCAL GRADIENT AND HESSIAN METHOD: PASS")
print("FIRST CANONICAL MULTIPLIER COEFFICIENT: PASS")
print("SECOND-ORDER PHASE RECURRENCE: PASS")
print("EXACT RATIONAL TRAJECTORY JET: PASS")
print("INDEPENDENT TIME-DOMAIN RECONSTRUCTION: PASS")
print("SECOND-ORDER CONSTRAINT PRESERVATION: PASS")
print("INDEPENDENT VARIABLE CONSISTENCY: PASS")
print("SECOND-ORDER MULTIPLIER RESIDUAL: PASS")
print("SYNTHETIC V AND D PROFILES: NOT USED")
print("GAUGE: lambda1=0")
print("FINITE TRAJECTORY JET: NOT GLOBAL SOLUTION")
print("ANALYTIC CONVERGENCE: EXTERNAL THEOREM")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

