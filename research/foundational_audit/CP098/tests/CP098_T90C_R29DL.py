"""
CP098 R29DL
Euler-Lagrange correspondence at transverse degeneracy.

Explicit candidate action from R29CW.
Original canonical Hamiltonian from R27U.
Exact crossing witness from R29DE/R29DI.

No division by A or g.
Historical action equivalence is not assumed.
"""

import sympy as S

from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DL =====")
print("EULER-LAGRANGE CROSSING CORRESPONDENCE")
print("SymPy:", S.__version__)


def check(label, residual):
    value = S.factor(S.cancel(residual))
    if value != 0:
        raise AssertionError(f"{label}: {value}")
    print("PASS:", label, flush=True)


def check_matrix(label, matrix):
    for i, value in enumerate(matrix):
        value = S.factor(S.cancel(value))
        if value != 0:
            raise AssertionError(
                f"{label}, index {i}: {value}"
            )
    print("PASS:", label, flush=True)


# ---------------------------------------------------
# STAGE 1: canonical source and exact witness
# ---------------------------------------------------

print("\nSTAGE 1: canonical source reconstruction")

folder = Path(__file__).parent
source = folder/"CP098_T90C_R29DI.py"
text = source.read_text()

marker = (
    'print("\\nSTAGE 2: exact local '
    'gradients and Hessians")'
)

assert text.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

exec(
    compile(
        text.split(marker)[0],
        str(source),
        "exec"
    ),
    env
)

u,q,P,p0,p1 = (
    env[k] for k in ("u","q","P","p0","p1")
)

IA,IS,IW,pA,pS,pW = (
    env[k] for k in
    ("IA","IS","IW","pA","pS","pW")
)

H,A,C,v,W,g = (
    env[k] for k in ("H","A","C","v","W","g")
)

phi1 = env["phi1"]
phi2 = env["phi2"]

z = env["z"]
Omega = env["Omega"]
point = env["point"]
at = env["at"]

eta = S.diag(-1,1,1,1)

I = S.Matrix([IA,IS,IW])
pI = S.Matrix([pA,pS,pW])

a = S.Symbol("lambda1",real=True)
ell = S.Symbol("lambda2",real=True)

ell0 = -S.Rational(73,32)

print("PRIMARY GAUGE: arbitrary finite a")
print("CROSSING MULTIPLIER:",ell0)

check("initial degeneracy",at(g))

assert at(v).is_positive
assert at(W).is_positive
assert at(C).is_nonzero


# ---------------------------------------------------
# STAGE 2: independent Lagrangian reconstruction
# ---------------------------------------------------

print("\nSTAGE 2: candidate Lagrangian reconstruction")

j = S.Matrix(S.symbols("j0:4",real=True))
vel = S.Matrix(S.symbols("Idot0:3",real=True))

U = S.Matrix.hstack(u,q)

Gram = U.T*eta*U

# Construct the transverse kinetic invariant using
# the 2x2 Gram inverse rather than expanding Pi.

detG = S.factor(Gram.det())

check(
    "Gram determinant at witness",
    at(detG+v**2*W)
)

projection_data = U.T*eta*j

Jperp2 = (
    (j.T*eta*j)[0]
    - (
        projection_data.T
        *Gram.inv()
        *projection_data
    )[0]
)

potential = (I.T*I)[0]/2

L = (
    -v*(1+potential)
    -A*W/v**3
    -C*Jperp2/(v*W)
    +(vel.T*vel)[0]/(2*v)
)

print("INTERNAL PARAMETERS: unit masses and stiffnesses")
print("WORLDLINE MASS PARAMETER: 1")
print("CANDIDATE LAGRANGIAN: reconstructed")


# ---------------------------------------------------
# STAGE 3: inverse Legendre map at crossing
# ---------------------------------------------------

print("\nSTAGE 3: inverse Legendre map")

j_inverse = (
    -v*W*eta*P/(2*C)
    +a*u+ell*q
)

vel_inverse = v*pI

j0 = j_inverse.applyfunc(at).subs(ell,ell0)
vel0 = vel_inverse.applyfunc(at)

print("WORLDLINE JERK AT CROSSING:")
print(j0.T)

print("INTERNAL VELOCITY AT CROSSING:")
print(vel0.T)

lag_point = dict(point)
lag_point.update(zip(j,j0))
lag_point.update(zip(vel,vel0))


def lag_at(expr):
    return S.factor(
        S.cancel(
            expr.subs(
                lag_point,
                simultaneous=True
            )
        )
    )


@lru_cache(None)
def lag_derivative(expr,var):

    if not expr.has(var):
        return S.Integer(0)

    return lag_at(S.diff(expr,var))


def lag_gradient(expr,variables):
    return S.Matrix([
        lag_derivative(expr,var)
        for var in variables
    ])


print("Computing L_j",flush=True)

Lj = lag_gradient(L,j)

print("Computing L_Idot",flush=True)

Lvel = lag_gradient(L,vel)

check_matrix(
    "geometric Legendre momentum",
    Lj-P.applyfunc(at)
)

check_matrix(
    "internal Legendre momentum",
    Lvel-pI.applyfunc(at)
)

print("LEGENDRE MAP REGULAR ON TRANSVERSE IMAGE")
print("NO DIVISION BY A OR g")


# ---------------------------------------------------
# STAGE 4: canonical evolution at crossing
# ---------------------------------------------------

print("\nSTAGE 4: canonical vector field")

HT = H+a*phi1+ell*phi2


@lru_cache(None)
def canonical_derivative(expr,var):

    if not expr.has(var):
        return S.Integer(0)

    return at(S.diff(expr,var)).subs(ell,ell0)


gradHT = S.Matrix([
    canonical_derivative(HT,var)
    for var in z
])

F = Omega*gradHT

rates = dict(zip(z,F))


def rate(vector):
    return S.Matrix([
        rates[var] for var in vector
    ])


check_matrix(
    "canonical u derivative",
    rate(u)-q.applyfunc(at)
)

check_matrix(
    "canonical q derivative",
    rate(q)-j0
)

check_matrix(
    "canonical internal velocity",
    rate(I)-vel0
)

print("CANONICAL GEOMETRIC VELOCITIES: PASS")


# ---------------------------------------------------
# STAGE 5: Ostrogradsky momentum identities
# ---------------------------------------------------

print("\nSTAGE 5: Ostrogradsky momentum identities")

print("Computing L_q",flush=True)

Lq = lag_gradient(L,q)

print("Computing L_u",flush=True)

Lu = lag_gradient(L,u)

Pdot = rate(P)
p1dot = rate(p1)

check_matrix(
    "first Ostrogradsky identity",
    Lq-Pdot-p1.applyfunc(at)
)

check_matrix(
    "second Ostrogradsky identity",
    Lu-p1dot-p0.applyfunc(at)
)

print("L_q =",Lq.T)
print("L_u =",Lu.T)
print("Pdot =",Pdot.T)
print("p1dot =",p1dot.T)


# ---------------------------------------------------
# STAGE 6: Euler-Lagrange residuals
# ---------------------------------------------------

print("\nSTAGE 6: Euler-Lagrange residuals")

print("Computing L_I",flush=True)

LI = lag_gradient(L,I)

EX = -rate(p0)
EI = LI-rate(pI)

check_matrix(
    "worldline Euler-Lagrange residual",
    EX
)

check_matrix(
    "internal Euler-Lagrange residual",
    EI
)

print("WORLDLINE RESIDUAL:",EX.T)
print("INTERNAL RESIDUAL:",EI.T)

check(
    "Noether contraction",
    (u.applyfunc(at).T*EX)[0]
    +(vel0.T*EI)[0]
)


# ---------------------------------------------------
# STAGE 7: reverse Legendre identity
# ---------------------------------------------------

print("\nSTAGE 7: reverse Legendre identity")

legendre = (
    (p0.applyfunc(at).T*u.applyfunc(at))[0]
    +(p1.applyfunc(at).T*q.applyfunc(at))[0]
    +(P.applyfunc(at).T*j0)[0]
    +(pI.applyfunc(at).T*vel0)[0]
    -lag_at(L)
)

check(
    "reverse Legendre Hamiltonian",
    legendre-at(H)
)

print("LAGRANGIAN AT CROSSING:",lag_at(L))
print("RECONSTRUCTED HAMILTONIAN:",legendre)


# ---------------------------------------------------
# STAGE 8: finite primary gauge regressions
# ---------------------------------------------------

print("\nSTAGE 8: finite gauge regressions")

for value in [
    -S.Integer(2),
    S.Integer(0),
    S.Integer(1),
    S.Rational(5,3)
]:

    check_matrix(
        f"worldline residual gauge={value}",
        EX.subs(a,value)
    )

    check_matrix(
        f"internal residual gauge={value}",
        EI.subs(a,value)
    )

print("ARBITRARY SYMBOLIC PRIMARY GAUGE: PASS")


print("\n===== R29DL SUMMARY =====")
print("ORIGINAL CANONICAL SOURCE: PASS")
print("INDEPENDENT CANDIDATE ACTION: PASS")
print("EXACT DEGENERATE WITNESS: PASS")
print("GEOMETRIC LEGENDRE MOMENTUM: PASS")
print("INTERNAL LEGENDRE MOMENTUM: PASS")
print("CANONICAL VELOCITY CORRESPONDENCE: PASS")
print("FIRST OSTROGRADSKY IDENTITY: PASS")
print("SECOND OSTROGRADSKY IDENTITY: PASS")
print("WORLDLINE EULER-LAGRANGE RESIDUAL: PASS")
print("INTERNAL EULER-LAGRANGE RESIDUAL: PASS")
print("NOETHER CONTRACTION: PASS")
print("REVERSE LEGENDRE IDENTITY: PASS")
print("ARBITRARY FINITE PRIMARY GAUGE: PASS")
print("DIVISION BY DEGENERACY PARAMETER: NOT REQUIRED")
print("CORRESPONDENCE SCOPE: EXACT CROSSING WITNESS")
print("FULL NEIGHBORHOOD CORRESPONDENCE: OPEN")
print("HISTORICAL ACTION EQUIVALENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

