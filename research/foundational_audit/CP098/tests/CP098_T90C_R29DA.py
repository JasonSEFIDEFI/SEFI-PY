import sympy as S
import runpy
import contextlib
import io
import hashlib

from pathlib import Path
from time import perf_counter

start = perf_counter()
folder = Path(__file__).resolve().parent

def check(label, expr):
    result = S.simplify(S.expand(expr))
    assert result == 0, (label, result)
    print("PASS:", label, flush=True)

print("===== CP098 R29DA =====")
print("EXACT OFF-SHELL NOETHER IDENTITY")
print("SymPy:", S.__version__)

print("\nSTAGE 1: prerequisite reconstruction")

source = folder/"CP098_T90C_R29CZ.py"

assert source.is_file()

print("PREREQUISITE SOURCE:", source.name)
print("PREREQUISITE SHA256:",
      hashlib.sha256(source.read_bytes()).hexdigest())

# Reexecute the complete prerequisite rather
# than assuming its Zermelo identities.

with contextlib.redirect_stdout(io.StringIO()) as capture:
    ns = runpy.run_path(str(source))

output = capture.getvalue()

assert "COMPLETE ZERMELO IDENTITIES: PASS" in output
assert "CANDIDATE INFINITESIMAL SYMMETRY: PASS" in output

print("R29CZ REEXECUTION: PASS")

L = ns["L"]
variables = ns["variables"]
invariants = ns["invariants"]
components = ns["components"]

u = ns["u"]
q = ns["q"]
j = ns["j"]
vel = ns["vel"]

IA,IS,IW = (
    ns[k] for k in ("IA","IS","IW")
)

mapping = dict(zip(variables,invariants))

Lc = L.subs(mapping,simultaneous=True)

print("CANDIDATE LAGRANGIAN RECOVERED")

print("\nSTAGE 2: general differential decomposition")

t = S.Symbol("t",real=True)

X = S.Function("X")(t)
I = S.Function("I")(t)

U = S.diff(X,t)
Q = S.diff(X,t,2)
J = S.diff(X,t,3)
Id = S.diff(I,t)

# Arbitrary derivative functions.
# No equations of motion are imposed.

LX = S.Function("LX")(t)
LU = S.Function("LU")(t)
LQ = S.Function("LQ")(t)
LJ = S.Function("LJ")(t)
LI = S.Function("LI")(t)
LID = S.Function("LID")(t)

LF = S.Function("LF")(t)

def D(expr,n=1):
    return S.diff(expr,t,n)

EX = LX-D(LU)+D(LQ,2)-D(LJ,3)
EI = LI-D(LID)

Z1 = U*LU+2*Q*LQ+3*J*LJ+Id*LID-LF
Z2 = U*LQ+3*Q*LJ
Z3 = U*LJ

# Exact chain rule for a third-order geometric
# and first-order internal Lagrangian.

chain = (
    LX*U
    +LU*Q
    +LQ*J
    +LJ*D(J)
    +LI*Id
    +LID*D(Id)
)

residual = (
    U*EX+Id*EI
    +D(Z1)-D(Z2,2)+D(Z3,3)
)

check(
    "general differential decomposition",
    residual.subs(D(LF),chain)
)

print("GENERAL DIFFERENTIAL DECOMPOSITION: PASS")

print("\nSTAGE 3: integration-by-parts identity")

eps = S.Function("epsilon")(t)

deltaX = eps*U
deltaI = eps*Id

deltaL = (
    LX*deltaX
    +LU*D(deltaX)
    +LQ*D(deltaX,2)
    +LJ*D(deltaX,3)
    +LI*deltaI
    +LID*D(deltaI)
)

boundary = (
    (LU-D(LQ)+D(LJ,2))*deltaX
    +(LQ-D(LJ))*D(deltaX)
    +LJ*D(deltaX,2)
    +LID*deltaI
)

check(
    "general first variation identity",
    deltaL-EX*deltaX-EI*deltaI-D(boundary)
)

check(
    "infinitesimal density decomposition",
    (
        deltaL-D(eps*LF)
        -D(eps)*Z1
        -D(eps,2)*Z2
        -D(eps,3)*Z3
    ).subs(D(LF),chain)
)

print("\nSTAGE 4: Ostrogradsky boundary coefficients")

P2 = LJ
P1 = LQ-D(LJ)
P0 = LU-D(LQ)+D(LJ,2)

B0 = P0*U+P1*Q+P2*J+LID*Id-LF
B1 = P1*U+2*P2*Q
B2 = P2*U

check(
    "boundary epsilon coefficient",
    B0-(Z1-D(Z2)+D(Z3,2))
)

check(
    "boundary epsilon-prime coefficient",
    B1-(Z2-D(Z3))
)

check(
    "boundary epsilon-double-prime coefficient",
    B2-Z3
)

check(
    "complete boundary current decomposition",
    boundary-eps*LF
    -eps*B0-D(eps)*B1-D(eps,2)*B2
)

print("NOETHER BOUNDARY CURRENT: VERIFIED")

print("\nSTAGE 5: exact candidate off-shell trajectory")

# Choose an arbitrary smooth trajectory.
# It is NOT constructed to satisfy any
# Euler-Lagrange or Hamiltonian equation.

trajectory = S.Matrix([
    3*t+t**2/2+t**3/6+t**4/24,
    t+t**2+t**3/6+t**5/120,
    t-t**3/6+t**4/12,
    t**2/2+t**3/2+t**6/720
])

internal = S.Matrix([
    S.Rational(1,2)+t+t**2/2,
    S.Rational(3,2)-2*t+t**3/6,
    2+3*t+t**2/2
])

eta = S.diag(-1,1,1,1)

uw = trajectory.diff(t)
qw = trajectory.diff(t,2)
jw = trajectory.diff(t,3)
iv = internal.diff(t)

sw = -(uw.T*eta*uw)[0]
dw = (uw.T*eta*qw)[0]

Ww = (qw.T*eta*qw)[0]+dw**2/sw

assert sw.subs(t,0) > 0
assert Ww.subs(t,0) > 0

Cw = (
    2+internal[0]
    +S.Rational(3,2)*internal[0]**2
)*internal[2]

assert Cw.subs(t,0) != 0

print("WITNESS s(0):",sw.subs(t,0))
print("WITNESS W(0):",Ww.subs(t,0))
print("WITNESS C(0):",Cw.subs(t,0))

print("\nSTAGE 6: exact truncated-series differentiation")

# Work with exact Taylor jets at t=0.
# Order three is sufficient for the third
# total derivative of L_j.

ORDER = 4

def trunc(expr):
    return S.series(expr,t,0,ORDER).removeO().expand()

def dot(x,y):
    return (x.T*eta*y)[0]

s,d,Qg,R,T,N = variables[:6]

gram_series = [
    trunc(-dot(uw,uw)),
    trunc(dot(uw,qw)),
    trunc(dot(qw,qw)),
    trunc(dot(uw,jw)),
    trunc(dot(qw,jw)),
    trunc(dot(jw,jw))
]

values = gram_series+[
    trunc(z) for z in iv
]

series_map = dict(zip(variables,values))

series_map.update(dict(zip(
    [IA,IS,IW],
    [trunc(z) for z in internal]
)))

# Evaluate invariant partial derivatives.
# Differentiate before restricting to the path.

partials = []

for index,z in enumerate(variables):
    print(
        "SERIES PARTIAL:",
        index+1,"/",len(variables),
        z,
        flush=True
    )

    value = trunc(
        S.diff(L,z).subs(
            series_map,simultaneous=True
        )
    )

    partials.append(value)

Ls,Ld,LQ,LR,LT,LN = partials[:6]

# Unrestricted component chain rule.

Lu = (
    -2*Ls*eta*uw
    +Ld*eta*qw
    +LR*eta*jw
)

Lq = (
    Ld*eta*uw
    +2*LQ*eta*qw
    +LT*eta*jw
)

Lj = (
    LR*eta*uw
    +LT*eta*qw
    +2*LN*eta*jw
)

Lv = S.Matrix(partials[6:9])

LI = S.Matrix([
    trunc(
        S.diff(L,z).subs(
            series_map,simultaneous=True
        )
    )
    for z in (IA,IS,IW)
])

Lu = Lu.applyfunc(trunc)
Lq = Lq.applyfunc(trunc)
Lj = Lj.applyfunc(trunc)

print("\nSTAGE 7: Euler-Lagrange residuals")

EX0 = (
    -Lu.diff(t)
    +Lq.diff(t,2)
    -Lj.diff(t,3)
).subs(t,0).applyfunc(S.simplify)

EI0 = (
    LI-Lv.diff(t)
).subs(t,0).applyfunc(S.simplify)

print("GEOMETRIC EULER-LAGRANGE RESIDUAL:")
print(EX0)

print("INTERNAL EULER-LAGRANGE RESIDUAL:")
print(EI0)

# Confirm that this really is an off-shell test.

assert EX0 != S.zeros(4,1)
assert EI0 != S.zeros(3,1)

print("NONZERO GEOMETRIC RESIDUAL: PASS")
print("NONZERO INTERNAL RESIDUAL: PASS")

geometric = S.simplify(
    (uw.subs(t,0).T*EX0)[0]
)

internal_term = S.simplify(
    (iv.subs(t,0).T*EI0)[0]
)

print("GEOMETRIC NOETHER CONTRIBUTION:")
print(geometric)

print("INTERNAL NOETHER CONTRIBUTION:")
print(internal_term)

check(
    "exact off-shell Noether cancellation",
    geometric+internal_term
)

print("\nSTAGE 8: candidate Noether boundary regression")

Lpath = trunc(
    L.subs(series_map,simultaneous=True)
)

P2w = Lj
P1w = Lq-Lj.diff(t)
P0w = Lu-Lq.diff(t)+Lj.diff(t,2)

B0w = (
    (P0w.T*uw)[0]
    +(P1w.T*qw)[0]
    +(P2w.T*jw)[0]
    +(Lv.T*iv)[0]
    -Lpath
)

B1w = (
    (P1w.T*uw)[0]
    +2*(P2w.T*qw)[0]
)

B2w = (P2w.T*uw)[0]

check(
    "candidate boundary epsilon coefficient",
    B0w.subs(t,0)
)

check(
    "candidate boundary epsilon-prime coefficient",
    B1w.subs(t,0)
)

check(
    "candidate boundary epsilon-double-prime coefficient",
    B2w.subs(t,0)
)

print("\n===== R29DA SUMMARY =====")
print("PREREQUISITE ZERMELO REEXECUTION: PASS")
print("GENERAL DIFFERENTIAL DECOMPOSITION: PASS")
print("GENERAL FIRST VARIATION IDENTITY: PASS")
print("INFINITESIMAL DENSITY DECOMPOSITION: PASS")
print("OSTROGRADSKY BOUNDARY COEFFICIENTS: PASS")
print("NOETHER BOUNDARY CURRENT: PASS")
print("EXACT CANDIDATE OFF-SHELL TRAJECTORY: PASS")
print("NONZERO EULER-LAGRANGE RESIDUALS: PASS")
print("EXACT OFF-SHELL NOETHER CANCELLATION: PASS")
print("CANDIDATE BOUNDARY REGRESSION: PASS")
print("OFF-SHELL NOETHER DIFFERENTIAL IDENTITY: PASS")
print("EQUATIONS OF MOTION: NOT IMPOSED")
print("HAMILTONIAN CONSTRAINTS: NOT IMPOSED")
print("INTERNAL STATIONARITY: NOT IMPOSED")
print("HAMILTONIAN GAUGE GENERATOR: NEXT CHECKPOINT")
print("HISTORICAL ORIGINAL ACTION EQUIVALENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:",
      round(perf_counter()-start,3))
