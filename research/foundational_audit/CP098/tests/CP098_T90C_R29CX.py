import sympy as S
import runpy
import contextlib
import io
import hashlib
import subprocess

from pathlib import Path
from time import perf_counter

start = perf_counter()
folder = Path(__file__).resolve().parent

def check(label, expr):
    if isinstance(expr, S.MatrixBase):
        result = expr.applyfunc(S.simplify)
        assert result == S.zeros(*result.shape), (
            label, result
        )
    else:
        result = S.simplify(expr)
        assert result == 0, (label, result)

    print("PASS:", label, flush=True)

print("===== CP098 R29CX =====")
print("EXACT CANONICAL HAMILTONIAN CORRESPONDENCE")
print("SymPy:", S.__version__)

print("\nSTAGE 1: committed source provenance")

repo = Path(subprocess.check_output(
    ["git", "rev-parse", "--show-toplevel"],
    text=True
).strip())

source = folder/"CP098_T90C_R27U.py"
relative = source.relative_to(repo)

committed = subprocess.check_output([
    "git", "show", f"HEAD:{relative.as_posix()}"
])

assert source.read_bytes() == committed

print("CANONICAL SOURCE:", relative)
print("CANONICAL SHA256:",
      hashlib.sha256(committed).hexdigest())

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(str(source))

u, q, P, p0, p1 = (
    ns[k] for k in ("u","q","P","p0","p1")
)

IA, IS, IW, pA, pS, pW = (
    ns[k] for k in (
        "IA","IS","IW","pA","pS","pW"
    )
)

H, A, C, v, W, M = (
    ns[k] for k in ("H","A","C","v","W","M")
)

phi1, phi2 = (
    ns[k] for k in ("phi1","phi2")
)

eta = S.diag(-1,1,1,1)

print("COMMITTED SOURCE INTEGRITY: PASS")

print("\nSTAGE 2: independent reconstruction")

I = S.Matrix([IA,IS,IW])
p = S.Matrix([pA,pS,pW])

s_rec = -(u.T*eta*u)[0]
d_rec = (u.T*eta*q)[0]

v_rec = S.sqrt(s_rec)

W_rec = (
    (q.T*eta*q)[0]
    +d_rec**2/s_rec
)

A_rec = (3+2*IA)*IS

C_rec = (
    2+IA+S.Rational(3,2)*IA**2
)*IW

V_rec = (I.T*I)[0]/2
K_rec = (p.T*p)[0]/2

M_rec = 1+V_rec+K_rec

Pnorm = (P.T*eta*P)[0]

check("speed correspondence", v-v_rec)
check("transverse norm correspondence", W-W_rec)
check("A correspondence", A-A_rec)
check("C correspondence", C-C_rec)
check("internal energy correspondence", M-M_rec)

Hrec = (
    (p0.T*u)[0]
    +(p1.T*q)[0]
    -v_rec*W_rec*Pnorm/(4*C_rec)
    +A_rec*W_rec/v_rec**3
    +v_rec*M_rec
)

check(
    "exact unrestricted Hamiltonian identity",
    Hrec-H
)

print("HAMILTONIAN RESIDUAL: ZERO")

print("\nSTAGE 3: primary constraint correspondence")

check(
    "first primary constraint identity",
    phi1-(u.T*P)[0]
)

check(
    "second primary constraint identity",
    phi2-(q.T*P)[0]
)

for variable in list(I)+list(p):
    check(
        f"phi1 internal independence {variable}",
        S.diff(phi1,variable)
    )
    check(
        f"phi2 internal independence {variable}",
        S.diff(phi2,variable)
    )

print("\nSTAGE 4: canonical velocity reconstruction")

l1,l2 = S.symbols("lambda1 lambda2",real=True)

HT = H+l1*phi1+l2*phi2

def gradient(expr, variables):
    return S.Matrix([
        S.diff(expr,z) for z in variables
    ])

check(
    "Ostrogradsky position velocity",
    gradient(HT,p0)-u
)

check(
    "Ostrogradsky first derivative velocity",
    gradient(HT,p1)-q
)

j_rec = (
    -v*W*eta*P/(2*C)
    +l1*u+l2*q
)

check(
    "Ostrogradsky highest derivative velocity",
    gradient(HT,P)-j_rec
)

check(
    "internal velocity reconstruction",
    gradient(HT,p)-v*p
)

print("HIGHEST DERIVATIVE VELOCITY:")
print("j = -v*W*eta*P/(2*C) + lambda1*u + lambda2*q")

print("\nSTAGE 5: abstract inverse momentum map")

# Work in an exact adapted frame to avoid
# unnecessarily expanding general projector expressions.

vv, WW = S.symbols("vv WW",positive=True)
CC = S.Symbol("CC",real=True,nonzero=True)
AA, VV = S.symbols("AA VV",real=True)

dd = S.Symbol("dd",real=True)

ua = S.Matrix([vv,0,0,0])

qa = S.Matrix([
    -dd/vv,
    S.sqrt(WW),
    0,
    0
])

U = S.Matrix.hstack(ua,qa)
G = U.T*eta*U

Pi = S.eye(4)-U*G.inv()*U.T*eta

check(
    "adapted projector",
    Pi-S.diag(0,0,1,1)
)

P2,P3 = S.symbols("P2 P3",real=True)
Pa = S.Matrix([0,0,P2,P3])

pa = S.Matrix(
    S.symbols("pa0:3",real=True)
)

ja = (
    -vv*WW*eta*Pa/(2*CC)
    +l1*ua+l2*qa
)

Idot = vv*pa

check(
    "primary momentum annihilation",
    U.T*Pa
)

check(
    "inverse geometric momentum map",
    -2*CC*eta*Pi*ja/(vv*WW)-Pa
)

check(
    "inverse internal momentum map",
    Idot/vv-pa
)

check(
    "first multiplier lies in Hessian kernel",
    Pi*ja.diff(l1)
)

check(
    "second multiplier lies in Hessian kernel",
    Pi*ja.diff(l2)
)

print("\nSTAGE 6: reverse Legendre reconstruction")

Lrec = (
    -vv*(1+VV)
    -AA*WW/vv**3
    -CC*(ja.T*eta*Pi*ja)[0]/(vv*WW)
    +(Idot.T*Idot)[0]/(2*vv)
)

Hred = (
    vv*(1+VV)
    +AA*WW/vv**3
    -vv*WW*(Pa.T*eta*Pa)[0]/(4*CC)
    +vv*(pa.T*pa)[0]/2
)

Lback = (
    (Pa.T*ja)[0]
    +(pa.T*Idot)[0]
    -Hred
)

check(
    "reverse Legendre identity",
    Lback-Lrec
)

check(
    "Lagrangian first multiplier independence",
    S.diff(Lrec,l1)
)

check(
    "Lagrangian second multiplier independence",
    S.diff(Lrec,l2)
)

print("\nSTAGE 7: non-adapted exact regression")

uw = S.Matrix([3,1,1,0])
qw = S.Matrix([1,2,0,1])

Uw = S.Matrix.hstack(uw,qw)

Gw = Uw.T*eta*Uw

sw = -(uw.T*eta*uw)[0]
vw = S.sqrt(sw)

dw = (uw.T*eta*qw)[0]
Ww = (qw.T*eta*qw)[0]+dw**2/sw

Piw = S.eye(4)-Uw*Gw.inv()*Uw.T*eta

basis = Uw.T.nullspace()

assert len(basis) == 2

a,b = S.symbols("a b",real=True)

Pw = a*basis[0]+b*basis[1]

check(
    "non-adapted primary constraints",
    Uw.T*Pw
)

jw = (
    -vw*Ww*eta*Pw/(2*CC)
    +l1*uw+l2*qw
)

check(
    "non-adapted inverse momentum map",
    -2*CC*eta*Piw*jw/(vw*Ww)-Pw
)

Lw = (
    -CC*(jw.T*eta*Piw*jw)[0]
    /(vw*Ww)
)

Hw = (
    -vw*Ww*(Pw.T*eta*Pw)[0]
    /(4*CC)
)

check(
    "non-adapted reverse Legendre identity",
    (Pw.T*jw)[0]-Hw-Lw
)

print("\n===== R29CX SUMMARY =====")
print("COMMITTED CANONICAL SOURCE INTEGRITY: PASS")
print("INDEPENDENT GEOMETRIC RECONSTRUCTION: PASS")
print("INTERNAL ENERGY CORRESPONDENCE: PASS")
print("EXACT UNRESTRICTED HAMILTONIAN IDENTITY: PASS")
print("PRIMARY CONSTRAINT CORRESPONDENCE: PASS")
print("INTERNAL PRIMARY INDEPENDENCE: PASS")
print("OSTROGRADSKY VELOCITY RECONSTRUCTION: PASS")
print("INTERNAL VELOCITY RECONSTRUCTION: PASS")
print("INVERSE GEOMETRIC MOMENTUM MAP: PASS")
print("INVERSE INTERNAL MOMENTUM MAP: PASS")
print("PRIMARY MULTIPLIER KERNEL: PASS")
print("REVERSE LEGENDRE IDENTITY: PASS")
print("NON-ADAPTED EXACT REGRESSION: PASS")
print("RECONSTRUCTED CANDIDATE HAMILTONIAN MATCH: PASS")
print("HISTORICAL ORIGINAL ACTION EQUIVALENCE: OPEN")
print("REPARAMETRIZATION INVARIANCE: NEXT CHECKPOINT")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:",
      round(perf_counter()-start,3))
