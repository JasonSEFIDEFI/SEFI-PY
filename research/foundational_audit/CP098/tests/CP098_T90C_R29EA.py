import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EA =====")
print("CANONICAL COMPATIBILITY RECONSTRUCTION")
print("SymPy:", S.__version__)

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder / "CP098_T90C_R27U.py")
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

phi1,phi2 = (
    ns[k] for k in ("phi1","phi2")
)

eta = S.diag(-1,1,1,1)

def dot(x,y):
    return (x.T*eta*y)[0]

def red(expr):
    return S.factor(S.cancel(expr))

def check(label,expr):
    t = perf_counter()
    result = red(expr)
    assert result == 0,(label,result)
    print(
        f"PASS: {label} "
        f"({perf_counter()-t:.3f}s)"
    )

pairs = (
    list(zip(u,p1))
    + list(zip(q,P))
    + [(IA,pA),(IS,pS),(IW,pW)]
)

fixed = {
    IA:-S.Rational(3,2),
    pA:S.Integer(0)
}

d = dot(u,q)
P2 = dot(P,P)
R = dot(P,p1)

M = 1+(
    IA**2+IS**2+IW**2
    +pA**2+pS**2+pW**2
)/2

Cstar = S.Rational(31,8)*IW
Mstar = M.subs(fixed)

print("\nSTAGE 1: canonical reconstruction")

Hexpected = (
    (p0.T*u)[0]
    +(p1.T*q)[0]
    -v*W*P2/(4*C)
    +A*W/v**3
    +v*M
)

check("canonical Hamiltonian",H-Hexpected)

check("fixed branch A",A.subs(fixed))
check("fixed branch C",C.subs(fixed)-Cstar)

Hstar = H.subs(fixed)

Bstar = (
    -(p0.T*q)[0]
    -v*W*R/(2*Cstar)
    +d*W*P2/(4*Cstar*v)
    +d*Mstar/v
)

check(
    "fixed branch B reconstruction",
    B.subs(fixed)-Bstar
)

print("\nSTAGE 2: normal force")

Q = -S.diff(H,IA).subs(fixed)

Qexpected = (
    3*v/2
    -2*IS*W/v**3
    +56*v*W*P2/(961*IW)
)

check("canonical normal force",Q-Qexpected)

check(
    "fixed branch IA rate",
    S.diff(H,pA).subs(fixed)
)

K = W/v**4
N = v**4*P2

Qn = (
    S.Rational(3,2)
    -2*K*IS
    +56*K*N/(961*IW)
)

check("normalized normal force",Q-v*Qn)

print("\nSTAGE 3: restriction derivative defect")

# Differentiate before imposing the fixed branch.
#
# The omitted canonical pair contributes:
#
# B_IA H_pA - B_pA H_IA.
#
# On IA=-3/2, pA=0, H_pA=0.

BpA = S.diff(B,pA).subs(fixed)

check(
    "normal derivative of B",
    BpA-4*W*IS/v**2
)

normal_defect = BpA*Q

check(
    "normal derivative defect",
    normal_defect-4*W*IS*Q/v**2
)

print("D = Dstar + 4*W*IS*Q/v**2")
print("on the fixed IA,pA branch.")
print("Thus D=Dstar only when Q=0.")

reduced_pairs = [
    pair for pair in pairs
    if pair != (IA,pA)
]

print("\nSTAGE 4: exact canonical regressions")

def at(expr,point):
    return red(
        expr.subs(point,simultaneous=True)
    )

def bracket_at(f,h,pairset,point):
    result = S.Integer(0)

    for x,p in pairset:
        fx = at(S.diff(f,x),point)
        fp = at(S.diff(f,p),point)
        hx = at(S.diff(h,x),point)
        hp = at(S.diff(h,p),point)

        result += fx*hp-fp*hx

    return red(result)

def make_point(w,rho,z,svalue):

    point = dict(fixed)

    for vec,values in (
        (u,[2,0,0,0]),
        (q,[0,w,0,0]),
        (P,[0,0,rho,0]),
        (p1,[0,0,z,0]),
        (p0,[-1,0,0,0])
    ):
        point.update(
            zip(vec,map(S.sympify,values))
        )

    point.update({
        IS:S.sympify(svalue),
        IW:S.Integer(1),
        pS:S.Rational(1,3),
        pW:-S.Rational(2,5)
    })

    return point

cases = [
    (1,0,1,S.Integer(12)),
    (2,1,2,
     S.Integer(3)+S.Rational(448,961)),
    (3,2,1,S.Integer(2))
]

for index,case in enumerate(cases,1):

    point = make_point(*case)

    check(
        f"case {index} phi1",
        at(phi1,point)
    )

    check(
        f"case {index} phi2",
        at(phi2,point)
    )

    qvalue = at(Q,point)

    full = bracket_at(
        B,H,pairs,point
    )

    reduced = bracket_at(
        Bstar,Hstar,reduced_pairs,point
    )

    defect = at(normal_defect,point)

    check(
        f"case {index} exact defect",
        full-reduced-defect
    )

    if index in (1,2):
        check(
            f"case {index} normal force",
            qvalue
        )
        check(
            f"case {index} reduction",
            full-reduced
        )
    else:
        assert qvalue != 0
        assert defect != 0

    print(f"CASE {index}")
    print("Q =",qvalue)
    print("D =",full)
    print("Dstar =",reduced)
    print("Restriction defect =",defect)

print("\nSTAGE 5: higher derivative warning")

# Equality of D and Dstar on Q=0 does not
# establish equality of unrestricted derivatives.

t = S.symbols("t",real=True)

L = S.Function("L")(t)
Qf = S.Function("Q")(t)
Df = S.Function("Dstar")(t)

full_model = Df+L*Qf

check(
    "first derivative product rule",
    S.diff(full_model,t)
    -S.diff(Df,t)
    -S.diff(L,t)*Qf
    -L*S.diff(Qf,t)
)

print("On Q=0, the first derivative")
print("retains L*Qdot unless Qdot=0.")
print("Additional normal-direction terms")
print("must be audited for canonical derivatives.")

print("\nSTAGE 6: compatibility reconstruction")

k,s = S.symbols("k s",positive=True)
DH,D2,QH,l = S.symbols(
    "DH D2 QH l",real=True
)

Qrate = QH-4*k*s*l
Drate = DH+D2*l

check(
    "division-free elimination",
    4*k*s*Drate+D2*Qrate
    -(4*k*s*DH+D2*QH)
)

lQ = QH/(4*k*s)

check(
    "normal force preservation",
    Qrate.subs(l,lQ)
)

check(
    "remaining preservation residual",
    Drate.subs(l,lQ)
    -(4*k*s*DH+D2*QH)/(4*k*s)
)

check(
    "zero D2 compatibility",
    (4*k*s*DH+D2*QH).subs(D2,0)
    -4*k*s*DH
)

print("No division by D2 required.")
print("Compatibility remains necessary,")
print("not sufficient for existence.")

print("\n===== R29EA SUMMARY =====")
print("CANONICAL RECONSTRUCTION: PASS")
print("FIXED BRANCH REDUCTION: PASS")
print("NORMAL FORCE: PASS")
print("RESTRICTION DERIVATIVE DEFECT: PASS")
print("EXACT CANONICAL REGRESSIONS: PASS")
print("HIGHER DERIVATIVE PRODUCT RULE: PASS")
print("DIVISION-FREE COMPATIBILITY: PASS")
print("FULL CANONICAL COMPATIBILITY: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
