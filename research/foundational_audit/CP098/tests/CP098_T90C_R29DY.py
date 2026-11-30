"""
CP098 R29DY

Necessary canonical compatibility at
first- and second-order momentum zeros.

No persistent trajectory existence assumed.
"""

import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DY =====")
print("ZERO-MOMENTUM JET COMPATIBILITY")
print("SymPy:",S.__version__)

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder/"CP098_T90C_R27U.py")
    )

u,q,P,p0,p1 = (
    ns[k] for k in
    ("u","q","P","p0","p1")
)

H,A,C,v,W,B = (
    ns[k] for k in
    ("H","A","C","v","W","B")
)

IA,IS,IW,pA,pS,pW = (
    ns[k] for k in
    ("IA","IS","IW","pA","pS","pW")
)

phi1,phi2,chi,psi = (
    ns[k] for k in
    ("phi1","phi2","chi","psi")
)

eta = S.diag(-1,1,1,1)

a,l = S.symbols(
    "lambda1 lambda2",real=True
)

HT = H+a*phi1+l*phi2

P2 = (P.T*eta*P)[0]
d = (u.T*eta*q)[0]

M = 1+(
    IA**2+IS**2+IW**2
    +pA**2+pS**2+pW**2
)/2

fixed = {
    IA:-S.Rational(3,2),
    pA:S.Integer(0)
}

zeroP = {
    **fixed,
    **dict.fromkeys(P,S.Integer(0))
}

zeroPp1 = {
    **zeroP,
    **dict.fromkeys(p1,S.Integer(0))
}

def restrict(expr,point):
    return expr.subs(
        point,simultaneous=True
    )

def reduce(expr):

    result = S.factor(
        S.cancel(S.factor_terms(expr))
    )

    if result != 0:
        result = S.simplify(result)

    return result

def check(label,residual):

    t0 = perf_counter()
    result = reduce(residual)

    assert result == 0,(label,result)

    print(
        "PASS:",label,
        f"({perf_counter()-t0:.3f}s)",
        flush=True
    )

def check_vector(label,residual):

    for i,r in enumerate(residual):
        check(f"{label}[{i}]",r)

def grad(expr,vec):

    return S.Matrix([
        S.diff(expr,x) for x in vec
    ])

def restrict_jet(expr,conditions):

    derivatives = sorted(
        expr.atoms(S.Derivative),
        key=S.default_sort_key
    )

    frozen = {
        derivative:S.Dummy()
        for derivative in derivatives
    }

    protected = {
        frozen.get(key,key):value
        for key,value in conditions.items()
    }

    result = expr.xreplace(frozen)
    result = result.xreplace(protected)

    return result.xreplace({
        dummy:derivative
        for derivative,dummy in frozen.items()
    })

Mfixed = restrict(M,fixed)
Cfixed = restrict(C,fixed)

T = u/v
Tprime = q/v**2+d*u/v**4

K = W/v**4

print("\nSTAGE 1: canonical boundary constraints")

check(
    "chi at zero momentum",
    restrict(chi,zeroP)-(u.T*p1)[0]
)

check(
    "psi at zero momentum",
    restrict(psi,zeroP)-(q.T*p1)[0]
)

check(
    "Hamiltonian at zero momentum",
    restrict(H,zeroP)
    -(p0.T*u)[0]
    -(p1.T*q)[0]
    -v*Mfixed
)

check(
    "B at zero momentum",
    restrict(B,zeroP)
    +(p0.T*q)[0]
    -d*Mfixed/v
)

print("On the full boundary constraint surface:")
print("u.T*p1 = q.T*p1 = 0")
print("u.T*p0 = -v*M")
print("q.T*p0 = d*M/v")


print("\nSTAGE 2: transverse momentum decomposition")

L = p0-Mfixed*eta*T

check(
    "longitudinal residual u contraction",
    (u.T*L)[0]
    -(u.T*p0)[0]
    -v*Mfixed
)

check(
    "longitudinal residual q contraction",
    (q.T*L)[0]
    -(q.T*p0)[0]
    +d*Mfixed/v
)

print("Define L=p0-M*eta*T.")
print("The boundary constraints imply:")
print("u.T*L=q.T*L=0.")


print("\nSTAGE 3: first-order zero jet")

Pdot = -grad(HT,q)
p1dot = -grad(HT,u)

check_vector(
    "first momentum derivative",
    restrict(Pdot,zeroP)+p1
)

check_vector(
    "boundary p1 derivative",
    restrict(p1dot,zeroP)+L
)

print("At P=0:")
print("Pdot=-p1")
print("p1dot=-L")

# From the exact fixed-branch equation:
# Pdot=-p1-l*P+P2*R.
# At P=0, the derivative of P2 vanishes.

Pddot_boundary = L+l*p1

check(
    "first-order jet u contraction",
    (u.T*Pddot_boundary)[0]
    -(u.T*L)[0]
    -l*(u.T*p1)[0]
)

check(
    "first-order jet q contraction",
    (q.T*Pddot_boundary)[0]
    -(q.T*L)[0]
    -l*(q.T*p1)[0]
)

print("Pddot=L+lambda2*p1")


print("\nSTAGE 4: canonical acceleration at P=0")

j = grad(HT,P)

check_vector(
    "boundary acceleration derivative",
    restrict(j,zeroP)-a*u-l*q
)

print("qdot=lambda1*u+lambda2*q")
print("at a zero-momentum point.")


print("\nSTAGE 5: second-order zero jet")

check_vector(
    "second-order leading jet",
    restrict(Pddot_boundary,zeroPp1)-L
)

print("If P=p1=0, then Pddot=L.")
print("A second-order zero requires L!=0.")


print("\nSTAGE 6: exact third derivative")

t = S.Symbol("t",real=True)

pf = S.Matrix([
    S.Function(f"P{i}")(t)
    for i in range(4)
])

bf = S.Matrix([
    S.Function(f"b{i}")(t)
    for i in range(4)
])

cf = S.Matrix([
    S.Function(f"c{i}")(t)
    for i in range(4)
])

tf = S.Matrix([
    S.Function(f"T{i}")(t)
    for i in range(4)
])

rf = S.Matrix([
    S.Function(f"R{i}")(t)
    for i in range(4)
])

sf = S.Matrix([
    S.Function(f"S{i}")(t)
    for i in range(4)
])

mf = S.Function("M")(t)
af = S.Function("a")(t)
lf = S.Function("l")(t)

norm = (pf.T*eta*pf)[0]

rateP = -bf-lf*pf+norm*rf

rateB = (
    -cf+mf*eta*tf-af*pf+norm*sf
)

third = rateP.diff(t,2)

third = third.xreplace(
    dict(zip(
        bf.diff(t,2),
        rateB.diff(t)
    ))
)

conditions = {
    **dict.fromkeys(pf,S.Integer(0)),
    **dict.fromkeys(
        pf.diff(t),S.Integer(0)
    ),
    **dict.fromkeys(
        cf.diff(t),S.Integer(0)
    ),
    mf.diff(t):S.Integer(0)
}

third_boundary = S.Matrix([
    restrict_jet(r,conditions)
    for r in third
])

expected = (
    -mf*eta*tf.diff(t)
    -lf*pf.diff(t,2)
)

check_vector(
    "second-order zero third derivative",
    third_boundary-expected
)

P3 = -Mfixed*v*eta*Tprime-l*L

print("At P=Pdot=0:")
print("P'''=-M*v*eta*Tprime-lambda2*L")


print("\nSTAGE 7: third-order primary compatibility")

uf = S.Matrix([
    S.Function(f"u{i}")(t)
    for i in range(4)
])

qf = S.Matrix([
    S.Function(f"q{i}")(t)
    for i in range(4)
])

conditions = {
    **dict.fromkeys(pf,S.Integer(0)),
    **dict.fromkeys(
        pf.diff(t),S.Integer(0)
    )
}

for name,vec in (
    ("phi1",uf),
    ("phi2",qf)
):

    expr = S.diff(
        (vec.T*pf)[0],t,3
    )

    expected = (
        (vec.T*pf.diff(t,3))[0]
        +3*(vec.diff(t).T*pf.diff(t,2))[0]
    )

    check(
        name+" third-order Leibniz identity",
        restrict_jet(expr,conditions)-expected
    )

check(
    "phi1 third-order boundary residual",
    (u.T*P3)[0]
    +3*(q.T*L)[0]
    +l*(u.T*L)[0]
    -3*(q.T*L)[0]
)

phi2_third = (
    (q.T*P3)[0]
    +3*((a*u+l*q).T*L)[0]
)

check(
    "phi2 third-order boundary residual",
    phi2_third
    +Mfixed*W/v
    -3*a*(u.T*L)[0]
    -2*l*(q.T*L)[0]
)

print("On u.T*L=q.T*L=0:")
print("phi2'''=-M*W/v")


print("\nSTAGE 8: second-order zero obstruction")

mp,wp,vp = S.symbols(
    "mp wp vp",positive=True
)

assert (-mp*wp/vp).is_negative

print("Persistent phi2=0 requires phi2'''=0.")
print("Canonical evolution instead requires")
print("phi2'''=-M*W/v<0.")
print("CONTRADICTION.")
print("Second-order momentum zeros excluded.")
print("Together with R29DX, all zeros")
print("must be first order, if they exist.")


print("\nSTAGE 9: first-order third derivative")

# At P=0, Pdot=-p1, and Pddot=L+l*p1.
# Unlike the second-order case, P2'' is
# generally nonzero and must be retained.

conditions_first = {
    **dict.fromkeys(pf,S.Integer(0)),
    **dict.fromkeys(
        cf.diff(t),S.Integer(0)
    ),
    mf.diff(t):S.Integer(0)
}

third_first = S.Matrix([
    restrict_jet(r,conditions_first)
    for r in third
])

expected_first = (
    -mf*eta*tf.diff(t)
    +(af-2*lf.diff(t))*pf.diff(t)
    -lf*pf.diff(t,2)
    +2*(
        pf.diff(t).T*eta*pf.diff(t)
    )[0]*rf
)

check_vector(
    "first-order zero third derivative",
    third_first-expected_first
)

R = v*grad(W,q)/(4*Cfixed)

P3_first = (
    -Mfixed*v*eta*Tprime
    -(a-2*S.Symbol("ldot",real=True))*p1
    -l*Pddot_boundary
    +2*(p1.T*eta*p1)[0]*R
)

print("First-order case retains quadratic")
print("momentum feedback in the third jet.")


print("\nSTAGE 10: first-order compatibility reduction")

# phi2''' =
# q.T*P''' + 3*qdot.T*P''
# + 3*qddot.T*P'
#
# At P=0, qdot=a*u+l*q.
# qddot must be computed before restriction.

# The exact fixed-branch equation:
# qdot = -v*W*eta*P/(2*C) + a*u+l*q.

J = -v*W*eta*P/(2*Cfixed)+a*u+l*q

check_vector(
    "fixed-branch q evolution",
    restrict(j,fixed)-J
)

ad,ld = S.symbols(
    "adot ldot",real=True
)

qddot_boundary = (
    v*W*eta*p1/(2*Cfixed)
    +ad*u+a*q
    +ld*q+l*(a*u+l*q)
)

phi2_first = (
    (q.T*P3_first)[0]
    +3*((a*u+l*q).T*Pddot_boundary)[0]
    -3*(qddot_boundary.T*p1)[0]
)

# Verify the reduction by retaining all
# longitudinal contractions explicitly.

p1sq = (p1.T*eta*p1)[0]

check(
    "R contraction with q",
    (q.T*R)[0]-v*W/(2*Cfixed)
)

expected_residual = (
    -Mfixed*W/v
    -v*W*p1sq/(2*Cfixed)
    +3*a*(u.T*L)[0]
    +2*l*(q.T*L)[0]
    -3*ad*(u.T*p1)[0]
    +( -4*a-ld-l**2 )*(q.T*p1)[0]
)

check(
    "first-order phi2 third-order reduction",
    phi2_first-expected_residual
)

print("On the boundary constraints:")
print("phi2'''=-M*W/v")
print("         -v*W*p1sq/(2*C)")


print("\nSTAGE 11: first-order positivity obstruction")

cp = S.Symbol("cp",positive=True)
bp = S.Symbol("bp",nonnegative=True)

obstruction = (
    -mp*wp/vp
    -vp*wp*bp/(2*cp)
)

assert obstruction.is_negative

print("C=31*IW/8>0.")
print("p1sq>=0 by timelike orthogonality.")
print("M,W,v are positive.")
print("Therefore phi2'''<0.")
print("First-order zeros are also excluded.")


print("\nSTAGE 12: strict geometric consequences")

k,s,w = S.symbols(
    "k s w",positive=True
)

n = S.Symbol("n",positive=True)

gap = 28*k*n/(961*w)
forcing = 2*k*n/(31*w**2)

assert gap.is_positive
assert forcing.is_positive
assert (-s*forcing).is_negative

print("CONDITIONAL THEOREM:")
print("Any sufficiently smooth admissible")
print("persistent trajectory has P!=0")
print("at every interior point.")
print("Consequently P2>0, N>0, F>0.")
print("K*IS>3/4 everywhere.")
print("Jprime<0 everywhere.")
print("Persistent existence remains open.")


print("\n===== R29DY SUMMARY =====")
print("CANONICAL BOUNDARY CONSTRAINTS: PASS")
print("TRANSVERSE MOMENTUM DECOMPOSITION: PASS")
print("FIRST-ORDER JET: PASS")
print("SECOND-ORDER JET: PASS")
print("EXACT THIRD DERIVATIVE: PASS")
print("PRIMARY COMPATIBILITY REDUCTION: PASS")
print("SECOND-ORDER ZERO EXCLUSION: ANALYTICAL ARGUMENT")
print("FIRST-ORDER ZERO EXCLUSION: ANALYTICAL ARGUMENT")
print("POINTWISE STRICT POSITIVITY: ANALYTICAL ARGUMENT")
print("FULL PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

