"""
CP098 R29DP
Consolidated mathematical theorem audit.

General Legendre residual identity.
First-derivative compatibility.
Constraint propagation.
Analytic crossing nonresonance.
Persistent-sector obstruction hierarchy.

Exact algebraic certificates and inherited identities.
No historical action equivalence assumed.
No physical validation claimed.
"""

import sympy as S

from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DP =====")
print("CONSOLIDATED MATHEMATICAL THEOREM AUDIT")
print("SymPy:", S.__version__)


def reduce(expr):
    return S.factor(S.cancel(expr))


def check(label,residual):

    value = reduce(residual)

    if value != 0:
        raise AssertionError(
            f"{label}: {value}"
        )

    print("PASS:",label,flush=True)


def check_matrix(label,matrix):

    for i,value in enumerate(matrix):

        residual = reduce(value)

        if residual != 0:
            raise AssertionError(
                f"{label}, index {i}: {residual}"
            )

    print("PASS:",label,flush=True)


# ---------------------------------------------------
# STAGE 1: general Gram and residual algebra
# ---------------------------------------------------

print("\nSTAGE 1: general Legendre residual")

v,W = S.symbols("v W",positive=True)
C = S.Symbol("C",real=True,nonzero=True)

d = S.Symbol("d",real=True)

G = S.Matrix([
    [-v**2,d],
    [d,W-d**2/v**2]
])

check(
    "general Gram determinant",
    G.det()+v**2*W
)

Ginv = G.inv().applyfunc(reduce)

check_matrix(
    "general Gram inverse",
    G*Ginv-S.eye(2)
)

c1,c2 = S.symbols(
    "phi1 phi2",real=True
)

c = S.Matrix([c1,c2])

P2 = S.Symbol("P2",real=True)

projected_P2 = (
    P2-(c.T*Ginv*c)[0]
)

a,l = S.symbols(
    "lambda1 lambda2",real=True
)

HTgeom = (
    -v*W*P2/(4*C)
    +a*c1+l*c2
)

Leggeom = (
    -v*W*P2/(2*C)
    +a*c1+l*c2
    +v*W*projected_P2/(4*C)
)

R = v*W*(c.T*Ginv*c)[0]/(4*C)

check(
    "general Legendre residual identity",
    HTgeom-Leggeom-R
)

print("LEGENDRE RESIDUAL:")
print(S.factor(R))

primary = {c1:0,c2:0}

check(
    "residual vanishes on primary surface",
    R.subs(primary)
)

for variable in [v,W,C,d,c1,c2]:

    check(
        f"first derivative vanishes: {variable}",
        S.diff(R,variable).subs(primary)
    )

print("RESIDUAL VANISHES TO SECOND ORDER")
print("NO DIVISION BY g")


# ---------------------------------------------------
# STAGE 2: general differential compatibility
# ---------------------------------------------------

print("\nSTAGE 2: differential compatibility")

dc1,dc2 = S.symbols("dc1 dc2")

dv,dW,dC,dd = S.symbols(
    "dv dW dC dd"
)

dR = sum(
    S.diff(R,var)*direction
    for var,direction in [
        (c1,dc1),
        (c2,dc2),
        (v,dv),
        (W,dW),
        (C,dC),
        (d,dd)
    ]
)

check(
    "arbitrary first variation of residual",
    dR.subs(primary)
)

# Differential Legendre identity:
#
# HT = p0.u + p1.q + P.j + pI.vel - L + R
#
# On the primary surface:
# R=0, dR=0, L_j=P, L_vel=pI.
#
# Hence all terms involving dj and dvel cancel.

Pj,pIv,Lj,Lv = S.symbols(
    "Pj pIv Lj Lv"
)

dj,dvel = S.symbols("dj dvel")

velocity_terms = (
    (Pj-Lj)*dj
    +(pIv-Lv)*dvel
)

check(
    "Legendre velocity differential cancellation",
    velocity_terms.subs({
        Lj:Pj,Lv:pIv
    })
)

print("FIRST-DERIVATIVE COMPATIBILITY: PASS")
print("REQUIRES PRIMARY LEGENDRE RELATIONS")


# ---------------------------------------------------
# STAGE 3: exact canonical source reconstruction
# ---------------------------------------------------

print("\nSTAGE 3: canonical source reconstruction")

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

u,q,P,p0,p1 = (
    env[k] for k in
    ("u","q","P","p0","p1")
)

IA,IS,IW,pA,pS,pW = (
    env[k] for k in
    ("IA","IS","IW","pA","pS","pW")
)

H,A,Cc,vc,Wc = (
    env[k] for k in
    ("H","A","C","v","W")
)

gc,Bc = env["g"],env["B"]

phi1,phi2 = env["phi1"],env["phi2"]

z,Omega = env["z"],env["Omega"]

at = env["at"]
point = env["point"]

eta = S.diag(-1,1,1,1)

I = S.Matrix([IA,IS,IW])
pI = S.Matrix([pA,pS,pW])

U = S.Matrix.hstack(u,q)

Gram = U.T*eta*U

j = S.Matrix(S.symbols("j0:4",real=True))
vel = S.Matrix(S.symbols("Idot0:3",real=True))

projection_data = U.T*eta*j

Jperp2 = (
    (j.T*eta*j)[0]
    -(
        projection_data.T
        *Gram.inv()
        *projection_data
    )[0]
)

L = (
    -vc*(1+(I.T*I)[0]/2)
    -A*Wc/vc**3
    -Cc*Jperp2/(vc*Wc)
    +(vel.T*vel)[0]/(2*vc)
)

HT = H+a*phi1+l*phi2

j_inverse = (
    -vc*Wc*eta*P/(2*Cc)
    +a*u+l*q
)

vel_inverse = vc*pI


# ---------------------------------------------------
# STAGE 4: nonadapted exact regression
# ---------------------------------------------------

print("\nSTAGE 4: nonadapted primary-surface regression")

# Nonadapted timelike u and transverse q.
# Nonzero transverse momentum.
# No assumption of secondary constraint satisfaction.

regular_point = dict(point)

for vector,values in [
    (u,[3,1,1,0]),
    (q,[1,2,0,1]),
    (P,[1,0,-3,-1]),
    (p0,[-2,1,0,0]),
    (p1,[0,1,2,0])
]:

    regular_point.update(
        zip(vector,map(S.sympify,values))
    )

regular_point.update({
    IA:S.Integer(0),
    IS:S.Integer(1),
    IW:S.Integer(1),
    pA:S.Rational(1,3),
    pS:-S.Rational(2,5),
    pW:S.Rational(1,7),
    a:S.Rational(2,3),
    l:-S.Rational(3,4)
})


def evaluate(expr,substitutions):

    return reduce(
        expr.subs(
            substitutions,
            simultaneous=True
        )
    )


def reg_at(expr):
    return evaluate(expr,regular_point)


check("nonadapted phi1",reg_at(phi1))
check("nonadapted phi2",reg_at(phi2))

assert reg_at(vc).is_positive
assert reg_at(Wc).is_positive
assert reg_at(Cc).is_nonzero

assert reg_at(gc) != 0

print("NONADAPTED v =",reg_at(vc))
print("NONADAPTED W =",reg_at(Wc))
print("NONADAPTED C =",reg_at(Cc))

jr = j_inverse.applyfunc(reg_at)
vr = vel_inverse.applyfunc(reg_at)

lag_point = dict(regular_point)

lag_point.update(zip(j,jr))
lag_point.update(zip(vel,vr))


def lag_at(expr):
    return evaluate(expr,lag_point)


@lru_cache(None)
def lag_diff(var):

    return lag_at(
        S.diff(L,var)
    )


def lag_gradient(vector):

    return S.Matrix([
        lag_diff(var)
        for var in vector
    ])


print("Checking nonadapted Legendre map",flush=True)

check_matrix(
    "nonadapted geometric momentum",
    lag_gradient(j)-P.applyfunc(reg_at)
)

check_matrix(
    "nonadapted internal momentum",
    lag_gradient(vel)-pI.applyfunc(reg_at)
)

legendre = (
    (p0.T*u)[0]
    +(p1.T*q)[0]
    +(P.T*j)[0]
    +(pI.T*vel)[0]
    -L
)

check(
    "nonadapted reverse Legendre identity",
    reg_at(HT)-lag_at(legendre)
)


# ---------------------------------------------------
# STAGE 5: independent first derivatives
# ---------------------------------------------------

print("\nSTAGE 5: nonadapted derivative correspondence")

@lru_cache(None)
def hd(var):

    return reg_at(
        S.diff(HT,var)
    )


def hgradient(vector):

    return S.Matrix([
        hd(var) for var in vector
    ])


check_matrix(
    "canonical jerk derivative",
    hgradient(P)-jr
)

check_matrix(
    "canonical internal velocity derivative",
    hgradient(pI)-vr
)

print("Computing nonadapted L_u",flush=True)

check_matrix(
    "worldline u derivative correspondence",
    hgradient(u)
    -p0.applyfunc(reg_at)
    +lag_gradient(u)
)

print("Computing nonadapted L_q",flush=True)

check_matrix(
    "worldline q derivative correspondence",
    hgradient(q)
    -p1.applyfunc(reg_at)
    +lag_gradient(q)
)

print("Computing nonadapted L_I",flush=True)

check_matrix(
    "internal derivative correspondence",
    hgradient(I)+lag_gradient(I)
)

print("NONADAPTED FIRST DERIVATIVES: PASS")


# ---------------------------------------------------
# STAGE 6: off-primary residual regression
# ---------------------------------------------------

print("\nSTAGE 6: off-primary residual")

off_point = dict(regular_point)

off_point.update(
    zip(P,map(S.sympify,[1,2,-1,1]))
)


def off_at(expr):
    return evaluate(expr,off_point)


jo = j_inverse.applyfunc(off_at)
vo = vel_inverse.applyfunc(off_at)

off_lag = dict(off_point)

off_lag.update(zip(j,jo))
off_lag.update(zip(vel,vo))

co = (U.T*P).applyfunc(off_at)

Go = Gram.applyfunc(off_at)

expected_R = reduce(
    off_at(vc*Wc/(4*Cc))
    *(co.T*Go.inv()*co)[0]
)

actual_R = reduce(
    off_at(HT)
    -evaluate(legendre,off_lag)
)

check(
    "off-primary quadratic residual",
    actual_R-expected_R
)

assert expected_R != 0

print("OFF-PRIMARY CONSTRAINT VECTOR:",co.T)
print("EXACT NONZERO RESIDUAL:",actual_R)

print("OFF-PRIMARY IDENTITY: PASS")


# ---------------------------------------------------
# STAGE 7: crossing compatibility
# ---------------------------------------------------

print("\nSTAGE 7: transverse crossing compatibility")

g,B,V,D = S.symbols(
    "g B V D",real=True
)

ldot = S.Symbol("ldot",real=True)

E = (
    g*ldot+D+2*V*l
    +g*l**2-3*a*g
)

V0 = S.Symbol("V0",real=True,nonzero=True)
D0 = S.Symbol("D0",real=True)

l0 = -D0/(2*V0)

check(
    "general transverse multiplier",
    E.subs({
        g:0,V:V0,D:D0,l:l0
    })
)

check(
    "exact witness multiplier",
    l0.subs({
        V0:1,D0:S.Rational(73,16)
    })+S.Rational(73,32)
)

x = S.Symbol("x",real=True)

RHS = -(
    D+2*V*l+x*l**2-3*a*x
)/(V+2*x*l)

check(
    "universal multiplier eigenvalue",
    S.diff(RHS,l).subs({
        x:0,V:V0,D:D0,l:l0
    })+2
)

print("CROSSING MULTIPLIER:",l0)
print("UNIVERSAL EIGENVALUE: -2")


# ---------------------------------------------------
# STAGE 8: nonresonance and propagation
# ---------------------------------------------------

print("\nSTAGE 8: analytic crossing theorem certificates")

k = S.Symbol(
    "k",integer=True,positive=True
)

for n in [30,31]:

    row = S.Matrix(
        1,n,
        S.symbols(f"j{n}_0:{n}")
    )

    J = S.zeros(n+1)

    J[n,:n] = row
    J[n,n] = -2

    mu = S.Symbol("mu")

    check(
        f"characteristic polynomial dimension {n+1}",
        J.charpoly(mu).as_expr()
        -mu**n*(mu+2)
    )

    certificate = k**n*(k+2)

    assert certificate.is_positive

    print(
        f"DIMENSION {n+1}:",
        certificate
    )

p1s,p2s,chi,psi,Hs,r = S.symbols(
    "phi1 phi2 chi psi H r"
)

constraints = S.Matrix([
    p1s,p2s,chi,psi,Hs,r
])

M = S.Matrix([
    [-l,1,-1,0,0,0],
    [a,0,0,-1,0,0],
    [-a,0,0,2,-1,0],
    [0,-a,a,l,0,1],
    [0,-a,a,l,0,0],
    [0,0,0,a,-a,l]
])

rates = S.Matrix([
    p2s-chi-l*p1s,
    -psi+a*p1s,
    2*psi-Hs-a*p1s,
    r+a*(chi-p2s)+l*psi,
    a*(chi-p2s)+l*psi,
    l*r+a*(psi-Hs)
])

check_matrix(
    "general homogeneous propagation",
    rates-M*constraints
)

check_matrix(
    "zero constraint solution",
    rates.subs({
        value:0
        for value in constraints
    })
)

print("POSITIVE-INTEGER RESONANCES: NONE")
print("CONSTRAINT PROPAGATION: HOMOGENEOUS")
print("EXISTENCE THEOREM: EXTERNAL ANALYTIC RESULT")


# ---------------------------------------------------
# STAGE 9: higher-order and persistent sectors
# ---------------------------------------------------

print("\nSTAGE 9: degenerate compatibility hierarchy")

VH,DH,D2 = S.symbols(
    "VH DH D2",real=True
)

V1,V2,D1 = S.symbols(
    "V1 V2 D1",real=True
)

dgeom = S.Symbol("dgeom",real=True)

# Inherited strong identities from R29DO.

reductions = {
    V1:-5*g,
    V2:2*V+5*dgeom*g/v**2,
    D1:-6*V
}

poly = (
    2*V2*l**2
    +(D2+2*VH+2*a*V1)*l
    +DH+a*D1
)

reduced_poly = (
    poly.subs(reductions)
    .subs({g:0,V:0})
)

check(
    "higher-order linear compatibility",
    reduced_poly-DH-(D2+2*VH)*l
)

persistent = reduced_poly.subs(VH,0)

check(
    "persistent compatibility",
    persistent-DH-D2*l
)

print("HIGHER-ORDER NECESSITY:",reduced_poly)
print("PERSISTENT NECESSITY:",persistent)
print("ADDITIONAL PERSISTENT NECESSITY: VH=0")

print("PERSISTENT EXISTENCE: NOT ESTABLISHED")


# ---------------------------------------------------
# STAGE 10: constraint rank theorem
# ---------------------------------------------------

print("\nSTAGE 10: constraint rank theorem")

Delta = S.Matrix([
    [0,0,0,0,0],
    [0,0,0,-g,0],
    [0,0,0,2*g,0],
    [0,g,-2*g,0,B],
    [0,0,0,-B,0]
])

e = S.Matrix([0,0,0,1,0])
w = S.Matrix([0,g,-2*g,0,B])

check_matrix(
    "rank-two decomposition",
    Delta-e*w.T+w*e.T
)

check(
    "regular rank lower bound",
    Delta.extract([1,3],[1,3]).det()-g**2
)

check(
    "nonzero B rank lower bound",
    Delta.extract([3,4],[3,4]).det()-B**2
)

check_matrix(
    "degenerate rank-zero certificate",
    Delta.subs({g:0,B:0})
)

print("REGULAR POISSON RANK: 2")
print("CONSISTENT DEGENERATE POISSON RANK: 0")
print("SINGULAR GAUGE COUNT: NOT INFERRED")


print("\n===== R29DP SUMMARY =====")
print("GENERAL LEGENDRE RESIDUAL: PASS")
print("GENERAL FIRST VARIATION: PASS")
print("NONADAPTED LEGENDRE REGRESSION: PASS")
print("NONADAPTED DERIVATIVE REGRESSION: PASS")
print("OFF-PRIMARY RESIDUAL REGRESSION: PASS")
print("TRANSVERSE MULTIPLIER CERTIFICATE: PASS")
print("ANALYTIC NONRESONANCE CERTIFICATES: PASS")
print("GENERAL CONSTRAINT PROPAGATION: PASS")
print("HIGHER-ORDER LINEAR COMPATIBILITY: PASS")
print("PERSISTENT NECESSARY CONDITIONS: PASS")
print("CONSTRAINT RANK CERTIFICATES: PASS")
print("VARIATIONAL CORRESPONDENCE: CONDITIONAL ON LEGENDRE DOMAIN")
print("TRANSVERSE EXISTENCE: EXTERNAL THEOREM APPLICATION")
print("HIGHER-ORDER EXISTENCE: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("HISTORICAL ACTION EQUIVALENCE: OPEN")
print("PHYSICAL GAUGE EQUIVALENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

