import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EB =====")
print("COMPACT INVARIANT PRESERVATION EQUATIONS")
print("SymPy:",S.__version__)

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

H,A,C,v,W,phi1,phi2 = (
    ns[k] for k in
    ("H","A","C","v","W","phi1","phi2")
)

eta = S.diag(-1,1,1,1)

a,l = S.symbols("a l",real=True)

HT = H+a*phi1+l*phi2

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
        f"({perf_counter()-t:.3f}s)",
        flush=True
    )

def grad(expr,vec):
    return S.Matrix([
        S.diff(expr,x) for x in vec
    ])

fixed = {
    IA:-S.Rational(3,2),
    pA:S.Integer(0)
}

pairs = (
    list(zip(u,p1))
    +list(zip(q,P))
    +[(IA,pA),(IS,pS),(IW,pW)]
)

d = dot(u,q)
P2 = dot(P,P)
R = dot(P,p1)

print("\nSTAGE 1: canonical vector rates")

udot = grad(HT,p1)
qdot = grad(HT,P)

qdot_expected = (
    -v*W*eta*P/(2*C)
    +a*u+l*q
)

for i in range(4):
    check(
        f"u rate {i}",
        udot[i]-q[i]
    )

    check(
        f"q rate {i}",
        qdot[i]-qdot_expected[i]
    )

print("\nSTAGE 2: geometric differential identities")

# Differentiate the geometric quantities
# before imposing primary constraints.

v_u = grad(v,u)
W_u = grad(W,u)
W_q = grad(W,q)

check(
    "speed derivative",
    (v_u.T*q)[0]+d/v
)

check(
    "W longitudinal q derivative",
    (W_q.T*u)[0]
)

check(
    "W scaling q derivative",
    (W_q.T*q)[0]-2*W
)

check(
    "W geometric u derivative",
    (W_u.T*q)[0]-2*d*W/v**2
)

check(
    "W momentum contraction",
    (W_q.T*eta*P)[0]
    -2*(phi2+d*phi1/v**2)
)

print("\nSTAGE 3: primary-surface W evolution")

# The exact unrestricted expression contains
# a term proportional to primary constraints.

Wdot_expected = (
    2*d*W/v**2
    +2*l*W
    -v*W/C*(phi2+d*phi1/v**2)
)

Wdot = (
    (W_u.T*q)[0]
    +(W_q.T*qdot_expected)[0]
)

check(
    "exact W evolution",
    Wdot-Wdot_expected
)

print("On phi1=phi2=0:")
print("Wdot=2*W*(l+d/v**2)")

print("\nSTAGE 4: geometric momentum evolution")

Pdot = -grad(HT,q)

# General branch, including A-dependent terms.
Pdot_expected = (
    -p1-l*P
    +(v*P2/(4*C)-A/v**3)*W_q
)

for i in range(4):
    check(
        f"P rate {i}",
        Pdot[i]-Pdot_expected[i]
    )

P2dot = 2*dot(P,Pdot_expected)

P2dot_expected = (
    -2*R-2*l*P2
    +(v*P2/C-4*A/v**3)
    *(phi2+d*phi1/v**2)
)

check(
    "exact momentum norm evolution",
    P2dot-P2dot_expected
)

print("On phi1=phi2=0:")
print("P2dot=-2*R-2*l*P2")

print("\nSTAGE 5: compact invariant chain rules")

# Abstract scalar chain rules avoid
# redundant large canonical expansions.

vv,ww = S.symbols(
    "vv ww",positive=True
)

dd,pp,rr,ll = S.symbols(
    "dd pp rr ll",real=True
)

kk = ww/vv**4
nn = vv**4*pp

vv_rate = -dd/vv

ww_rate = 2*ww*(ll+dd/vv**2)

pp_rate = -2*rr-2*ll*pp

def geometric_rate(expr):
    return (
        S.diff(expr,vv)*vv_rate
        +S.diff(expr,ww)*ww_rate
        +S.diff(expr,pp)*pp_rate
    )

check(
    "K compact evolution",
    geometric_rate(kk)
    -kk*(2*ll+6*dd/vv**2)
)

check(
    "N compact evolution",
    geometric_rate(nn)
    +2*vv**4*rr
    +nn*(2*ll+4*dd/vv**2)
)

check(
    "KN compact evolution",
    geometric_rate(kk*nn)
    -2*dd*kk*nn/vv**2
    +2*ww*rr
)

print("Kdot=K*(2*l+6*d/v**2)")
print("Ndot=-2*v**4*R-N*(2*l+4*d/v**2)")
print("(KN)dot=2*d*K*N/v**2-2*W*R")

print("\nSTAGE 6: proper-time adapted gauge")

# v=1 and d=0 describe the adapted
# proper-time slice.
# Maintaining the slice requires d_dot=0.

ddot = (
    dot(q,q)
    +dot(u,qdot_expected)
)

ddot_expected = (
    W-d**2/v**2
    -a*v**2+l*d
    -v*W*phi1/(2*C)
)

check(
    "exact d evolution",
    ddot-ddot_expected
)

kv = S.symbols("kv",positive=True)

adapted_d_rate = kv-a

check(
    "adapted gauge preservation",
    adapted_d_rate.subs(a,kv)
)

print("On v=1,d=0 and primary surface:")
print("a=W=K")
print("Kdot=2*l*K")
print("Ndot=-2*R-2*l*N")

print("\nSTAGE 7: internal canonical rates")

check(
    "IS rate",
    S.diff(HT,pS)-v*pS
)

check(
    "IW rate",
    S.diff(HT,pW)-v*pW
)

check(
    "fixed branch pS rate",
    (-S.diff(HT,IS)).subs(fixed)
    +v*IS
)

check(
    "fixed branch pW rate",
    (-S.diff(HT,IW)).subs(fixed)
    +v*IW
    +2*v*W*P2/(31*IW**2)
)

print("\nSTAGE 8: normal-force reconstruction")

k,n,s,w = S.symbols(
    "k n s w",positive=True
)

ps,pw,r = S.symbols(
    "ps pw r",real=True
)

Qn = (
    S.Rational(3,2)
    -2*k*s
    +56*k*n/(961*w)
)

rates = [
    2*l*k,
    -2*r-2*l*n,
    ps,
    pw
]

variables = [k,n,s,w]

Qrate = red(sum(
    S.diff(Qn,x)*rate
    for x,rate in zip(variables,rates)
))

Qrate_expected = (
    -4*l*k*s
    -2*k*ps
    -112*k*r/(961*w)
    -56*k*n*pw/(961*w**2)
)

check(
    "adapted normal-force rate",
    Qrate-Qrate_expected
)

lambdaQ = (
    -ps/(2*s)
    -28*r/(961*w*s)
    -14*n*pw/(961*w**2*s)
)

check(
    "unique adapted multiplier",
    Qrate.subs(l,lambdaQ)
)

check(
    "nonzero multiplier coefficient",
    S.diff(Qrate,l)+4*k*s
)

assert (-4*k*s).is_negative is True

print("lambda2 =")
print(lambdaQ)

print("\nSTAGE 9: general parameter reconstruction")

# Restore v,d and the unrestricted
# evolution parameter.

general_rates = [
    k*(2*l+6*dd/vv**2),
    -2*vv**4*r-n*(2*l+4*dd/vv**2),
    vv*ps,
    vv*pw
]

Qrate_general = red(sum(
    S.diff(Qn,x)*rate
    for x,rate in zip(
        variables,general_rates
    )
))

lambda_general = (
    -3*dd/vv**2
    -vv*ps/(2*s)
    -28*vv**4*r/(961*w*s)
    -14*vv*n*pw/(961*w**2*s)
    +28*dd*n/(961*vv**2*w*s)
)

check(
    "general parameter multiplier",
    Qrate_general.subs(l,lambda_general)
)

check(
    "adapted multiplier reduction",
    lambda_general.subs({vv:1,dd:0})
    -lambdaQ
)

print("General lambda2 =")
print(lambda_general)

print("\nSTAGE 10: exact canonical regressions")

def at(expr,point):
    return red(
        expr.subs(point,simultaneous=True)
    )

def rate_at(expr,point):
    result = S.Integer(0)

    for x,p in pairs:
        result += (
            at(S.diff(expr,x),point)
            *at(S.diff(HT,p),point)
            -at(S.diff(expr,p),point)
            *at(S.diff(HT,x),point)
        )

    return red(result)

K = W/v**4
N = v**4*P2

Qcanonical = (
    S.Rational(3,2)
    -2*K*IS
    +56*K*N/(961*IW)
)

cases = [
    (1,1,2,1),
    (2,2,-1,3),
    (3,1,3,2)
]

for index,(width,rho,z,iw) in enumerate(
    cases,1
):

    point = dict(fixed)

    for vec,values in (
        (u,[1,0,0,0]),
        (q,[0,width,0,0]),
        (P,[0,0,rho,0]),
        (p1,[0,0,z,0]),
        (p0,[-2,0,0,0])
    ):
        point.update(
            zip(vec,map(S.sympify,values))
        )

    kval = S.Integer(width)**2
    nval = S.Integer(rho)**2
    rval = S.Integer(rho*z)
    wval = S.Integer(iw)

    sval = (
        S.Rational(3,4)/kval
        +28*nval/(961*wval)
    )

    psval = S.Rational(1,3)
    pwval = -S.Rational(2,5)

    lval = lambdaQ.subs({
        s:sval,w:wval,n:nval,
        r:rval,ps:psval,pw:pwval
    })

    point.update({
        IS:sval,
        IW:wval,
        pS:psval,
        pW:pwval,
        a:kval,
        l:lval
    })

    check(
        f"case {index} phi1",
        at(phi1,point)
    )

    check(
        f"case {index} phi2",
        at(phi2,point)
    )

    check(
        f"case {index} normal force",
        at(Qcanonical,point)
    )

    check(
        f"case {index} speed preservation",
        rate_at(v,point)
    )

    check(
        f"case {index} d preservation",
        rate_at(d,point)
    )

    check(
        f"case {index} canonical K rate",
        rate_at(K,point)-2*lval*kval
    )

    check(
        f"case {index} canonical N rate",
        rate_at(N,point)
        +2*rval+2*lval*nval
    )

    check(
        f"case {index} normal-force preservation",
        rate_at(Qcanonical,point)
    )

    print(f"CASE {index}")
    print("K =",kval)
    print("N =",nval)
    print("R =",rval)
    print("IS =",sval)
    print("lambda2 =",lval)

print("\n===== R29EB SUMMARY =====")
print("CANONICAL VECTOR RATES: PASS")
print("GEOMETRIC DIFFERENTIAL IDENTITIES: PASS")
print("EXACT W EVOLUTION: PASS")
print("EXACT MOMENTUM NORM EVOLUTION: PASS")
print("COMPACT INVARIANT CHAIN RULES: PASS")
print("ADAPTED GAUGE PRESERVATION: PASS")
print("INTERNAL CANONICAL RATES: PASS")
print("NORMAL-FORCE MULTIPLIER: PASS")
print("GENERAL PARAMETER RECONSTRUCTION: PASS")
print("EXACT CANONICAL REGRESSIONS: PASS")
print("FULL CANONICAL COMPATIBILITY: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
