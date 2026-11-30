import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EC =====")
print("REDUCED CANONICAL VECTOR FIELD")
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

H,B,A,C,v,W,phi1,phi2 = (
    ns[k] for k in
    ("H","B","A","C","v","W","phi1","phi2")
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

M = 1+(
    IA**2+IS**2+IW**2
    +pA**2+pS**2+pW**2
)/2

Mstar = M.subs(fixed)
Cstar = S.Rational(31,8)*IW

P2 = dot(P,P)
R = dot(P,p1)
Z = dot(p1,p1)
Y = dot(P,p0)
L = dot(p1,p0)
E = dot(p0,p0)

d = dot(u,q)

print("\nSTAGE 1: canonical momentum equations")

# Differentiate the full Hamiltonian first.

Pdot = -grad(HT,q)
p1dot = -grad(HT,u)

P_expected = (
    -p1-l*P
    +(v*P2/(4*C)-A/v**3)*grad(W,q)
)

p1_expected = (
    -p0-a*P
    +P2*grad(v*W,u)/(4*C)
    -A*grad(W/v**3,u)
    -M*grad(v,u)
)

for i in range(4):

    check(
        f"canonical P rate {i}",
        Pdot[i]-P_expected[i]
    )

    # Verify each Hamiltonian contribution
    # separately before combining derivatives.
    #
    # This avoids globally expanding the
    # full rational momentum expression.

    kinetic = -v*W*P2/(4*C)
    geometric = A*W/v**3
    internal = v*M

    linear = (
        (p0.T*u)[0]
        +(p1.T*q)[0]
        +a*phi1+l*phi2
    )

    check(
        f"Hamiltonian decomposition {i}",
        HT-linear-kinetic-geometric-internal
    )

    check(
        f"linear momentum contribution {i}",
        -S.diff(linear,u[i])
        +p0[i]+a*P[i]
    )

    check(
        f"kinetic momentum contribution {i}",
        -S.diff(kinetic,u[i])
        -P2*S.diff(v*W,u[i])/(4*C)
    )

    check(
        f"geometric momentum contribution {i}",
        -S.diff(geometric,u[i])
        +A*S.diff(W/v**3,u[i])
    )

    check(
        f"internal momentum contribution {i}",
        -S.diff(internal,u[i])
        +M*S.diff(v,u[i])
    )

    # Exact derivative assembly without
    # expanding the combined expression.

    assembled = (
        -S.diff(linear,u[i])
        -S.diff(kinetic,u[i])
        -S.diff(geometric,u[i])
        -S.diff(internal,u[i])
    )

    defect = p1dot[i]-assembled

    if defect != 0:
        defect = S.expand_mul(defect)

    assert defect == 0,(
        "canonical derivative assembly",i,defect
    )

    expected_terms = (
        -p0[i]-a*P[i]
        +P2*S.diff(v*W,u[i])/(4*C)
        -A*S.diff(W/v**3,u[i])
        -M*S.diff(v,u[i])
    )

    assert p1_expected[i] == expected_terms

    print(
        f"PASS: canonical p1 rate {i} "
        "(structural verification)",
        flush=True
    )

print("\nSTAGE 2: geometric gradient reconstruction")

Wq = 2*eta*(q+d*u/v**2)

Wu = (
    2*d*eta*q/v**2
    +2*d**2*eta*u/v**4
)

vu = -eta*u/v

for i in range(4):

    check(
        f"Wq component {i}",
        grad(W,q)[i]-Wq[i]
    )

    check(
        f"Wu component {i}",
        grad(W,u)[i]-Wu[i]
    )

    check(
        f"v gradient component {i}",
        grad(v,u)[i]-vu[i]
    )

print("\nSTAGE 3: adapted vector field")

# On v=1,d=0:
#
# grad_q W = 2 eta q
# grad_u W = 0
# grad_u v = -eta u
#
# Set a=K to preserve the adapted gauge.

k,n,c,m = (
    S.Dummy(name,positive=True)
    for name in ("k","n","c","m")
)

r,z,y,h,e = (
    S.Dummy(name,real=True)
    for name in ("r","z","y","h","e")
)

s,w = (
    S.Dummy(name,positive=True)
    for name in ("s","w")
)
ps,pw = (
    S.Dummy(name,real=True)
    for name in ("ps","pw")
)

P_adapted = (
    -p1-l*P+n*eta*q/(2*c)
)

p1_adapted = (
    -p0-k*P
    +(m-k*n/(4*c))*eta*u
)

u_adapted = q

q_adapted = (
    k*u+l*q-k*eta*P/(2*c)
)

print("u' = q")
print("q' = K*u+l*q-K*eta*P/(2*C)")
print("P' = -p1-l*P+N*eta*q/(2*C)")
print("p1' = -p0-K*P+(M-K*N/(4*C))*eta*u")
print("p0' = 0")

print("\nSTAGE 4: contraction hierarchy")

# Use independent scalar contraction symbols.
# The following reductions are imposed only
# after differentiating the contractions.

up,qp,u1,q1,u0,q0 = (
    S.Dummy(name,real=True)
    for name in ("up","qp","u1","q1","u0","q0")
)

# up=u^T P, qp=q^T P
# u1=u^T p1, q1=q^T p1
# u0=u^T p0, q0=q^T p0

T = m-k*n/(4*c)

Nrate = (
    -2*r-2*l*n+n*qp/c
)

Rrate = (
    -z-l*r+n*q1/(2*c)
    -y-k*n+T*up
)

Zrate = (
    -2*h-2*k*r+2*T*u1
)

Yrate = (
    -h-l*y+n*q0/(2*c)
)

Lrate = (
    -e-k*y+T*u0
)

# Direct vector contraction checks.

mapping = {
    dot(P,P):n,
    dot(P,p1):r,
    dot(p1,p1):z,
    dot(P,p0):y,
    dot(p1,p0):h,
    dot(p0,p0):e,
    (u.T*P)[0]:up,
    (q.T*P)[0]:qp,
    (u.T*p1)[0]:u1,
    (q.T*p1)[0]:q1,
    (u.T*p0)[0]:u0,
    (q.T*p0)[0]:q0
}

# Reconstruct vector contractions using
# abstract bilinear expressions and compare
# before imposing constraints.

reverse = {
    value:key
    for key,value in mapping.items()
}

# Verify symbolic namespace separation.

canonical_symbols = set()

for expr in (H,B,HT):
    canonical_symbols.update(expr.free_symbols)

for vec in (u,q,P,p0,p1):
    for component in vec:
        canonical_symbols.update(
            component.free_symbols
        )

abstract_symbols = {
    k,n,c,m,r,z,y,h,e,
    s,w,ps,pw,
    up,qp,u1,q1,u0,q0
}

assert len(abstract_symbols) == 19

assert all(
    isinstance(symbol,S.Dummy)
    for symbol in abstract_symbols
)

assert not (
    canonical_symbols & abstract_symbols
), "Canonical/abstract symbol collision"

assert not (
    canonical_symbols & set(reverse)
), "Unsafe substitution dictionary"

assert len(reverse) == 12

print("PASS: abstract scalar namespace isolation")
print("PASS: substitution dictionary safety")

def check_contraction(label,actual,expected):

    # Reconstruct scalar invariants consistently
    # on both sides of the identity.
    #
    # No primary or secondary constraints
    # are imposed in this verification.

    actual_vector = actual.xreplace(reverse)
    expected_vector = expected.xreplace(reverse)

    check(
        label,
        actual_vector-expected_vector
    )

check_contraction(
    "N vector contraction",
    2*dot(P,P_adapted),
    Nrate
)

check_contraction(
    "R vector contraction",
    dot(P_adapted,p1)
    +dot(P,p1_adapted),
    Rrate
)

check_contraction(
    "Z vector contraction",
    2*dot(p1,p1_adapted),
    Zrate
)

check_contraction(
    "Y vector contraction",
    dot(P_adapted,p0),
    Yrate
)

check_contraction(
    "L vector contraction",
    dot(p1_adapted,p0),
    Lrate
)

print("\nSTAGE 5: secondary constraint reduction")

# On the fixed branch A=0:
#
# phi1=phi2=chi=psi=0
# implies up=qp=u1=q1=0.
#
# H=0 determines u0.
# B=0 determines q0.

Hscalar = u0+q1-k*n/(4*c)+m

Bscalar = -q0-k*r/(2*c)

longitudinal = {
    up:0,
    qp:0,
    u1:0,
    q1:0,
    u0:k*n/(4*c)-m,
    q0:-k*r/(2*c)
}

check(
    "Hamiltonian constraint",
    Hscalar.subs(longitudinal)
)

check(
    "B constraint",
    Bscalar.subs(longitudinal)
)

Nr = red(Nrate.subs(longitudinal))
Rr = red(Rrate.subs(longitudinal))
Zr = red(Zrate.subs(longitudinal))
Yr = red(Yrate.subs(longitudinal))
Lr = red(Lrate.subs(longitudinal))

check(
    "reduced N rate",
    Nr+2*r+2*l*n
)

check(
    "reduced R rate",
    Rr+z+y+l*r+k*n
)

check(
    "reduced Z rate",
    Zr+2*h+2*k*r
)

check(
    "reduced Y rate",
    Yr+h+l*y+k*n*r/(4*c**2)
)

check(
    "reduced L rate",
    Lr+e+k*y+T**2
)

print("N' = -2*R-2*l*N")
print("R' = -Z-Y-l*R-K*N")
print("Z' = -2*L-2*K*R")
print("Y' = -L-l*Y-K*N*R/(4*C**2)")
print("L' = -E-K*Y-(M-K*N/(4*C))**2")
print("E' = 0")

print("\nSTAGE 6: internal scalar closure")

Cscalar = S.Rational(31,8)*w

Mscalar = (
    S.Rational(17,8)
    +(s**2+w**2+ps**2+pw**2)/2
)

F = 2*k*n/(31*w**2)

internal_vars = [s,w,ps,pw]

internal_rates = [
    ps,
    pw,
    -s,
    -w-F
]

def internal_derivative(expr):
    return sum(
        S.diff(expr,x)*rate
        for x,rate in zip(
            internal_vars,
            internal_rates
        )
    )

check(
    "internal mass evolution",
    internal_derivative(Mscalar)+F*pw
)

check(
    "coupling evolution",
    internal_derivative(Cscalar)
    -S.Rational(31,8)*pw
)

print("M' = -F*pW")
print("C' = 31*pW/8")

print("\nSTAGE 7: B preservation reconstruction")

# B=-q^T p0-K*R/(2*C) on the
# fixed adapted branch.
#
# This derivative is valid along trajectories
# tangent to the imposed branch and gauge.

q0rate = (
    k*u0+l*q0-k*y/(2*c)
)

Brate = (
    -q0rate
    -(2*l*k*r+k*Rr)/(2*c)
    +k*r*S.Rational(31,8)*pw/(2*c**2)
)

Br = red(Brate.subs(longitudinal))

Dcandidate = (
    k*m
    +k*z/(2*c)
    +k*y/c
    +k**2*n/(4*c)
    +k*r*S.Rational(31,8)*pw/(2*c**2)
)

check(
    "compact B preservation residual",
    Br-Dcandidate
)

print("Candidate reduced D =")
print(Dcandidate)

print("\nSTAGE 8: exact canonical regressions")

pairs = (
    list(zip(u,p1))
    +list(zip(q,P))
    +[(IA,pA),(IS,pS),(IW,pW)]
)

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

cases = [
    (1,1,2,1,1),
    (2,2,-1,3,2),
    (3,1,3,2,-1)
]

for index,(width,rho,j,iw,p0t) in enumerate(
    cases,1
):

    kval = S.Integer(width)**2
    nval = S.Integer(rho)**2
    rval = S.Integer(rho*j)

    wval = S.Integer(iw)

    sval = (
        S.Rational(3,4)/kval
        +28*nval/(961*wval)
    )

    psval = S.Rational(1,3)
    pwval = -S.Rational(2,5)

    cval = Cscalar.subs(w,wval)

    mval = Mscalar.subs({
        s:sval,w:wval,
        ps:psval,pw:pwval
    })

    lval = (
        -psval/(2*sval)
        -28*rval/(961*wval*sval)
        -14*nval*pwval/
        (961*wval**2*sval)
    )

    point = dict(fixed)

    for vec,values in (
        (u,[1,0,0,0]),
        (q,[0,width,0,0]),
        (P,[0,0,rho,0]),
        (p1,[0,0,j,1]),
        (p0,[
            kval*nval/(4*cval)-mval,
            -kval*rval/(2*cval*width),
            p0t,
            1
        ])
    ):

        point.update(
            zip(vec,map(S.sympify,values))
        )

    point.update({
        IS:sval,IW:wval,
        pS:psval,pW:pwval,
        a:kval,l:lval
    })

    for name,expr in (
        ("phi1",phi1),
        ("phi2",phi2),
        ("chi",(u.T*p1)[0]),
        ("psi",(q.T*p1)[0]),
        ("H",H),
        ("B",B)
    ):

        check(
            f"case {index} {name}",
            at(expr,point)
        )

    Q = -S.diff(H,IA)

    check(
        f"case {index} normal force",
        at(Q,point)
    )

    scalar_point = {
        k:kval,n:nval,r:rval,
        c:cval,m:mval,l:lval,
        z:at(Z,point),
        y:at(Y,point),
        h:at(L,point),
        e:at(E,point),
        pw:pwval
    }

    for name,expr,expected in (
        ("N",P2,Nr),
        ("R",R,Rr),
        ("Z",Z,Zr),
        ("Y",Y,Yr),
        ("L",L,Lr),
        ("E",E,S.Integer(0))
    ):

        check(
            f"case {index} {name} rate",
            rate_at(expr,point)
            -at(expected,scalar_point)
        )

    direct_Brate = rate_at(B,point)

    predicted_Brate = at(
        Dcandidate,scalar_point
    )

    check(
        f"case {index} B preservation",
        direct_Brate-predicted_Brate
    )

    print(f"CASE {index}")
    print("K =",kval)
    print("N =",nval)
    print("R =",rval)
    print("D candidate =",predicted_Brate)

print("\n===== R29EC SUMMARY =====")
print("CANONICAL MOMENTUM EQUATIONS: PASS")
print("GEOMETRIC GRADIENTS: PASS")
print("ADAPTED VECTOR FIELD: DERIVED")
print("SCALAR CONTRACTION HIERARCHY: PASS")
print("SECONDARY CONSTRAINT REDUCTION: PASS")
print("INTERNAL SCALAR CLOSURE: PASS")
print("COMPACT B PRESERVATION: PASS")
print("EXACT CANONICAL REGRESSIONS: PASS")
print("FULL PRESERVATION HIERARCHY: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
