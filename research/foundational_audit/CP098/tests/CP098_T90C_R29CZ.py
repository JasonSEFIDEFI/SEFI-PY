import sympy as S
from time import perf_counter

start = perf_counter()

def check(label, expr):
    result = S.factor(S.cancel(expr))
    assert result == 0, (label, result)
    print("PASS:", label, flush=True)

print("===== CP098 R29CZ =====")
print("INFINITESIMAL REPARAMETRIZATION IDENTITIES")
print("SymPy:", S.__version__)

print("\nSTAGE 1: infinitesimal jet transformations")

e0,e1,e2,e3 = S.symbols(
    "epsilon epsilon1 epsilon2 epsilon3",
    real=True
)

r = S.Symbol("r", real=True)

u0,q0,j0,k0 = S.symbols(
    "u0 q0 j0 k0", real=True
)

a = 1+r*e1
b = r*e2
c = r*e3

# Include the infinitesimal shift of the
# evaluation point as well as the jet weights.

ut = a*(u0+r*e0*q0)

qt = (
    a**2*(q0+r*e0*j0)
    +b*(u0+r*e0*q0)
)

jt = (
    a**3*(j0+r*e0*k0)
    +3*a*b*(q0+r*e0*j0)
    +c*(u0+r*e0*q0)
)

def linear(expr):
    return S.diff(expr,r).subs(r,0)

check(
    "first jet variation",
    linear(ut)-e0*q0-e1*u0
)

check(
    "second jet variation",
    linear(qt)-e0*j0-2*e1*q0-e2*u0
)

check(
    "third jet variation",
    linear(jt)
    -e0*k0-3*e1*j0-3*e2*q0-e3*u0
)

print("\nSTAGE 2: unrestricted scalar invariants")

# Use independent Gram invariants to avoid
# expensive four-component rational expansion.

s = S.Symbol("s", positive=True)

d,Q,R,T,N = S.symbols(
    "d Q R T N", real=True
)

# s = -u.u
# d = u.q
# Q = q.q
# R = u.j
# T = q.j
# N = j.j

v = S.sqrt(s)
W = Q+d**2/s

G = S.Matrix([
    [-s,d],
    [d,Q]
])

z = S.Matrix([R,T])

Jperp2 = (
    N-(z.T*G.inv()*z)[0]
)

Jperp2 = S.factor(Jperp2)

print("TRANSVERSE JERK NORM:")
print(Jperp2)

IA,IS,IW = S.symbols(
    "IA IS IW", real=True
)

vel = S.Matrix(
    S.symbols("Idot0:3", real=True)
)

I = S.Matrix([IA,IS,IW])

A = (3+2*IA)*IS

C = (
    2+IA+S.Rational(3,2)*IA**2
)*IW

V = (I.T*I)[0]/2

Lmass = -v*(1+V)
Lcurv = -A*W/v**3
Ltors = -C*Jperp2/(v*W)
Lint = (vel.T*vel)[0]/(2*v)

L = Lmass+Lcurv+Ltors+Lint

print("\nSTAGE 3: infinitesimal invariant generators")

# Coefficients of epsilon', epsilon'', epsilon'''
# in the variations of the Gram invariants.

variables = [s,d,Q,R,T,N]+list(vel)

weights1 = [
    2*s,
    3*d,
    4*Q,
    4*R,
    5*T,
    6*N
]+list(vel)

weights2 = [
    0,
    -s,
    2*d,
    3*d,
    R+3*Q,
    6*T
]+[0,0,0]

weights3 = [
    0,
    0,
    0,
    -s,
    d,
    2*R
]+[0,0,0]

def directional(expr,weights):
    return sum(
        S.diff(expr,x)*w
        for x,w in zip(variables,weights)
    )

check(
    "speed infinitesimal weight",
    directional(v,weights1)-v
)

check(
    "W infinitesimal weight",
    directional(W,weights1)-4*W
)

check(
    "W second-derivative invariance",
    directional(W,weights2)
)

check(
    "W third-derivative invariance",
    directional(W,weights3)
)

check(
    "projected jerk norm weight",
    directional(Jperp2,weights1)-6*Jperp2
)

check(
    "projected jerk second-derivative invariance",
    directional(Jperp2,weights2)
)

check(
    "projected jerk third-derivative invariance",
    directional(Jperp2,weights3)
)

print("\nSTAGE 4: termwise Zermelo identities")

terms = {
    "mass and potential": Lmass,
    "curvature": Lcurv,
    "torsion": Ltors,
    "internal kinetic": Lint
}

for name,term in terms.items():

    check(
        name+" weighted Euler identity",
        directional(term,weights1)-term
    )

    check(
        name+" second-derivative identity",
        directional(term,weights2)
    )

    check(
        name+" third-derivative identity",
        directional(term,weights3)
    )

check(
    "complete first Zermelo identity",
    directional(L,weights1)-L
)

check(
    "complete second Zermelo identity",
    directional(L,weights2)
)

check(
    "complete third Zermelo identity",
    directional(L,weights3)
)

print("\nSTAGE 5: independent component regression")

eta = S.diag(-1,1,1,1)

u = S.Matrix(S.symbols("u0:4",real=True))
q = S.Matrix(S.symbols("q0:4",real=True))
j = S.Matrix(S.symbols("j0:4",real=True))

def dot(x,y):
    return (x.T*eta*y)[0]

# Construct the invariant-to-component map
# without imposing a frame restriction.

invariants = [
    -dot(u,u),
    dot(u,q),
    dot(q,q),
    dot(u,j),
    dot(q,j),
    dot(j,j)
]+list(vel)

components = (
    list(u)+list(q)+list(j)+list(vel)
)

Jac = S.Matrix(invariants).jacobian(components)

D1 = S.Matrix(
    list(u)+list(2*q)+list(3*j)+list(vel)
)

D2 = S.Matrix(
    [0]*4+list(u)+list(3*q)+[0]*3
)

D3 = S.Matrix(
    [0]*8+list(u)+[0]*3
)

mapping = dict(zip(variables,invariants))

for name,D,weights in (
    ("epsilon prime",D1,weights1),
    ("epsilon double prime",D2,weights2),
    ("epsilon triple prime",D3,weights3)
):
    expected = S.Matrix(weights).subs(
        mapping,simultaneous=True
    )

    residual = Jac*D-expected

    for index,value in enumerate(residual):
        check(
            f"{name} component chain rule {index}",
            value
        )

print("\nSTAGE 6: direct component-gradient witness")

uw = S.Matrix([3,1,1,0])
qw = S.Matrix([1,2,0,1])
jw = S.Matrix([2,1,-1,3])

point = dict(zip(
    list(u)+list(q)+list(j),
    list(uw)+list(qw)+list(jw)
))

point.update({
    IA: S.Rational(1,2),
    IS: S.Rational(3,2),
    IW: S.Integer(2),
    vel[0]: S.Integer(1),
    vel[1]: S.Integer(-2),
    vel[2]: S.Integer(3)
})

Lc = L.subs(mapping,simultaneous=True)

# Differentiate before substituting the witness.

grad = S.Matrix([
    S.diff(Lc,x).subs(point,simultaneous=True)
    for x in components
])

Lu = grad[:4,:]
Lq = grad[4:8,:]
Lj = grad[8:12,:]
LI = grad[12:15,:]

vw = vel.subs(point)

Lw = Lc.subs(point,simultaneous=True)

check(
    "direct highest derivative identity",
    (uw.T*Lj)[0]
)

check(
    "direct second derivative identity",
    (uw.T*Lq)[0]+3*(qw.T*Lj)[0]
)

check(
    "direct weighted Euler identity",
    (uw.T*Lu)[0]
    +2*(qw.T*Lq)[0]
    +3*(jw.T*Lj)[0]
    +(vw.T*LI)[0]
    -Lw
)

# Additional primary momentum identity.

check(
    "direct second geometric primary",
    (qw.T*Lj)[0]
)

print("\nSTAGE 7: complete infinitesimal density law")

Ldot = S.Symbol("Ldot",real=True)

deltaL = (
    e0*Ldot
    +e1*directional(L,weights1)
    +e2*directional(L,weights2)
    +e3*directional(L,weights3)
)

check(
    "complete infinitesimal density variation",
    deltaL-e0*Ldot-e1*L
)

print("\n===== R29CZ SUMMARY =====")
print("INFINITESIMAL JET TRANSFORMATIONS: PASS")
print("UNRESTRICTED GRAM INVARIANTS: PASS")
print("INFINITESIMAL GEOMETRIC WEIGHTS: PASS")
print("PROJECTED JERK IDENTITIES: PASS")
print("TERM-WISE ZERMELO IDENTITIES: PASS")
print("COMPLETE ZERMELO IDENTITIES: PASS")
print("UNRESTRICTED COMPONENT CHAIN RULE: PASS")
print("DIRECT COMPONENT-GRADIENT REGRESSION: PASS")
print("GEOMETRIC PRIMARY REGRESSION: PASS")
print("INFINITESIMAL DENSITY VARIATION: PASS")
print("CANDIDATE INFINITESIMAL SYMMETRY: PASS")
print("NOETHER DIFFERENTIAL IDENTITY: NEXT CHECKPOINT")
print("HAMILTONIAN GAUGE GENERATOR: OPEN")
print("HISTORICAL ORIGINAL ACTION EQUIVALENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:",
      round(perf_counter()-start,3))
