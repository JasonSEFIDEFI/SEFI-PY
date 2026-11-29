import sympy as S
from time import perf_counter

start = perf_counter()

def check(label, expr):
    if isinstance(expr, S.MatrixBase):
        result = expr.applyfunc(
            lambda z: S.factor(S.cancel(z))
        )
        assert result == S.zeros(*result.shape), (
            label, result
        )
    else:
        result = S.simplify(expr)
        assert result == 0, (label, result)

    print("PASS:", label, flush=True)

print("===== CP098 R29CY =====")
print("EXACT REPARAMETRIZATION INVARIANCE")
print("SymPy:", S.__version__)

print("\nSTAGE 1: derivative transformation")

sigma = S.Symbol("sigma", real=True)
tau = S.Symbol("tau", real=True)

f = S.Function("f")(sigma)
X = S.Function("X")

composed = X(f)

a = S.Symbol("a", positive=True)
b,c = S.symbols("b c", real=True)

u0,q0,j0 = S.symbols("u0 q0 j0", real=True)

rules = {
    S.diff(f,sigma): a,
    S.diff(f,sigma,2): b,
    S.diff(f,sigma,3): c
}

rules.update({
    S.diff(X(tau),tau).subs(tau,f): u0,
    S.diff(X(tau),tau,2).subs(tau,f): q0,
    S.diff(X(tau),tau,3).subs(tau,f): j0
})

check(
    "first derivative chain rule",
    S.diff(composed,sigma).subs(rules)-a*u0
)

check(
    "second derivative chain rule",
    S.diff(composed,sigma,2).subs(rules)
    -(a**2*q0+b*u0)
)

check(
    "third derivative chain rule",
    S.diff(composed,sigma,3).subs(rules)
    -(a**3*j0+3*a*b*q0+c*u0)
)

print("\nSTAGE 2: geometric scalar weights")

v,W = S.symbols("v W", positive=True)
d = S.Symbol("d", real=True)

s = v**2
qnorm = W-d**2/s

st = a**2*s

dt = a**3*d-a*b*s

qt_norm = (
    a**4*qnorm
    +2*a**2*b*d
    -b**2*s
)

vt = S.sqrt(st)
Wt = S.factor(qt_norm+dt**2/st)

check("speed weight", vt-a*v)
check("transverse norm weight", Wt-a**4*W)

check(
    "curvature squared invariance",
    Wt/vt**4-W/v**4
)

print("TRANSFORMED SPEED:", vt)
print("TRANSFORMED W:", Wt)

print("\nSTAGE 3: abstract Gram transformation")

G = S.Matrix([
    [-s,d],
    [d,qnorm]
])

R = S.Matrix([
    [a,b],
    [0,a**2]
])

Gt = R.T*G*R

expected_Gt = S.Matrix([
    [-st,dt],
    [dt,qt_norm]
])

check(
    "transformed Gram matrix",
    Gt-expected_Gt
)

check(
    "tangent basis invertibility",
    R.det()-a**3
)

check(
    "Gram determinant scaling",
    Gt.det()-a**6*G.det()
)

# U_t = U R.
# The projector remains unchanged if
# R (R.T G R)^(-1) R.T = G^(-1).

Gti = R.inv()*G.inv()*R.T.inv()

check(
    "transformed inverse Gram matrix",
    Gt*Gti-S.eye(2)
)

check(
    "projector basis invariance coefficient",
    R*Gti*R.T-G.inv()
)

print("ABSTRACT PROJECTOR INVARIANCE: PASS")

print("\nSTAGE 4: adapted-frame jerk transformation")

eta = S.diag(-1,1,1,1)

u = S.Matrix([v,0,0,0])

q = S.Matrix([
    -d/v,
    S.sqrt(W),
    0,
    0
])

j = S.Matrix(
    S.symbols("j0:4", real=True)
)

Pi = S.diag(0,0,1,1)

ut = a*u
qt = a**2*q+b*u
jt = a**3*j+3*a*b*q+c*u

check(
    "transformed tangent kernel",
    Pi*S.Matrix.hstack(ut,qt)
)

check(
    "transverse jerk scaling",
    Pi*jt-a**3*Pi*j
)

Jnorm = (j.T*eta*Pi*j)[0]
Jnorm_t = (jt.T*eta*Pi*jt)[0]

check(
    "transverse jerk norm weight",
    Jnorm_t-a**6*Jnorm
)

check(
    "torsion squared invariance",
    Jnorm_t/(vt**2*Wt)
    -Jnorm/(v**2*W)
)

print("\nSTAGE 5: termwise Lagrangian covariance")

m,V,A = S.symbols("m V A", real=True)
C = S.Symbol("C", real=True, nonzero=True)

h = S.symbols("h0:3", positive=True)
K = S.diag(*h)

Idot = S.Matrix(
    S.symbols("Idot0:3", real=True)
)

Idot_t = a*Idot

terms = {
    "mass and potential": -v*(m+V),
    "curvature": -A*W/v**3,
    "torsion": -C*Jnorm/(v*W),
    "internal kinetic":
        (Idot.T*K*Idot)[0]/(2*v)
}

transformed = {
    "mass and potential": -vt*(m+V),
    "curvature": -A*Wt/vt**3,
    "torsion": -C*Jnorm_t/(vt*Wt),
    "internal kinetic":
        (Idot_t.T*K*Idot_t)[0]/(2*vt)
}

for name in terms:
    check(
        f"{name} density weight",
        transformed[name]-a*terms[name]
    )

L = sum(terms.values())
Lt = sum(transformed.values())

check(
    "complete Lagrangian density covariance",
    Lt-a*L
)

print("COMPLETE ACTION DENSITY WEIGHT: ONE")

print("\nSTAGE 6: momentum transformation")

P = -2*C*eta*Pi*j/(v*W)

Pt = -2*C*eta*Pi*jt/(vt*Wt)

pI = K*Idot/v
pIt = K*Idot_t/vt

check(
    "highest derivative momentum weight",
    Pt-P/a**2
)

check(
    "internal momentum invariance",
    pIt-pI
)

phi1 = (u.T*P)[0]
phi2 = (q.T*P)[0]

check("first primary constraint", phi1)
check("second primary constraint", phi2)

check(
    "transformed first primary constraint",
    (ut.T*Pt)[0]
)

check(
    "transformed second primary constraint",
    (qt.T*Pt)[0]
)

print("\nSTAGE 7: non-adapted exact regression")

uw = S.Matrix([3,1,1,0])
qw = S.Matrix([1,2,0,1])

Uw = S.Matrix.hstack(uw,qw)

Gw = Uw.T*eta*Uw

Piw = S.eye(4)-Uw*Gw.inv()*Uw.T*eta

sw = -(uw.T*eta*uw)[0]
vw = S.sqrt(sw)

dw = (uw.T*eta*qw)[0]
Ww = (qw.T*eta*qw)[0]+dw**2/sw

assert sw > 0
assert Ww > 0

Uwt = Uw*R

# Independent construction of the
# transformed projector.

Gwt = Uwt.T*eta*Uwt

Piwt = (
    S.eye(4)
    -Uwt*Gwt.inv()*Uwt.T*eta
)

check(
    "non-adapted projector invariance",
    Piwt-Piw
)

jw = S.Matrix(
    S.symbols("jw0:4", real=True)
)

jwt = a**3*jw+3*a*b*qw+c*uw

check(
    "non-adapted transverse jerk scaling",
    Piwt*jwt-a**3*Piw*jw
)

Lw = (
    -vw*(m+V)
    -A*Ww/vw**3
    -C*(jw.T*eta*Piw*jw)[0]/(vw*Ww)
    +(Idot.T*K*Idot)[0]/(2*vw)
)

Lwt = (
    -a*vw*(m+V)
    -A*a**4*Ww/(a*vw)**3
    -C*(jwt.T*eta*Piwt*jwt)[0]/
        (a**5*vw*Ww)
    +(Idot_t.T*K*Idot_t)[0]/(2*a*vw)
)

check(
    "non-adapted full density covariance",
    Lwt-a*Lw
)

print("\nSTAGE 8: nonlinear transformation composition")

alpha = S.Symbol("alpha", positive=True)
beta,gamma = S.symbols("beta gamma", real=True)

# Second parameter transformation applied
# to the already transformed derivatives.

u2 = alpha*ut

q2 = alpha**2*qt+beta*ut

j2 = (
    alpha**3*jt
    +3*alpha*beta*qt
    +gamma*ut
)

ac = a*alpha
bc = b*alpha**2+a*beta

cc = (
    c*alpha**3
    +3*b*alpha*beta
    +a*gamma
)

check(
    "composed first derivative",
    u2-ac*u
)

check(
    "composed second derivative",
    q2-(ac**2*q+bc*u)
)

check(
    "composed third derivative",
    j2-(ac**3*j+3*ac*bc*q+cc*u)
)

check(
    "composed action density weight",
    alpha*Lt-ac*L
)

print("\n===== R29CY SUMMARY =====")
print("THIRD-ORDER CHAIN RULE: PASS")
print("GEOMETRIC SPEED WEIGHT: PASS")
print("TRANSVERSE NORM WEIGHT: PASS")
print("CURVATURE INVARIANCE: PASS")
print("GRAM TRANSFORMATION: PASS")
print("ABSTRACT PROJECTOR INVARIANCE: PASS")
print("TRANSVERSE JERK TRANSFORMATION: PASS")
print("TORSION INVARIANCE: PASS")
print("TERM-WISE DENSITY COVARIANCE: PASS")
print("COMPLETE ACTION DENSITY COVARIANCE: PASS")
print("GEOMETRIC MOMENTUM WEIGHT: PASS")
print("INTERNAL MOMENTUM INVARIANCE: PASS")
print("PRIMARY CONSTRAINT COVARIANCE: PASS")
print("NON-ADAPTED EXACT REGRESSION: PASS")
print("NONLINEAR TRANSFORMATION COMPOSITION: PASS")
print("CANDIDATE REPARAMETRIZATION INVARIANCE: PASS")
print("ORIENTATION-PRESERVING DOMAIN: REQUIRED")
print("INTERNAL SCALAR TRANSFORMATION: ASSUMED")
print("INFINITESIMAL NOETHER IDENTITIES: OPEN")
print("HAMILTONIAN GAUGE GENERATOR: OPEN")
print("HISTORICAL ORIGINAL ACTION EQUIVALENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:",
      round(perf_counter()-start,3))
