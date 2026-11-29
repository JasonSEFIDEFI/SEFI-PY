import sympy as S
from time import perf_counter

start = perf_counter()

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

print("===== CP098 R29CW =====")
print("JOINT GEOMETRIC-INTERNAL LEGENDRE MAP")
print("SymPy:", S.__version__)

print("\nSTAGE 1: geometric domain")

eta = S.diag(-1, 1, 1, 1)

v, W = S.symbols("v W", positive=True)
d = S.Symbol("d", real=True)
C = S.Symbol("C", real=True, nonzero=True)
A, m, V = S.symbols("A m V", real=True)

G = S.Matrix([
    [-v**2, d],
    [d, W-d**2/v**2]
])

check("Gram determinant", G.det()+v**2*W)
check("Gram inverse", G*G.inv()-S.eye(2))

print("Gram determinant:", S.factor(G.det()))

print("\nSTAGE 2: abstract projector identities")

# Algebraic reduction using U.T*eta*U = G.
# No coordinate-specific geometry is assumed here.

Gi = G.inv()

check(
    "projector idempotence coefficient",
    -2*Gi+Gi*G*Gi+Gi
)

check(
    "tangent annihilation coefficient",
    S.eye(2)-Gi*G
)

check(
    "metric self-adjointness coefficient",
    Gi-Gi.T
)

check(
    "projector trace",
    4-S.trace(Gi*G)-2
)

print("TRANSVERSE PROJECTOR RANK: 2")
print("TRANSVERSE PROJECTOR NULLITY: 2")

print("\nSTAGE 3: adapted-frame Legendre map")

# In an orthonormal adapted frame, the tangent
# directions occupy coordinates 0 and 1.

Pi = S.diag(0, 0, 1, 1)

j = S.Matrix(S.symbols("j0:4", real=True))
vel = S.Matrix(S.symbols("Idot0:3", real=True))

h = S.symbols("h0:3", positive=True)
K = S.diag(*h)

Lgeom = (
    -v*(m+V)
    -A*W/v**3
    -C*(j.T*eta*Pi*j)[0]/(v*W)
)

Lint = (vel.T*K*vel)[0]/(2*v)

L = Lgeom+Lint

velocities = list(j)+list(vel)

momenta = S.Matrix([
    S.diff(L, z) for z in velocities
])

P = momenta[:4, :]
pI = momenta[4:, :]

Hessian = S.hessian(L, velocities)

expected = S.diag(
    0,
    0,
    -2*C/(v*W),
    -2*C/(v*W),
    h[0]/v,
    h[1]/v,
    h[2]/v
)

check("joint Hessian", Hessian-expected)

assert Hessian.rank() == 5
assert len(Hessian.nullspace()) == 2

check("first tangent momentum", P[0])
check("second tangent momentum", P[1])

check(
    "internal momentum map",
    pI-K*vel/v
)

minor = Hessian.extract(
    [2,3,4,5,6],
    [2,3,4,5,6]
).det()

check(
    "nonzero rank-five minor",
    minor-4*C**2*h[0]*h[1]*h[2]/(v**5*W**2)
)

print("JOINT HESSIAN RANK:", Hessian.rank())
print("JOINT HESSIAN NULLITY:", len(Hessian.nullspace()))
print("RANK-FIVE MINOR:", S.factor(minor))

print("\nSTAGE 4: exact inverse Legendre map")

P2, P3 = S.symbols("P2 P3", real=True)
p = S.Matrix(S.symbols("pI0:3", real=True))

inverse = {
    j[2]: -v*W*P2/(2*C),
    j[3]: -v*W*P3/(2*C)
}

inverse.update({
    vel[i]: v*p[i]/h[i]
    for i in range(3)
})

check(
    "transverse inverse momentum map",
    P[2:].__class__([
        P[2].subs(inverse)-P2,
        P[3].subs(inverse)-P3
    ]) if False else S.Matrix([
        P[2].subs(inverse)-P2,
        P[3].subs(inverse)-P3
    ])
)

check(
    "internal inverse momentum map",
    pI.subs(inverse)-p
)

energy = (
    (P.T*j)[0]
    +(pI.T*vel)[0]
    -L
)

Hred = S.factor(energy.subs(inverse))

Hexpected = (
    v*(m+V)
    +A*W/v**3
    -v*W*(P2**2+P3**2)/(4*C)
    +v*(p.T*K.inv()*p)[0]/2
)

check(
    "reduced Legendre Hamiltonian",
    Hred-Hexpected
)

check(
    "first arbitrary tangent velocity independence",
    S.diff(Hred,j[0])
)

check(
    "second arbitrary tangent velocity independence",
    S.diff(Hred,j[1])
)

print("REDUCED HAMILTONIAN:")
print(Hexpected)

print("\nSTAGE 5: non-adapted rational witness")

# Timelike u and independent q, with nonzero u.q.
# This witness is not restricted to the adapted frame.

u = S.Matrix([3,1,1,0])
q = S.Matrix([1,2,0,1])

U = S.Matrix.hstack(u,q)
Gw = U.T*eta*U

sw = -(u.T*eta*u)[0]
dw = (u.T*eta*q)[0]
Ww = (q.T*eta*q)[0]+dw**2/sw

assert sw > 0
assert Ww > 0

check(
    "witness Gram determinant",
    Gw.det()+sw*Ww
)

Piw = S.eye(4)-U*Gw.inv()*U.T*eta

check("witness idempotence", Piw**2-Piw)
check("witness tangent kernel", Piw*U)
check(
    "witness metric self-adjointness",
    Piw.T*eta-eta*Piw
)

assert Piw.rank() == 2

jw = S.Matrix(S.symbols("jw0:4", real=True))
vw = S.sqrt(sw)

Lw = -C*(jw.T*eta*Piw*jw)[0]/(vw*Ww)

Pw = S.Matrix([
    S.diff(Lw,z) for z in jw
])

check(
    "covariant transverse momentum",
    Pw+2*C*eta*Piw*jw/(vw*Ww)
)

check(
    "first primary constraint",
    (u.T*Pw)[0]
)

check(
    "second primary constraint",
    (q.T*Pw)[0]
)

Hw = S.hessian(Lw,list(jw))

assert Hw.rank() == 2

check("geometric Hessian tangent kernel", Hw*U)

Joint = S.diag(
    Hw,
    K/vw
)

assert Joint.rank() == 5
assert len(Joint.nullspace()) == 2

check(
    "non-adapted joint kernel",
    Joint*S.Matrix.vstack(U,S.zeros(3,2))
)

check(
    "witness torsion Legendre energy",
    (Pw.T*jw)[0]-Lw
    +vw*Ww*(Pw.T*eta*Pw)[0]/(4*C)
)

print("WITNESS s:", sw)
print("WITNESS W:", Ww)
print("WITNESS PROJECTOR RANK:", Piw.rank())
print("WITNESS JOINT HESSIAN RANK:", Joint.rank())

print("\nSTAGE 6: primary constraint completeness")

# The geometric momentum map has rank two.
# Its image is contained in ker(U.T).
# Since U has rank two, ker(U.T) also has
# dimension two, establishing equality.

assert U.rank() == 2
assert len(U.T.nullspace()) == 2
assert Hw.rank() == 2

check("momentum image containment", U.T*Hw)

print("GEOMETRIC MOMENTUM IMAGE DIMENSION: 2")
print("GEOMETRIC PRIMARY CONSTRAINT COUNT: 2")
print("INTERNAL PRIMARY CONSTRAINT COUNT: 0")

print("\n===== R29CW SUMMARY =====")
print("GEOMETRIC GRAM IDENTITY: PASS")
print("ABSTRACT PROJECTOR IDENTITIES: PASS")
print("TRANSVERSE PROJECTOR RANK: TWO")
print("JOINT HESSIAN RANK: FIVE")
print("JOINT HESSIAN NULLITY: TWO")
print("INTERNAL MOMENTUM MAP: PASS")
print("TRANSVERSE INVERSE LEGENDRE MAP: PASS")
print("INTERNAL INVERSE LEGENDRE MAP: PASS")
print("REDUCED LEGENDRE HAMILTONIAN: PASS")
print("ARBITRARY TANGENT VELOCITY INDEPENDENCE: PASS")
print("NON-ADAPTED GEOMETRIC WITNESS: PASS")
print("PRIMARY CONSTRAINT COMPLETENESS: PASS")
print("INTERNAL PRIMARY DEGENERACY: ABSENT")
print("RECONSTRUCTED CANDIDATE ACTION: EXPLICIT")
print("HISTORICAL ORIGINAL ACTION EQUIVALENCE: OPEN")
print("CANONICAL SOURCE MATCH: NEXT CHECKPOINT")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:", round(perf_counter()-start,3))
