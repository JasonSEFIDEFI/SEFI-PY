import itertools
import json
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix

r, I = s.sqrt(2), s.I

B = s.Matrix([
    [1,0], [0,1],
    [1/r,1/r], [1/r,I/r]
])

P = (B*(B.H*B).inv()*B.H).applyfunc(s.simplify)

labels = [(0,0),(1,0),(0,1),(2,2)]

roots = [
    1,(1+I)/r,I,(-1+I)/r,
    -1,(-1-I)/r,-I,(1-I)/r
]

grid = list(itertools.product(range(8), repeat=2))

U = [
    s.Matrix([
        roots[(k[0]*a+k[1]*b)%8]
        for a,b in labels
    ])
    for k in grid
]

def canon(expr):
    return s.expand(s.radsimp(expr))

def signq(expr):
    expr = canon(expr)
    a,b = expr.coeff(r,0),expr.coeff(r,1)

    assert a.is_Rational and b.is_Rational

    if a == 0:
        return int(s.sign(b))

    if b == 0 or s.sign(a)==s.sign(b):
        return int(s.sign(a))

    return int(s.sign(a)*s.sign(a*a-2*b*b))

# Build the exact linear optimization problem:
# maximize t, subject to Ax=b and x>=0.

rows = [[1]*64+[0]]

for i,j in itertools.combinations(range(4),2):

    z = [
        u[i]*s.conjugate(u[j])
        for u in U
    ]

    rows.append(
        [canon(s.re(v)) for v in z]
        + [canon(-s.re(P[i,j]))]
    )

    rows.append(
        [canon(s.im(v)) for v in z]
        + [canon(-s.im(P[i,j]))]
    )

A = s.Matrix(rows)
b = s.Matrix([1]+[0]*12)
c = s.Matrix([0]*64+[1])

# Candidate support from numerical optimization.
# Everything below is checked exactly.

support = [
    (0,0), (0,1), (1,0), (2,1),
    (2,3), (3,0), (3,1), (3,3),
    (3,4), (4,3), (4,4), (5,7)
]

basis = [grid.index(k) for k in support]+[64]
M = A[:,basis]

print("Solving exact algebraic basis...", flush=True)

M_inv = (
    DomainMatrix.from_Matrix(M, extension=True)
    .to_field()
    .inv()
    .to_Matrix()
    .applyfunc(canon)
)

z = (M_inv*b).applyfunc(canon)
x = s.zeros(65,1)

for j,v in zip(basis,z):
    x[j] = v

# Exact primal feasibility.

assert (A*x-b).applyfunc(canon) == s.zeros(13,1)
assert all(signq(v)>=0 for v in x)

# Exact dual feasibility.

y = (M_inv.T*c[basis,0]).applyfunc(canon)
slack = (A.T*y-c).applyfunc(canon)

assert all(signq(v)>=0 for v in slack)

# Exact primal-dual equality.

assert canon((c.T*x)[0]-(b.T*y)[0]) == 0

assert all(
    canon(x[j]*slack[j]) == 0
    for j in range(65)
)

t = x[64]

# Independently reconstruct the channel.

D = s.diag(*P.diagonal())
G = s.eye(4)+t*(P-D)

G2 = sum(
    (x[k]*(u*u.H) for k,u in enumerate(U)),
    s.zeros(4)
)

assert (G-G2).applyfunc(canon) == s.zeros(4)

# Verify the recovery certificate.

X = B*B.H
Y = s.eye(4)+t*(s.eye(4)-D)

assert (
    Y-G-t*(s.eye(4)-P)
).applyfunc(canon) == s.zeros(4)

assert ((Y-G)*X).applyfunc(canon) == s.zeros(4)

assert (P*P-P).applyfunc(canon) == s.zeros(4)
assert (P.H-P).applyfunc(canon) == s.zeros(4)

assert all(
    canon(X[j,j]-1)==0 for j in range(4)
)

F = canon(s.trace(G*X)/16)
assert canon(F-s.trace(Y)/16) == 0

gap = canon(t/1600)

report = {
    "scope": "fixed 8x8 kick grid and correlation family",
    "t_exact": str(t),
    "t_numeric": float(t),
    "support": len(support),
    "primal_exact": str((c.T*x).applyfunc(canon)[0]),
    "dual_exact": str((b.T*y).applyfunc(canon)[0]),
    "F_CPTP_exact": str(F),
    "F_CPTP_numeric": float(F),
    "strict_gap_lower_exact": str(gap),
    "strict_gap_lower_numeric": float(gap),
    "exact_reconstruction": True,
    "exact_primal_dual_certificate": True
}

out = Path(__file__).resolve().parent

(out/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

(out/"certificate.json").write_text(
    json.dumps({
        "weights": [
            {"k":k,"weight":str(x[j])}
            for j,k in enumerate(grid)
        ],
        "dual": [str(v) for v in y],
        "dual_slacks": [str(v) for v in slack],
        "t": str(t)
    },indent=2)+"\n"
)

print(json.dumps(report,indent=2))
print("PASS: exact grid-constrained optimum, channel and recovery certificate.")
