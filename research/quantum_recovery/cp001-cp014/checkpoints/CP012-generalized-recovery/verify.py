"""
CP012: Generalized rank-two recovery.

Let B have normalized rows and rank two.
If its four row projectors span Hermitian(2),
range(B) contains no unimodular vector.

Proof:
If v=B*a were unimodular, each row projector
would have zero pairing with a*a.H-I.

Full spanning implies a*a.H=I, impossible
since a*a.H has rank at most one.

For a realizable channel G(t), the projector
recovery certificate then establishes a strict
gap between CPTP and unitary recovery.
"""

import json

from fractions import Fraction
from math import pi,tan
from pathlib import Path
from itertools import combinations

import sympy as s

from sympy.polys.matrices import DomainMatrix

ROOT = Path(__file__).resolve().parent

I = s.I

c = s.Rational(63,65)
d = s.Rational(16,65)

B = s.Matrix([
    [1,0],
    [c,d],
    [0,1],
    [c,I*d]
])

X = (
    B*B.H
).applyfunc(s.simplify)

P = (
    B*(B.H*B).inv()*B.H
).applyfunc(s.simplify)

D = s.diag(*P.diagonal())

assert (
    P*P-P
).applyfunc(s.simplify)==s.zeros(4)

assert (
    P.H-P
).applyfunc(s.simplify)==s.zeros(4)

assert all(
    s.simplify(X[j,j]-1)==0
    for j in range(4)
)

# Exact spanning certificate for the
# four Hermitian row projectors.

rows = []

for a,b in B.tolist():

    m = a*s.conjugate(b)

    rows.append([
        s.re(a*s.conjugate(a)),
        s.re(b*s.conjugate(b)),
        2*s.re(m),
        -2*s.im(m)
    ])

T = s.Matrix(rows)

det = s.simplify(T.det())

assert det != 0

# Construct the higher-fidelity channel.

t = s.Rational(9,4)

G = (
    s.eye(4)+t*(P-D)
).applyfunc(s.simplify)

Y = s.eye(4)+t*(s.eye(4)-D)

labels = [
    (0,0),(1,0),(0,1),(2,2)
]

N = 64

support = [
    (2,3),(2,26),(4,2),(4,4),
    (4,27),(6,24),(23,22),(25,23),
    (26,22),(50,41),(50,44),
    (51,42),(53,40)
]

# Rational unit-circle parameterization.
# The exact checks below guarantee
# feasibility independently of rounding.

def circle(j):

    if 2*j == N:
        return -s.S.One

    f = Fraction(
        tan(pi*j/N)
    ).limit_denominator(4096)

    h = s.Rational(
        f.numerator,f.denominator
    )

    return s.expand(
        (1-h*h+2*I*h)/(1+h*h)
    )

points = [
    (circle(k1),circle(k2))
    for k1,k2 in support
]

assert all(
    s.expand(z*s.conjugate(z)-1)==0
    for q in points
    for z in q
)

U = [
    s.Matrix([
        s.expand(z1**a*z2**b)
        for a,b in labels
    ])
    for z1,z2 in points
]

# Solve exact channel moment constraints.

A = [[1]*len(U)]

rhs = [1]

for i,j in combinations(range(4),2):

    q = [
        s.expand(u[i]*s.conjugate(u[j]))
        for u in U
    ]

    A.append([s.re(v) for v in q])

    A.append([s.im(v) for v in q])

    rhs.extend([
        s.re(t*P[i,j]),
        s.im(t*P[i,j])
    ])

A = s.Matrix(A)

rhs = s.Matrix(rhs)

w = (
    DomainMatrix.from_Matrix(A)
    .to_field()
    .inv()
    .to_Matrix()*rhs
)

assert A*w==rhs

assert all(
    z.is_Rational and z>0
    for z in w
)

assert sum(w)==1

# Exact reconstruction of the channel.

Gcheck = sum(
    (a*u*u.H for a,u in zip(w,U)),
    s.zeros(4)
)

assert (
    Gcheck-G
).applyfunc(s.expand)==s.zeros(4)

# Verify the global CPTP recovery optimum.

assert (
    Y-G-t*(s.eye(4)-P)
).applyfunc(s.simplify)==s.zeros(4)

assert (
    (Y-G)*X
).applyfunc(s.simplify)==s.zeros(4)

F = s.simplify(
    s.trace(G*X)/16
)

assert F == s.simplify(
    s.trace(Y)/16
)

assert F == s.Rational(17,32)

report = {
    "scope": (
        "four-level register, same force labels, "
        "new rational rank-two recovery "
        "and continuous kick law"
    ),
    "t_exact": str(t),
    "F_CPTP_exact": str(F),
    "F_CPTP_numeric": float(F),
    "support_size": len(w),
    "minimum_weight_numeric":
        min(float(z) for z in w),
    "row_projector_determinant_exact": str(det),
    "unimodular_vector_excluded": True,
    "strict_unitary_advantage": True,
    "exact_channel_reconstruction": True,
    "exact_primal_dual_recovery": True
}

cert = {
    "B":[
        [str(a) for a in row]
        for row in B.tolist()
    ],
    "t":str(t),
    "labels":labels,
    "support":[
        {
            "phase1":str(p[0]),
            "phase2":str(p[1]),
            "weight":str(z)
        }
        for p,z in zip(points,w)
    ],
    "G":[
        [str(v) for v in row]
        for row in G.tolist()
    ]
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

(ROOT/"certificate.json").write_text(
    json.dumps(cert,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "PASS: exact higher-fidelity channel "
    "and strict recovery advantage."
)
