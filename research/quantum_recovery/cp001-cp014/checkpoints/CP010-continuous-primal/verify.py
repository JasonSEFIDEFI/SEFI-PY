from fractions import Fraction
from math import pi,tan
from itertools import combinations
from pathlib import Path

import json
import sympy as s

from sympy.polys.matrices import DomainMatrix

ROOT = Path(__file__).resolve().parent

r,I = s.sqrt(2),s.I

B = s.Matrix([
    [1,0],[0,1],
    [1/r,1/r],[1/r,I/r]
])

P = (
    B*(B.H*B).inv()*B.H
).applyfunc(s.simplify)

n = [
    (0,0),(1,0),(0,1),(2,2)
]

# Support discovered on a finer numerical grid.
# Rational unit-circle phases are introduced
# below to produce an exact feasible channel.

N = 256

support = [
    (20,8),(21,7),(22,7),
    (78,36),(78,37),(79,36),
    (127,97),(127,98),(128,97),
    (152,222),(153,221),(153,222)
]

def rational_circle(j):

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

def canon(x):

    return s.expand(s.radsimp(x))

def signq(x):

    x = canon(x)

    a,b = x.coeff(r,0),x.coeff(r,1)

    assert a.is_Rational
    assert b.is_Rational

    if a == 0:
        return int(s.sign(b))

    if b == 0 or s.sign(a)==s.sign(b):
        return int(s.sign(a))

    return int(
        s.sign(a)*s.sign(a*a-2*b*b)
    )

circle = [
    (
        rational_circle(k[0]),
        rational_circle(k[1])
    )
    for k in support
]

# The circle points are exactly unimodular.
# No floating-point feasibility assumption.

assert all(
    s.simplify(z*s.conjugate(z)-1)==0
    for pair in circle
    for z in pair
)

U = [
    s.Matrix([
        s.expand(z1**a*z2**b)
        for a,b in n
    ])
    for z1,z2 in circle
]

rows = [[1]*12+[0]]

for i,j in combinations(range(4),2):

    q = [
        s.expand(u[i]*s.conjugate(u[j]))
        for u in U
    ]

    rows.append(
        [canon(s.re(v)) for v in q]
        +[canon(-s.re(P[i,j]))]
    )

    rows.append(
        [canon(s.im(v)) for v in q]
        +[canon(-s.im(P[i,j]))]
    )

M = s.Matrix(rows)
b = s.Matrix([1]+[0]*12)

print(
    "Solving exact continuous support system...",
    flush=True
)

z = (
    DomainMatrix.from_Matrix(M,extension=True)
    .to_field()
    .inv()
    .to_Matrix()*b
).applyfunc(canon)

assert (
    M*z-b
).applyfunc(canon)==s.zeros(13,1)

assert all(
    signq(a)>0 for a in z
)

t = z[-1]

assert signq(
    t-s.Rational(1661,1000)
)>0

weights = z[:-1]

assert canon(sum(weights)-1)==0

# Independently reconstruct the channel
# using the exact continuous support.

D = s.diag(*P.diagonal())

G = s.eye(4)+t*(P-D)

G2 = sum(
    (v*u*u.H for v,u in zip(weights,U)),
    s.zeros(4)
)

assert (
    G2-G
).applyfunc(canon)==s.zeros(4)

# Exact recovery certificate.

X = B*B.H

Y = s.eye(4)+t*(s.eye(4)-D)

assert (
    P*P-P
).applyfunc(canon)==s.zeros(4)

assert (
    Y-G-t*(s.eye(4)-P)
).applyfunc(canon)==s.zeros(4)

assert (
    (Y-G)*X
).applyfunc(canon)==s.zeros(4)

Fstar = canon(s.trace(G*X)/16)

assert canon(
    Fstar-s.trace(Y)/16
)==0

# CP004 exact unitary optimum.

delta = (
    2-4*s.sqrt(1+1/r)/(2+1/r)
)

gap = t*delta/16

FU = Fstar-gap

certificate = {
    "t_exact": str(t),
    "support": [
        {
            "phase1":str(a),
            "phase2":str(b),
            "weight":str(w)
        }
        for (a,b),w in zip(circle,weights)
    ]
}

report = {
    "scope": (
        "Exact feasible construction on "
        "the continuous momentum torus"
    ),
    "support_size": len(support),
    "t_lower_bound": float(t),
    "minimum_probability": min(
        float(w) for w in weights
    ),
    "optimal_CPTP_fidelity": float(Fstar),
    "optimal_unitary_fidelity": float(FU),
    "exact_recovery_gap": float(gap),
    "exact_channel_reconstruction": True,
    "exact_recovery_certificate": True
}

(ROOT/"certificate.json").write_text(
    json.dumps(certificate,indent=2)+"\n"
)

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "PASS: exact continuous-momentum "
    "construction and recovery certificate."
)
