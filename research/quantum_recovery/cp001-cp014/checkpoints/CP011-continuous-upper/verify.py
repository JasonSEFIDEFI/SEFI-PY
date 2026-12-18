"""
CP011: Continuous-domain primal-dual certificate.

Build a trigonometric dual polynomial q(theta).

Its minimum over the periodic torus is
bounded below using a finite interval
arithmetic grid and a Hessian remainder.

At a continuous minimum, the gradient
vanishes. Rounding to the nearest grid
point incurs at most

 (pi/M)^2/2 *
 sum_j sqrt(a_j^2+b_j^2)*||d_j||_1^2.

Add a constant sufficient to make q
nonnegative everywhere.

Integrating the certified nonnegative
polynomial over any admissible momentum
distribution gives a global upper bound
on t.

Combine this with the exact feasible
construction from CP010.
"""

import json
from pathlib import Path
from itertools import combinations

import numpy as np
import sympy as s

from mpmath import iv

ROOT = Path(__file__).resolve().parent

p = json.loads(
    (ROOT.parent /
     "CP010-continuous-primal" /
     "certificate.json").read_text()
)

tprimal = s.sympify(p["t_exact"])

r,I = s.sqrt(2),s.I

B = s.Matrix([
    [1,0],[0,1],
    [1/r,1/r],[1/r,I/r]
])

P = (
    B*(B.H*B).inv()*B.H
).applyfunc(s.simplify)

n = np.array([
    (0,0),(1,0),(0,1),(2,2)
],int)

pairs = list(combinations(range(4),2))

# Exact rational dual candidate,
# initially located numerically.

y = [
    s.Rational(k,10**9)
    for k in [
        1661023065,
        1014430264,423705749,
        -1059287471,465402075,
        -553382649,-10317552,
        -618861286,233149240,
        -359765709,521466462,
        282514933,87258146
    ]
]

# Use the verified rounded coefficient.
y[9] = s.Rational(233149240,10**9)
y[9+0] = s.Rational(233149240,10**9)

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

# Rational dual polynomial coefficients.

y = [
    s.Rational(k,10**9)
    for k in [
        1661023065,
        1014430264,423705749,
        -1059287471,465402075,
        -553382649,-10317552,
        -618861286,233149240,
        -359765710,521466462,
        282514933,87258146
    ]
]

ct = canon(-sum(
    y[1+2*j]*s.re(P[b,c])
    +y[2+2*j]*s.im(P[b,c])
    for j,(b,c) in enumerate(pairs)
))

assert signq(ct)>0

iv.dps = 45

def ri(a):

    return iv.mpf(int(a.p))/int(a.q)

def qi(x):

    x = canon(x)

    a,b = x.coeff(r,0),x.coeff(r,1)

    assert a.is_Rational
    assert b.is_Rational

    return ri(a)+ri(b)*iv.sqrt(2)

# Enclose the trigonometric polynomial
# on a 1024x1024 grid.

M = 1024
Q = 2**40

assert (
    sum(abs(a) for a in y)*Q+100
    <2**62
)

angles = [
    2*iv.pi*k/M
    for k in range(M)
]

co = [iv.cos(a) for a in angles]
si = [iv.sin(a) for a in angles]

K = np.indices(
    (M,M),dtype=np.int64
)

qgrid = np.full(
    (M,M),
    int(s.floor(y[0]*Q)),
    dtype=np.int64
)

hbound = iv.mpf(0)

for j,(b,c) in enumerate(pairs):

    a,d = ri(y[1+2*j]),ri(y[2+2*j])

    lower = []

    for cc,ss in zip(co,si):

        v = (a*cc+d*ss).a

        k = int(np.floor(float(v)*Q))-2

        # Verify each integer lower bound
        # independently using intervals.

        assert (iv.mpf(k)/Q).b <= v

        lower.append(k)

    diff = n[b]-n[c]

    qgrid += np.array(
        lower,dtype=np.int64
    )[
        (diff[0]*K[0]+diff[1]*K[1]) % M
    ]

    hbound += (
        iv.sqrt(a*a+d*d)
        *int(np.abs(diff).sum())**2
    )

qmin_integer = int(qgrid.min())

qmin = iv.mpf(qmin_integer)/Q

# Global Taylor remainder between grid
# points on the continuous torus.

remainder = (
    (iv.pi/M)**2*hbound/2
)

correction = (
    iv.mpf(max(0,-qmin_integer))/Q
    +remainder
)

upper = (
    (ri(y[0])+correction)/qi(ct)
).b

# Establish a simple certified rational
# bracket for publication.

L = s.Rational(1661023,10**6)

U = s.Rational(1661387,10**6)

assert signq(tprimal-L)>0

assert upper<ri(U).a

assert U-L<s.Rational(1,1000)

report = {
    "scope": (
        "all momentum probability laws on the "
        "continuous torus; fixed labels and "
        "G(t) family"
    ),
    "grid_for_interval_enclosure": M,
    "primal_t_numeric": float(tprimal),
    "dual_upper_numeric": float(upper),
    "certified_rational_bracket": [
        str(L),str(U)
    ],
    "bracket_width": float(U-L),
    "max_CPTP_interval": [
        float(s.Rational(1,4)+L/8),
        float(s.Rational(1,4)+U/8)
    ],
    "q_grid_lower": float(qmin),
    "continuum_taylor_remainder_upper":
        float(remainder.b),
    "strict_width_target_met": True
}

cert = {
    "rational_dual_coefficients":
        list(map(str,y)),
    "t_constraint_coefficient": str(ct),
    "integer_scale": Q,
    "qmin_integer": qmin_integer,
    "hessian_bound": str(hbound),
    "correction": str(correction),
    "upper_interval": str(upper),
    "rational_bracket": [str(L),str(U)]
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

(ROOT/"certificate.json").write_text(
    json.dumps(cert,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "PASS: certified continuous-domain "
    "primal-dual bracket."
)
