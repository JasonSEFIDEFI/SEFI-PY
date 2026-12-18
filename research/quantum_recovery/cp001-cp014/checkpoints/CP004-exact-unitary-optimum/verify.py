"""
CP004: Exact unitary recovery optimum.

ANALYTICAL CERTIFICATE

For the orthogonal projector P onto range(B),

max_{|v_j|=1} ||Pv||^2
    = max_{u in range(B), ||u||=1} ||u||_1^2.

Write an unnormalized u = B(a,b), and normalize
the squared component moduli by S = |a|^2+|b|^2.

Introduce real Bloch coordinates x,y,z satisfying

    x^2+y^2+z^2 = 1,

where x=2 Re(conj(a)*b)/S,
y=-2 Im(conj(a)*b)/S,
z=(|a|^2-|b|^2)/S.

The four normalized squared moduli are

    (1+z)/2, (1-z)/2,
    (1+x)/2, (1+y)/2.

Set m=(x+y)/2 and n=(x-y)/2.

Then z^2+2*n^2=1-2*m^2,
and |m| <= alpha = 1/sqrt(2).

Let A be the sum of the four square roots.
Its squared-norm denominator is 2+m.

Define

    A0 = sqrt(2) + sqrt(2*(1+m))
    L = A0-A.

The concavity inequality for sqrt gives

    L >= z^2/(4*sqrt(2))
       + n^2/(4*sqrt(2)*(1+m)^(3/2))
      >= (3/80)*(1-2*m^2).

Also A >= A0/sqrt(2).

For q=sqrt(1+m), we have 1/2 < q < 4/3.

The function (1+q)/(1+q^2) decreases on
this interval. Therefore

    A0/(2+m) > 7/6.

Consequently

    (A0^2-A^2)/(2+m)
        >= (7/96)*(1-2*m^2).

Define

    d0(m) = 2-4*sqrt(1+m)/(2+m).

For negative m, d0(m) >= d0(abs(m)).

For m>=0, d0 as a function of m^2
is concave, since its derivative is

    1/(sqrt(1+m)*(2+m)^2),

which is decreasing.

Therefore

    d0(m) >= 2*m^2*d0(alpha).

The symbolic constant check below establishes

    d0(alpha) < 7/96.

Combining these inequalities gives

    4-A^2/(2+m)
        >= d0(alpha)
          +(7/96-d0(alpha))*(1-2*m^2)
        >= d0(alpha).

Equality holds for m=alpha, z=n=0,
and the explicit phase witness below.

Hence the exact global minimum is

    min_{|v_j|=1} ||(I-P)v||^2
        = d0(alpha).

The original manuscript's reduction covers
all logical unitaries, not just diagonal ones.

The script checks the exact constants and
attaining witness. The analytical argument
above establishes the global bound.
"""

import json
from pathlib import Path
import sympy as s

r, I = s.sqrt(2), s.I
alpha = 1/r

delta = 2-4*s.sqrt(1+alpha)/(2+alpha)

# Exact sign arithmetic in Q(sqrt(2)).

def signq(expr):

    expr = s.expand(s.radsimp(expr))
    p = expr.coeff(r,0)
    q = expr.coeff(r,1)

    assert p.is_Rational and q.is_Rational

    if p == 0:
        return int(s.sign(q))

    if q == 0 or s.sign(p)==s.sign(q):
        return int(s.sign(p))

    return int(s.sign(p)*s.sign(p*p-2*q*q))

# Exact constants used in the proof.

assert signq(r-s.Rational(7,5)) > 0
assert signq(s.Rational(10,7)-r) > 0
assert signq(s.Rational(3,4)-alpha) > 0

assert s.Rational(7,4) < s.Rational(16,9)
assert s.Rational(147,125) > s.Rational(7,6)

assert signq(
    1+alpha-s.Rational(5,3)
) > 0

assert (
    s.Rational(3,80)
    * s.Rational(7,6)
    * s.Rational(5,3)
) == s.Rational(7,96)

# Exact proof that delta < 7/96.

assert signq(
    16*(1+alpha)
    -(s.Rational(185,96))**2*(2+alpha)**2
) > 0

# Construct projector and attaining witness.

B = s.Matrix([
    [1,0], [0,1],
    [1/r,1/r], [1/r,I/r]
])

P = (
    B*(B.H*B).inv()*B.H
).applyfunc(s.simplify)

v = s.Matrix([
    1,
    (1-I)/r,
    (s.sqrt(2+r)-I*s.sqrt(2-r))/2,
    (s.sqrt(2+r)+I*s.sqrt(2-r))/2
])

assert all(
    s.simplify(z*s.conjugate(z)-1)==0
    for z in v
)

witness = (v.H*(s.eye(4)-P)*v)[0]

assert s.simplify(
    s.expand_complex(witness-delta)
) == 0

# Evaluate at the CP003 optimum.

t = (206+50*r)/191

Fstar = s.Rational(1,4)+t/8
gap = t*delta/16
FU = Fstar-gap

base_gap = s.Rational(1,4)*delta/16

report = {
    "scope": "exact unitary optimum for valid G(t)",
    "minimum_squared_distance_exact": str(delta),
    "minimum_squared_distance_numeric": float(delta),
    "t": str(t),
    "CPTP_fidelity": float(Fstar),
    "unitary_optimum": float(FU),
    "exact_gap": str(gap),
    "gap_numeric": float(gap),
    "original_t_exact_gap": float(base_gap),
    "ratio_to_original_certified_lower_bound":
        float(gap*6400),
    "exact_witness_verified": True
}

Path(__file__).with_name(
    "verification.json"
).write_text(json.dumps(report,indent=2)+"\n")

print(json.dumps(report,indent=2))

print(
    "PASS: exact witness and constants "
    "for analytical global bound."
)
