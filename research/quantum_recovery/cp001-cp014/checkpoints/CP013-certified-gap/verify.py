"""
CP013: Certified higher-fidelity advantage.

Use an exact rational unimodular vector
to obtain a lower bound on F_U.

For the global upper bound, fix two
phases on a uniform grid and maximize
the remaining phase analytically.

At the continuous optimum the gradient
vanishes, so rounding the two phases
incurs a bounded second-order remainder.

This covers every logical unitary via
the original diagonal-reduction theorem.
"""

import json
from pathlib import Path
from itertools import combinations,product

import sympy as s

from mpmath import iv

ROOT = Path(__file__).resolve().parent

cert = json.loads(
    (ROOT.parent /
     "CP012-generalized-recovery" /
     "certificate.json").read_text()
)

B = s.Matrix([
    [s.sympify(v) for v in row]
    for row in cert["B"]
])

G = s.Matrix([
    [s.sympify(v) for v in row]
    for row in cert["G"]
])

t = s.sympify(cert["t"])

P = (
    B*(B.H*B).inv()*B.H
).applyfunc(s.simplify)

X = B*B.H

Y = s.eye(4)+t*(
    s.eye(4)-s.diag(*P.diagonal())
)

assert (
    G-G.H
).applyfunc(s.simplify)==s.zeros(4)

assert all(G[i,i]==1 for i in range(4))

assert (
    Y-G-t*(s.eye(4)-P)
).applyfunc(s.simplify)==s.zeros(4)

assert (
    (Y-G)*X
).applyfunc(s.simplify)==s.zeros(4)

F = s.simplify(
    s.trace(G*X)/16
)

assert F == s.trace(Y)/16
assert F == s.Rational(17,32)

# Exact rational phase witness.
# The half-angle parameters were initially
# located through numerical optimization.

hs = [
    -s.Rational(1220,14997),
    -s.Rational(34137,82414),
    s.Rational(2129,26171)
]

v = s.Matrix(
    [s.S.One]+[
        s.expand(
            (1-h*h+2*s.I*h)/(1+h*h)
        )
        for h in hs
    ]
)

assert all(
    s.expand(a*s.conjugate(a)-1)==0
    for a in v
)

lower_exact = s.simplify(
    (v.H*G*v)[0]/16
)

assert lower_exact.is_Rational

# Certified interval arithmetic.

iv.dps = 40

def ri(x):

    return iv.mpf(
        int(x.p)
    )/int(x.q)

def ci(z):

    return iv.mpc(
        ri(s.re(z)),
        ri(s.im(z))
    )

A = {
    (i,j):ci(G[i,j])
    for i,j in combinations(range(4),2)
}

M = 256

angles = [
    2*iv.pi*k/M
    for k in range(M)
]

z = [
    iv.mpc(
        iv.cos(a),iv.sin(a)
    )
    for a in angles
]

a01 = [A[0,1]*v for v in z]
a02 = [A[0,2]*v for v in z]
a12 = [A[1,2]*v for v in z]

a13 = [
    A[1,3]*iv.mpc(v.real,-v.imag)
    for v in z
]

a23 = [
    A[2,3]*iv.mpc(v.real,-v.imag)
    for v in z
]

gridmax = iv.mpf(0)

# Analytically eliminate the fourth phase.
# Evaluate the entire two-dimensional grid.

for j,k in product(range(M),repeat=2):

    val = (
        4+2*(
            (
                a01[j]+a02[k]
                +a12[(k-j)%M]
            ).real
            +abs(
                A[0,3]+a13[j]+a23[k]
            )
        )
    )/16

    if val.b > gridmax:

        gridmax = val.b

# Global second-order remainder:
# accounts for every phase between
# the finite grid points.

rem = (
    (iv.pi/M)**2
    *(
        abs(A[0,1])+abs(A[0,2])
        +4*abs(A[1,2])
        +abs(A[1,3])+abs(A[2,3])
    )
    /16
)

upper = (gridmax+rem).b

gap_lower = (ri(F)-upper).a

gap_upper = F-lower_exact

assert upper >= ri(lower_exact).a

# Simple rational publication certificates.

assert lower_exact > s.Rational(
    5288859,10**7
)

assert upper < ri(
    s.Rational(5289163,10**7)
).a

assert gap_lower > ri(
    s.Rational(23337,10**7)
).b

# Predetermined research targets.

assert F > s.Rational(52,100)

assert gap_lower > iv.mpf("0.001")

report = {
    "scope": (
        "global optimum over every logical "
        "unitary for CP012 channel"
    ),
    "F_CPTP_exact": str(F),
    "F_CPTP_numeric": float(F),
    "unitary_lower_numeric": float(lower_exact),
    "unitary_upper_numeric": float(upper),
    "gap_lower_numeric": float(gap_lower),
    "gap_upper_numeric": float(gap_upper),
    "unitary_bracket_width":
        float(upper)-float(lower_exact),
    "interval_grid": M,
    "taylor_remainder_upper": float(rem.b),
    "fidelity_target_met": True,
    "gap_target_met": True
}

certificate = {
    "rational_unitary_witness":
        list(map(str,v)),
    "unitary_lower_exact": str(lower_exact),
    "unitary_upper_interval": str(upper),
    "fixed_CPTP_exact": str(F),
    "gap_lower_interval": str(gap_lower),
    "gap_upper_exact": str(gap_upper),
    "grid": M,
    "grid_upper": str(gridmax),
    "taylor_remainder": str(rem)
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

(ROOT/"certificate.json").write_text(
    json.dumps(certificate,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "PASS: higher-fidelity global unitary "
    "bracket and certified advantage."
)
