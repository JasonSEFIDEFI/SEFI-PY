import itertools
import json
from pathlib import Path
import sympy as s

r, I = s.sqrt(2), s.I

B = s.Matrix([
    [1, 0],
    [0, 1],
    [1/r, 1/r],
    [1/r, I/r]
])

P = (B*(B.H*B).inv()*B.H).applyfunc(s.simplify)

assert (P*P-P).applyfunc(s.simplify) == s.zeros(4)

labels = [(0,0), (1,0), (0,1), (2,2)]

roots = [
    1, (1+I)/r, I, (-1+I)/r,
    -1, (-1-I)/r, -I, (1-I)/r
]

grid = list(itertools.product(range(8), repeat=2))

phases = {
    k: s.Matrix([
        roots[(k[0]*x+k[1]*y)%8]
        for x,y in labels
    ])
    for k in grid
}

scores = {
    k: s.expand(2*s.re(sum(
        P[b,c]*s.conjugate(u[b])*u[c]
        for b in range(4)
        for c in range(b+1,4)
    )))
    for k,u in phases.items()
}

# Exact sign in Q(sqrt(2)).
# No floating-point comparisons.

def signq(expr):
    expr = s.expand(s.radsimp(expr))
    a = expr.coeff(r,0)
    b = expr.coeff(r,1)

    assert a.is_Rational and b.is_Rational

    if a == 0:
        return int(s.sign(b))

    if b == 0 or s.sign(a) == s.sign(b):
        return int(s.sign(a))

    return int(s.sign(a)*s.sign(a*a-2*b*b))

kmin = grid[0]

for k in grid:
    if signq(scores[k]-scores[kmin]) < 0:
        kmin = k

minimum = scores[kmin]

assert signq(minimum) < 0

tmax = s.simplify(-1/minimum)

assert signq(1-tmax) > 0
assert s.simplify(sum(scores.values())) == 0

def weights(t):
    return {
        k: s.expand((1+t*scores[k])/64)
        for k in grid
    }

w = weights(tmax)

assert all(signq(v) >= 0 for v in w.values())
assert s.simplify(sum(w.values())-1) == 0

# Verify that exceeding the boundary creates
# a negative probability.

assert signq(
    weights(tmax+s.Rational(1,1000))[kmin]
) < 0

# Independently reconstruct the channel.

D = s.diag(*P.diagonal())
G = s.eye(4)+tmax*(P-D)

G_reconstructed = sum(
    (w[k]*(u*u.H) for k,u in phases.items()),
    s.zeros(4)
)

assert (
    G_reconstructed-G
).applyfunc(s.simplify) == s.zeros(4)

fstar = s.simplify(s.Rational(1,4)+tmax/8)
gap = s.simplify(tmax/1600)

zero_grid = [
    k for k,v in w.items()
    if signq(v) == 0
]

assert s.simplify(tmax-(3*r-2)/4) == 0

assert all(
    signq(v) > 0
    for v in weights(s.Rational(11,20)).values()
)

report = {
    "scope": "canonical 64-kick Fourier weights",
    "minimum_score": str(minimum),
    "minimizing_kick": kmin,
    "maximum_t_exact": str(tmax),
    "maximum_t_numeric": float(tmax),
    "zero_probability_kicks": zero_grid,
    "CPTP_fidelity_exact": str(fstar),
    "CPTP_fidelity_numeric": float(fstar),
    "strict_gap_lower_bound_exact": str(gap),
    "strict_gap_lower_bound_numeric": float(gap),
    "exact_reconstruction": True
}

root = Path(__file__).resolve().parent

(root/"weights_exact.json").write_text(
    json.dumps([
        {
            "k": k,
            "score": str(scores[k]),
            "weight": str(w[k])
        }
        for k in grid
    ], indent=2)+"\n"
)

(root/"verification.json").write_text(
    json.dumps(report, indent=2)+"\n"
)

print(json.dumps(report, indent=2))
print("PASS: exact positivity boundary and reconstruction.")
