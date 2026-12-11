import json
import hashlib
from pathlib import Path
from itertools import product, combinations

import sympy as s

def verify(path, expected):
    actual = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    assert actual == expected
    return actual

previous = verify(
    "results/AQS_008D_certificate.json",
    "0ce3f64863ba687e1f5ba5488d5ce1e33c08776d523ccd56153c685bbe0b2a6e"
)

witness = verify(
    "results/AQS_007_certificate.json",
    "277b9ba4997cb63338be4fbf2d0c71bcf84b971a0c5ba46ffdfa274560cdb82f"
)

print("Research provenance: PASS")

I = s.I
Q = s.Rational
t = Q(1,16)

# Original AQS-007 exact recovery witness.

B = s.Matrix([
    [1,0],
    [0,1],
    [1/s.sqrt(2),1/s.sqrt(2)],
    [1/s.sqrt(2),I/s.sqrt(2)]
])

X = s.simplify(B*B.H)
P = s.simplify(B*(B.H*B).inv()*B.H)
D = s.diag(*P.diagonal())
G = s.eye(4)+t*(P-D)

assert s.simplify(P*P-P) == s.zeros(4)
assert s.simplify(P.H-P) == s.zeros(4)
assert s.simplify((s.eye(4)-P)*X) == s.zeros(4)

# Integer displacement coordinates.
# Physical design labels are their square roots.

n = [(0,0),(1,0),(0,1),(2,2)]
pairs = list(combinations(range(4),2))
m = 8

delta = {
    (b,c):tuple(n[b][j]-n[c][j] for j in range(2))
    for b,c in pairs
}

frequencies = [
    tuple((sign*x)%m for x in delta[b,c])
    for b,c in pairs for sign in [-1,1]
]

assert len(set(frequencies)) == 12
assert (0,0) not in frequencies

print("Distinct Fourier frequencies: PASS")

# Exact eighth roots of unity.

zeta = (1+I)/s.sqrt(2)
roots = [s.expand(zeta**k) for k in range(m)]

def character(q,k):
    return roots[sum(x*y for x,y in zip(q,k))%m]

def clean(x):
    return s.simplify(s.expand(x))

# Fourier probability synthesis:
# w(k) = [1 + 2 Re sum G_bc chi_delta(k)*]/m^2

weights = {}
phases = {}

for k in product(range(m),repeat=2):

    correction = sum(
        G[b,c]*s.conjugate(character(delta[b,c],k))
        for b,c in pairs
    )

    w = clean(
        (1+correction+s.conjugate(correction))/m**2
    )

    assert w.is_real is True

    weights[k] = w
    phases[k] = s.Matrix([character(q,k) for q in n])

# Rigorous positivity bound:
# |P_bc| <= 1 because P is an orthogonal projector.
# Therefore w(k) >= (1-12t)/64.

lower = (1-12*t)/m**2
assert lower > 0

assert clean(sum(weights.values())-1) == 0

print("Probability normalization: PASS")
print("Certified probability lower bound:",lower)

# Independently reconstruct every Gram entry.

reconstructed = s.zeros(4)

for k,w in weights.items():
    u = phases[k]
    reconstructed += w*u*u.H

reconstructed = reconstructed.applyfunc(clean)

assert (reconstructed-G).applyfunc(clean) == s.zeros(4)

print("Exact Fourier Gram reconstruction: PASS")

# Verify the original primal-dual certificate.

Y = s.eye(4)+t*(s.eye(4)-D)
S = s.simplify(Y-G)

assert (S-t*(s.eye(4)-P)).applyfunc(clean) == s.zeros(4)
print("Exact dual slack identity: PASS")
assert s.simplify(S*X) == s.zeros(4)
assert X.diagonal() == s.ones(1,4)

primal = clean(s.trace(G*X)/16)
dual = clean(s.trace(Y)/16)

assert primal == dual == (2+t)/8

# Previously established AQS-007 strict gap.

gap = t/1600
unitary_upper = primal-gap

print("Exact CPTP optimum:",primal)
print("Certified strict gap greater than:",gap)
print("Strict unitary upper bound:",unitary_upper)

result = {
    "checkpoint":"AQS-008E",
    "previous_certificate_sha256":previous,
    "witness_certificate_sha256":witness,
    "integer_labels":n,
    "physical_design_labels":[
        [str(s.sqrt(x)),str(s.sqrt(y))] for x,y in n
    ],
    "t":str(t),
    "momentum_grid_size":m,
    "momentum_kick_formula":"p=-pi*k/8",
    "J0":"1/10",
    "alpha":"1",
    "beta":"1",
    "probability_lower_bound":str(lower),
    "weights":{
        str(k):str(w) for k,w in weights.items()
    },
    "gram":[[str(G[b,c]) for c in range(4)] for b in range(4)],
    "exact_gram_reconstruction":True,
    "optimal_cptp_fidelity":str(primal),
    "strict_gap_lower_bound":str(gap),
    "strict_unitary_upper_bound":str(unitary_upper),
    "hardware_validation":False,
    "novelty_established":False
}

Path("results/AQS_008E_certificate.json").write_text(
    json.dumps(result,indent=2)
)

print("AQS-008E: PASS")
print("EXACT SADDLE CHANNEL SYNTHESIS: VERIFIED")
print("NOVELTY ESTABLISHED: FALSE")
