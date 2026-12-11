import json
import ast
import hashlib
from pathlib import Path
import sympy as s

def load(path, expected):
    p = Path(path)
    assert hashlib.sha256(p.read_bytes()).hexdigest() == expected
    return json.loads(p.read_text())

old = load(
    "results/AQS_008E_certificate.json",
    "654b03511c045c275be0cefc990a3ce1085666a1e469d8531a4fcd3bae4f914b"
)

load(
    "results/AQS_008F_certificate.json",
    "e1bec2d3b17a00030d4ca135ac05fbd9e6789fd82b600cc4a33c793e9f648e6b"
)

print("Research provenance: PASS")

Q = s.Rational
t = Q(1,4)
uniform = Q(1,64)
scale = t/s.sympify(old["t"])
clean = lambda x: s.simplify(s.expand(x))

# Fourier probabilities depend affinely on t.

weights = {
    ast.literal_eval(k): clean(
        uniform + scale*(s.sympify(w)-uniform)
    )
    for k,w in old["weights"].items()
}

lower = (1-2*t*s.sqrt(3))/64

assert lower.is_positive is True
assert clean(sum(weights.values())-1) == 0

for w in weights.values():
    assert clean(w-lower).is_nonnegative is True

print("Improved exact positivity bound:", lower)
print("Probability normalization: PASS")

# Independently reconstruct the new Gram matrix.

n = old["integer_labels"]
zeta = (1+s.I)/s.sqrt(2)
roots = [clean(zeta**k) for k in range(8)]
G = s.zeros(4)

for k,w in weights.items():
    u = s.Matrix([
        roots[sum(x*y for x,y in zip(q,k))%8]
        for q in n
    ])
    G += w*u*u.H

G = G.applyfunc(clean)

B = s.Matrix([
    [1,0],
    [0,1],
    [1/s.sqrt(2),1/s.sqrt(2)],
    [1/s.sqrt(2),s.I/s.sqrt(2)]
])

X = B*B.H
P = (B*(B.H*B).inv()*B.H).applyfunc(clean)
D = s.diag(*P.diagonal())

assert (P*P-P).applyfunc(clean) == s.zeros(4)
assert (P.H-P).applyfunc(clean) == s.zeros(4)
assert s.trace(P) == 2

target = s.eye(4)+t*(P-D)

assert (G-target).applyfunc(clean) == s.zeros(4)

print("Exact strengthened Gram reconstruction: PASS")

Y = s.eye(4)+t*(s.eye(4)-D)
S = Y-G

assert (S-t*(s.eye(4)-P)).applyfunc(clean) == s.zeros(4)
assert (S*X).applyfunc(clean) == s.zeros(4)

primal = clean(s.trace(G*X)/16)
dual = clean(s.trace(Y)/16)

assert primal == dual == Q(9,32)

gap = t/1600
upper = primal-gap

assert gap == Q(1,6400)
assert upper == Q(1799,6400)

result = {
    "checkpoint":"AQS-008G",
    "t":str(t),
    "momentum_outcomes":len(weights),
    "probability_lower_bound":str(lower),
    "weights":{str(k):str(w) for k,w in weights.items()},
    "gram":[[str(G[i,j]) for j in range(4)] for i in range(4)],
    "exact_cptp_optimum":str(primal),
    "strict_unitary_upper_bound":str(upper),
    "strict_gap_lower_bound":str(gap),
    "certified_gap_improvement_factor":4,
    "hardware_validation":False,
    "novelty_established":False
}

Path("results/AQS_008G_certificate.json").write_text(
    json.dumps(result,indent=2)
)

print("Exact CPTP optimum:",primal)
print("Strict unitary upper bound:",upper)
print("Certified gap greater than:",gap)
print("AQS-008G: PASS")
