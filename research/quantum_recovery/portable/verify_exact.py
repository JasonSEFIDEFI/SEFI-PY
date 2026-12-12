from itertools import product, combinations
import sympy as s

I = s.I
Q = s.Rational
d = 4
t = Q(1, 4)

def clean(M):
    return M.applyfunc(s.simplify)

def equal(A, B):
    assert clean(A-B) == s.zeros(*A.shape)

# 1. Rank-two correlation witness

B = s.Matrix([
    [1, 0],
    [0, 1],
    [1/s.sqrt(2), 1/s.sqrt(2)],
    [1/s.sqrt(2), I/s.sqrt(2)]
])

X = clean(B*B.H)
P = clean(B*(B.H*B).inv()*B.H)

equal(P.H, P)
equal(P*P, P)

assert P.rank() == 2
assert X.rank() == 2
assert all(X[j,j] == 1 for j in range(d))

D = s.diag(*P.diagonal())
G = clean(s.eye(d) + t*(P-D))

assert all(G[j,j] == 1 for j in range(d))

print("Rank-two correlation witness: PASS")

# 2. Asymmetric saddle labels

labels = [(0,0), (1,0), (0,1), (2,2)]
pairs = list(combinations(range(d), 2))

def frequency(b, c):
    return tuple(
        (labels[b][j]-labels[c][j]) % 8
        for j in range(2)
    )

freqs = {
    frequency(b,c)
    for b in range(d)
    for c in range(d)
    if b != c
}

assert len(freqs) == 12
assert (0,0) not in freqs

print("Distinct signed Fourier frequencies: PASS")

# 3. Exact Fourier probability distribution

zeta = (1+I)/s.sqrt(2)

roots = [
    s.simplify(s.expand_complex(zeta**j))
    for j in range(8)
]

def chi(n, k):
    return roots[sum(a*b for a,b in zip(n,k)) % 8]

weights = []
reconstructed = s.zeros(d)

for k in product(range(8), repeat=2):

    u = s.Matrix([chi(n,k) for n in labels])

    correction = sum(
        G[b,c]*s.conjugate(u[b])*u[c]
        for b,c in pairs
    )

    w = s.simplify(
        (1+2*s.re(correction))/64
    )

    assert s.im(w) == 0

    weights.append(w)
    reconstructed += w*u*u.H

assert s.simplify(sum(weights)-1) == 0
equal(reconstructed, G)

# Exact analytical positivity bound

lower = (1-2*t*s.sqrt(3))/64

assert lower.is_positive

for w in weights:
    assert s.simplify(w-lower).is_nonnegative

print("Probability normalization: PASS")
print("Exact Fourier reconstruction: PASS")
print("Probability lower bound:", lower)

# 4. Exact primal-dual certificate

Y = clean(s.eye(d) + t*(s.eye(d)-D))
S = clean(Y-G)

equal(S, t*(s.eye(d)-P))
equal(S*X, s.zeros(d))

# P is an orthogonal projector.
# Therefore S = t(I-P) is positive semidefinite.

primal = s.simplify(s.trace(G*X)/d**2)
dual = s.simplify(s.trace(Y)/d**2)

assert primal == dual == Q(9,32)

print("Exact primal-dual optimum:", primal)

# 5. Quantitative unitary obstruction

epsilon = Q(1,10)
delta = 2*epsilon + epsilon**2

lower_product = (1-delta)**2
upper_product = 8*delta**2

assert lower_product > upper_product

margin = lower_product-upper_product
gap = t*epsilon**2/d**2
unitary_upper = primal-gap

assert margin == Q(2713,10000)
assert gap == Q(1,6400)
assert unitary_upper == Q(1799,6400)

print("Distance contradiction margin:", margin)
print("Certified strict gap:", gap)
print("Strict unitary upper bound:", unitary_upper)

print()
print("AQS-010A: PASS")
print("Historical certificates required: NONE")
print("Numerical optimization required: NONE")
print("Hardware validation: FALSE")
print("Scientific novelty established: FALSE")
