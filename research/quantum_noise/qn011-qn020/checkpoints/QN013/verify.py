from fractions import Fraction as Q
from pathlib import Path
import json

def apply_channel(K, A):
    return [
        [
            sum(
                w*M[i][a]*A[a][b]*M[j][b]
                for w,M in K
                for a in range(2)
                for b in range(2)
            )
            for j in range(2)
        ]
        for i in range(2)
    ]

def choi(K):
    # Input index first, output index second.
    return [
        [
            sum(
                w*M[i % 2][i // 2]*M[j % 2][j // 2]
                for w,M in K
            )
            for j in range(4)
        ]
        for i in range(4)
    ]

def rank(A):
    A = [[Q(x) for x in row] for row in A]
    r = 0

    for c in range(len(A[0])):
        pivot = next(
            (i for i in range(r,len(A)) if A[i][c]),
            None
        )

        if pivot is None:
            continue

        A[r],A[pivot] = A[pivot],A[r]

        p = A[r][c]
        A[r] = [x/p for x in A[r]]

        for i in range(len(A)):
            if i == r:
                continue

            v = A[i][c]
            A[i] = [
                x-v*y for x,y in zip(A[i],A[r])
            ]

        r += 1

    return r

def characterize(K):
    assert all(w >= 0 for w,M in K)

    J = choi(K)

    # Positive semidefiniteness follows directly
    # from the weighted outer-product construction.
    partial_trace = [
        [
            sum(J[2*i+a][2*j+a] for a in range(2))
            for j in range(2)
        ]
        for i in range(2)
    ]

    assert partial_trace == [[1,0],[0,1]]

    # Verify reconstruction on every matrix unit.
    for i in range(2):
        for j in range(2):
            E = [[Q(0),Q(0)],[Q(0),Q(0)]]
            E[i][j] = Q(1)

            reconstructed = [
                [J[2*i+a][2*j+b] for b in range(2)]
                for a in range(2)
            ]

            assert reconstructed == apply_channel(K,E)

    fidelity = (
        J[0][0]+J[0][3]+J[3][0]+J[3][3]
    ) / 4

    image_identity = apply_channel(K,[[1,0],[0,1]])

    return {
        "CPTP": True,
        "minimal_environment_dimension": rank(J),
        "entanglement_fidelity": str(fidelity),
        "unital": image_identity == [[1,0],[0,1]],
        "operator_basis_reconstruction": True,
        "choi_matrix": [
            [str(x) for x in row] for row in J
        ]
    }

I = [[Q(1),Q(0)],[Q(0),Q(1)]]
X = [[Q(0),Q(1)],[Q(1),Q(0)]]
Z = [[Q(1),Q(0)],[Q(0),Q(-1)]]

# Real representation of Y, up to a factor of i.
Y_real = [[Q(0),Q(-1)],[Q(1),Q(0)]]

# Phase damping.
phase = [
    (Q(9,16), I),
    (Q(7,16), Z)
]

# Amplitude damping with gamma = 3/4.
# Positive weights permit exact rational Kraus factors.
amplitude = [
    (Q(1), [[Q(1),Q(0)],[Q(0),Q(1,2)]]),
    (Q(3,4), [[Q(0),Q(1)],[Q(0),Q(0)]])
]

P = characterize(phase)
A = characterize(amplitude)

assert P["entanglement_fidelity"] == "9/16"
assert A["entanglement_fidelity"] == "9/16"

assert P["minimal_environment_dimension"] == 2
assert A["minimal_environment_dimension"] == 2

assert P["unital"]
assert not A["unital"]

def scale(M,s):
    return [[s*x for x in row] for row in M]

# Exact Bloch transformation identities.
assert apply_channel(phase,X) == scale(X,Q(1,8))
assert apply_channel(phase,Y_real) == scale(Y_real,Q(1,8))
assert apply_channel(phase,Z) == Z

assert apply_channel(amplitude,X) == scale(X,Q(1,2))
assert apply_channel(amplitude,Y_real) == scale(Y_real,Q(1,2))
assert apply_channel(amplitude,Z) == scale(Z,Q(1,4))

assert apply_channel(amplitude,I) == [
    [Q(7,4),Q(0)],
    [Q(0),Q(1,4)]
]

# Squared Hilbert-Schmidt distance between
# normalized Choi matrices.
JP = choi(phase)
JA = choi(amplitude)

distance_squared = sum(
    ((JP[i][j]-JA[i][j])/2)**2
    for i in range(4)
    for j in range(4)
)

assert distance_squared == Q(45,128)

result = {
    "checkpoint": "QN013",
    "status": "PASS",
    "phase_damping": P,
    "amplitude_damping": A,
    "identical_entanglement_fidelity": True,
    "identical_minimal_environment_dimension": True,
    "distinct_bloch_transformations": True,
    "normalized_choi_distance_squared": str(distance_squared)
}

Path("verification.json").write_text(
    json.dumps(result,indent=2) + "\n"
)

print(json.dumps(result,indent=2))
print("\nPASS: QN013 — General quantum channel geometry")
