import sympy as S
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from time import perf_counter
from math import lcm

start = perf_counter()

print("=== CP098-T90C-R29CI ===")
print("GENERALIZED WEIGHTED AM-GM CERTIFICATES")

folder = Path(__file__).resolve().parent

print("\nSTAGE 1: reconstruct verified polynomial")

source = folder / "CP098_T90C_R29CD.py"
text = source.read_text()

marker = 'print("\\nSTAGE 4: exact rational slice search")'

assert text.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

exec(
    compile(
        text.split(marker,1)[0],
        str(source),
        "exec"
    ),
    env
)

x,s,t = (
    env[name]
    for name in ("x","s","t")
)

variables = (x,s,t)

P = S.Poly(env["G"],*variables)

assert len(P.terms()) == 63
assert P.degree(t) == 3

_,P = P.primitive()

leading = S.Poly(
    S.Poly(P.as_expr(),t).nth(3),
    x,s
)

if all(c<0 for c in leading.coeffs()):
    P = -P

G = P.as_expr()

assert all(
    c>0 for c in S.Poly(
        S.Poly(G,t).nth(3),
        x,s
    ).coeffs()
)

assert all(
    c>0 for c in S.Poly(
        S.Poly(G,t).nth(0),
        x,s
    ).coeffs()
)

terms = dict(P.terms())

print("PASS: cubic reconstruction")

print("\nSTAGE 2: exact weighted certificate engine")

@lru_cache(maxsize=None)
def barycentric(vertices,target):

    n = len(vertices)

    # Solve an affinely independent
    # barycentric representation.

    matrix = S.Matrix([
        [v[i] for v in vertices]
        for i in range(3)
    ] + [[1]*n])

    rhs = S.Matrix(list(target)+[1])

    try:
        weights,parameters = (
            matrix.gauss_jordan_solve(rhs)
        )
    except ValueError:
        return None

    if parameters.rows:
        return None

    weights = tuple(weights)

    if not all(w>0 for w in weights):
        return None

    assert sum(weights)==1

    for i in range(3):
        assert sum(
            weight*vertex[i]
            for weight,vertex in zip(
                weights,vertices
            )
        ) == target[i]

    return weights


def integer_weights(weights):

    denominator = lcm(*[
        int(w.q) for w in weights
    ])

    powers = tuple(
        int(w*denominator)
        for w in weights
    )

    assert all(p>0 for p in powers)
    assert sum(powers)==denominator

    return denominator,powers


def capacity_power(coefficients,weights):

    denominator,powers = (
        integer_weights(weights)
    )

    capacity = S.prod(
        (coefficient/weight)**power
        for coefficient,weight,power in zip(
            coefficients,weights,powers
        )
    )

    return capacity,denominator


def certify(coefficients,weights,B):

    capacity,denominator = (
        capacity_power(
            coefficients,weights
        )
    )

    return capacity>=B**denominator


# Regression against ordinary AM-GM.

assert certify(
    (S.Integer(1),S.Integer(1)),
    (S.Rational(1,2),S.Rational(1,2)),
    S.Integer(2)
)

assert not certify(
    (S.Integer(1),S.Integer(1)),
    (S.Rational(1,2),S.Rational(1,2)),
    S.Integer(3)
)

print("PASS: exact weighted inequality engine")

print("\nSTAGE 3: reconstruct exposed faces")

directions = [
    (0,-1,-1),
    (1,1,1),
    (1,2,1),
    (2,3,2)
]

expected_sizes = [10,9,6,3]

def dot(a,b):
    return sum(i*j for i,j in zip(a,b))

faces = []

for direction,size in zip(
    directions,expected_sizes
):

    maximum = max(
        dot(e,direction)
        for e in terms
    )

    selected = {
        e:c for e,c in terms.items()
        if dot(e,direction)==maximum
    }

    assert len(selected)==size

    faces.append(selected)

print("PASS: four face supports reconstructed")

print("\nSTAGE 4: weighted decomposition search")

# Candidate discovery uses a numerical
# geometry filter for efficiency.
#
# Every accepted barycentric representation
# and inequality is independently verified
# with exact rational arithmetic.
#
# A failed numerical filter cannot prove
# nonexistence of a certificate.

import numpy as np

def candidate_geometry(vertices,target):

    matrix = np.array([
        [v[i] for v in vertices]
        for i in range(3)
    ] + [[1]*len(vertices)],dtype=float)

    rhs = np.array(
        list(target)+[1],
        dtype=float
    )

    weights,_,rank,_ = (
        np.linalg.lstsq(
            matrix,rhs,rcond=None
        )
    )

    if rank != len(vertices):
        return False

    if np.max(
        np.abs(matrix@weights-rhs)
    ) > 1e-8:
        return False

    return bool(
        np.all(weights>1e-9)
    )


def candidate_list(data,target,max_size):

    positive = sorted(
        e for e,c in data.items()
        if c>0
    )

    result = []

    for size in range(2,max_size+1):

        for vertices in combinations(
            positive,size
        ):

            if not all(
                min(v[i] for v in vertices)
                <=target[i]
                <=max(v[i] for v in vertices)
                for i in range(3)
            ):
                continue

            if not candidate_geometry(
                vertices,target
            ):
                continue

            weights = barycentric(
                vertices,target
            )

            if weights is not None:

                result.append(
                    (vertices,weights)
                )

    return result


def decomposition(original,label,max_size):

    data = dict(original)

    negative = [
        e for e,c in data.items()
        if c<0
    ]

    print("\n"+label,flush=True)
    print("Original terms =",len(data))
    print("Negative targets =",len(negative))

    catalog = {}

    for target in negative:

        catalog[target] = candidate_list(
            data,target,max_size
        )

        print(
            "Target",target,
            "| verified candidates =",
            len(catalog[target]),
            flush=True
        )

    negative.sort(
        key=lambda e:(
            len(catalog[e]),e
        )
    )

    history = []

    for target in negative:

        B = -data[target]

        if B<=0:
            continue

        best = None

        for vertices,weights in (
            catalog[target]
        ):

            available = tuple(
                data.get(v,S.Integer(0))
                for v in vertices
            )

            if not all(
                a>0 for a in available
            ):
                continue

            # Determine whether all available
            # coefficients can cover B.

            if not certify(
                available,weights,B
            ):
                continue

            # Find a sufficient common rational
            # allocation by exact bisection.

            low = S.Integer(0)
            high = S.Integer(1)

            for _ in range(20):

                mid = (low+high)/2

                allocation = tuple(
                    mid*a for a in available
                )

                if certify(
                    allocation,weights,B
                ):
                    high = mid
                else:
                    low = mid

            allocation = tuple(
                high*a for a in available
            )

            assert certify(
                allocation,weights,B
            )

            # Heuristic ranking only:
            # prefer consuming a smaller
            # fraction of available resources.

            score = (
                high*len(vertices),
                high,
                len(vertices)
            )

            if best is None or score<best[0]:

                best = (
                    score,
                    vertices,
                    weights,
                    allocation
                )

        if best is None:

            print(
                "Unresolved target =",target,
                flush=True
            )

            continue

        _,vertices,weights,allocation = best

        for vertex,amount in zip(
            vertices,allocation
        ):

            assert amount>0
            assert amount<=data[vertex]

            data[vertex] -= amount

        data[target] += B

        assert data[target]==0

        history.append((
            target,
            vertices,
            weights,
            allocation,
            B
        ))

        print(
            "Certified target =",target,
            "| support size =",len(vertices),
            "| weights =",weights,
            flush=True
        )

    print("\nExact certificate verification")

    reconstructed = dict(data)

    for (
        target,
        vertices,
        weights,
        allocation,
        B
    ) in history:

        assert all(
            weight>0 for weight in weights
        )

        assert sum(weights)==1

        for i in range(3):

            assert sum(
                weight*vertex[i]
                for weight,vertex in zip(
                    weights,vertices
                )
            ) == target[i]

        assert all(
            a>0 for a in allocation
        )

        assert B>0

        assert certify(
            allocation,weights,B
        )

        for vertex,amount in zip(
            vertices,allocation
        ):

            reconstructed[vertex] = (
                reconstructed.get(
                    vertex,S.Integer(0)
                )+amount
            )

        reconstructed[target] = (
            reconstructed.get(
                target,S.Integer(0)
            )-B
        )

    reconstructed = {
        e:c for e,c in reconstructed.items()
        if c!=0
    }

    assert reconstructed==original

    print("PASS: exact reconstruction")

    remaining_negative = {
        e:c for e,c in data.items()
        if c<0
    }

    remaining_positive = {
        e:c for e,c in data.items()
        if c>0
    }

    print("Weighted certificates =",len(history))

    print(
        "Remaining negative terms =",
        len(remaining_negative)
    )

    print(
        "Remaining positive terms =",
        len(remaining_positive)
    )

    for e,c in sorted(
        remaining_negative.items()
    ):

        print("Unresolved:",e,c)

    if not remaining_negative:

        if remaining_positive:

            print("CERTIFIED STRICTLY POSITIVE")
            return "STRICTLY POSITIVE"

        print("CERTIFIED NONNEGATIVE")
        return "NONNEGATIVE"

    print("CERTIFICATE INCOMPLETE")
    return "OPEN"


print("\nSTAGE 5: unresolved face certificates")

face_results = {}

# Faces 1 and 4 already have exact
# certificates in R29CH.
#
# Concentrate on the unresolved faces.

for index in (1,2):

    face_results[index+1] = decomposition(
        faces[index],
        "Face "+str(index+1),
        max_size=4
    )

print("\nSTAGE 6: full cubic certificate")

# Limit the full polynomial search
# to two- and three-vertex supports.
#
# Four-vertex enumeration is reserved
# for a subsequent checkpoint if needed.

full_result = decomposition(
    terms,
    "Full compatibility cubic",
    max_size=3
)

print("\n===== R29CI SUMMARY =====")

print("CUBIC RECONSTRUCTION: PASS")
print("WEIGHTED INEQUALITY ENGINE: PASS")
print("FACE RECONSTRUCTION: PASS")
print("EXACT CERTIFICATE VERIFICATION: PASS")

for index,result in face_results.items():

    print(
        "FACE "+str(index)+":",
        result
    )

print("FULL CUBIC:",full_result)

print(
    "GLOBAL STRICT POSITIVITY:",
    "CERTIFIED"
    if full_result=="STRICTLY POSITIVE"
    else "OPEN"
)

print(
    "RESTRICTED D-Q COMPATIBILITY LOCUS:",
    "EMPTY"
    if full_result=="STRICTLY POSITIVE"
    else "OPEN"
)

print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
