import sympy as S
from pathlib import Path
from time import perf_counter
from itertools import combinations

start = perf_counter()

print("=== CP098-T90C-R29CH ===")
print("EXACT FACE POSITIVITY")
print("SQUARE DECOMPOSITION ANALYSIS")

folder = Path(__file__).resolve().parent

print("\nSTAGE 1: reconstruct verified cubic")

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
        S.Poly(G,t).nth(3),x,s
    ).coeffs()
)

terms = dict(P.terms())

print("PASS: cubic reconstruction")

print("\nSTAGE 2: reconstruct exposed faces")

directions = [
    (0,-1,-1),
    (1,1,1),
    (1,2,1),
    (2,3,2)
]

expected_sizes = [10,9,6,3]

def dot(a,b):
    return sum(i*j for i,j in zip(a,b))

def monomial(exponent):

    return S.prod(
        variable**power
        for variable,power in zip(
            variables,exponent
        )
    )

def face_polynomial(direction):

    maximum = max(
        dot(e,direction)
        for e in terms
    )

    selected = {
        e:c
        for e,c in terms.items()
        if dot(e,direction)==maximum
    }

    expr = S.Add(*[
        c*monomial(e)
        for e,c in selected.items()
    ])

    return selected,S.factor(expr)

faces = []

for index,direction in enumerate(
    directions,1
):

    selected,F = face_polynomial(
        direction
    )

    assert len(selected) == (
        expected_sizes[index-1]
    )

    assert any(
        c<0 for c in selected.values()
    )

    faces.append(F)

    print("\nFace",index)
    print("Direction =",direction)
    print("Monomials =",len(selected))
    print("Polynomial =",F)

print("PASS: all four reported faces reconstructed")

print("\nSTAGE 3: exact Face 4 certificate")

F4 = (
    2310144*t**2
    -521664*t*x
    +29791*x**2
)

ratio = S.cancel(faces[3]/F4)

rp = S.Poly(ratio,*variables)

assert len(rp.terms()) == 1
assert rp.terms()[0][1]>0

A = S.Integer(2310144)
B = S.Integer(521664)
C = S.Integer(29791)

delta = 4*A*C-B**2

print("4*A*C-B^2 =",delta)

assert delta>0

square = A*(
    t-B*x/(2*A)
)**2

remainder = delta*x**2/(4*A)

assert S.expand(
    F4-square-remainder
) == 0

print("Square term =",square)
print("Positive remainder =",remainder)

print("CERTIFIED: Face 4 strictly positive")

print("\nSTAGE 4: general exact AM-GM engine")

# For exponent vectors a,b,m satisfying
#
#     a+b = 2*m
#
# and positive coefficients A,C,
#
# A*X^a + C*X^b - B*X^m >= 0
#
# whenever 4*A*C >= B^2.
#
# This is an exact square certificate:
#
# (sqrt(A*X^a)-sqrt(C*X^b))^2
# +(2*sqrt(A*C)-B)*X^m.
#
# We use rational coefficient allocations
# to avoid approximate arithmetic.

def pair_candidates(data,target):

    positives = [
        e for e,c in data.items()
        if c>0
    ]

    result = []

    for a,c in combinations(positives,2):

        if all(
            i+j==2*k
            for i,j,k in zip(a,c,target)
        ):

            result.append((a,c))

    return result

def certificate_search(expr,label):

    original = dict(
        S.Poly(
            S.expand(expr),
            *variables
        ).terms()
    )

    data = dict(original)

    history = []

    negative_targets = sorted(
        (
            e for e,c in data.items()
            if c<0
        ),
        key=lambda e: (
            len(pair_candidates(data,e)),
            e
        )
    )

    print("\n",label,sep="")
    print("Original terms =",len(original))
    print("Negative targets =",len(negative_targets))

    for target in negative_targets:

        if data.get(target,0)>=0:
            continue

        needed = -data[target]

        candidates = pair_candidates(
            data,target
        )

        print(
            "Target =",target,
            "| candidate pairs =",len(candidates)
        )

        # Largest exact capacity first.

        candidates.sort(
            key=lambda pair: (
                data[pair[0]]*data[pair[1]]
            ),
            reverse=True
        )

        for a,c in candidates:

            Amax = data.get(a,0)
            Cmax = data.get(c,0)

            if Amax<=0 or Cmax<=0:
                continue

            # First attempt to cancel the
            # entire remaining negative term.

            if 4*Amax*Cmax >= needed**2:

                # Allocate only the coefficients
                # necessary for an exact square.

                Ause = Amax
                Cuse = needed**2/(4*Ause)

                assert Cuse<=Cmax

                Buse = needed

            else:

                # Rational lower bound on
                # the pair's AM-GM capacity.

                capacity = S.sqrt(
                    4*Amax*Cmax
                )

                Buse = S.floor(capacity)

                if Buse<=0:
                    continue

                Ause = Amax
                Cuse = Buse**2/(4*Ause)

                assert Cuse<=Cmax

            assert Ause>0
            assert Cuse>0
            assert Buse>0

            assert (
                4*Ause*Cuse-Buse**2
            ) == 0

            data[a] -= Ause
            data[c] -= Cuse
            data[target] += Buse

            history.append(
                (
                    a,c,target,
                    Ause,Cuse,Buse
                )
            )

            needed = -data[target]

            if needed==0:
                break

        print(
            "Remaining negative coefficient =",
            min(data[target],0)
        )

    print("\nVerifying exact decomposition")

    reconstructed = dict(data)

    for a,c,m,Ause,Cuse,Buse in history:

        assert all(
            i+j==2*k
            for i,j,k in zip(a,c,m)
        )

        assert Ause>0
        assert Cuse>0
        assert Buse>0

        assert (
            4*Ause*Cuse-Buse**2
        ) == 0

        reconstructed[a] = (
            reconstructed.get(a,0)+Ause
        )

        reconstructed[c] = (
            reconstructed.get(c,0)+Cuse
        )

        reconstructed[m] = (
            reconstructed.get(m,0)-Buse
        )

    reconstructed = {
        e:c
        for e,c in reconstructed.items()
        if c!=0
    }

    assert reconstructed == original

    print("PASS: exact coefficient reconstruction")
    print("Certified square terms =",len(history))

    remaining_negative = {
        e:c
        for e,c in data.items()
        if c<0
    }

    remaining_positive = {
        e:c
        for e,c in data.items()
        if c>0
    }

    print(
        "Remaining negative terms =",
        len(remaining_negative)
    )

    print(
        "Remaining positive terms =",
        len(remaining_positive)
    )

    if not remaining_negative:

        if remaining_positive:

            print(
                "CERTIFIED STRICTLY POSITIVE"
            )

            return "STRICTLY POSITIVE"

        print(
            "CERTIFIED NONNEGATIVE"
        )

        return "NONNEGATIVE"

    print("Certificate incomplete")

    for exponent,coefficient in sorted(
        remaining_negative.items()
    ):

        print(
            "Unresolved term:",
            exponent,
            coefficient
        )

    return "OPEN"

print("\nSTAGE 5: exact face decomposition")

results = {}

for index,F in enumerate(faces,1):

    _,primitive = S.Poly(
        F,*variables
    ).primitive()

    results[index] = certificate_search(
        primitive.as_expr(),
        "Face "+str(index)
    )

# Face 4 already has an independent
# direct completion-of-squares proof.

results[4] = "STRICTLY POSITIVE"

print("\nSTAGE 6: full cubic decomposition")

full_result = certificate_search(
    G,
    "Full compatibility cubic"
)

print("\n===== R29CH SUMMARY =====")

print("CUBIC RECONSTRUCTION: PASS")
print("FACE RECONSTRUCTION: PASS")
print("FACE 4 DIRECT CERTIFICATE: PASS")
print("EXACT SQUARE DECOMPOSITION: VERIFIED")

for index,result in results.items():

    print(
        "FACE "+str(index)+":",
        result
    )

print(
    "FULL CUBIC:",
    full_result
)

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
