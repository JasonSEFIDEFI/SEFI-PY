import sympy as S
from pathlib import Path
from time import perf_counter
from math import gcd

start = perf_counter()

print("=== CP098-T90C-R29CF ===")
print("EXACT POSITIVE MULTIPLIER SEARCH")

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

G = env["G"]

poly = S.Poly(G,x,s,t)

assert poly.degree(t) == 3
assert len(poly.terms()) == 63

content, primitive = poly.primitive()

if content < 0:
    primitive = -primitive

leading = S.Poly(
    S.Poly(primitive.as_expr(),t).nth(3),
    x,s
)

if all(c<0 for c in leading.coeffs()):
    primitive = -primitive

assert all(
    c>0 for c in S.Poly(
        S.Poly(primitive.as_expr(),t).nth(3),
        x,s
    ).coeffs()
)

assert all(
    c>0 for c in S.Poly(
        S.Poly(primitive.as_expr(),t).nth(0),
        x,s
    ).coeffs()
)

base = {
    powers:int(coefficient)
    for powers,coefficient in primitive.terms()
}

print("Original monomials =",len(base))
print("PASS: positive orientation")
print("PASS: exact integer representation")

print("\nSTAGE 2: sparse multiplication engine")

def multiply_linear(P,axis,scale):

    scale = S.Rational(scale)

    a = int(scale.p)
    d = int(scale.q)

    # Multiply by d*variable+a.
    # Both coefficients are positive.

    assert a>0 and d>0

    result = {}

    for powers,c in P.items():

        result[powers] = (
            result.get(powers,0)+a*c
        )

        shifted = list(powers)
        shifted[axis] += 1
        shifted = tuple(shifted)

        result[shifted] = (
            result.get(shifted,0)+d*c
        )

    return {
        powers:c
        for powers,c in result.items()
        if c
    }

def negative_count(P):

    return sum(
        1 for c in P.values()
        if c<0
    )

def as_expr(P):

    return S.Add(*[
        S.Integer(c)
        *x**powers[0]
        *s**powers[1]
        *t**powers[2]
        for powers,c in P.items()
    ])

for axis,var in enumerate((x,s,t)):

    for scale in (
        S.Rational(1,2),
        S.Integer(1),
        S.Integer(10)
    ):

        result = multiply_linear(
            base,axis,scale
        )

        expected = (
            primitive.as_expr()
            *(scale.q*var+scale.p)
        )

        assert S.expand(
            as_expr(result)-expected
        ) == 0

print("PASS: sparse multiplication identities")

print("\nSTAGE 3: original coefficient structure")

print(
    "Positive coefficients =",
    sum(1 for c in base.values() if c>0)
)

print(
    "Negative coefficients =",
    negative_count(base)
)

print("\nSTAGE 4: exact multiplier search")

# Positive scales chosen to cover
# several parameter magnitudes.
#
# These choices affect search efficiency,
# not the validity of any certificate.

scales = [
    S.Rational(1,10),
    S.Integer(1),
    S.Integer(10),
    S.Integer(30),
    S.Integer(100),
    S.Integer(1000)
]

MAX_STEPS = 24
MAX_TERMS = 20000

P = dict(base)

history = []

best_negative = negative_count(P)

certificate = None

for step in range(1,MAX_STEPS+1):

    best = None

    for axis in range(3):

        for scale in scales:

            candidate = multiply_linear(
                P,axis,scale
            )

            if len(candidate)>MAX_TERMS:
                continue

            negatives = negative_count(
                candidate
            )

            # Exact rational ranking.
            # No floating-point arithmetic.

            score = (
                S.Rational(
                    negatives,len(candidate)
                ),
                negatives,
                len(candidate)
            )

            if best is None or score<best[0]:

                best = (
                    score,
                    axis,
                    scale,
                    candidate
                )

    if best is None:

        print("STOP: search size limit")
        break

    score,axis,scale,P = best

    history.append(
        (axis,scale)
    )

    negatives = negative_count(P)

    best_negative = min(
        best_negative,negatives
    )

    print(
        "Step",step,
        "| variable =", (x,s,t)[axis],
        "| scale =",scale,
        "| terms =",len(P),
        "| negative =",negatives,
        "| fraction =",score[0],
        flush=True
    )

    if negatives == 0:

        certificate = dict(P)
        break

print("\nSTAGE 5: exact reconstruction")

W = S.Integer(1)

reconstructed = dict(base)

for axis,scale in history:

    W *= (
        scale.q*(x,s,t)[axis]
        +scale.p
    )

    reconstructed = multiply_linear(
        reconstructed,
        axis,
        scale
    )

assert reconstructed == P

print("Multiplier =",S.factor(W))
print("Multiplier degree =",len(history))
print("Final monomials =",len(P))
print("Final negative count =",negative_count(P))
print("Best negative count =",best_negative)

assert all(
    c>0 for c in S.Poly(
        W,x,s,t
    ).coeffs()
)

print("CERTIFIED: multiplier strictly positive")

print("\nSTAGE 6: independent polynomial verification")

# Use SymPy polynomial multiplication
# rather than the custom sparse engine.

WP = S.Poly(W,x,s,t)

independent = primitive*WP

assert dict(independent.terms()) == P

print("PASS: independent multiplication agreement")

print("\nSTAGE 7: global certificate classification")

if certificate is not None:

    assert len(certificate)>0

    assert all(
        c>0
        for c in certificate.values()
    )

    print(
        "CERTIFIED: W*G strictly positive "
        "after positive normalization"
    )

    print(
        "CERTIFIED: G strictly positive "
        "for x,s,t>0"
    )

    print(
        "CERTIFIED: no positive resultant root"
    )

    print(
        "CERTIFIED: regular and exceptional "
        "compatibility branches excluded"
    )

else:

    print("No positive multiplier certificate found.")

    print(
        "The finite multiplier search "
        "does not establish nonpositivity."
    )

    print(
        "Global compatibility remains unresolved."
    )

print("\n===== R29CF SUMMARY =====")

print("CUBIC RECONSTRUCTION: PASS")
print("SPARSE MULTIPLICATION: PASS")
print("POSITIVE MULTIPLIER DOMAIN: CERTIFIED")
print("EXACT MULTIPLIER SEARCH: COMPLETE")
print("INDEPENDENT PRODUCT VERIFICATION: PASS")

print(
    "GLOBAL STRICT POSITIVITY:",
    "CERTIFIED"
    if certificate is not None
    else "OPEN"
)

print(
    "RESTRICTED D-Q COMPATIBILITY LOCUS:",
    "EMPTY"
    if certificate is not None
    else "OPEN"
)

print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
