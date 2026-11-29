import sympy as S
from pathlib import Path
from itertools import product
from math import gcd
from functools import reduce
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CG ===")
print("NEWTON POLYTOPE ANALYSIS")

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

G = env["G"]

P = S.Poly(G,x,s,t)

assert P.degree(t) == 3
assert len(P.terms()) == 63

_,P = P.primitive()

a3 = S.Poly(
    S.Poly(P.as_expr(),t).nth(3),
    x,s
)

if all(c<0 for c in a3.coeffs()):
    P = -P

G = P.as_expr()

for degree in (0,3):

    assert all(
        c>0 for c in S.Poly(
            S.Poly(G,t).nth(degree),
            x,s
        ).coeffs()
    )

terms = {
    powers:int(c)
    for powers,c in P.terms()
}

support = tuple(terms)

negative = {
    powers:c
    for powers,c in terms.items()
    if c<0
}

print("Support size =",len(support))
print("Negative monomials =",len(negative))
print("PASS: verified polynomial reconstructed")

print("\nSTAGE 2: exact directional search")

def dot(a,b):
    return sum(i*j for i,j in zip(a,b))

def primitive_direction(direction):

    divisor = reduce(
        gcd,
        (abs(v) for v in direction)
    )

    return tuple(
        v//divisor for v in direction
    )

LIMIT = 12

directions = {
    primitive_direction(d)
    for d in product(
        range(-LIMIT,LIMIT+1),
        repeat=3
    )
    if any(d)
}

print("Primitive directions =",len(directions))

vertices = {}
faces = {}
negative_vertices = {}

for direction in sorted(directions):

    weights = {
        exponent:dot(exponent,direction)
        for exponent in support
    }

    maximum = max(weights.values())

    face = tuple(sorted(
        exponent
        for exponent,weight in weights.items()
        if weight == maximum
    ))

    if len(face)==1:

        exponent = face[0]

        vertices.setdefault(
            exponent,direction
        )

        if terms[exponent]<0:

            negative_vertices.setdefault(
                exponent,direction
            )

    else:

        faces.setdefault(face,direction)

print("Exposed vertices found =",len(vertices))
print("Distinct exposed faces =",len(faces))
print("Negative exposed vertices =",
      len(negative_vertices))

print("\nSTAGE 3: vertex classification")

for exponent,direction in sorted(
    vertices.items()
):

    coefficient = terms[exponent]

    print(
        "Exponent =",exponent,
        "| coefficient =",coefficient,
        "| direction =",direction,
        "| sign =",
        "POSITIVE" if coefficient>0 else "NEGATIVE"
    )

    assert all(
        dot(exponent,direction)
        > dot(other,direction)
        for other in support
        if other != exponent
    )

print("PASS: exact exposure inequalities")

print("\nSTAGE 4: face polynomial construction")

mixed_faces = []

for face,direction in faces.items():

    coefficients = [
        terms[exponent]
        for exponent in face
    ]

    if not any(c<0 for c in coefficients):
        continue

    face_poly = S.Add(*[
        terms[exponent]
        *x**exponent[0]
        *s**exponent[1]
        *t**exponent[2]
        for exponent in face
    ])

    mixed_faces.append(
        (face,direction,face_poly)
    )

print("Faces containing negative terms =",
      len(mixed_faces))

for index,(face,direction,F) in enumerate(
    mixed_faces,1
):

    print("\nFace",index)
    print("Direction =",direction)
    print("Monomials =",len(face))
    print("Face polynomial =",S.factor(F))

print("\nSTAGE 5: exact face sign search")

# Positive rational amplitudes.
# Negative values certify an asymptotic
# obstruction. Positive samples do not
# certify global face positivity.

values = [
    S.Rational(1,100),
    S.Rational(1,10),
    S.Rational(1,2),
    S.Integer(1),
    S.Integer(2),
    S.Integer(5),
    S.Integer(10),
    S.Integer(100)
]

obstruction = None
evaluations = 0

if negative_vertices:

    exponent,direction = next(
        iter(negative_vertices.items())
    )

    obstruction = (
        direction,
        (S.Integer(1),)*3
    )

    print("CERTIFIED: negative exposed vertex")

else:

    for face,direction,F in mixed_faces:

        for amplitudes in product(
            values,repeat=3
        ):

            xv,sv,tv = amplitudes

            value = sum(
                terms[e]
                *xv**e[0]
                *sv**e[1]
                *tv**e[2]
                for e in face
            )

            evaluations += 1

            if value<0:

                obstruction = (
                    direction,amplitudes
                )

                print("Negative face value =",value)
                print("Direction =",direction)
                print("Amplitudes =",amplitudes)

                break

        if obstruction is not None:
            break

print("Exact face evaluations =",evaluations)

print("\nSTAGE 6: asymptotic certification")

counterexample = None

if obstruction is not None:

    direction,amplitudes = obstruction

    R = S.Symbol("R",positive=True)

    weights = {
        exponent:dot(exponent,direction)
        for exponent in support
    }

    maximum = max(weights.values())
    minimum = min(weights.values())

    xv,sv,tv = amplitudes

    scaled = S.Add(*[
        coefficient
        *xv**exponent[0]
        *sv**exponent[1]
        *tv**exponent[2]
        *R**(weights[exponent]-minimum)
        for exponent,coefficient in terms.items()
    ])

    scaled = S.Poly(
        scaled,R,domain=S.QQ
    )

    assert scaled.degree() == maximum-minimum
    assert scaled.LC()<0

    print("Scaling polynomial =",scaled.as_expr())
    print("Leading coefficient =",scaled.LC())

    print("CERTIFIED: eventual negative sign")

    # Exact sufficient dominance bound:
    # for R>=1, all lower-degree terms
    # are bounded by their absolute
    # coefficient sum times R^(degree-1).

    lower_sum = sum(
        abs(c)
        for c in scaled.all_coeffs()[1:]
    )

    radius = (
        S.floor(
            lower_sum/abs(scaled.LC())
        )+2
    )

    assert radius>1
    assert scaled.eval(radius)<0

    point = tuple(
        amplitude*radius**power
        for amplitude,power in zip(
            amplitudes,direction
        )
    )

    assert all(v>0 for v in point)

    exact_value = G.subs(
        dict(zip((x,s,t),point)),
        simultaneous=True
    )

    assert exact_value<0

    counterexample = point

    print("Certified radius =",radius)
    print("Exact negative point =",point)
    print("Exact G value =",exact_value)

else:

    print("No asymptotic obstruction found.")
    print("Finite directional and face search only.")

print("\nSTAGE 7: positive-root consequence")

if counterexample is not None:

    xv,sv,tv = counterexample

    cubic = S.Poly(
        G.subs({x:xv,s:sv}),
        t,
        domain=S.QQ
    )

    assert cubic.degree()==3
    assert cubic.LC()>0
    assert cubic.eval(0)>0
    assert cubic.eval(tv)<0

    lower_roots = cubic.count_roots(0,tv)
    upper_roots = cubic.count_roots(tv,S.oo)

    assert lower_roots>=1
    assert upper_roots>=1

    print("Positive roots below witness =",lower_roots)
    print("Positive roots above witness =",upper_roots)

    print("CERTIFIED: positive resultant roots exist")
    print("CERTIFIED: global positivity disproven")

    # Determine whether any positive root
    # survives the exceptional U=0 branch.

    U = env["U"]
    y = env["y"]

    up = S.Poly(
        U.subs({x:xv,y:sv/xv}),
        t,
        domain=S.QQ
    )

    regular = cubic

    while regular.degree()>0:

        common = S.gcd(regular,up)

        if common.degree()==0:
            break

        regular = regular.exquo(common)

    regular_count = (
        regular.count_roots(0,S.oo)
        if regular.degree()>0 else 0
    )

    print("Regular positive roots =",regular_count)

    if regular_count>0:

        print("CERTIFIED: regular resultant roots exist")
        print("Original-system witness verification pending")

else:

    print("Positive-root existence remains unresolved.")

print("\n===== R29CG SUMMARY =====")
print("CUBIC RECONSTRUCTION: PASS")
print("EXACT DIRECTIONAL SEARCH: COMPLETE")
print("EXPOSED VERTEX VERIFICATION: PASS")
print("FACE POLYNOMIAL SEARCH: COMPLETE")

print(
    "GLOBAL STRICT POSITIVITY:",
    "DISPROVEN"
    if counterexample is not None
    else "OPEN"
)

print("ORIGINAL COMPATIBILITY LOCUS: OPEN")
print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
