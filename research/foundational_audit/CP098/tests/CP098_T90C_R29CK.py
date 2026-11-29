import sympy as S
from pathlib import Path
from itertools import combinations
from math import lcm
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CK ===")
print("LEADING COEFFICIENT POSITIVITY")
print("EXACT TWO-TERM OBSTRUCTION AUDIT")

folder = Path(__file__).resolve().parent

print("\nSTAGE 1: reconstruct alternative reduction")

source = folder / "CP098_T90C_R29CJ.py"
text = source.read_text()

marker = 'print("\\n===== R29CJ SUMMARY =====")'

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

x,r,v = (
    env[name]
    for name in ("x","r","v")
)

pn = env["pn"]
pd = env["pd"]

P = pn.as_expr()
D = pd.as_expr()

assert len(pn.terms()) == 65

negative = {
    e:c for e,c in pn.terms()
    if c<0
}

assert negative == {
    (4,6,1): -1539103157760,
    (4,5,2): -25843693453312
}

assert all(
    c>0 for c in pd.coeffs()
)

print("PASS: exact numerator reconstruction")
print("PASS: both negative terms reproduced")
print("CERTIFIED: denominator strictly positive")

print("\nSTAGE 2: coefficient decomposition in x")

PX = S.Poly(P,x)

degree = PX.degree()

print("Degree in x =",degree)

assert degree == 4

coefficients = {
    i:S.expand(PX.nth(i))
    for i in range(degree+1)
}

assert S.expand(
    sum(
        c*x**i
        for i,c in coefficients.items()
    )-P
) == 0

for i,c in coefficients.items():

    if c==0:
        print("x^",i,": zero",sep="")
        continue

    pc = S.Poly(c,r,v)

    positive_count = sum(
        1 for a in pc.coeffs()
        if a>0
    )

    negative_count = sum(
        1 for a in pc.coeffs()
        if a<0
    )

    print(
        "x^",i,
        "| positive =",positive_count,
        "| negative =",negative_count
    )

    if i<4:
        assert all(
            a>0 for a in pc.coeffs()
        )

print("PASS: exact coefficient reconstruction")
print("CERTIFIED: lower nonzero coefficients positive")

L = coefficients[4]

assert L != 0

_,LP = S.Poly(L,r,v).primitive()

Lprimitive = LP.as_expr()

print("\nLeading coefficient:")
print(S.factor(L))

print("\nPrimitive leading coefficient:")
print(Lprimitive)

print("\nSTAGE 3: inspect v-coefficient structure")

LV = S.Poly(Lprimitive,v)

for i in range(LV.degree()+1):

    ci = S.factor(LV.nth(i))

    print("v^",i,"=",ci)

print("\nSTAGE 4: exact weighted certificate search")

original = dict(
    S.Poly(Lprimitive,r,v).terms()
)

data = dict(original)

targets = sorted(
    e for e,c in data.items()
    if c<0
)

assert len(targets)==2

history = []

def weights_for(vertices,target):

    n = len(vertices)

    M = S.Matrix([
        [a[i] for a in vertices]
        for i in range(2)
    ]+[[1]*n])

    rhs = S.Matrix(list(target)+[1])

    try:
        weights,params = (
            M.gauss_jordan_solve(rhs)
        )
    except ValueError:
        return None

    if params.rows:
        return None

    weights = tuple(weights)

    if not all(w>0 for w in weights):
        return None

    assert sum(weights)==1

    for i in range(2):

        assert sum(
            w*a[i]
            for w,a in zip(weights,vertices)
        ) == target[i]

    return weights

def certify(amounts,weights,B):

    d = lcm(*[
        int(w.q) for w in weights
    ])

    powers = [
        int(w*d) for w in weights
    ]

    assert sum(powers)==d

    lhs = S.prod(
        (a/w)**p
        for a,w,p in zip(
            amounts,weights,powers
        )
    )

    return lhs >= B**d

for target in targets:

    B = -data[target]

    positives = sorted(
        e for e,c in data.items()
        if c>0
    )

    best = None
    candidates = 0
    feasible = 0

    for size in (2,3):

        for vertices in combinations(
            positives,size
        ):

            weights = weights_for(
                vertices,target
            )

            if weights is None:
                continue

            candidates += 1

            available = tuple(
                data[a] for a in vertices
            )

            if not certify(
                available,weights,B
            ):
                continue

            feasible += 1

            low = S.Integer(0)
            high = S.Integer(1)

            for _ in range(24):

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

            score = (
                high*size,
                high,
                size
            )

            if best is None or score<best[0]:

                best = (
                    score,
                    vertices,
                    weights,
                    allocation
                )

    print(
        "Target =",target,
        "| candidates =",candidates,
        "| feasible =",feasible
    )

    if best is None:

        print("Unresolved target:",target)
        continue

    _,vertices,weights,allocation = best

    for vertex,amount in zip(
        vertices,allocation
    ):

        assert 0<amount<=data[vertex]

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

    print("CERTIFIED: target controlled")
    print("Vertices =",vertices)
    print("Weights =",weights)
    print("Allocation =",allocation)

print("\nSTAGE 5: exact reconstruction")

reconstructed = dict(data)

for target,vertices,weights,allocation,B in history:

    assert sum(weights)==1
    assert all(w>0 for w in weights)
    assert all(a>0 for a in allocation)
    assert B>0

    for i in range(2):

        assert sum(
            w*a[i]
            for w,a in zip(weights,vertices)
        ) == target[i]

    assert certify(
        allocation,weights,B
    )

    for vertex,amount in zip(
        vertices,allocation
    ):

        reconstructed[vertex] = (
            reconstructed.get(vertex,0)
            +amount
        )

    reconstructed[target] = (
        reconstructed.get(target,0)-B
    )

reconstructed = {
    e:c for e,c in reconstructed.items()
    if c!=0
}

assert reconstructed==original

print("PASS: exact weighted reconstruction")

remaining_negative = {
    e:c for e,c in data.items()
    if c<0
}

remaining_positive = {
    e:c for e,c in data.items()
    if c>0
}

print("Weighted certificates =",len(history))
print("Remaining negative =",len(remaining_negative))
print("Remaining positive =",len(remaining_positive))

weighted_nonnegative = (
    not remaining_negative
)

weighted_strict = (
    weighted_nonnegative
    and bool(remaining_positive)
)

print("Weighted nonnegativity =",weighted_nonnegative)
print("Weighted strict positivity =",weighted_strict)

print("\nSTAGE 6: independent domain subdivisions")

a,b = S.symbols(
    "a b",
    positive=True
)

def coefficient_certificate(expr,variables):

    expr = S.cancel(expr)

    num,den = S.fraction(expr)

    np = S.Poly(num,*variables)
    dp = S.Poly(den,*variables)

    if all(c<0 for c in dp.coeffs()):
        np = -np
        dp = -dp

    assert S.cancel(
        np.as_expr()/dp.as_expr()-expr
    ) == 0

    npos = sum(
        1 for c in np.coeffs()
        if c>0
    )

    nneg = sum(
        1 for c in np.coeffs()
        if c<0
    )

    den_positive = all(
        c>0 for c in dp.coeffs()
    )

    certified = (
        den_positive
        and nneg==0
        and npos>0
    )

    return certified,npos,nneg

# For any positive split point q:
#
# r=q*a/(1+a) covers 0<r<q.
# r=q+a covers r>q.
# r=q is checked separately.
#
# v remains arbitrary and positive.

splits = [
    S.Rational(1,4),
    S.Rational(1,2),
    S.Integer(1),
    S.Integer(2),
    S.Integer(4),
    S.Integer(8),
    S.Integer(16)
]

domain_certified = False

for q in splits:

    lower = coefficient_certificate(
        Lprimitive.subs(r,q*a/(1+a)),
        (a,v)
    )

    upper = coefficient_certificate(
        Lprimitive.subs(r,q+a),
        (a,v)
    )

    boundary = coefficient_certificate(
        Lprimitive.subs(r,q),
        (v,)
    )

    print(
        "Split =",q,
        "| lower =",lower,
        "| upper =",upper,
        "| boundary =",boundary
    )

    if lower[0] and upper[0] and boundary[0]:

        domain_certified = True

        print(
            "CERTIFIED: complete positive r domain"
        )

        break

print("\nSTAGE 7: scaled admissible coordinates")

# Alternative parameterizations:
#
# v = positive_scale(r)*b
#
# For each fixed r>0, these maps
# cover every v>0.

scales = [
    r,
    r**2,
    1/r,
    (1+r),
    (1+r)**2,
    (1+r)**2/r,
    r/(1+r),
    r**2/(1+r)
]

scaled_certified = False

for scale in scales:

    assert S.ask(
        S.Q.positive(scale)
    ) is True

    result = coefficient_certificate(
        Lprimitive.subs(v,scale*b),
        (r,b)
    )

    print(
        "Scale =",scale,
        "| certificate =",result
    )

    if result[0]:

        scaled_certified = True

        print(
            "CERTIFIED: complete scaled positive domain"
        )

        break

print("\nSTAGE 8: global consequence")

leading_nonnegative = (
    weighted_nonnegative
    or domain_certified
    or scaled_certified
)

leading_strict = (
    weighted_strict
    or domain_certified
    or scaled_certified
)

lower_strict = any(
    c!=0
    for i,c in coefficients.items()
    if i<4
)

global_positive = (
    leading_strict
    or (
        leading_nonnegative
        and lower_strict
    )
)

if global_positive:

    print("CERTIFIED: full numerator strictly positive")
    print("CERTIFIED: denominator strictly positive")
    print("CERTIFIED: reduced compatibility cannot vanish")
    print("CERTIFIED: restricted D-Q locus empty")

else:

    print("Global certificate remains incomplete")

print("\n===== R29CK SUMMARY =====")

print("ALTERNATIVE REDUCTION RECONSTRUCTION: PASS")
print("NEGATIVE TERM REGRESSION: PASS")
print("COEFFICIENT DECOMPOSITION: PASS")
print("LOWER COEFFICIENT POSITIVITY: CERTIFIED")
print("WEIGHTED CERTIFICATE VERIFICATION: PASS")

print(
    "LEADING COEFFICIENT NONNEGATIVITY:",
    "CERTIFIED" if leading_nonnegative else "OPEN"
)

print(
    "LEADING COEFFICIENT STRICT POSITIVITY:",
    "CERTIFIED" if leading_strict else "OPEN"
)

print(
    "GLOBAL STRICT POSITIVITY:",
    "CERTIFIED" if global_positive else "OPEN"
)

print(
    "RESTRICTED D-Q COMPATIBILITY LOCUS:",
    "EMPTY" if global_positive else "OPEN"
)

print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
