import sympy as S
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BW ===", flush=True)
print("PRODUCT COORDINATE CONSISTENCY REDUCTION")

x, y, t, s = S.symbols(
    "x y t s", positive=True
)

print("\nSTAGE 1: reconstruct certified polynomials")

A = 3664531328*x**2*y

B = -961*y*(
    1605632*x**3*y**2
    - 476656*x**3*y
    - 802816*x**2*y**2
    + 82661376*x**2*y
    - 19393941*x**2
    - 41330688*x*y
    + 1063896192*x
    - 531948096
)

C = (112*x*y+2883)**4

alpha = 29791*x*(
    3552*x**2*y**2
    - 89373*x**2*y
    + 3398096*x*y
    + 66493512
)

beta = -2*(112*x*y+2883)**2*(
    37632*x**2*y**2
    - 29791*x**2*y
    + 2260272*x*y
    + 33246756
)

G = A*t**2+B*t+C
L = alpha*t+beta

print("G =", G)
print("L =", L)

print("\nSTAGE 2: exact coordinate transformation")

def transform(expr):
    return S.factor(
        S.cancel(expr.subs(y, s/x))
    )

GS = transform(G)
LS = transform(L)

assert S.cancel(
    GS.subs(s, x*y)-G
) == 0

assert S.cancel(
    LS.subs(s, x*y)-L
) == 0

print("PASS: invertible positive-coordinate map")

AS = transform(A)
BS = transform(B)
CS = transform(C)

aS = transform(alpha)
bS = transform(beta)

print("A =", AS)
print("B =", BS)
print("C =", CS)
print("alpha =", aS)
print("beta =", bS)

print("\nSTAGE 3: exceptional branch")

# Remove strictly nonzero factors.

U = S.cancel(aS/(29791*x))

V = S.cancel(
    bS/(-2*(112*s+2883)**2)
)

print("U =", S.factor(U))
print("V =", S.factor(V))

assert S.Poly(U, x).degree() == 1
assert S.Poly(V, x).degree() == 1

xU = S.factor(S.solve(U, x)[0])
xV = S.factor(S.solve(V, x)[0])

print("alpha zero at x =", xU)
print("beta zero at x =", xV)

difference = S.factor(
    S.cancel(xV-xU)
)

print("Exceptional root difference =", difference)

N, Den = S.fraction(difference)

NP = S.Poly(N, s)
DP = S.Poly(Den, s)

def uniform_sign(poly):

    coeffs = poly.coeffs()

    if all(c > 0 for c in coeffs):
        return 1

    if all(c < 0 for c in coeffs):
        return -1

    return 0

signN = uniform_sign(NP)
signD = uniform_sign(DP)

if signN and signD:

    sign = signN*signD

    print(
        "CERTIFIED exceptional root difference:",
        "POSITIVE" if sign > 0 else "NEGATIVE"
    )

    print("CERTIFIED: alpha=beta=0 impossible")

else:

    print("Exceptional branch requires further analysis")

print("\nSTAGE 4: positive t domain")

T = S.factor(
    S.cancel(-bS/aS)
)

print("t =", T)

print("Positive t requires U and V")
print("to have the same nonzero sign.")

print("\nSTAGE 5: reduced consistency polynomial")

R = S.factor(
    AS*bS**2
    - BS*aS*bS
    + CS*aS**2
)

direct = S.factor(
    S.resultant(GS, LS, t)
)

assert S.cancel(R-direct) == 0

print("PASS: exact resultant identity")

RN, RD = S.fraction(R)

constant, factors = S.factor_list(RN)

print("Resultant constant =", constant)
print("Resultant denominator =", RD)

mixed = []

for factor, multiplicity in factors:

    poly = S.Poly(factor, x, s)

    print("\nFactor =", factor)
    print("Multiplicity =", multiplicity)
    print("Degree x =", poly.degree(x))
    print("Degree s =", poly.degree(s))
    print("Total degree =", poly.total_degree())
    print("Monomial count =", len(poly.terms()))

    sign = uniform_sign(poly)

    if sign:

        print(
            "CERTIFIED SIGN:",
            "POSITIVE" if sign > 0 else "NEGATIVE"
        )

    else:

        print("MIXED COEFFICIENT SIGNS")
        mixed.append(factor)

print("\nSTAGE 6: nontrivial coefficient structure")

for factor in mixed:

    poly = S.Poly(factor, x)

    print("Degree in x =", poly.degree())

    for powers, coefficient in poly.terms():

        coefficient = S.factor(coefficient)

        print(
            "x^"+str(powers[0]),
            "=",
            coefficient
        )

        cp = S.Poly(coefficient, s)

        sign = uniform_sign(cp)

        print(
            "Coefficient sign:",
            "POSITIVE" if sign > 0 else
            "NEGATIVE" if sign < 0 else
            "MIXED"
        )

print("\nSTAGE 7: exact rational sign diagnostics")

samples = [
    S.Rational(1, 10),
    S.Rational(1, 2),
    S.Integer(1),
    S.Integer(2),
    S.Integer(5),
    S.Integer(10),
    S.Integer(20),
    S.Integer(50),
    S.Integer(100),
    S.Integer(200),
    S.Integer(500),
    S.Integer(1000)
]

positive = 0
negative = 0
zero = 0
excluded = 0

first = {}

for xv in samples:

    for sv in samples:

        subs = {x: xv, s: sv}

        av = aS.subs(subs)
        bv = bS.subs(subs)

        if av == 0:

            excluded += 1
            continue

        tv = S.cancel(-bv/av)

        if tv <= 0:

            excluded += 1
            continue

        residual = S.cancel(
            GS.subs({
                x: xv,
                s: sv,
                t: tv
            })
        )

        sign = int(S.sign(residual))

        if sign > 0:
            positive += 1
        elif sign < 0:
            negative += 1
        else:
            zero += 1

        if sign not in first:

            first[sign] = (xv, sv, tv, residual)

print("Positive residual samples:", positive)
print("Negative residual samples:", negative)
print("Exact zero samples:", zero)
print("Excluded samples:", excluded)

for sign, values in sorted(first.items()):

    xv, sv, tv, residual = values

    print("\nSign =", sign)
    print("x =", xv)
    print("s =", sv)
    print("t =", tv)
    print("Residual =", residual)

print("\n===== R29BW SUMMARY =====")
print("COORDINATE EQUIVALENCE: PASS")
print("RESULTANT IDENTITY: PASS")
print("EXCEPTIONAL BRANCH: ANALYZED")
print("POSITIVE ROOT DOMAIN: REDUCED")
print("EXACT SIGN DIAGNOSTICS: COMPLETE")
print("GLOBAL CONSISTENCY CLASSIFICATION: OPEN")
print("FULL DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start, 3)
)
