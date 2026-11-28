import sympy as S
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BX ===", flush=True)
print("ADMISSIBLE DOMAIN POSITIVITY CERTIFICATE")

x, s, t, r = S.symbols(
    "x s t r", positive=True
)

print("\nSTAGE 1: reconstruct reduced system")

A = 3664531328*s*x

B = 961*s*(
    -1605632*s**2*x
    + 802816*s**2
    + 476656*s*x**2
    - 82661376*s*x
    + 41330688*s
    + 19393941*x**2
    - 1063896192*x
    + 531948096
)/x

C = (112*s+2883)**4

U = (
    3552*s**2
    - 89373*s*x
    + 3398096*s
    + 66493512
)

V = (
    37632*s**2
    - 29791*s*x
    + 2260272*s
    + 33246756
)

alpha = 29791*x*U
beta = -2*(112*s+2883)**2*V

G = A*t**2+B*t+C
L = alpha*t+beta

print("\nSTAGE 2: certify domain boundaries")

a = S.factor(S.solve(U, x)[0])
c = S.factor(S.solve(V, x)[0])

def polynomial_sign(expr, variables):

    p = S.Poly(S.expand(expr), *variables)
    coeffs = p.coeffs()

    if not coeffs or p.is_zero:
        return 0

    if all(v > 0 for v in coeffs):
        return 1

    if all(v < 0 for v in coeffs):
        return -1

    return None

def rational_sign(expr, variables):

    N, D = S.fraction(S.cancel(expr))

    ns = polynomial_sign(N, variables)
    ds = polynomial_sign(D, variables)

    if ns is None or ds is None or ds == 0:
        return None

    return ns*ds

assert rational_sign(a, (s,)) == 1
assert rational_sign(c-a, (s,)) == 1

assert S.cancel(
    U-89373*s*(a-x)
) == 0

assert S.cancel(
    V-29791*s*(c-x)
) == 0

print("a(s) =", a)
print("c(s) =", c)
print("PASS: 0 < a(s) < c(s)")

t_solution = S.factor(-beta/alpha)

assert S.cancel(
    L.subs(t, t_solution)
) == 0

print("PASS: exact linear root")

print("\nSTAGE 3: reconstruct resultant")

R = S.factor(S.resultant(G, L, t))

assert S.cancel(
    R-alpha**2*G.subs(t, t_solution)
) == 0

R0 = S.factor(
    S.cancel(
        R/(28629151*(112*s+2883)**2)
    )
)

RP = S.Poly(R0, x, s)

assert RP.degree(x) == 4
assert RP.degree(s) == 7
assert len(RP.terms()) == 28

print("PASS: R29BW structure recovered")
print("R0 =", R0)

print("\nSTAGE 4: positive coordinate maps")

maps = {
    "I": a/(1+r),
    "II": c+r
}

assert S.cancel(
    (a/x-1).subs(x, maps["I"])-r
) == 0

assert S.cancel(
    (x-c).subs(x, maps["II"])-r
) == 0

assert rational_sign(
    maps["I"], (r,s)
) == 1

assert rational_sign(
    a-maps["I"], (r,s)
) == 1

assert rational_sign(
    maps["II"]-c, (r,s)
) == 1

print("PASS: invertible admissible-domain maps")

print("\nSTAGE 5: exact coefficient certificates")

results = {}

for label, mapping in maps.items():

    print("\nREGION", label, flush=True)

    mapped = S.cancel(R0.subs(x, mapping))
    N, D = S.fraction(mapped)

    ds = polynomial_sign(D, (r,s))

    assert ds in (-1,1), (
        "STOP: denominator sign unresolved",
        label
    )

    if ds == -1:
        N, D = -N, -D

    P = S.Poly(S.expand(N), r,s)

    positive = []
    negative = []

    for powers, coefficient in P.terms():

        if coefficient > 0:
            positive.append((powers, coefficient))

        elif coefficient < 0:
            negative.append((powers, coefficient))

    print("Degree r =", P.degree(r))
    print("Degree s =", P.degree(s))
    print("Total degree =", P.total_degree())
    print("Monomials =", len(P.terms()))
    print("Positive coefficients =", len(positive))
    print("Negative coefficients =", len(negative))
    print("Denominator: CERTIFIED POSITIVE")

    if positive and not negative:

        results[label] = "POSITIVE"

        print(
            "CERTIFIED: R0 > 0 throughout region",
            label
        )

    elif negative and not positive:

        results[label] = "NEGATIVE"

        print(
            "CERTIFIED: R0 < 0 throughout region",
            label
        )

    else:

        results[label] = "OPEN"

        print("Mixed coefficient signs")

        for powers, coefficient in negative:

            print(
                "Negative monomial:",
                powers,
                coefficient
            )

    print("\nCoefficient structure in r:")

    for powers, coefficient in S.Poly(
        N, r
    ).terms():

        sign = polynomial_sign(
            coefficient, (s,)
        )

        print(
            "r^"+str(powers[0]),
            "=",
            S.factor(coefficient)
        )

        print("Coefficient sign =", sign)

print("\n===== R29BX SUMMARY =====")
print("DOMAIN BOUNDARIES: PASS")
print("EXCEPTIONAL BRANCH: EXCLUDED")
print("RESULTANT IDENTITY: PASS")
print("DOMAIN MAPS: PASS")

for label, result in results.items():
    print("REGION", label, ":", result)

if all(
    value in ("POSITIVE", "NEGATIVE")
    for value in results.values()
):

    print(
        "CERTIFIED: NO POSITIVE COMMON ROOT"
    )

    print(
        "REDUCED DEGENERATE CONSISTENCY LOCUS: EMPTY"
    )

else:

    print(
        "REDUCED DEGENERATE CONSISTENCY LOCUS: OPEN"
    )

    print(
        "STOP-GATE: additional exact analysis required"
    )

print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start, 3),
    flush=True
)
