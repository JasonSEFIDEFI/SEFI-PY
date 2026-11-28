import sympy as S
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BY ===", flush=True)
print("INDEPENDENT RESULTANT-FREE CERTIFICATE")

w, rho, z, b = S.symbols(
    "w rho z b", real=True
)

x, y, s, t, r = S.symbols(
    "x y s t r", positive=True
)

print("\nSTAGE 1: original family expressions")

ND = (
    3694084*b**2*w**4
    + 7626496*b*rho*w**4*z
    + 802816*rho**4*w**4
    + 476656*rho**2*w**6
    + 41330688*rho**2*w**2
    + 3813248*w**4*z**2
    + 19393941*w**4
    + 531948096
)

D = ND/(14776336*w**2)

F = (
    59582*b*rho*w**2*z
    + 12544*rho**4*w**4
    + 645792*rho**2*w**2
    + 8311689
)

K2 = 2*D-8*F/923521

J = -2*w**2*(
    953312*b**2*rho*z
    + 50176*b*rho**4*w**2
    + 119164*b*rho**2*w**2
    + 1291584*b*rho**2
    + 476656*b*z**2
    + 96800*rho**3*w**2*z
    + 89373*rho*w**2*z
    + 1768240*rho*z
)/923521

def strict_poly_sign(expr, variables):

    p = S.Poly(S.expand(expr), *variables)

    if p.is_zero:
        return 0

    coefficients = p.coeffs()

    if all(c > 0 for c in coefficients):
        return 1

    if all(c < 0 for c in coefficients):
        return -1

    return None

def strict_rational_sign(expr, variables):

    N, Q = S.fraction(S.cancel(expr))

    ns = strict_poly_sign(N, variables)
    qs = strict_poly_sign(Q, variables)

    if ns is None or qs is None or qs == 0:
        return None

    return ns*qs

print("\nSTAGE 2: boundary and elimination checks")

assert S.cancel(
    F-(59582*b*rho*w**2*z
       +(112*rho**2*w**2+2883)**2)
) == 0

for variable in (rho, z):

    residual = S.factor(F.subs(variable, 0))

    assert residual.is_positive is True

    print(
        "Excluded boundary:",
        variable, "= 0"
    )

b0 = -(
    112*rho**2*w**2+2883
)**2/(59582*rho*w**2*z)

assert S.cancel(F.subs(b,b0)) == 0

assert S.cancel(
    K2.subs(b,b0)-2*D.subs(b,b0)
) == 0

print("PASS: exact elimination")

DR = S.cancel(D.subs(b,b0))
JR = S.cancel(J.subs(b,b0))

DN, DD = S.fraction(DR)
JN, JD = S.fraction(JR)

for denominator in (DD, JD):

    p = S.Poly(denominator, w,rho,z)

    assert len(p.terms()) == 1
    assert p.coeffs()[0] != 0

print("PASS: denominators nonzero on domain")

print("\nSTAGE 3: direct positive-variable mapping")

def square_map(expr):

    p = S.Poly(S.expand(expr), w,rho,z)

    result = S.Integer(0)

    for (i,j,k), coefficient in p.terms():

        assert i%2 == j%2 == k%2 == 0

        result += (
            coefficient
            *x**(i//2)
            *y**(j//2)
            *t**(k//2)
        )

    assert S.expand(
        result.subs(
            {x:w**2,y:rho**2,t:z**2},
            simultaneous=True
        )-expr
    ) == 0

    return result

DXY = S.cancel(
    square_map(DN)/square_map(DD)
)

JXY = square_map(JN)

DS = S.cancel(DXY.subs(y,s/x))
JS = S.cancel(JXY.subs(y,s/x))

assert S.cancel(
    DS.subs(s,x*y)-DXY
) == 0

assert S.cancel(
    JS.subs(s,x*y)-JXY
) == 0

print("PASS: exact coordinate equivalence")

print("\nSTAGE 4: reconstruct linear equation")

JP = S.Poly(JS,t)

assert JP.degree() == 1

alpha = S.factor(JP.coeff_monomial(t))
beta = S.factor(JP.coeff_monomial(1))

print("alpha =", alpha)
print("beta =", beta)

# Locate the two distinct positive boundaries.

a = S.factor(S.solve(alpha,x)[0])
c = S.factor(S.solve(beta,x)[0])

assert strict_rational_sign(a,(s,)) == 1
assert strict_rational_sign(c-a,(s,)) == 1

print("a =", a)
print("c =", c)
print("PASS: 0 < a < c")

# Verify the signs of the factors multiplying
# the boundary functions.

af = S.cancel(alpha/(a-x))
bf = S.cancel(beta/(x-c))

sa = strict_rational_sign(af,(x,s))
sb = strict_rational_sign(bf,(x,s))

assert sa in (-1,1)
assert sb == sa

print("PASS: boundary factors have equal sign")
print("PASS: exceptional simultaneous zero excluded")

T = S.factor(-beta/alpha)

assert S.cancel(JS.subs(t,T)) == 0

print("Exact preservation root =", T)

print("\nSTAGE 5: direct substitution into D")

E = S.cancel(DS.subs(t,T))

print("PASS: D evaluated on J=0")
print("No resultant computation used")

print("\nSTAGE 6: independent domain maps")

# Region I uses a different parametrization
# from the previous R29BX certificate.

maps = {
    "I": a*r/(1+r),
    "II": c+r/s
}

assert S.cancel(
    (x/(a-x)).subs(x,maps["I"])-r
) == 0

assert S.cancel(
    (s*(x-c)).subs(x,maps["II"])-r
) == 0

assert strict_rational_sign(
    maps["I"],(r,s)
) == 1

assert strict_rational_sign(
    a-maps["I"],(r,s)
) == 1

assert strict_rational_sign(
    maps["II"]-c,(r,s)
) == 1

print("PASS: both maps invertible")

print("\nSTAGE 7: strict positivity certificates")

for label, mapping in maps.items():

    print("\nREGION", label, flush=True)

    Tmapped = S.cancel(T.subs(x,mapping))

    assert strict_rational_sign(
        Tmapped,(r,s)
    ) == 1

    print("PASS: t strictly positive")

    residual = S.cancel(E.subs(x,mapping))

    N,Q = S.fraction(residual)

    qs = strict_poly_sign(Q,(r,s))

    assert qs in (-1,1)

    if qs == -1:
        N,Q = -N,-Q

    NP = S.Poly(S.expand(N),r,s)
    QP = S.Poly(S.expand(Q),r,s)

    nc = NP.coeffs()
    qc = QP.coeffs()

    print("Numerator monomials =",len(nc))
    print("Denominator monomials =",len(qc))

    print(
        "Positive numerator coefficients =",
        sum(1 for v in nc if v > 0)
    )

    print(
        "Negative numerator coefficients =",
        sum(1 for v in nc if v < 0)
    )

    assert nc and qc

    assert all(v > 0 for v in qc), (
        "STOP: denominator sign unresolved"
    )

    assert all(v > 0 for v in nc), (
        "STOP: numerator sign unresolved"
    )

    print("CERTIFIED: D > 0 on F=J=0")

print("\n===== R29BY SUMMARY =====")
print("ORIGINAL EXPRESSION REDUCTION: PASS")
print("BOUNDARY EXCLUSIONS: PASS")
print("EXCEPTIONAL BRANCH: EXCLUDED")
print("REGION I: CERTIFIED POSITIVE")
print("REGION II: CERTIFIED POSITIVE")
print("RESULTANT-FREE VERIFICATION: PASS")
print("RESTRICTED DEGENERATE LOCUS: EMPTY")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3),
    flush=True
)
