import sympy as S
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BV ===", flush=True)
print("EXACT DEGENERATE CONSISTENCY ELIMINATION")

w, rho, z, b = S.symbols(
    "w rho z b", real=True
)

x, y, t = S.symbols(
    "x y t", positive=True
)

print("\nSTAGE 1: certified expressions")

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

P = (
    953312*b**2*rho*z
    + 50176*b*rho**4*w**2
    + 119164*b*rho**2*w**2
    + 1291584*b*rho**2
    + 476656*b*z**2
    + 96800*rho**3*w**2*z
    + 89373*rho*w**2*z
    + 1768240*rho*z
)

J = -2*w**2*P/923521

print("D =", D)
print("F =", F)
print("J =", J)

print("\nSTAGE 2: exact boundary exclusions")

for variable in (rho, z):

    boundary = S.Poly(
        F.subs(variable, 0),
        w, rho, z, b
    )

    assert all(
        c > 0 for c in boundary.coeffs()
    )

    assert boundary.coeff_monomial(1) > 0

    assert all(
        all(e % 2 == 0 for e in powers)
        for powers, c in boundary.terms()
    )

    print(
        variable, "= 0:",
        "excluded by F > 0"
    )

print("PASS: rho*z != 0")
print("Domain assumption: w != 0")

print("\nSTAGE 3: eliminate b")

b_solution = S.factor(
    S.solve(F, b)[0]
)

assert S.cancel(
    F.subs(b, b_solution)
) == 0

print("b =", b_solution)

D_reduced = S.factor(
    S.cancel(D.subs(b, b_solution))
)

J_reduced = S.factor(
    S.cancel(J.subs(b, b_solution))
)

assert S.cancel(
    K2.subs(b, b_solution)-2*D_reduced
) == 0

print("D reduced =", D_reduced)
print("J reduced =", J_reduced)

print("\nSTAGE 4: positive-variable reduction")

def even_polynomial_transform(expr):

    poly = S.Poly(
        S.expand(expr), w, rho, z
    )

    result = S.Integer(0)

    for powers, coefficient in poly.terms():

        assert all(
            exponent % 2 == 0
            for exponent in powers
        ), ("Non-even monomial", powers)

        i, j, k = powers

        result += (
            coefficient
            * x**(i//2)
            * y**(j//2)
            * t**(k//2)
        )

    result = S.factor(result)

    assert S.expand(
        result.subs(
            {x:w**2, y:rho**2, t:z**2},
            simultaneous=True
        )-expr
    ) == 0

    return result

def strip_nonzero_monomial(expr):

    poly = S.Poly(
        S.expand(expr), w, rho, z
    )

    minima = [
        min(m[i] for m, c in poly.terms())
        for i in range(3)
    ]

    monomial = (
        w**minima[0]
        * rho**minima[1]
        * z**minima[2]
    )

    reduced = S.cancel(expr/monomial)

    assert S.expand(
        monomial*reduced-expr
    ) == 0

    print(
        "Removed nonzero monomial:",
        monomial
    )

    return reduced

def verify_denominator(expr):

    poly = S.Poly(expr, w, rho, z)

    assert len(poly.terms()) == 1
    assert poly.coeffs()[0] != 0

    print(
        "Certified nonzero denominator:",
        expr
    )

DN, DD = S.fraction(D_reduced)
JN, JD = S.fraction(J_reduced)

verify_denominator(DD)
verify_denominator(JD)

DN = strip_nonzero_monomial(DN)
JN = strip_nonzero_monomial(JN)

G = even_polynomial_transform(DN)
L = even_polynomial_transform(JN)

G = S.Poly(G, x, y, t).primitive()[1].as_expr()
L = S.Poly(L, x, y, t).primitive()[1].as_expr()

print("G(x,y,t) =", S.factor(G))
print("L(x,y,t) =", S.factor(L))

print("PASS: exact positive-variable mapping")

print("\nSTAGE 5: recover R29BQ quadratic")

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

G_reference = A*t**2+B*t+C

ratio = S.cancel(G/G_reference)

print("G/reference ratio =", ratio)

assert ratio.is_Rational
assert ratio != 0

G = G_reference

print("PASS: exact agreement with R29BQ")

print("\nSTAGE 6: polynomial degrees")

GP = S.Poly(G, t)
LP = S.Poly(L, t)

print("G degree in t =", GP.degree())
print("L degree in t =", LP.degree())

print("G leading coefficient =", GP.LC())
print("L leading coefficient =", LP.LC())

print("\nL coefficients:")

for powers, coefficient in LP.terms():

    print(
        "t^"+str(powers[0]),
        "=",
        S.factor(coefficient)
    )

print("\nSTAGE 7: eliminate t")

R = S.factor(
    S.resultant(G, L, t)
)

print("Resultant =", R, flush=True)

if R == 0:

    print("RESULTANT IDENTICALLY ZERO")
    print("STOP: shared-factor analysis required")

else:

    constant, factors = S.factor_list(R)

    print("Resultant constant =", constant)

    for i, (factor, multiplicity) in enumerate(
        factors, 1
    ):

        fp = S.Poly(factor, x, y)

        print("\nFactor", i)
        print("Expression =", factor)
        print("Multiplicity =", multiplicity)
        print("Total degree =", fp.total_degree())
        print("Degree x =", fp.degree(x))
        print("Degree y =", fp.degree(y))
        print("Monomials =", len(fp.terms()))

        coefficients = fp.coeffs()

        if all(c > 0 for c in coefficients):

            print("CERTIFIED POSITIVE for x,y>0")

        elif all(c < 0 for c in coefficients):

            print("CERTIFIED NEGATIVE for x,y>0")

        else:

            print("MIXED COEFFICIENT SIGNS")
            print("Further classification required")

print("\nSTAGE 8: exact witness regression")

a = S.Integer(18322656640)
c = S.Integer(-3540779105575)
d = S.Integer(140523219354001)

tv = (-c+S.sqrt(c**2-4*a*d))/(2*a)

witness = {
    x: S.Integer(1),
    y: S.Integer(5),
    t: tv
}

assert S.simplify(
    G.subs(witness)
) == 0

L_witness = S.simplify(
    L.subs(witness)
)

s = S.Symbol("s")

minimal = S.Poly(
    S.minimal_polynomial(L_witness, s),
    s
)

assert minimal.eval(0) != 0

print("G at witness = 0")
print("L at witness =", L_witness)
print("L minimal polynomial =", minimal.as_expr())
print("PASS: witness excluded exactly")

print("\n===== R29BV SUMMARY =====")
print("BOUNDARY EXCLUSIONS: PASS")
print("EXACT b ELIMINATION: PASS")
print("POSITIVE-VARIABLE REDUCTION: PASS")
print("R29BQ QUADRATIC AGREEMENT: PASS")
print("CONSISTENCY RESULTANT: COMPUTED")
print("EXACT WITNESS REGRESSION: PASS")
print("REAL CONSISTENCY CLASSIFICATION: OPEN")
print("FULL DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start, 3),
    flush=True
)
