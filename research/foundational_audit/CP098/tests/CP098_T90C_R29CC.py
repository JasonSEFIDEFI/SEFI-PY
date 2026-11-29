import sympy as S
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CC ===")
print("GLOBAL REGULAR MULTIPLIER")
print("EXACT COMPATIBILITY ELIMINATION")

w,rho,z,b = S.symbols(
    "w rho z b", real=True
)

x,y,t,s = S.symbols(
    "x y t s", positive=True
)

print("\nSTAGE 1: established expressions")

ND = (
    3694084*b**2*w**4
    +7626496*b*rho*w**4*z
    +802816*rho**4*w**4
    +476656*rho**2*w**6
    +41330688*rho**2*w**2
    +3813248*w**4*z**2
    +19393941*w**4
    +531948096
)

D = ND/(14776336*w**2)

T = 112*rho**2*w**2+2883

F = 59582*b*rho*w**2*z+T**2

K2 = 2*D-8*F/923521

J = -2*w**2*(
    953312*b**2*rho*z
    +50176*b*rho**4*w**2
    +119164*b*rho**2*w**2
    +1291584*b*rho**2
    +476656*b*z**2
    +96800*rho**3*w**2*z
    +89373*rho*w**2*z
    +1768240*rho*z
)/923521

L = -224*rho*w**2*(b*rho+z)/961

M1 = S.Integer(0)
M2 = -2*T/961

print("\nSTAGE 2: globally regular Q multiplier")

assert T.is_positive is True
assert M2.is_negative is True

lambda_Q = S.factor(-L/M2)

print("M2 =",M2)
print("lambda_Q =",lambda_Q)

assert S.cancel(L+lambda_Q*M2) == 0

print("CERTIFIED: M2 strictly negative")
print("CERTIFIED: Q multiplier globally regular")
print("PASS: exact Q preservation")

print("\nSTAGE 3: D-preservation residual")

E = S.factor(
    S.cancel(J+lambda_Q*K2)
)

C = S.factor(
    S.cancel(K2*L-J*M2)
)

assert S.cancel(E+C/M2) == 0

Esurface = S.factor(
    S.cancel(J-8*F*lambda_Q/923521)
)

assert S.cancel(
    E-Esurface-2*D*lambda_Q
) == 0

print("D-preservation residual =",Esurface)

print("PASS: compatibility equivalence")
print("PASS: no division by K2 required")

print("\nSTAGE 4: exclude coordinate boundaries")

for variable in (rho,z):

    boundary = S.factor(
        ND.subs(variable,0)
    )

    print(variable,"= 0:",boundary)

    poly = S.Poly(boundary,w,rho,z,b)

    assert all(
        coefficient > 0
        for coefficient in poly.coeffs()
    )

    assert all(
        all(power % 2 == 0 for power in powers)
        for powers,coefficient in poly.terms()
    )

    assert poly.TC() > 0

print("CERTIFIED: D=0 requires rho*z!=0")

print("\nSTAGE 5: reduce compatibility modulo D")

EN,ED = S.fraction(
    S.cancel(Esurface)
)

EN = S.factor(EN)
ED = S.factor(ED)

print("Residual numerator =",EN)
print("Residual denominator =",ED)

R = S.factor(
    S.cancel(S.rem(EN,ND,b))
)

RN,RD = S.fraction(S.cancel(R))

assert S.Poly(RN,b).degree() == 1

den = S.Poly(RD,w,rho,z,b)

assert len(den.terms()) == 1

powers,coefficient = den.terms()[0]

assert coefficient != 0
assert powers[1:] == (0,0,0)

quotient = S.cancel((EN-R)/ND)

assert S.cancel(
    EN-quotient*ND-R
) == 0

U = S.factor(S.Poly(RN,b).nth(1))
V = S.factor(S.Poly(RN,b).nth(0))

assert S.expand(RN-U*b-V) == 0

print("U =",U)
print("V =",V)

print("PASS: exact linear reduction")
print("PASS: reduction denominator domain")

print("\nSTAGE 6: regular branch elimination")

b_regular = S.factor(-V/U)

print("Regular b =",b_regular)

assert S.cancel(
    RN.subs(b,b_regular)
) == 0

A,B,C0 = S.Poly(ND,b).all_coeffs()

P = S.factor(
    A*V**2-B*U*V+C0*U**2
)

assert S.cancel(
    U**2*ND.subs(b,b_regular)-P
) == 0

print("PASS: exact denominator-cleared elimination")

print("\nSTAGE 7: independent resultant check")

resultant = S.factor(
    S.resultant(ND,RN,b)
)

assert S.cancel(resultant-P) == 0

print("PASS: resultant agrees with direct elimination")

print("\nSTAGE 8: positive-variable mapping")

def even_map(expr):

    poly = S.Poly(
        S.expand(expr),
        w,rho,z
    )

    result = S.Integer(0)

    for powers,coefficient in poly.terms():

        assert all(
            power % 2 == 0
            for power in powers
        ), ("STOP: odd exponent",powers)

        i,j,k = powers

        result += (
            coefficient
            *x**(i//2)
            *y**(j//2)
            *t**(k//2)
        )

    result = S.factor(result)

    assert S.expand(
        result.subs(
            {x:w**2,y:rho**2,t:z**2},
            simultaneous=True
        )-expr
    ) == 0

    return result

constant,factors = S.factor_list(P)

print("Resultant constant =",constant)

nontrivial = []

for factor,multiplicity in factors:

    print("\nFactor =",factor)
    print("Multiplicity =",multiplicity)

    if factor in (w,rho,z):

        print("CERTIFIED NONZERO on D=0")
        continue

    mapped = even_map(factor)

    poly = S.Poly(mapped,x,y,t)

    coefficients = poly.coeffs()

    print("Mapped factor =",mapped)
    print("Total degree =",poly.total_degree())
    print("Degree x =",poly.degree(x))
    print("Degree y =",poly.degree(y))
    print("Degree t =",poly.degree(t))
    print("Monomials =",len(poly.terms()))

    if all(c>0 for c in coefficients):

        print("CERTIFIED POSITIVE")

    elif all(c<0 for c in coefficients):

        print("CERTIFIED NEGATIVE")

    else:

        print("MIXED COEFFICIENT SIGNS")
        nontrivial.append(mapped)

print("\nSTAGE 9: exceptional branch reduction")

# U is even in w,rho,z.
# V contains the nonzero factor rho*z.

Vbase = S.cancel(V/(rho*z))

assert S.denom(Vbase) == 1

Up = even_map(U)
Vp = even_map(Vbase)

print("Exceptional U =",Up)
print("Exceptional V/(rho*z) =",Vp)

print("U degree in t =",S.Poly(Up,t).degree())
print("V degree in t =",S.Poly(Vp,t).degree())

exceptional_resultant = S.factor(
    S.resultant(Up,Vp,t)
)

print(
    "Exceptional resultant =",
    exceptional_resultant
)

print("\nSTAGE 10: product-coordinate reduction")

for index,factor in enumerate(nontrivial,1):

    transformed = S.factor(
        S.cancel(factor.subs(y,s/x))
    )

    numerator,denominator = S.fraction(
        transformed
    )

    assert S.cancel(
        transformed.subs(s,x*y)-factor
    ) == 0

    print("\nNontrivial factor",index)
    print("Product-coordinate numerator =",numerator)
    print("Product-coordinate denominator =",denominator)

    poly = S.Poly(numerator,x,s,t)

    print("Degree x =",poly.degree(x))
    print("Degree s =",poly.degree(s))
    print("Degree t =",poly.degree(t))
    print("Monomials =",len(poly.terms()))

print("\nSTAGE 11: exact witness regression")

witness = {
    w:S.Integer(1),
    rho:S.Integer(1),
    z:S.Integer(100),
    b:-S.Rational(3200,31)
      -3*S.sqrt(70680867)/1922
}

assert S.simplify(D.subs(witness)) == 0

qres = S.simplify(
    (L+lambda_Q*M2).subs(witness)
)

assert qres == 0

eres = S.simplify(E.subs(witness))

m = S.symbols("m")

mp = S.Poly(S.minpoly(eres,m),m)

assert mp.eval(0) != 0

print("Q-preserving multiplier =",
      S.simplify(lambda_Q.subs(witness)))

print("D-preservation residual =",eres)
print("Numerical diagnostic =",S.N(eres,20))

print("CERTIFIED: witness incompatibility")
print("PASS: alternative multiplier regression")

print("\n===== R29CC SUMMARY =====")
print("Q MULTIPLIER REGULARITY: CERTIFIED")
print("EXACT COMPATIBILITY EQUIVALENCE: PASS")
print("COORDINATE BOUNDARY EXCLUSIONS: PASS")
print("LINEAR REDUCTION: PASS")
print("DIRECT ELIMINATION: PASS")
print("RESULTANT AGREEMENT: PASS")
print("POSITIVE-VARIABLE MAPPING: PASS")
print("EXCEPTIONAL BRANCH: REDUCED")
print("PRODUCT-COORDINATE REDUCTION: PASS")
print("WITNESS REGRESSION: PASS")
print("GENERAL REAL COMPATIBILITY LOCUS: OPEN")
print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
