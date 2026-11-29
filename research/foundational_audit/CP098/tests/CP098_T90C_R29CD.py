import sympy as S
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CD ===")
print("EXACT REAL COMPATIBILITY SEARCH")

x,y,t,s,k = S.symbols(
    "x y t s k", positive=True
)

print("\nSTAGE 1: reduced coordinate construction")

# Coordinates:
#
# x = w^2
# y = rho^2
# t = z^2
# s = x*y
# k = b/(rho*z)
#
# k is allowed to have either sign.

k = S.Symbol("k", real=True)

# ND reconstructed using b = k*rho*z.

N = (
    3694084*k**2*y*t*x**2
    +7626496*k*y*t*x**2
    +802816*y**2*x**2
    +476656*y*x**3
    +41330688*y*x
    +3813248*x**2*t
    +19393941*x**2
    +531948096
)

# R29CC reduced compatibility:
# U*b + V = rho*z*(U*k + Vbase)

U = 238328*x**2*(
    -3472*y**2*x**2
    +43008*y**2*x*t
    -6944*y*x*t
    -89373*y*x
    +1476096*y*t
    -357492*t
)

Vbase = 2*(
    539492352*y**3*x**3
    +158434304*y**2*x**4
    +46290370560*y**2*x**2
    -310303056*y*x**4
    +2562502656*y*x**3*t
    +18204445952*y*x**3
    +1310720108544*y*x
    -7987533129*x**3
    +87948751872*x**2*t
    +404701678536*x**2
    +12268850886144
)

R = U*k+Vbase

print("PASS: reduced coordinate expressions")

print("\nSTAGE 2: original-expression regression")

w,rho,z,b = S.symbols(
    "w rho z b", real=True
)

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

lambda_Q = (
    -112*rho*w**2*(b*rho+z)/T
)

E = S.cancel(
    J-8*F*lambda_Q/923521
)

EN,ED = S.fraction(E)

mapping = {
    x:w**2,
    y:rho**2,
    t:z**2,
    k:b/(rho*z)
}

assert S.cancel(
    N.subs(mapping,simultaneous=True)-ND
) == 0

# Reconstruct the linear remainder directly
# from the original preservation residual.

rem = S.cancel(
    S.rem(EN,ND,b)
)

Roriginal = S.cancel(
    rho*z*R.subs(
        mapping,
        simultaneous=True
    )
)

ratio = S.cancel(rem/Roriginal)

assert not ratio.has(b)

print("Remainder normalization =",ratio)

# Normalization must not vanish or become
# undefined in the nonzero-coordinate domain.

num,den = S.fraction(ratio)

for expr in (num,den):

    poly = S.Poly(expr,w,rho,z)

    assert len(poly.terms()) == 1
    assert poly.terms()[0][1] != 0

print("PASS: original D equivalence")
print("PASS: original compatibility equivalence")
print("PASS: nonzero normalization")

print("\nSTAGE 3: exact resultant")

A,B,C = S.Poly(N,k).all_coeffs()

P = S.factor(
    A*Vbase**2-B*U*Vbase+C*U**2
)

assert S.cancel(
    S.resultant(N,R,k)-P
) == 0

print("PASS: direct elimination identity")

# Change from y to s/x.

Pxs = S.factor(
    S.cancel(P.subs(y,s/x))
)

PN,PD = S.fraction(Pxs)

assert S.cancel(
    Pxs.subs(s,x*y)-P
) == 0

print("PASS: product-coordinate equivalence")

constant,factors = S.factor_list(PN)

candidates = []

for factor,multiplicity in factors:

    poly = S.Poly(factor,x,s,t)

    if all(c>0 for c in poly.coeffs()):
        continue

    if all(c<0 for c in poly.coeffs()):
        continue

    candidates.append(factor)

assert len(candidates) == 1

G = candidates[0]

assert S.Poly(G,t).degree() == 3

print("Cubic monomials =",len(
    S.Poly(G,x,s,t).terms()
))

print("PASS: cubic compatibility factor")

print("\nSTAGE 4: exact rational slice search")

values = [
    S.Rational(1,100),
    S.Rational(1,10),
    S.Rational(1,2),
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

slices = 0
positive_root_slices = 0
regular_witness = None
exceptional_roots = 0

for xv in values:

    if regular_witness is not None:
        break

    for sv in values:

        yv = sv/xv

        fixed = {x:xv,y:yv}

        g = S.Poly(
            G.subs({x:xv,s:sv}),
            t
        )

        slices += 1

        if g.is_zero:

            print(
                "Exceptional identically zero slice:",
                xv,sv
            )

            continue

        # Exact Sturm root count.

        count = g.count_roots(0,S.oo)

        if count == 0:
            continue

        positive_root_slices += 1

        print(
            "Positive-root slice:",
            "x =",xv,
            "s =",sv,
            "roots =",count,
            flush=True
        )

        up = S.Poly(U.subs(fixed),t)
        vp = S.Poly(Vbase.subs(fixed),t)

        # Remove all factors sharing roots with U.
        # Such roots require exceptional-branch
        # analysis rather than division by U.

        shared = S.gcd(g,up)

        if shared.degree() > 0:

            exceptional_roots += (
                shared.count_roots(0,S.oo)
            )

        regular = g

        while regular.degree() > 0:

            common = S.gcd(regular,up)

            if common.degree() == 0:
                break

            regular = regular.exquo(common)

        if regular.degree() == 0:
            continue

        roots = regular.real_roots(
            radicals=False
        )

        for root in roots:

            if root.is_positive is not True:
                continue

            regular_witness = (
                xv,yv,sv,root
            )

            break

        if regular_witness is not None:
            break

print("Slices inspected =",slices)
print("Positive-root slices =",positive_root_slices)
print("Exceptional roots encountered =",exceptional_roots)

print("\nSTAGE 5: exact witness certification")

if regular_witness is None:

    print("No regular witness found.")
    print("FINITE SEARCH ONLY")
    print("GLOBAL EXCLUSION NOT ESTABLISHED")

else:

    xv,yv,sv,tv = regular_witness

    fixed = {x:xv,y:yv}

    print("x =",xv)
    print("y =",yv)
    print("s =",sv)
    print("Exact t =",tv)
    print("Numerical t =",S.N(tv,20))

    m = S.Symbol("m")

    minimal = S.Poly(
        S.minpoly(tv,m).subs(m,t),
        t,
        domain=S.QQ
    ).monic()

    print("Minimal polynomial =",minimal.as_expr())

    assert tv.is_positive is True

    def reduce_at_root(expr):

        expr = S.cancel(expr)

        numerator,denominator = S.fraction(expr)

        np = S.Poly(numerator,t,domain=S.QQ)
        dp = S.Poly(denominator,t,domain=S.QQ)

        nr = np.rem(minimal)
        dr = dp.rem(minimal)

        assert not dr.is_zero, (
            "STOP: denominator vanishes at root"
        )

        inverse = S.invert(dr,minimal)

        return (nr*inverse).rem(minimal)

    u = U.subs(fixed)
    v = Vbase.subs(fixed)

    assert not reduce_at_root(u).is_zero

    kval = S.cancel(-v/u)

    nres = N.subs(fixed).subs(k,kval)
    rres = R.subs(fixed).subs(k,kval)

    assert reduce_at_root(nres).is_zero
    assert reduce_at_root(rres).is_zero

    print("PASS: U nonzero at algebraic root")
    print("PASS: exact D numerator vanishes")
    print("PASS: exact compatibility vanishes")

    # Verify nondegeneracy using F.

    Fpositive = (
        59582*k*y*x*t
        +(112*y*x+2883)**2
    )

    fres = Fpositive.subs(fixed).subs(k,kval)

    assert not reduce_at_root(fres).is_zero, (
        "STOP: unexpected degenerate witness"
    )

    print("PASS: F nonzero")
    print("PASS: K2 nonzero on D=0")

    # Recover one real configuration.

    kv = kval.subs(t,tv)

    wv = S.sqrt(xv)
    rv = S.sqrt(yv)
    zv = S.sqrt(tv)
    bv = kv*rv*zv

    print("\nRecovered configuration:")
    print("w =",wv)
    print("rho =",rv)
    print("z =",zv)
    print("b =",bv)

    print("\nNumerical diagnostics:")
    print("w =",S.N(wv,16))
    print("rho =",S.N(rv,16))
    print("z =",S.N(zv,16))
    print("b =",S.N(bv,16))

    # In the transformed coordinates:
    # b*rho+z = z*(k*y+1).

    multiplier = (
        -112*rv*xv*zv*(kv*yv+1)
        /(112*sv+2883)
    )

    print("lambda2 =",S.N(multiplier,20))

    print(
        "CERTIFIED: real nondegenerate "
        "D-Q compatibility witness"
    )

print("\n===== R29CD SUMMARY =====")
print("ORIGINAL EXPRESSION EQUIVALENCE: PASS")
print("EXACT ELIMINATION: PASS")
print("CUBIC REDUCTION: PASS")
print("EXACT REAL ROOT SEARCH: COMPLETE")

print(
    "REGULAR COMPATIBILITY LOCUS:",
    "NONEMPTY"
    if regular_witness is not None
    else "UNRESOLVED"
)

print("EXCEPTIONAL BRANCH: OPEN")
print("GENERAL LOCUS CLASSIFICATION: OPEN")
print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
