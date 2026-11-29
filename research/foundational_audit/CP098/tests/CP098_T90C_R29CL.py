import sympy as S
from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CL ===")
print("INDEPENDENT CANONICAL RECONSTRUCTION")
print("COMPACT GLOBAL POSITIVITY PROOF")

folder = Path(__file__).resolve().parent

print("\nSTAGE 1: reconstruct canonical family")

source = folder / "CP098_T90C_R29BO.py"
text = source.read_text()

marker = 'print("STAGE 1: verify family'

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

ns = env["ns"]

pairs = env["pairs"]
point = env["point"]

w,rho,z,b = (
    env[name]
    for name in ("w","rho","z","b")
)

H,B,Q,phi1,phi2 = (
    ns[name]
    for name in (
        "H","B","Q","phi1","phi2"
    )
)

assert len(pairs)==11

def at(expr):

    return S.factor(
        S.cancel(
            expr.subs(
                point,
                simultaneous=True
            )
        )
    )

@lru_cache(maxsize=None)
def diff_at(expr,var):

    return at(
        S.diff(expr,var)
    )

def pb_at(f,g):

    return S.factor(
        S.cancel(
            sum(
                diff_at(f,q)*diff_at(g,p)
                -diff_at(f,p)*diff_at(g,q)
                for q,p in pairs
            )
        )
    )

print("PASS: canonical family reconstructed")

print("\nSTAGE 2: reconstruct D before restriction")

# Do not differentiate a restricted expression.
# Construct the full canonical bracket first.

Dfull = sum(
    S.diff(B,q)*S.diff(H,p)
    -S.diff(B,p)*S.diff(H,q)
    for q,p in pairs
)

D = at(Dfull)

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

assert S.cancel(
    D-ND/(14776336*w**2)
) == 0

print("PASS: canonical D identity")

print("\nSTAGE 3: direct preservation brackets")

K1 = pb_at(Dfull,phi1)
K2 = pb_at(Dfull,phi2)

J = pb_at(Dfull,H)

L = pb_at(Q,H)
M1 = pb_at(Q,phi1)
M2 = pb_at(Q,phi2)

T = 112*rho**2*w**2+2883

F = (
    59582*b*rho*w**2*z
    +T**2
)

assert K1==0
assert M1==0

assert S.cancel(
    K2-2*D+8*F/923521
) == 0

assert S.cancel(
    L+224*rho*w**2*(b*rho+z)/961
) == 0

assert S.cancel(
    M2+2*T/961
) == 0

print("K1 =",K1)
print("M1 =",M1)
print("M2 =",M2)

print("PASS: canonical preservation brackets")

print("\nSTAGE 4: unique Q-preserving multiplier")

lambda_Q = S.factor(
    S.cancel(-L/M2)
)

assert S.cancel(
    lambda_Q
    +112*rho*w**2*(b*rho+z)/T
) == 0

assert S.cancel(
    L+lambda_Q*M2
) == 0

# T>0 for all real rho,w.
# Hence M2 is strictly negative.

assert S.Poly(
    T,rho,w
).coeffs() == [
    S.Integer(112),
    S.Integer(2883)
]

print("CERTIFIED: multiplier denominator positive")
print("CERTIFIED: unique Q-preserving lambda2")

E = S.factor(
    S.cancel(
        J-8*F*lambda_Q/923521
    )
)

assert S.cancel(
    J+lambda_Q*K2-E-2*D*lambda_Q
) == 0

print("PASS: exact D=0 preservation residual")

print("\nSTAGE 5: exclude coordinate boundaries")

# w is nonzero by the canonical family definition.
# At rho=0 or z=0 the mixed term in ND vanishes,
# leaving a polynomial with positive coefficients
# and nonnegative even powers.

for variable in (rho,z):

    boundary = S.Poly(
        ND.subs(variable,0),
        b,rho,w,z
    )

    assert all(
        c>0 for c in boundary.coeffs()
    )

    assert all(
        all(power%2==0 for power in exponent)
        for exponent,_ in boundary.terms()
    )

    assert boundary.coeff_monomial(1)>0

print("CERTIFIED: D=0 excludes rho=0")
print("CERTIFIED: D=0 excludes z=0")

print("\nSTAGE 6: independent positive-coordinate reduction")

x,y,t,r,v = S.symbols(
    "x y t r v",
    positive=True
)

h = S.Symbol("h",real=True)

A = x**2*(
    3694084*h**2/y
    -7626496*h
    +3813248
)

B0 = (
    802816*x**2*y**2
    +476656*x**3*y
    +41330688*x*y
    +19393941*x**2
    +531948096
)

W0 = (
    (112*x*y+2883)
    *(
        -3844*h*x
        +1504*x*y
        +2883*x
        +15376
    )
)

W1 = (
    15376*h
    *(
        168*h*x*y
        +5766*h
        -56*x*y
        -2883
    )/y
)

# Verify directly in the original real coordinates.
# This avoids assuming a particular sign of rho or z.

original_map = {
    x:w**2,
    y:rho**2,
    t:z**2,
    h:-b*rho/z
}

assert S.cancel(
    (A*t+B0).subs(
        original_map,
        simultaneous=True
    )-ND
) == 0

Woriginal = S.cancel(
    (W0+W1*t).subs(
        original_map,
        simultaneous=True
    )
)

# Compare directly with canonical residual E.
# No resultant or remainder is used here.

expected_E = (
    -2*w**2*rho*z
    *Woriginal/(29791*T)
)

assert S.cancel(
    E-expected_E
) == 0

print("PASS: original canonical D equivalence")
print("PASS: original canonical residual equivalence")

print("\nSTAGE 7: complete admissible domain")

threshold = (
    S.Rational(31,32)
    *h**2/(2*h-1)
)

assert S.cancel(
    A
    -3813248*x**2*(
        S.Rational(31,32)*h**2/y
        -(2*h-1)
    )
) == 0

assert all(
    c>0 for c in S.Poly(
        B0,x,y
    ).coeffs()
)

# Since B0>0 and t>0, D=0 requires A<0.
# This is equivalent to h>1/2 and y>threshold.

hv = (1+r)/2

yv = (
    S.Rational(31,128)
    *(1+r)**2/r
    +v
)

positive_map = {
    h:hv,
    y:yv
}

assert S.cancel(
    hv.subs(r,2*h-1)-h
) == 0

assert S.cancel(
    yv.subs(
        {
            r:2*h-1,
            v:y-threshold
        },
        simultaneous=True
    )-y
) == 0

Ap = S.cancel(
    A.subs(
        positive_map,
        simultaneous=True
    )
)

Bp = S.cancel(
    B0.subs(
        positive_map,
        simultaneous=True
    )
)

assert S.cancel(
    Ap+3813248*x**2*r*v/yv
) == 0

assert S.ask(
    S.Q.negative(Ap)
) is True

assert S.ask(
    S.Q.positive(Bp)
) is True

tp = S.cancel(-Bp/Ap)

assert S.cancel(
    Ap*tp+Bp
) == 0

assert S.ask(
    S.Q.positive(tp)
) is True

print("CERTIFIED: complete positive domain")
print("CERTIFIED: unique positive t")

print("\nSTAGE 8: independent positivity reduction")

C = S.cancel(
    (-A)*W0+B0*W1
)

assert S.cancel(
    (-A)*(W0+W1*(-B0/A))-C
) == 0

Cp = S.cancel(
    C.subs(
        positive_map,
        simultaneous=True
    )
)

num,den = S.fraction(Cp)

pn = S.Poly(num,x,r,v)
pd = S.Poly(den,x,r,v)

if all(c<0 for c in pd.coeffs()):
    pn = -pn
    pd = -pd

assert all(
    c>0 for c in pd.coeffs()
)

assert S.cancel(
    pn.as_expr()/pd.as_expr()-Cp
) == 0

PX = S.Poly(pn.as_expr(),x)

assert PX.degree()==4

for i in range(4):

    ci = PX.nth(i)

    assert ci != 0

    assert all(
        c>0 for c in S.Poly(
            ci,r,v
        ).coeffs()
    )

print("CERTIFIED: denominator positive")
print("CERTIFIED: lower coefficients positive")

print("\nSTAGE 9: compact leading coefficient proof")

Y = (
    31*r**2
    +128*r*v
    +62*r
    +31
)

a = S.Integer(89373)
beta = S.Integer(428544)
c = S.Integer(770048)

quadratic = (
    a*r**2
    -beta*r*v
    +c*v**2
)

positive_remainder = (
    297910*r**3
    +1357056*r**2*v
    +357492*r**2
    +309504*r*v
    +178746*r
    +29791
)

Pcompact = (
    r**2*quadratic
    +positive_remainder
)

leading = PX.nth(4)

ratio = S.cancel(
    leading/(r*Y*Pcompact)
)

assert ratio.is_Rational
assert ratio>0

assert S.expand(
    leading-ratio*r*Y*Pcompact
) == 0

print("Leading factor normalization =",ratio)

delta = 4*a*c-beta**2

assert delta>0

square = c*(
    v-beta*r/(2*c)
)**2

remainder = (
    delta*r**2/(4*c)
)

assert S.expand(
    quadratic-square-remainder
) == 0

assert all(
    q>0 for q in S.Poly(
        positive_remainder,r,v
    ).coeffs()
)

assert all(
    q>0 for q in S.Poly(
        Y,r,v
    ).coeffs()
)

print("4*a*c-beta^2 =",delta)
print("Quadratic square =",square)
print("Quadratic positive remainder =",remainder)

print("PASS: exact completion of squares")
print("CERTIFIED: quadratic strictly positive")
print("CERTIFIED: leading coefficient positive")

print("\nSTAGE 10: global obstruction theorem")

# Every coefficient of the polynomial in x
# is now certified strictly positive for r,v>0.
#
# Its denominator is also strictly positive.
#
# Thus Cp>0 on the complete admissible domain.
#
# Since -A>0, W>0.
#
# Since w,rho,z are nonzero and T>0,
# the canonical residual E cannot vanish.
#
# Q preservation uniquely determines lambda2.
# lambda1 is absent from both preservation equations.
#
# Therefore simultaneous preservation is impossible.

print("CERTIFIED: C strictly positive")
print("CERTIFIED: W strictly positive on D=0")
print("CERTIFIED: canonical residual E nonzero")
print("CERTIFIED: no simultaneous finite multipliers")

print("\n===== R29CL SUMMARY =====")

print("CANONICAL D RECONSTRUCTION: PASS")
print("DIRECT CANONICAL BRACKETS: PASS")
print("COORDINATE BOUNDARY EXCLUSIONS: CERTIFIED")
print("ORIGINAL RESIDUAL EQUIVALENCE: PASS")
print("COMPLETE ADMISSIBLE DOMAIN: CERTIFIED")
print("RESULTANT-FREE ELIMINATION: PASS")
print("LOWER COEFFICIENT POSITIVITY: CERTIFIED")
print("COMPACT SQUARE CERTIFICATE: PASS")
print("GLOBAL STRICT POSITIVITY: CERTIFIED")
print("RESTRICTED D-Q COMPATIBILITY LOCUS: EMPTY")
print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
