import sympy as S
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CJ ===")
print("ALTERNATIVE EXACT ELIMINATION")
print("ADMISSIBLE DOMAIN PARAMETERIZATION")

folder = Path(__file__).resolve().parent

print("\nSTAGE 1: reconstruct published expressions")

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

x,y,t,k = (
    env[name]
    for name in ("x","y","t","k")
)

N = env["N"]

h = S.Symbol("h",real=True)

r,v = S.symbols(
    "r v",
    positive=True
)

print("PASS: published expressions reconstructed")

print("\nSTAGE 2: alternative D coordinates")

# h = -b*rho/z = -k*y

Nh = S.factor(
    S.cancel(
        N.subs(k,-h/y)
    )
)

A = x**2*(
    3694084*h**2/y
    -7626496*h
    +3813248
)

B = (
    802816*x**2*y**2
    +476656*x**3*y
    +41330688*x*y
    +19393941*x**2
    +531948096
)

assert S.cancel(
    Nh-A*t-B
) == 0

assert S.Poly(
    Nh,t
).degree()==1

assert all(
    c>0 for c in S.Poly(
        B,x,y
    ).coeffs()
)

print("A =",S.factor(A))
print("B =",B)

print("PASS: exact linear D identity")
print("CERTIFIED: B strictly positive")

print("\nSTAGE 3: necessary domain inequalities")

threshold = (
    S.Rational(31,32)
    *h**2/(2*h-1)
)

expected_A = (
    3813248*x**2
    *(
        S.Rational(31,32)*h**2/y
        -(2*h-1)
    )
)

assert S.cancel(
    A-expected_A
) == 0

print("Normalized A =",S.factor(expected_A))

# A<0 implies
#
# 2*h-1 > (31/32)*h**2/y >= 0.
#
# Therefore h>1/2.
#
# Multiplication by the positive
# quantities y and 2*h-1 gives
# y > threshold.

assert S.cancel(
    A
    +3813248*x**2
    *(2*h-1)
    *(y-threshold)/y
) == 0

print("CERTIFIED: D=0 requires h>1/2")
print("CERTIFIED: D=0 requires y>threshold")
print("Threshold =",threshold)

print("\nSTAGE 4: positive-domain coordinates")

hv = (1+r)/2

yv = (
    S.Rational(31,128)
    *(1+r)**2/r
    +v
)

mapping = {
    h:hv,
    y:yv
}

assert S.cancel(
    yv-threshold.subs(h,hv)-v
) == 0

assert S.cancel(
    2*hv-1-r
) == 0

Ap = S.factor(
    S.cancel(
        A.subs(
            mapping,
            simultaneous=True
        )
    )
)

Bp = S.factor(
    S.cancel(
        B.subs(
            mapping,
            simultaneous=True
        )
    )
)

expected_Ap = (
    -3813248*x**2*r*v/yv
)

assert S.cancel(
    Ap-expected_Ap
) == 0

assert S.ask(
    S.Q.negative(Ap)
) is True

assert S.ask(
    S.Q.positive(Bp)
) is True

print("Mapped A =",Ap)
print("CERTIFIED: A strictly negative")
print("CERTIFIED: B strictly positive")

# Inverse map:
#
# r = 2*h-1
# v = y-threshold
#
# Both are positive precisely on
# the derived admissible domain.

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

print("PASS: inverse coordinate identities")
print("CERTIFIED: complete admissible-domain map")

print("\nSTAGE 5: exact elimination of t")

t_solution = S.factor(
    S.cancel(-B/A)
)

tp = S.factor(
    S.cancel(-Bp/Ap)
)

assert S.cancel(
    Nh.subs(t,t_solution)
) == 0

assert S.cancel(
    t_solution.subs(
        mapping,
        simultaneous=True
    )-tp
) == 0

assert S.ask(
    S.Q.positive(tp)
) is True

print("CERTIFIED: unique positive t solution")
print("PASS: exact D elimination")

print("\nSTAGE 6: reconstruct compatibility numerator")

# The original compatibility expression,
# after removing nonzero factors, is W.
#
# Reconstruct it in the k coordinates.

Wk = (
    2583168*k**2*y**2*x*t
    +88658016*k**2*y*t
    +430528*k*y**2*x**2
    +861056*k*y*x*t
    +11082252*k*y*x
    +44329008*k*t
    +168448*y**2*x**2
    +322896*y*x**2
    +6058144*y*x
    +8311689*x
    +44329008
)

# Verify against the previously published
# linear compatibility remainder.
#
# Both expressions must have the same
# remainder modulo N, up to a nonzero
# normalization.

R = env["R"]

Wrem = S.factor(
    S.cancel(
        S.rem(Wk,N,k)
    )
)

Rrem = S.factor(
    S.cancel(
        S.rem(R,N,k)
    )
)

normalization = S.factor(
    S.cancel(Wrem/Rrem)
)

print("Compatibility normalization =",
      normalization)

assert normalization != 0

assert not normalization.has(k,t)

nn,nd = S.fraction(normalization)

# Certify that the normalization
# has no zeros or poles for x,y>0.

def coefficient_sign(expr,variables):

    coefficients = S.Poly(
        expr,*variables
    ).coeffs()

    if all(c>0 for c in coefficients):
        return 1

    if all(c<0 for c in coefficients):
        return -1

    return 0

assert coefficient_sign(
    nn,(x,y)
) != 0

assert coefficient_sign(
    nd,(x,y)
) != 0

assert S.cancel(
    Wrem-normalization*Rrem
) == 0

print("PASS: published compatibility equivalence")
print("CERTIFIED: nonzero normalization")

print("\nSTAGE 7: linear compatibility structure")

Wh = S.factor(
    S.cancel(
        Wk.subs(k,-h/y)
    )
)

Wp = S.Poly(Wh,t)

assert Wp.degree()==1

W1 = S.factor(Wp.nth(1))
W0 = S.factor(Wp.nth(0))

expected_W1 = (
    861056*h*x*(3*h-1)
    +44329008*h*(2*h-1)/y
)

assert S.cancel(
    W1-expected_W1
) == 0

print("W0 =",W0)
print("W1 =",W1)

W1p = S.factor(
    S.cancel(
        W1.subs(
            mapping,
            simultaneous=True
        )
    )
)

assert S.ask(
    S.Q.positive(W1p)
) is True

print("CERTIFIED: W1 strictly positive")
print("PASS: compatibility linear in t")

print("\nSTAGE 8: resultant-free compatibility")

# On D=0:
#
# t = B/(-A)
#
# W = W0 + W1*B/(-A)
#
# Multiplication by -A>0 gives
#
# C = (-A)*W0+B*W1.
#
# C and W have identical signs
# on the admissible domain.

C = S.factor(
    S.cancel(
        (-A)*W0+B*W1
    )
)

assert S.cancel(
    (-A)*Wh.subs(t,t_solution)-C
) == 0

assert not C.has(t)

print("PASS: resultant-free elimination")
print("Reduced expression =",C)

print("\nSTAGE 9: direct positivity certificate")

Cp = S.factor(
    S.cancel(
        C.subs(
            mapping,
            simultaneous=True
        )
    )
)

num,den = S.fraction(Cp)

pn = S.Poly(num,x,r,v)
pd = S.Poly(den,x,r,v)

if all(c<0 for c in pd.coeffs()):
    pn = -pn
    pd = -pd

nc = pn.coeffs()
dc = pd.coeffs()

npos = sum(1 for c in nc if c>0)
nneg = sum(1 for c in nc if c<0)

dpos = sum(1 for c in dc if c>0)
dneg = sum(1 for c in dc if c<0)

print("Numerator monomials =",len(nc))
print("Numerator positive =",npos)
print("Numerator negative =",nneg)

print("Denominator monomials =",len(dc))
print("Denominator positive =",dpos)
print("Denominator negative =",dneg)

assert S.cancel(
    pn.as_expr()/pd.as_expr()-Cp
) == 0

den_positive = all(c>0 for c in dc)

print("Exact denominator positivity =",
      den_positive)

certified = (
    den_positive
    and all(c>0 for c in nc)
)

if certified:

    print("CERTIFIED: reduced C strictly positive")
    print("CERTIFIED: W cannot vanish on D=0")
    print("CERTIFIED: restricted compatibility excluded")

else:

    print("Direct coefficient certificate incomplete")

    for exponent,coefficient in pn.terms():

        if coefficient<0:

            print(
                "Negative term:",
                exponent,
                coefficient
            )

print("\n===== R29CJ SUMMARY =====")

print("PUBLISHED EXPRESSION RECONSTRUCTION: PASS")
print("ALTERNATIVE D COORDINATES: PASS")
print("NECESSARY DOMAIN INEQUALITIES: CERTIFIED")
print("ADMISSIBLE DOMAIN PARAMETERIZATION: PASS")
print("UNIQUE POSITIVE t ELIMINATION: CERTIFIED")
print("PUBLISHED COMPATIBILITY EQUIVALENCE: PASS")
print("COMPATIBILITY SLOPE POSITIVITY: CERTIFIED")
print("RESULTANT-FREE REDUCTION: PASS")

print(
    "DIRECT GLOBAL CERTIFICATE:",
    "CERTIFIED" if certified else "OPEN"
)

print(
    "RESTRICTED D-Q COMPATIBILITY LOCUS:",
    "EMPTY" if certified else "OPEN"
)

print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
