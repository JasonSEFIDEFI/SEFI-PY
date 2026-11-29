import sympy as S
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CE ===")
print("GLOBAL POLYNOMIAL POSITIVITY ANALYSIS")

folder = Path(__file__).resolve().parent

print("\nSTAGE 1: reconstruct verified cubic")

source = folder / "CP098_T90C_R29CD.py"

text = source.read_text()

marker = 'print("\\nSTAGE 4: exact rational slice search")'

assert text.count(marker) == 1, (
    "STOP: source structure changed"
)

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

poly = S.Poly(G,t)

assert poly.degree() == 3

assert len(
    S.Poly(G,x,s,t).terms()
) == 63

print("PASS: verified cubic reconstructed")

print("\nSTAGE 2: coefficient decomposition")

a3,a2,a1,a0 = [
    S.factor(c)
    for c in poly.all_coeffs()
]

assert S.expand(
    G-(a3*t**3+a2*t**2+a1*t+a0)
) == 0

def coefficient_report(name,expr,variables):

    p = S.Poly(
        S.expand(expr),
        *variables
    )

    coefficients = p.coeffs()

    positive = sum(
        1 for c in coefficients if c>0
    )

    negative = sum(
        1 for c in coefficients if c<0
    )

    print("\n",name,sep="")
    print("Expression =",S.factor(expr))
    print("Monomials =",len(coefficients))
    print("Positive coefficients =",positive)
    print("Negative coefficients =",negative)

    if positive and not negative:

        print("CERTIFIED STRICTLY POSITIVE")
        return 1

    if negative and not positive:

        print("CERTIFIED STRICTLY NEGATIVE")
        return -1

    print("MIXED SIGNS OR ZERO")
    return 0

signs = {}

for name,expr in (
    ("a3",a3),
    ("a2",a2),
    ("a1",a1),
    ("a0",a0)
):

    signs[name] = coefficient_report(
        name,expr,(x,s)
    )

# Normalize the cubic orientation if necessary.

if signs["a3"] == -1:

    G = -G

    a3,a2,a1,a0 = (
        -a3,-a2,-a1,-a0
    )

    signs = {
        name:-value
        for name,value in signs.items()
    }

assert signs["a3"] == 1
assert signs["a0"] == 1

print("\nCERTIFIED: leading coefficient positive")
print("CERTIFIED: constant coefficient positive")

print("\nSTAGE 3: coefficient sign thresholds")

for name,expr in (
    ("a2",a2),
    ("a1",a1)
):

    p = S.Poly(expr,x)

    print("\n",name,sep="")
    print("Degree in x =",p.degree())

    for power in range(p.degree(),-1,-1):

        coefficient = S.factor(
            p.nth(power)
        )

        if coefficient == 0:
            continue

        coefficient_report(
            name+" x^"+str(power),
            coefficient,
            (s,)
        )

print("\nSTAGE 4: derivative discriminant")

# G'(t) = 3*a3*t^2 + 2*a2*t + a1
#
# The following expression determines
# the real stationary-point structure.

delta_derivative = S.factor(
    a2**2-3*a3*a1
)

print(
    "Derivative discriminant =",
    delta_derivative
)

assert S.expand(
    S.discriminant(S.diff(G,t),t)
    -4*delta_derivative
) == 0

print("PASS: derivative discriminant identity")

print("\nSTAGE 5: exact cubic discriminant")

delta = S.factor(
    a2**2*a1**2
    -4*a3*a1**3
    -4*a2**3*a0
    -27*a3**2*a0**2
    +18*a3*a2*a1*a0
)

assert S.expand(
    delta-S.discriminant(G,t)
) == 0

print("PASS: cubic discriminant identity")

constant,factors = S.factor_list(delta)

print("Discriminant constant =",constant)

for index,(factor,multiplicity) in enumerate(
    factors,1
):

    p = S.Poly(factor,x,s)

    print("\nFactor",index)
    print("Multiplicity =",multiplicity)
    print("Degree x =",p.degree(x))
    print("Degree s =",p.degree(s))
    print("Monomials =",len(p.terms()))

    coefficient_report(
        "Discriminant factor "+str(index),
        factor,
        (x,s)
    )

print("\nSTAGE 6: exact sufficient certificates")

# For a3>0 and a0>0:
#
# Certificate A:
# a2>=0 and a1>=0
#
# Certificate B:
# a1>=0 and a2^2-3*a3*a1<=0
#
# Certificate C:
# cubic discriminant<0
#
# Certificate C implies exactly one
# real root, which must be negative.

values = [
    S.Rational(1,1000),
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
    S.Integer(1000),
    S.Integer(10000)
]

counts = {
    "A":0,
    "B":0,
    "C":0,
    "unclassified":0
}

negative_a1 = 0
negative_a2 = 0
negative_both = 0
positive_root_slices = 0

unclassified = []

for xv in values:

    for sv in values:

        fixed = {x:xv,s:sv}

        g = S.Poly(
            G.subs(fixed),
            t,
            domain=S.QQ
        )

        A3,A2,A1,A0 = g.all_coeffs()

        assert A3>0
        assert A0>0

        if A1<0:
            negative_a1 += 1

        if A2<0:
            negative_a2 += 1

        if A1<0 and A2<0:
            negative_both += 1

        dd = A2**2-3*A3*A1

        if A2>=0 and A1>=0:

            counts["A"] += 1
            continue

        if A1>=0 and dd<=0:

            counts["B"] += 1
            continue

        if g.discriminant()<0:

            counts["C"] += 1
            continue

        counts["unclassified"] += 1

        roots = g.count_roots(0,S.oo)

        if roots>0:

            positive_root_slices += 1

        unclassified.append(
            (xv,sv,roots)
        )

print("Total slices =",len(values)**2)
print("Negative a1 slices =",negative_a1)
print("Negative a2 slices =",negative_a2)
print("Both negative =",negative_both)

print("Certificate counts =",counts)

assert sum(counts.values()) == len(values)**2

print(
    "Positive-root slices =",
    positive_root_slices
)

print("\nUnclassified slices:")

for item in unclassified:

    print(
        "x =",item[0],
        "s =",item[1],
        "positive roots =",item[2]
    )

print("\nSTAGE 7: additional positivity bounds")

# Split the cubic into two quadratics:
#
# G = t*(a3*t^2 + a2*t + c)
#     + ((a1-c)*t + a0)
#
# Alternatively:
#
# G = t^2*(a3*t + c)
#     + ((a2-c)*t^2 + a1*t + a0)
#
# Investigate sufficient discriminant bounds
# without claiming their global positivity.

B1 = S.factor(
    4*a3*a1-a2**2
)

B2 = S.factor(
    4*a2*a0-a1**2
)

coefficient_report(
    "Bound B1 = 4*a3*a1-a2^2",
    B1,
    (x,s)
)

coefficient_report(
    "Bound B2 = 4*a2*a0-a1^2",
    B2,
    (x,s)
)

print("\nSTAGE 8: exceptional branch implication")

U = env["U"]
V = env["Vbase"]
N = env["N"]
k = env["k"]
P = env["P"]

A,B,C = S.Poly(N,k).all_coeffs()

assert S.expand(
    P-(A*V**2-B*U*V+C*U**2)
) == 0

print("PASS: resultant quadratic-form identity")

print(
    "If U=V=0, the resultant vanishes."
)

print(
    "Therefore a global strict positivity "
    "certificate would exclude the exceptional "
    "branch as well."
)

print("\n===== R29CE SUMMARY =====")

print("CUBIC RECONSTRUCTION: PASS")
print("COEFFICIENT DECOMPOSITION: PASS")
print("LEADING COEFFICIENT POSITIVE: CERTIFIED")
print("CONSTANT COEFFICIENT POSITIVE: CERTIFIED")
print("DERIVATIVE DISCRIMINANT: PASS")
print("CUBIC DISCRIMINANT: PASS")
print("SUFFICIENT CERTIFICATE SEARCH: COMPLETE")
print("EXCEPTIONAL RESULTANT IMPLICATION: PASS")

print("GLOBAL STRICT POSITIVITY: OPEN")
print("GENERAL REAL COMPATIBILITY LOCUS: OPEN")
print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
