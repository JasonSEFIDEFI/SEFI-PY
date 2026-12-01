import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29ET =====")
print("CONTINUOUS SYMMETRIC COMPATIBILITY")
print("SymPy:", S.__version__)


def red(expr):
    return S.factor(S.cancel(expr))


def check(label, expr):

    t = perf_counter()
    result = red(expr)

    assert result == 0, (label, result)

    print(
        f"PASS: {label} "
        f"({perf_counter()-t:.3f}s)",
        flush=True
    )


print("\nSTAGE 1: verified ES reconstruction")

source = Path(__file__).resolve().with_name(
    "CP098_T90C_R29ES.py"
)

raw = source.read_bytes()

assert hashlib.sha256(raw).hexdigest() == (
    "e89ba1e9b33cf242dce18aa6f094995"
    "f3aa33851f5c51ed788d8661a3420faeb"
)

print("PASS: ES source integrity")

marker = (
    'print("\\nSTAGE 6: '
    'exact algebraic arithmetic")'
)

code = raw.decode()

assert code.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

with contextlib.redirect_stdout(io.StringIO()):
    exec(
        compile(
            code.split(marker, 1)[0],
            str(source),
            "exec"
        ),
        env
    )

k, n, w, gamma = (
    env[x] for x in
    ("k", "n", "w", "gamma")
)

Dsym = env["Dsym"]
Cdot_sym = env["Cdot_sym"]
terms = env["terms"]

print("PASS: symmetric field reconstructed")


print("\nSTAGE 2: exact compatibility polynomial")

Pnum, Pden = S.fraction(red(Dsym))

P = S.Poly(Pnum, gamma)

assert P.degree() == 2
assert not Pden.has(gamma)

print("Compatibility degree:", P.degree())
print("Compatibility denominator:", Pden)

A = red(P.nth(2))
B = red(P.nth(1))
C = red(P.nth(0))

check(
    "quadratic reconstruction",
    Pnum-(A*gamma**2+B*gamma+C)
)

print("A =", A)
print("B =", B)
print("C =", C)


print("\nSTAGE 3: coefficient sign audit")


def sign_audit(label, expr, generators):

    expr = S.factor(expr)

    if expr == 0:

        print(label, ": IDENTICALLY ZERO")

        return 0

    num, den = S.fraction(expr)

    pn = S.Poly(num, *generators)
    pd = S.Poly(den, *generators)

    nc = pn.coeffs()
    dc = pd.coeffs()

    assert all(c.is_Rational for c in nc)
    assert all(c.is_Rational for c in dc)

    npos = sum(1 for c in nc if c > 0)
    nneg = sum(1 for c in nc if c < 0)

    dpos = sum(1 for c in dc if c > 0)
    dneg = sum(1 for c in dc if c < 0)

    print(
        label,
        "numerator terms:", len(nc),
        "positive:", npos,
        "negative:", nneg
    )

    print(
        label,
        "denominator terms:", len(dc),
        "positive:", dpos,
        "negative:", dneg
    )

    ns = (
        1 if nneg == 0 else
        -1 if npos == 0 else 0
    )

    ds = (
        1 if dneg == 0 else
        -1 if dpos == 0 else 0
    )

    if ns != 0 and ds != 0:

        result = ns*ds

        print(
            label,
            "STRICT SIGN CERTIFICATE:",
            result
        )

        return result

    print(label, ": SIGN UNRESOLVED")

    return 0


generators = (k, n, w)

den_sign = sign_audit(
    "P denominator",
    Pden,
    generators
)

assert den_sign == 1

A_sign = sign_audit("A", A, generators)
B_sign = sign_audit("B", B, generators)
C_sign = sign_audit("C", C, generators)

if A_sign != 0 and A_sign == B_sign:

    print(
        "Quadratic is strictly monotone "
        "for gamma>0."
    )

    print(
        "A positive root exists iff "
        "the constant coefficient has "
        "the opposite sign."
    )

    print(
        "When it exists, that positive "
        "root is unique."
    )

else:

    print(
        "Global monotonicity not certified "
        "by coefficient signs."
    )


print("\nSTAGE 4: higher derivative polynomial")

# Assemble the higher derivative termwise.
# This avoids a single large global expansion.

numerators = []
denominators = []

for index, term in enumerate(terms, 1):

    num, den = S.fraction(
        S.cancel(term)
    )

    numerators.append(num)
    denominators.append(den)

    assert not den.has(gamma)

    print(
        "Processed derivative term",
        index,
        "of",
        len(terms),
        flush=True
    )

common_den = S.Integer(1)

for den in denominators:

    common_den = S.lcm(
        common_den, den
    )

common_den = S.factor(common_den)

assert not common_den.has(gamma)

Q = S.Poly(0, gamma)

for index, (num, den) in enumerate(
    zip(numerators, denominators), 1
):

    scaled = S.cancel(
        common_den/den
    )

    assert not scaled.has(gamma)

    Q += S.Poly(
        num, gamma
    ).mul_ground(scaled)

    print(
        "Assembled polynomial term",
        index,
        flush=True
    )

Qnum = Q.as_expr()

print("Higher derivative degree:", Q.degree())

print(
    "Higher derivative denominator:",
    common_den
)

Qden_sign = sign_audit(
    "Q denominator",
    common_den,
    generators
)

assert Qden_sign != 0

if Qden_sign < 0:

    Q = -Q
    common_den = -common_den
    Qnum = Q.as_expr()

print("PASS: positive denominator normalization")


print("\nSTAGE 5: exact polynomial reduction")

# Use pseudo-division to avoid introducing
# unnecessary parameter-dependent denominators.

quotient, remainder = S.pdiv(Q, P)

exponent = max(
    0,
    Q.degree()-P.degree()+1
)

assert remainder.is_zero or remainder.degree() < 2

check(
    "pseudo-division reconstruction",
    A**exponent*Qnum
    -quotient.as_expr()*Pnum
    -remainder.as_expr()
)

U = red(remainder.nth(1))
V = red(remainder.nth(0))

print("Pseudo-division exponent:", exponent)

print(
    "Reduced higher derivative degree:",
    remainder.degree()
)

print(
    "U operation count:",
    S.count_ops(U)
)

print(
    "V operation count:",
    S.count_ops(V)
)

U_sign = sign_audit(
    "Reduced linear coefficient U",
    U,
    generators
)

V_sign = sign_audit(
    "Reduced constant coefficient V",
    V,
    generators
)

if (
    U_sign != 0
    and U_sign == V_sign
):

    print(
        "GLOBAL CERTIFICATE: "
        "the reduced higher derivative "
        "cannot vanish for positive gamma."
    )

    global_certificate = True

elif U == 0 and V_sign != 0:

    print(
        "GLOBAL CERTIFICATE: "
        "strictly nonzero constant remainder."
    )

    global_certificate = True

elif V == 0 and U_sign != 0:

    print(
        "GLOBAL CERTIFICATE: "
        "strictly nonzero linear remainder."
    )

    global_certificate = True

else:

    global_certificate = False

    print(
        "No global sign certificate "
        "from the direct remainder."
    )


print("\nSTAGE 6: resultant structure")

# For P=A*g^2+B*g+C and L=U*g+V,
# the resultant is A*V^2-B*U*V+C*U^2.
#
# Verify the generic identity independently.

a, b, c, u, v, x = S.symbols(
    "a b c u v x"
)

generic = S.resultant(
    a*x**2+b*x+c,
    u*x+v,
    x
)

check(
    "generic resultant identity",
    generic-(a*v**2-b*u*v+c*u**2)
)

resultant_expression = (
    A*V**2-B*U*V+C*U**2
)

print(
    "Unexpanded resultant operation count:",
    S.count_ops(resultant_expression)
)

print(
    "A simultaneous root requires "
    "the resultant to vanish."
)

print(
    "Global resultant expansion deferred "
    "until coefficient structure is reviewed."
)


print("\nSTAGE 7: exact regression and expanded slices")

K_values = [
    S.Rational(1, 4),
    S.Rational(1, 2),
    S.Integer(1),
    S.Integer(3),
    S.Integer(8)
]

N_values = [
    S.Rational(1, 4),
    S.Integer(1),
    S.Integer(4),
    S.Integer(16),
    S.Integer(64)
]

W_values = [
    S.Rational(1, 4),
    S.Rational(1, 2),
    S.Integer(1),
    S.Integer(2),
    S.Integer(4)
]

counts = {
    "slices": 0,
    "degree_drops": 0,
    "zero_polynomials": 0,
    "positive_roots": 0,
    "positive_higher": 0,
    "negative_higher": 0,
    "higher_survivors": 0,
    "noncoprime_pairs": 0
}

survivors = []
negative_records = []

for K in K_values:
    for N in N_values:
        for IW in W_values:

            point = {
                k: K,
                n: N,
                w: IW
            }

            counts["slices"] += 1

            pp = S.Poly(
                Pnum.subs(point),
                gamma,
                domain=S.QQ
            )

            if pp.is_zero:

                counts["zero_polynomials"] += 1

                print(
                    "ZERO COMPATIBILITY POLYNOMIAL:",
                    K, N, IW
                )

                continue

            if pp.degree() != 2:

                counts["degree_drops"] += 1

            qq = S.Poly(
                Qnum.subs(point),
                gamma,
                domain=S.QQ
            )

            lp = S.Poly(
                (U*gamma+V).subs(point),
                gamma,
                domain=S.QQ
            )

            check(
                "slice pseudo-division",
                (
                    A.subs(point)**exponent
                    *qq-lp
                ).rem(pp).as_expr()
            )

            gcd = pp.gcd(qq)

            if gcd.degree() > 0:

                counts["noncoprime_pairs"] += 1

            roots = [
                root
                for root in pp.sqf_part().real_roots()
                if root > 0
            ]

            denominator_value = red(
                common_den.subs(point)
            )

            assert denominator_value > 0

            for root in roots:

                counts["positive_roots"] += 1

                if root.is_Rational:

                    mp = S.Poly(
                        gamma-root,
                        gamma,
                        domain=S.QQ
                    )

                else:

                    mp = S.Poly(
                        S.minimal_polynomial(
                            root, gamma
                        ),
                        gamma,
                        domain=S.QQ
                    ).monic()

                residual = qq.rem(mp)

                if residual.is_zero:

                    counts["higher_survivors"] += 1

                    survivors.append(
                        (K, N, IW, root)
                    )

                    print(
                        "EXACT HIGHER SURVIVOR:",
                        K, N, IW, root
                    )

                    continue

                exact_value = (
                    residual.as_expr().subs(
                        gamma, root
                    )/denominator_value
                )

                sign = S.sign(exact_value)

                assert sign in (
                    S.Integer(-1),
                    S.Integer(1)
                )

                if sign == 1:

                    counts["positive_higher"] += 1

                else:

                    counts["negative_higher"] += 1

                    negative_records.append(
                        (K, N, IW, root)
                    )

                print(
                    "Positive gamma candidate:",
                    K, N, IW,
                    "gamma =", S.N(root, 12),
                    "higher sign =", sign,
                    flush=True
                )

            if counts["slices"] % 25 == 0:

                print(
                    "Completed",
                    counts["slices"],
                    "of 125 slices",
                    flush=True
                )


print("\nSTAGE 8: classification audit")

assert counts["slices"] == 125

assert counts["positive_roots"] == (
    counts["positive_higher"]
    +counts["negative_higher"]
    +counts["higher_survivors"]
)

for key, value in counts.items():

    print(f"{key}: {value}")

print("Higher survivors:", survivors)
print("Negative higher records:", negative_records)

print("Global direct sign certificate:", global_certificate)

if (
    counts["positive_higher"] > 0
    and counts["negative_higher"] > 0
):

    print(
        "Mixed higher signs observed."
    )

    print(
        "A connecting admissible path "
        "must be established before "
        "inferring a continuous zero."
    )


print("\nSTAGE 9: interpretation stop-gate")

print(
    "The investigation concerns "
    "reflection-fixed states."
)

print(
    "A global certificate, if obtained, "
    "applies only to the symmetric "
    "open rank-two locus."
)

print(
    "Finite parameter slices do not "
    "establish continuous-domain exclusion."
)

print(
    "Persistent nonsymmetric trajectories "
    "remain a separate problem."
)

print("\n===== R29ET SUMMARY =====")

print("SOURCE INTEGRITY: PASS")
print("EXACT QUADRATIC STRUCTURE: PASS")
print("COEFFICIENT SIGN AUDIT: COMPLETE")
print("HIGHER DERIVATIVE POLYNOMIAL: PASS")
print("EXACT PSEUDO-DIVISION: PASS")
print("GENERIC RESULTANT IDENTITY: PASS")
print("PARAMETER SLICES:", counts["slices"])
print("POSITIVE ROOTS:", counts["positive_roots"])
print("POSITIVE HIGHER:", counts["positive_higher"])
print("NEGATIVE HIGHER:", counts["negative_higher"])
print("HIGHER SURVIVORS:", counts["higher_survivors"])
print("GLOBAL SIGN CERTIFICATE:", global_certificate)
print("GENERAL PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
