import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EM =====")
print("GLOBAL CUBIC STRUCTURE AND SYMMETRIC RESULTANT")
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


print("\nSTAGE 1: verified EL reconstruction")

source = Path(__file__).resolve().with_name(
    "CP098_T90C_R29EL.py"
)

raw = source.read_bytes()

assert hashlib.sha256(raw).hexdigest() == (
    "564f541f18ccb0f2d2509d6d9c3d1eb55"
    "ce52703fe6579f1159d1fcdcd1456a2"
)

print("PASS: EL source integrity")

marker = (
    'print("\\nSTAGE 8: '
    'exact rational slices")'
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

k, n, w, ps, pw, alpha = (
    env[x] for x in
    ("k", "n", "w", "ps", "pw", "alpha")
)

H = env["H"]
P = env["P"]
Pdot = env["Pdot"]

denominator = env["denominator"]

variables = env["variables"]
rates = env["rates"]

direction = env["direction"]

E6 = env["E6"]

print("PASS: six-variable compatibility reconstructed")


print("\nSTAGE 2: global cubic coefficient bounds")

a3 = red(P.nth(3)/denominator)

expected_a3 = (
    (2883*w+56*k*n)
    /(2883*w+112*k*n)
)

check(
    "global leading coefficient",
    a3-expected_a3
)

lower = red(a3-S.Rational(1, 2))
upper = red(1-a3)

check(
    "strict lower-bound certificate",
    lower
    -2883*w/(2*(2883*w+112*k*n))
)

check(
    "strict upper-bound certificate",
    upper
    -56*k*n/(2883*w+112*k*n)
)

print("Leading coefficient:", a3)
print("Lower-bound gap:", lower)
print("Upper-bound gap:", upper)

print("For K,N,IW > 0:")
print("1/2 < leading coefficient < 1")

assert P.degree() == 3

print("Cubic degree cannot drop.")
print("At least one real root exists.")
print("No identically zero cubic is possible.")


print("\nSTAGE 3: differentiated degree bounds")

# Combine the six directional terms
# using their rational denominators.

terms = [
    S.diff(P.as_expr(), x)*dx
    for x, dx in zip(variables, rates)
]

denoms = []

for term in terms:
    _, den = S.fraction(S.cancel(term))

    assert not den.has(alpha)

    denoms.append(den)

common_den = S.Integer(1)

for den in denoms:
    common_den = S.lcm(common_den, den)

assert not common_den.has(alpha)

print("PASS: derivative denominators independent of alpha")

# Construct the numerator coefficient by
# coefficient rather than globally expanding
# the complete rational vector field.

Q = S.Poly(0, alpha)

for i, term in enumerate(terms):

    scaled = S.cancel(common_den*term)

    num, den = S.fraction(scaled)

    assert not den.has(alpha)

    Q += S.Poly(num, alpha).mul_ground(1/den)

    print(
        f"PASS: directional contribution {i+1}",
        flush=True
    )

print("P degree:", P.degree())
print("Q degree:", Q.degree())

assert Q.degree() <= 4

print("Differentiated degree bound: <= 4")

print("Common denominator:", S.factor(common_den))

den_poly = S.Poly(common_den, k, n, w)

coeffs = den_poly.coeffs()

assert (
    all(x > 0 for x in coeffs)
    or
    all(x < 0 for x in coeffs)
)

print("PASS: derivative denominator nonzero")


print("\nSTAGE 4: symmetric polynomial reduction")

sym = {
    ps: S.Integer(0),
    pw: S.Integer(0)
}

Ps = S.Poly(
    P.as_expr().subs(sym),
    alpha
)

Qs = S.Poly(
    Q.as_expr().subs(sym),
    alpha
)

assert Ps.nth(0) == 0
assert Ps.nth(2) == 0

assert Qs.nth(1) == 0
assert Qs.nth(3) == 0

A = red(Ps.nth(3))
B = red(Ps.nth(1))

U = red(Qs.nth(4))
V = red(Qs.nth(2))
W = red(Qs.nth(0))

check(
    "symmetric cubic reconstruction",
    Ps.as_expr()-alpha*(A*alpha**2+B)
)

check(
    "symmetric quartic reconstruction",
    Qs.as_expr()
    -(U*alpha**4+V*alpha**2+W)
)

assert A != 0

print("P_s = alpha*(A*alpha^2+B)")
print("Q_s = U*alpha^4+V*alpha^2+W")

print("PASS: symmetric degree and parity structure")


print("\nSTAGE 5: universal resultant identity")

a, b, u, v, t = S.symbols(
    "A B U V W",
    real=True
)

p_generic = alpha*(a*alpha**2+b)

q_generic = (
    u*alpha**4+v*alpha**2+t
)

resultant_generic = S.resultant(
    p_generic,
    q_generic,
    alpha
)

candidate = (
    t*(u*b**2-v*a*b+t*a**2)**2
)

check(
    "universal symmetric resultant",
    resultant_generic-candidate
)

print("Exact resultant:")
print("W*(U*B^2-V*A*B+W*A^2)^2")

print(
    "Central branch compatibility: W=0"
)

print(
    "Noncentral branch compatibility:"
)

print("B<0 and U*B^2-V*A*B+W*A^2=0")


print("\nSTAGE 6: exact branch decomposition")

# Avoid expanding the full resultant.
# Preserve its mathematically exact
# factored representation.

central = W

noncentral = (
    U*B**2
    -V*A*B
    +W*A**2
)

check(
    "central branch derivative",
    Qs.as_expr().subs(alpha, 0)-central
)

x = S.Dummy("x", real=True)

quadratic = U*x**2+V*x+W

check(
    "noncentral branch certificate",
    A**2*quadratic.subs(x, -B/A)
    -noncentral
)

print("PASS: branch decomposition")

print("Central factor operation count:",
      S.count_ops(central))

print("Noncentral factor operation count:",
      S.count_ops(noncentral))

print("Central factor:")
print(central)


print("\nSTAGE 7: exact symmetric slice regression")

K_values = [
    S.Rational(1, 2),
    S.Integer(1),
    S.Integer(3),
    S.Integer(8)
]

N_values = [
    S.Rational(1, 4),
    S.Integer(1),
    S.Integer(4),
    S.Integer(16)
]

W_values = [
    S.Rational(1, 2),
    S.Integer(1),
    S.Integer(2)
]

counts = {
    "slices": 0,
    "central_roots": 0,
    "central_exclusions": 0,
    "central_survivors": 0,
    "noncentral_roots": 0,
    "noncentral_exclusions": 0,
    "noncentral_survivors": 0,
    "positive_central_residuals": 0,
    "negative_central_residuals": 0,
    "positive_noncentral_residuals": 0,
    "negative_noncentral_residuals": 0
}

records = []

for K in K_values:
    for N in N_values:
        for IW in W_values:

            case = {
                k: K,
                n: N,
                w: IW
            }

            av, bv, uv, vv, wv = [
                red(expr.subs(case))
                for expr in (A, B, U, V, W)
            ]

            assert av > 0

            counts["slices"] += 1

            counts["central_roots"] += 1

            if wv == 0:

                counts["central_survivors"] += 1

                records.append(
                    ("central", case)
                )

            else:

                counts["central_exclusions"] += 1

                key = (
                    "positive_central_residuals"
                    if wv > 0 else
                    "negative_central_residuals"
                )

                counts[key] += 1

            if bv < 0:

                counts["noncentral_roots"] += 2

                residual = (
                    uv*bv**2
                    -vv*av*bv
                    +wv*av**2
                )

                if residual == 0:

                    counts["noncentral_survivors"] += 2

                    records.append(
                        (
                            "noncentral",
                            case,
                            -bv/av
                        )
                    )

                else:

                    counts["noncentral_exclusions"] += 2

                    key = (
                        "positive_noncentral_residuals"
                        if residual > 0 else
                        "negative_noncentral_residuals"
                    )

                    counts[key] += 1

            # Independent resultant regression
            # using the specialized polynomials.

            p_case = alpha*(
                av*alpha**2+bv
            )

            q_case = (
                uv*alpha**4
                +vv*alpha**2
                +wv
            )

            direct = S.resultant(
                p_case,
                q_case,
                alpha
            )

            formula = wv*(
                uv*bv**2
                -vv*av*bv
                +wv*av**2
            )**2

            # The universal formula uses a
            # quartic degree convention.
            # Account for specialized degree drops.

            q_degree = S.Poly(
                q_case, alpha
            ).degree()

            if q_case != 0:

                assert (
                    direct*av**(4-q_degree)
                    == formula
                )

            else:
                assert formula == 0

            if counts["slices"] % 12 == 0:

                print(
                    "Completed",
                    counts["slices"],
                    "symmetric slices",
                    flush=True
                )


print("\nSTAGE 8: classification audit")

for key, value in counts.items():
    print(f"{key}: {value}")

assert counts["slices"] == 48

assert (
    counts["central_exclusions"]
    +counts["central_survivors"]
    ==counts["central_roots"]
)

assert (
    counts["noncentral_exclusions"]
    +counts["noncentral_survivors"]
    ==counts["noncentral_roots"]
)

# These slices are a subset of EL.

assert counts["central_survivors"] == 0
assert counts["noncentral_survivors"] == 0

print("PASS: EL symmetric subset reproduced")

print("Surviving records:", records)


print("\nSTAGE 9: central factor sign investigation")

central_num, central_den = S.fraction(
    red(central)
)

central_poly = S.Poly(
    central_num,
    k, n, w
)

positive_terms = sum(
    1
    for coeff in central_poly.coeffs()
    if coeff > 0
)

negative_terms = sum(
    1
    for coeff in central_poly.coeffs()
    if coeff < 0
)

print("Central numerator terms:",
      len(central_poly.terms()))

print("Positive coefficients:", positive_terms)
print("Negative coefficients:", negative_terms)

print("Central denominator:", central_den)

if positive_terms and negative_terms:

    print(
        "Mixed coefficients: no direct "
        "coefficient-sign certificate."
    )

else:

    print(
        "Uniform coefficient sign detected; "
        "denominator sign must also be retained."
    )

if (
    counts["positive_central_residuals"] > 0
    and
    counts["negative_central_residuals"] > 0
):

    print(
        "Both central residual signs occur "
        "in the positive parameter domain."
    )

    print(
        "By continuity, central first-order "
        "compatibility zeros exist between "
        "opposite-sign parameter points."
    )

    print(
        "Higher preservation is then required."
    )

else:

    print(
        "No opposite-sign central samples "
        "found in this investigation."
    )


print("\nSTAGE 10: interpretation stop-gate")

print(
    "The cubic degree is globally fixed "
    "on the positive domain."
)

print(
    "The symmetric resultant is known "
    "in exact factored form."
)

print(
    "The symmetric slice exclusions "
    "do not establish global nonexistence."
)

print(
    "Common-root loci require higher "
    "preservation and realizability analysis."
)

print("\n===== R29EM SUMMARY =====")

print("EL SOURCE INTEGRITY: PASS")
print("GLOBAL CUBIC DEGREE: ESTABLISHED")
print("STRICT LEADING COEFFICIENT BOUNDS: PASS")
print("REAL ROOT EXISTENCE: ESTABLISHED")
print("DIFFERENTIATED DEGREE BOUND: PASS")
print("DERIVATIVE DENOMINATOR CONTROL: PASS")
print("SYMMETRIC POLYNOMIAL REDUCTION: PASS")
print("UNIVERSAL RESULTANT IDENTITY: PASS")
print("EXACT BRANCH DECOMPOSITION: PASS")

print("SYMMETRIC SLICES:", counts["slices"])

print(
    "CENTRAL SURVIVORS:",
    counts["central_survivors"]
)

print(
    "NONCENTRAL SURVIVORS:",
    counts["noncentral_survivors"]
)

print("EL SYMMETRIC REGRESSION: PASS")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
