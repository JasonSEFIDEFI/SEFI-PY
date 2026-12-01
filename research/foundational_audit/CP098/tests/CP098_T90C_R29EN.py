import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EN =====")
print("EXACT CENTRAL WITNESSES AND THIRD-ORDER PRESERVATION")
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


print("\nSTAGE 1: verified EM reconstruction")

source = Path(__file__).resolve().with_name(
    "CP098_T90C_R29EM.py"
)

raw = source.read_bytes()

assert hashlib.sha256(raw).hexdigest() == (
    "d80bf677c9ad51f72c23c673ca0738b62"
    "a2c210477146d932aadfed4560e3cc2"
)

print("PASS: corrected EM source integrity")

marker = (
    'print("\\nSTAGE 7: '
    'exact symmetric slice regression")'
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

variables = env["variables"]
rates = env["rates"]

P = env["P"].as_expr()
Pdot = env["Pdot"]

central = env["central"]
common_den = env["common_den"]

assert len(variables) == 6
assert len(rates) == 6

print("PASS: verified compatibility field reconstructed")


print("\nSTAGE 2: reflection-fixed derivative structure")

fixed = {
    alpha: S.Integer(0),
    ps: S.Integer(0),
    pw: S.Integer(0)
}

odd = [
    i for i, x in enumerate(variables)
    if x in fixed
]

even = [
    i for i, x in enumerate(variables)
    if x not in fixed
]


def at_fixed(expr):
    return red(
        S.sympify(expr).subs(
            fixed,
            simultaneous=True
        )
    )


check("central P vanishes", at_fixed(P))

f0 = [at_fixed(f) for f in rates]

for i in even:

    check(
        f"even-coordinate velocity {variables[i]}",
        f0[i]
    )

gradient = [
    S.diff(P, x)
    for x in variables
]

g0 = [
    at_fixed(g)
    for g in gradient
]

for i in even:

    check(
        f"even-coordinate gradient {variables[i]}",
        g0[i]
    )

first = sum(
    g0[i]*f0[i]
    for i in odd
)

check(
    "central first derivative certificate",
    first*common_den-central
)

print("PASS: central compatibility reconstructed")


print("\nSTAGE 3: acceleration and jerk")

dimension = len(variables)

J = S.Matrix([
    [
        at_fixed(S.diff(f, x))
        for x in variables
    ]
    for f in rates
])

f0_matrix = S.Matrix(f0)

acceleration = J*f0_matrix

for i in odd:

    check(
        f"odd-coordinate acceleration {variables[i]}",
        acceleration[i]
    )

jerk = [S.Integer(0)]*dimension

for i in odd:

    hessian_terms = []

    for j in odd:
        for l in odd:

            derivative = at_fixed(
                S.diff(
                    rates[i],
                    variables[j],
                    variables[l]
                )
            )

            if derivative != 0:

                hessian_terms.append(
                    derivative*f0[j]*f0[l]
                )

    jerk[i] = (
        sum(hessian_terms)
        +sum(
            J[i, j]*acceleration[j]
            for j in even
        )
    )

    print(
        "PASS: jerk reconstruction",
        variables[i],
        flush=True
    )

print("PASS: reflection-compatible dynamical jet")


print("\nSTAGE 4: second derivative parity")

second_terms = []

for i in odd:
    for j in odd:

        derivative = at_fixed(
            S.diff(
                P,
                variables[i],
                variables[j]
            )
        )

        second_terms.append(
            derivative*f0[i]*f0[j]
        )

second_terms.extend(
    g0[i]*acceleration[i]
    for i in range(dimension)
)

check(
    "central second derivative vanishes",
    sum(second_terms)
)


print("\nSTAGE 5: compact third derivative")

third_terms = []

# D^3 P[F,F,F]

for i in odd:
    for j in odd:
        for l in odd:

            derivative = at_fixed(
                S.diff(
                    P,
                    variables[i],
                    variables[j],
                    variables[l]
                )
            )

            if derivative != 0:

                third_terms.append(
                    derivative
                    *f0[i]*f0[j]*f0[l]
                )

# 3 D^2 P[F, acceleration]

for i in odd:
    for j in even:

        derivative = at_fixed(
            S.diff(
                P,
                variables[i],
                variables[j]
            )
        )

        if derivative != 0:

            third_terms.append(
                3*derivative
                *f0[i]*acceleration[j]
            )

# Gradient P dot jerk

for i in odd:

    if g0[i] != 0:

        third_terms.append(
            g0[i]*jerk[i]
        )

third = sum(third_terms)

assert third.free_symbols <= {k, n, w}

print("Third derivative terms:", len(third_terms))
print("Third derivative operation count:",
      S.count_ops(third))

print("PASS: third-order central expression constructed")


print("\nSTAGE 6: independent rational jet regression")

# Independently generate the Taylor jet of the
# full six-variable system at a rational state.
# This checks the third derivative formula
# without differentiating the entire expression.

case = {
    k: S.Integer(3),
    n: S.Integer(4),
    w: S.Integer(1),
    **fixed
}

t = S.Dummy("t", real=True)

state0 = S.Matrix([
    case[x]
    for x in variables
])

v0 = S.Matrix([
    red(f.subs(case))
    for f in rates
])

J0 = S.Matrix([
    [
        red(S.diff(f, x).subs(case))
        for x in variables
    ]
    for f in rates
])

a0 = J0*v0

b0 = []

for i, f in enumerate(rates):

    value = sum(
        S.diff(
            f,
            variables[j],
            variables[l]
        ).subs(case)*v0[j]*v0[l]

        for j in odd
        for l in odd
    )

    value += (J0*a0)[i]

    b0.append(red(value))

for i in range(dimension):

    check(
        f"independent acceleration {variables[i]}",
        acceleration[i].subs(case)-a0[i]
    )

    check(
        f"independent jerk {variables[i]}",
        S.sympify(jerk[i]).subs(case)-b0[i]
    )

jet = [
    state0[i]
    +v0[i]*t
    +a0[i]*t**2/2
    +b0[i]*t**3/6

    for i in range(dimension)
]

# P is polynomial. Evaluate its Taylor
# coefficient using truncated polynomial
# multiplication.

Ppoly = S.Poly(P, *variables)

def trunc(expr):
    return S.Poly(
        S.expand(expr),
        t
    ).rem(
        S.Poly(t**4, t)
    ).as_expr()


powers = []

for i in range(dimension):

    max_degree = Ppoly.degree(variables[i])

    row = [S.Integer(1)]

    for j in range(max_degree):

        row.append(
            trunc(row[-1]*jet[i])
        )

    powers.append(row)

jetP = S.Integer(0)

for exponents, coeff in Ppoly.terms():

    term = coeff

    for i, exponent in enumerate(exponents):

        term = trunc(
            term*powers[i][exponent]
        )

    jetP += term

jetP = S.Poly(jetP, t)

check(
    "independent first Taylor derivative",
    jetP.nth(1)-first.subs(case)
)

check(
    "independent second Taylor derivative",
    2*jetP.nth(2)
)

check(
    "independent third Taylor derivative",
    6*jetP.nth(3)-third.subs(case)
)

print("PASS: independent Taylor-jet regression")


print("\nSTAGE 7: exact algebraic witness construction")

# Fix K and IW and solve the central
# compatibility polynomial exactly in N.

K_values = [
    S.Rational(1, 2),
    S.Integer(1),
    S.Integer(3),
    S.Integer(8)
]

W_values = [
    S.Rational(1, 2),
    S.Integer(1),
    S.Integer(2)
]

counts = {
    "parameter_lines": 0,
    "positive_algebraic_roots": 0,
    "third_derivative_exclusions": 0,
    "third_derivative_survivors": 0,
    "zero_polynomials": 0
}

records = []

for K in K_values:
    for IW in W_values:

        counts["parameter_lines"] += 1

        line = {k: K, w: IW}

        central_line = red(
            central.subs(line)
        )

        p = S.Poly(
            central_line,
            n,
            domain=S.QQ
        )

        if p.is_zero:

            counts["zero_polynomials"] += 1

            records.append(
                ("identically zero", K, IW)
            )

            continue

        roots = [
            root
            for root in p.sqf_part().real_roots()
            if root > 0
        ]

        counts[
            "positive_algebraic_roots"
        ] += len(roots)

        print(
            "K =", K,
            "IW =", IW,
            "positive roots =", len(roots),
            flush=True
        )

        if not roots:
            continue

        # Substitute the parameter line
        # before combining third-order terms.

        third_line = red(
            sum(
                term.subs(line)
                for term in third_terms
            )
        )

        numerator, denominator = S.fraction(
            third_line
        )

        q = S.Poly(
            numerator,
            n,
            domain=S.QQ
        )

        den = S.Poly(
            denominator,
            n,
            domain=S.QQ
        )

        for root in roots:

            if root.is_Rational:

                mp = S.Poly(
                    n-root,
                    n,
                    domain=S.QQ
                )

            else:

                mp = S.Poly(
                    S.minimal_polynomial(root, n),
                    n,
                    domain=S.QQ
                ).monic()

            assert p.rem(mp).is_zero

            den_remainder = den.rem(mp)

            assert not den_remainder.is_zero

            assert den_remainder.gcd(
                mp
            ).degree() == 0

            remainder = (
                q.rem(mp)
                *S.invert(den_remainder, mp)
            ).rem(mp)

            print("\nExact algebraic witness")
            print("K =", K)
            print("IW =", IW)
            print("N =", root)
            print("N approximate =", S.N(root, 15))
            print("Minimal polynomial:", mp.as_expr())
            print("P = 0: exact")
            print("First derivative = 0: exact")
            print("Second derivative = 0: symmetry")
            print(
                "Third derivative remainder:",
                remainder.as_expr()
            )

            if remainder.is_zero:

                counts[
                    "third_derivative_survivors"
                ] += 1

                records.append(
                    ("survivor", K, IW, root)
                )

                print(
                    "Higher preservation required."
                )

            else:

                counts[
                    "third_derivative_exclusions"
                ] += 1

                print(
                    "Third derivative approximate:",
                    S.N(
                        remainder.as_expr().subs(
                            n, root
                        ),
                        15
                    )
                )

                print(
                    "EXCLUDED: third derivative nonzero"
                )


print("\nSTAGE 8: exact classification audit")

for key, value in counts.items():

    print(f"{key}: {value}")

assert counts["parameter_lines"] == 12

assert (
    counts["third_derivative_exclusions"]
    +counts["third_derivative_survivors"]
    ==counts["positive_algebraic_roots"]
)

assert counts["positive_algebraic_roots"] > 0

print("PASS: exact positive compatibility witnesses")

print("Surviving records:", records)


print("\nSTAGE 9: interpretation stop-gate")

print(
    "Exact algebraic witnesses satisfy "
    "P=0 and first differentiated compatibility."
)

print(
    "Second differentiated compatibility "
    "vanishes at reflection-fixed states."
)

print(
    "Third derivative exclusions are exact "
    "minimal-polynomial certificates."
)

print(
    "The tested parameter lines do not exhaust "
    "the continuous admissible domain."
)

print("\n===== R29EN SUMMARY =====")

print("EM SOURCE INTEGRITY: PASS")
print("REFLECTION-FIXED STRUCTURE: PASS")
print("FIRST DERIVATIVE CERTIFICATE: PASS")
print("DYNAMICAL JET RECONSTRUCTION: PASS")
print("SECOND DERIVATIVE PARITY: PASS")
print("THIRD DERIVATIVE CONSTRUCTION: PASS")
print("INDEPENDENT TAYLOR REGRESSION: PASS")
print("EXACT ALGEBRAIC WITNESSES: ESTABLISHED")

print(
    "PARAMETER LINES:",
    counts["parameter_lines"]
)

print(
    "POSITIVE ALGEBRAIC ROOTS:",
    counts["positive_algebraic_roots"]
)

print(
    "THIRD DERIVATIVE EXCLUSIONS:",
    counts["third_derivative_exclusions"]
)

print(
    "THIRD DERIVATIVE SURVIVORS:",
    counts["third_derivative_survivors"]
)

print(
    "ZERO POLYNOMIALS:",
    counts["zero_polynomials"]
)

print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
