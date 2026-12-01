import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EU =====")
print("CONTINUOUS HIGHER COMPATIBILITY EXISTENCE")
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


print("\nSTAGE 1: ET source reconstruction")

source = Path(__file__).resolve().with_name(
    "CP098_T90C_R29ET.py"
)

raw = source.read_bytes()

print(
    "ET source SHA256:",
    hashlib.sha256(raw).hexdigest()
)

marker = (
    'print("\\nSTAGE 7: '
    'exact regression and expanded slices")'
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

A = env["A"]
B = env["B"]
C = env["C"]

Pnum = env["Pnum"]
Pden = env["Pden"]

Qnum = env["Qnum"]
Qden = env["common_den"]

U = env["U"]
V = env["V"]

assert env["A_sign"] == -1
assert env["B_sign"] == -1

print("PASS: inherited ES source verification")
print("PASS: ET polynomial reconstruction")
print("PASS: strict coefficient signs")


print("\nSTAGE 2: exact connecting parameter line")

line = {
    k: S.Rational(1, 4),
    w: S.Rational(1, 4)
}

left = S.Integer(4)
right = S.Integer(16)

a = red(A.subs(line))
b = red(B.subs(line))
c = red(C.subs(line))

p = red(Pnum.subs(line))
q = red(Qnum.subs(line))

pd = red(Pden.subs(line))
qd = red(Qden.subs(line))

u = red(U.subs(line))
v = red(V.subs(line))

check(
    "restricted quadratic reconstruction",
    p-(a*gamma**2+b*gamma+c)
)

assert not pd.has(gamma)
assert not qd.has(gamma)

print("K = IW = 1/4")
print("N interval: [4,16]")

print(
    "Constant coefficient degree:",
    S.Poly(c, n).degree()
)


print("\nSTAGE 3: exact interval positivity")


def interval_positive(expr, lo, hi):

    num, den = S.fraction(red(expr))

    pn = S.Poly(num, n, domain=S.QQ)
    pd = S.Poly(den, n, domain=S.QQ)

    if pn.is_zero or pd.is_zero:
        return False

    if pn.eval(lo) == 0:
        return False

    if pn.eval(hi) == 0:
        return False

    if pd.eval(lo) == 0:
        return False

    if pd.eval(hi) == 0:
        return False

    nr = pn.count_roots(lo, hi)
    dr = pd.count_roots(lo, hi)

    print(
        "Interval numerator roots:", nr,
        "denominator roots:", dr
    )

    return (
        nr == 0
        and dr == 0
        and expr.subs(n, lo) > 0
    )


assert interval_positive(-a, left, right)
assert interval_positive(-b, left, right)

assert interval_positive(pd, left, right)
assert interval_positive(qd, left, right)

print("PASS: quadratic signs on full interval")
print("PASS: denominator positivity")

connected = interval_positive(
    c, left, right
)

print(
    "Full interval constant positivity:",
    connected
)

intervals = []

if connected:

    intervals.append((left, right))

else:

    # Do not infer connectivity from samples.
    # Search for certified positive subintervals.

    for j in range(4, 16):

        lo = S.Integer(j)
        hi = S.Integer(j+1)

        if interval_positive(c, lo, hi):

            intervals.append((lo, hi))

print("Certified intervals:", intervals)


print("\nSTAGE 4: exact endpoint signs")


def positive_root(point):

    pp = S.Poly(
        p.subs(n, point),
        gamma,
        domain=S.QQ
    )

    roots = [
        root
        for root in pp.real_roots()
        if root > 0
    ]

    assert len(roots) == 1

    return roots[0]


def higher_sign(point):

    root = positive_root(point)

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

    qq = S.Poly(
        q.subs(n, point),
        gamma,
        domain=S.QQ
    )

    rem = qq.rem(mp)

    value = (
        rem.as_expr().subs(gamma, root)
        /qd.subs(n, point)
    )

    sign = S.sign(value)

    assert sign in (
        S.Integer(-1),
        S.Integer(0),
        S.Integer(1)
    )

    print(
        "N =", point,
        "gamma =", S.N(root, 15),
        "higher sign =", sign
    )

    return sign


left_sign = higher_sign(left)
right_sign = higher_sign(right)

assert left_sign == -1
assert right_sign == 1

print("PASS: exact ET endpoint regression")

brackets = []

for lo, hi in intervals:

    sl = higher_sign(lo)
    sr = higher_sign(hi)

    if sl*sr < 0:

        brackets.append((lo, hi))

    elif sl == 0:

        brackets.append((lo, lo))

    elif sr == 0:

        brackets.append((hi, hi))

print("Certified sign-change brackets:", brackets)

existence_certified = bool(brackets)

if existence_certified:

    print(
        "THEOREM: at least one positive "
        "higher-compatible algebraic state exists."
    )

else:

    print(
        "Continuous existence not yet "
        "certified on the tested intervals."
    )


print("\nSTAGE 5: exact restricted resultant")

resultant = red(
    a*v**2-b*u*v+c*u**2
)

rnum, rden = S.fraction(resultant)

rp = S.Poly(
    rnum, n, domain=S.QQ
)

assert not rp.is_zero

print(
    "Restricted resultant degree:",
    rp.degree()
)

print(
    "Resultant denominator:",
    rden
)

# Independent resultant regression.

for point in (left, right):

    direct = S.resultant(
        p.subs(n, point),
        (u*gamma+v).subs(n, point),
        gamma
    )

    check(
        f"resultant regression N={point}",
        direct-resultant.subs(n, point)
    )

print("PASS: exact resultant construction")


print("\nSTAGE 6: resultant root isolation")

factors = S.factor_list(rp)[1]

records = []

for factor, multiplicity in factors:

    degree = factor.degree()

    if degree == 0:
        continue

    root_count = factor.count_roots(
        left, right
    )

    print(
        "Factor degree:", degree,
        "multiplicity:", multiplicity,
        "interval roots:", root_count
    )

    if root_count == 0:
        continue

    isolations = factor.intervals(
        eps=S.Rational(1, 10**12),
        inf=left,
        sup=right
    )

    for interval, mult in isolations:

        records.append(
            (factor, interval)
        )

        print(
            "Exact isolating interval:",
            interval
        )

        print(
            "Approximate N:",
            S.N(
                sum(interval)/2,
                15
            )
        )

print(
    "Resultant roots isolated:",
    len(records)
)


print("\nSTAGE 7: exact algebraic reconstruction")


def rational_mod(expr, mp):

    num, den = S.fraction(
        S.cancel(expr)
    )

    pn = S.Poly(
        num, n, domain=S.QQ
    )

    pd = S.Poly(
        den, n, domain=S.QQ
    ).rem(mp)

    assert pd.gcd(mp).degree() == 0

    return (
        pn.rem(mp)
        *S.invert(pd, mp)
    ).rem(mp)


def sign_at_isolated_root(expr, mp, interval):

    # Exact sign using polynomial reduction
    # and rational interval refinement.

    remainder = rational_mod(expr, mp)

    if remainder.is_zero:
        return 0

    lo, hi = interval

    if lo == hi:

        return int(
            S.sign(remainder.eval(lo))
        )

    for digits in (12, 20, 32, 48, 64):

        if (
            remainder.eval(lo) != 0
            and remainder.eval(hi) != 0
            and remainder.count_roots(lo, hi) == 0
        ):

            return int(
                S.sign(remainder.eval(lo))
            )

        lo, hi = mp.refine_root(
            lo,
            hi,
            eps=S.Rational(1, 10**digits)
        )

    raise RuntimeError(
        "Exact algebraic sign unresolved"
    )


counts = {
    "resultant_roots": len(records),
    "admissible": 0,
    "nonpositive_gamma": 0,
    "singular_linear_remainder": 0,
    "unresolved": 0
}

admissible = []

for mp, interval in records:

    print("\nInvestigating resultant root")

    print("Minimal factor degree:", mp.degree())
    print("N interval:", interval)

    u_mod = rational_mod(u, mp)

    if u_mod.is_zero:

        counts[
            "singular_linear_remainder"
        ] += 1

        print(
            "U=0: separate algebraic "
            "branch required."
        )

        continue

    gamma_expr = red(-v/u)

    gamma_mod = rational_mod(
        gamma_expr, mp
    )

    # Verify the two compatibility equations
    # directly in the algebraic quotient field.

    p_residual = rational_mod(
        p.subs(gamma, gamma_mod.as_expr()),
        mp
    )

    assert p_residual.is_zero

    q_residual = rational_mod(
        q.subs(gamma, gamma_mod.as_expr()),
        mp
    )

    assert q_residual.is_zero

    try:

        gs = sign_at_isolated_root(
            gamma_mod.as_expr(),
            mp,
            interval
        )

    except RuntimeError:

        counts["unresolved"] += 1
        continue

    if gs <= 0:

        counts["nonpositive_gamma"] += 1

        print("Excluded: gamma is not positive")

        continue

    counts["admissible"] += 1

    admissible.append(
        (mp, interval, gamma_mod)
    )

    print("PASS: gamma strictly positive")
    print("PASS: P=0 exactly")
    print("PASS: higher derivative=0 exactly")

    midpoint = sum(interval)/2

    print(
        "Approximate N:",
        S.N(midpoint, 15)
    )

    print(
        "Approximate gamma:",
        S.N(
            gamma_expr.subs(n, midpoint),
            15
        )
    )

    print(
        "Exact algebraic state "
        "reconstruction complete."
    )


print("\nSTAGE 8: classification audit")

for key, value in counts.items():

    print(f"{key}: {value}")

assert counts["resultant_roots"] == (
    counts["admissible"]
    +counts["nonpositive_gamma"]
    +counts["singular_linear_remainder"]
    +counts["unresolved"]
)

if existence_certified:

    if counts["admissible"] == 0:

        print(
            "Existence established by continuity; "
            "explicit algebraic reconstruction "
            "requires further work."
        )

    else:

        print(
            "PASS: continuous existence "
            "and algebraic reconstruction agree."
        )


print("\nSTAGE 9: interpretation stop-gate")

print(
    "This test concerns reflection-fixed "
    "rank-two scalar states."
)

print(
    "An admissible reconstructed state "
    "satisfies Gram realizability, "
    "final compatibility, and its "
    "first differentiated condition."
)

print(
    "Reversing symmetry also forces "
    "the second differentiated condition "
    "to vanish at these states."
)

print(
    "The third differentiated condition "
    "remains to be investigated."
)

print(
    "No persistent trajectory or physical "
    "validation is established."
)

print("\n===== R29EU SUMMARY =====")

print("SOURCE RECONSTRUCTION: PASS")
print("QUADRATIC SIGN REGRESSION: PASS")
print("EXACT INTERVAL ROOT COUNTING: PASS")
print("ENDPOINT SIGN REGRESSION: PASS")
print("CONTINUOUS EXISTENCE:", existence_certified)
print("RESTRICTED RESULTANT: PASS")
print("RESULTANT ROOTS:", counts["resultant_roots"])
print("ADMISSIBLE STATES:", counts["admissible"])
print("UNRESOLVED:", counts["unresolved"])
print("HIGHER PRESERVATION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("GLOBAL CLASSIFICATION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
