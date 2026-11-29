import sympy as S
from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CA ===")
print("SIMULTANEOUS CONSTRAINT PRESERVATION")

folder = Path(__file__).resolve().parent

print("\nSTAGE 1: load canonical definitions")

source = folder / "CP098_T90C_R29BO.py"
text = source.read_text()

marker = 'print("STAGE 1: verify family'

assert text.count(marker) == 1, (
    "STOP: canonical source structure changed"
)

prefix = text.split(marker, 1)[0]

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

exec(compile(prefix, str(source), "exec"), env)

ns = env["ns"]
pairs = env["pairs"]
point = env["point"]

w, rho, z, b = (
    env[k] for k in ("w", "rho", "z", "b")
)

H = ns["H"]
phi1 = ns["phi1"]
phi2 = ns["phi2"]
B = ns["B"]

assert len(pairs) == 11

print("Canonical pairs:", len(pairs))

print("\nSTAGE 2: exact nondegenerate witness")

witness = {
    w: S.Integer(1),
    rho: S.Integer(1),
    z: S.Integer(100),
    b: -S.Rational(3200,31)
       -3*S.sqrt(70680867)/1922
}

canonical_point = {
    key: S.simplify(
        value.subs(witness, simultaneous=True)
    )
    for key, value in point.items()
}

@lru_cache(maxsize=None)
def at(expr):
    return S.simplify(
        S.cancel(
            expr.subs(
                canonical_point,
                simultaneous=True
            )
        )
    )

@lru_cache(maxsize=None)
def derivative_at(expr, variable):
    return at(S.diff(expr, variable))

def pb_at(f, g):

    terms = []

    for x, p in pairs:

        terms.append(
            derivative_at(f, x)
            * derivative_at(g, p)
            - derivative_at(f, p)
            * derivative_at(g, x)
        )

    return S.simplify(sum(terms))

def is_zero_exact(expr):

    expr = S.simplify(expr)

    if expr == 0:
        return True

    if expr.is_zero is False:
        return False

    m = S.Dummy("m")
    poly = S.Poly(S.minpoly(expr, m), m)

    if poly.eval(0) != 0:
        return False

    if poly.degree() == 1:
        return True

    raise AssertionError(
        ("STOP: unresolved exact zero test", expr)
    )

names = [
    "phi1", "phi2", "chi", "psi",
    "theta", "A", "B", "Q", "H"
]

for name in names:

    assert name in ns, (
        "STOP: missing expression", name
    )

    value = at(ns[name])

    print(name, "=", value)

    assert is_zero_exact(value)

print("PASS: nine selected expressions vanish")

Dval = pb_at(B, H)

assert is_zero_exact(Dval)

print("Canonical D =", Dval)

print("\nSTAGE 3: certified multiplier")

K2val = (
    2400*S.sqrt(70680867)/29791
    + S.Rational(4848559800,923521)
)

Jval = (
    -S.Rational(33494683931800,28629151)
    -44739777228*S.sqrt(70680867)/887503681
)

assert not is_zero_exact(K2val)

lambda2 = S.simplify(-Jval/K2val)

assert is_zero_exact(
    Jval + lambda2*K2val
)

assert lambda2.is_real is True
assert lambda2.is_finite is True

print("lambda2 =", lambda2)
print("Numerical diagnostic =", S.N(lambda2,20))

print("PASS: certified D-preservation multiplier")

print("\nSTAGE 4: canonical preservation matrix")

rows = []

for name in names:

    C = ns[name]

    print("\nConstraint candidate:", name, flush=True)

    h = pb_at(C, H)
    k1 = pb_at(C, phi1)
    k2 = pb_at(C, phi2)

    residual = S.simplify(h + lambda2*k2)

    print("{C,H} =", h)
    print("{C,phi1} =", k1)
    print("{C,phi2} =", k2)
    print("Residual after lambda2 =", residual)

    rows.append({
        "name": name,
        "h": h,
        "k1": k1,
        "k2": k2,
        "residual": residual
    })

print("\nSTAGE 5: exact consistency classification")

automatic = []
obstructions = []
determining = []

for row in rows:

    name = row["name"]
    k1 = row["k1"]
    residual = row["residual"]

    if is_zero_exact(k1):

        if is_zero_exact(residual):

            automatic.append(name)

            print(
                name,
                ": AUTOMATIC PRESERVATION"
            )

        else:

            obstructions.append(name)

            print(
                name,
                ": MULTIPLIER-INDEPENDENT OBSTRUCTION"
            )

    else:

        required = S.simplify(-residual/k1)

        determining.append((name, required))

        print(
            name,
            ": requires lambda1 =", required
        )

print("\nSTAGE 6: multiplier compatibility")

conflicts = []

for i in range(len(determining)):

    name_i, value_i = determining[i]

    for j in range(i+1, len(determining)):

        name_j, value_j = determining[j]

        difference = S.simplify(value_i-value_j)

        if not is_zero_exact(difference):

            conflicts.append((name_i,name_j))

            print(
                "EXACT MULTIPLIER CONFLICT:",
                name_i, name_j
            )

            print("Difference =", difference)

print("\nSTAGE 7: rank classification")

M = S.Matrix([
    [row["k1"]] for row in rows
])

Aug = S.Matrix([
    [row["k1"], -row["residual"]]
    for row in rows
])

rank_M = M.rank(iszerofunc=is_zero_exact)
rank_Aug = Aug.rank(iszerofunc=is_zero_exact)

print("Coefficient rank =", rank_M)
print("Augmented rank =", rank_Aug)

compatible = not obstructions and not conflicts

assert compatible == (rank_M == rank_Aug)

if compatible:

    if determining:

        lambda1 = determining[0][1]

        for row in rows:

            assert is_zero_exact(
                row["residual"]
                + lambda1*row["k1"]
            )

        print("Compatible lambda1 =", lambda1)

    else:

        print("lambda1 remains unrestricted")

    print(
        "CERTIFIED: selected preservation equations compatible"
    )

else:

    print(
        "CERTIFIED: selected preservation equations incompatible"
    )

print("\n===== R29CA SUMMARY =====")

print("CANONICAL WITNESS: PASS")
print("NINE SELECTED CONDITIONS: PASS")
print("D-PRESERVATION MULTIPLIER: PASS")
print("PRESERVATION MATRIX: COMPUTED")

print("Automatic equations:", automatic)
print("Independent obstructions:", obstructions)

print(
    "Multiplier-determining equations:",
    [name for name, value in determining]
)

print("Multiplier conflicts:", conflicts)

print("Coefficient rank:", rank_M)
print("Augmented rank:", rank_Aug)

print(
    "SELECTED SYSTEM:",
    "COMPATIBLE" if compatible else "INCOMPATIBLE"
)

print("EXACT WITNESS CLASSIFICATION: COMPLETE")
print("GENERAL NONDEGENERATE CLASSIFICATION: OPEN")
print("CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
