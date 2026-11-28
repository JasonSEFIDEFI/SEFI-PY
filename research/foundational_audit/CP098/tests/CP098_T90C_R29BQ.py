import sympy as S
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BQ ===", flush=True)
print("REAL DEGENERACY CLASSIFICATION")

# Recover exact expressions from R29BP.
path = Path(__file__).with_name(
    "CP098_T90C_R29BP.py"
)

source = path.read_text()
marker = 'print("\\nSTAGE 1:'

assert source.count(marker) == 1

ns = {
    "__name__": "r29bp_definitions",
    "__file__": str(path)
}

exec(
    compile(source.split(marker)[0], str(path), "exec"),
    ns
)

w, rho, z, b = (
    ns[k] for k in ("w", "rho", "z", "b")
)

D, K2, ND = (
    ns[k] for k in ("D", "K2", "ND")
)

F = (
    59582*b*rho*w**2*z
    + 12544*rho**4*w**4
    + 645792*rho**2*w**2
    + 8311689
)

print("\nSTAGE 1: verify exact identity")

assert S.cancel(
    K2 - 2*D + S.Rational(8, 923521)*F
) == 0

print("PASS: exact degeneracy identity")

print("\nSTAGE 2: exclude boundary branches")

for variable in (rho, z):

    P = S.Poly(
        F.subs(variable, 0),
        b, rho, z, w
    )

    assert all(c > 0 for c in P.coeffs())

    assert P.coeff_monomial(1) > 0

    assert all(
        all(k % 2 == 0 for k in m)
        for m in P.monoms()
    )

    print(f"PASS: {variable}=0 excluded")

print("\nSTAGE 3: eliminate b exactly")

b_solution = S.solve(F, b)[0]

assert S.cancel(
    F.subs(b, b_solution)
) == 0

print("b =", b_solution)

reduced = S.cancel(
    ND.subs(b, b_solution)
)

numerator, denominator = S.fraction(reduced)

print("Denominator =", S.factor(denominator))

print("\nSTAGE 4: positive-variable transformation")

x, y, t = S.symbols(
    "x y t", positive=True
)

# x=w^2, y=rho^2, t=z^2.
P = S.Poly(numerator, w, rho, z)

R = S.Integer(0)

for (i, j, k), coefficient in P.terms():

    assert i % 2 == 0
    assert j % 2 == 0
    assert k % 2 == 0

    R += coefficient * (
        x**(i//2)
        * y**(j//2)
        * t**(k//2)
    )

assert S.expand(
    R.subs({
        x: w**2,
        y: rho**2,
        t: z**2
    }) - numerator
) == 0

print("PASS: exact positive-variable mapping")

print("\nSTAGE 5: quadratic classification")

Q = S.Poly(R, t)

assert Q.degree() == 2

A = S.factor(Q.nth(2))
B = S.factor(Q.nth(1))
C = S.factor(Q.nth(0))

print("A =", A)
print("B =", B)
print("C =", C)

for name, expression in (("A", A), ("C", C)):

    coefficients = S.Poly(
        expression, x, y
    ).coeffs()

    assert all(c > 0 for c in coefficients)

    print(f"PASS: {name}>0 for x,y>0")

Delta = S.factor(B**2 - 4*A*C)

print("\nDiscriminant =", Delta)

print("\nSTAGE 6: exact rational witnesses")

positive_cases = []
excluded_cases = []

for xv in range(1, 13):
    for yv in range(1, 13):

        point = {x: xv, y: yv}

        av = A.subs(point)
        bv = B.subs(point)
        cv = C.subs(point)

        dv = bv**2 - 4*av*cv

        if bv < 0 and dv >= 0:

            positive_cases.append(
                (xv, yv, av, bv, cv, dv)
            )

        else:
            excluded_cases.append((xv, yv))

print("Admissible parameter pairs:",
      len(positive_cases))

print("Excluded parameter pairs:",
      len(excluded_cases))

if positive_cases:

    xv, yv, av, bv, cv, dv = positive_cases[0]

    print("\nEXACT WITNESS PARAMETERS")
    print("x =", xv)
    print("y =", yv)
    print("A =", av)
    print("B =", bv)
    print("C =", cv)
    print("Delta =", dv)

    tv = (-bv + S.sqrt(dv))/(2*av)

    assert tv.is_positive is True

    assert S.simplify(
        av*tv**2 + bv*tv + cv
    ) == 0

    print("Positive t root =", tv)

    wv = S.sqrt(xv)
    rv = S.sqrt(yv)
    zv = S.sqrt(tv)

    bv_original = b_solution.subs({
        w: wv,
        rho: rv,
        z: zv
    })

    witness = {
        w: wv,
        rho: rv,
        z: zv,
        b: bv_original
    }

    assert S.simplify(D.subs(witness)) == 0
    assert S.simplify(K2.subs(witness)) == 0

    print("w =", wv)
    print("rho =", rv)
    print("z =", zv)
    print("b =", bv_original)

    print("CERTIFIED: real D=K2=0 witness")
    print("REDUCED DEGENERATE BRANCH: NONEMPTY")

else:

    print("No witness found on sampled grid")
    print("GLOBAL NONEXISTENCE: NOT ESTABLISHED")

print("\n===== R29BQ SUMMARY =====")
print("EXACT ELIMINATION: PASS")
print("BOUNDARY EXCLUSIONS: PASS")
print("QUADRATIC REDUCTION: PASS")
print("POSITIVE ROOT CONDITION:")
print("B<0 and Delta>=0")
print("ORIGINAL CONSTRAINT ADMISSIBILITY: OPEN")
print("FULL DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:",
      round(perf_counter()-start, 3))
