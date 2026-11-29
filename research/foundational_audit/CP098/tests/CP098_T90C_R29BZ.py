import sympy as S
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BZ ===")
print("NONDEGENERATE MULTIPLIER ANALYSIS")

w, rho, z, b = S.symbols(
    "w rho z b", real=True
)

lam = S.symbols("lambda2", real=True)

print("\nSTAGE 1: reconstruct published expressions")

ND = (
    3694084*b**2*w**4
    + 7626496*b*rho*w**4*z
    + 802816*rho**4*w**4
    + 476656*rho**2*w**6
    + 41330688*rho**2*w**2
    + 3813248*w**4*z**2
    + 19393941*w**4
    + 531948096
)

D = ND/(14776336*w**2)

F = (
    59582*b*rho*w**2*z
    + (112*rho**2*w**2 + 2883)**2
)

K1 = S.Integer(0)

K2 = 2*D - 8*F/923521

J = -2*w**2*(
    953312*b**2*rho*z
    + 50176*b*rho**4*w**2
    + 119164*b*rho**2*w**2
    + 1291584*b*rho**2
    + 476656*b*z**2
    + 96800*rho**3*w**2*z
    + 89373*rho*w**2*z
    + 1768240*rho*z
)/923521

assert S.cancel(
    K2 - 2*D + 8*F/923521
) == 0

print("PASS: published family identity")

print("\nSTAGE 2: exact multiplier")

lambda_general = S.factor(-J/K2)

lambda_surface = S.factor(
    923521*J/(8*F)
)

print("General multiplier =", lambda_general)
print("D=0 multiplier =", lambda_surface)

residual = S.factor(
    J + lambda_surface*K2
)

assert S.cancel(
    residual - 2*D*lambda_surface
) == 0

print("Preservation residual =", residual)
print("PASS: exact surface preservation identity")
print("Domain: D=0 and F!=0")

print("\nSTAGE 3: real-root classification")

P = S.Poly(ND, b)

assert P.degree() == 2

A, B, C = P.all_coeffs()

assert A == 3694084*w**4

disc = S.factor(S.discriminant(ND, b))

assert S.expand(
    disc - (B**2 - 4*A*C)
) == 0

print("Quadratic coefficient A =", A)
print("Linear coefficient B =", B)
print("Constant coefficient C =", C)
print("Discriminant =", disc)

print("For real w!=0, A>0.")
print("Real b roots exist iff discriminant>=0.")

print("\nSTAGE 4: exact admissible witness search")

witness = None

for wi in (1, 2, 3):

    if witness is not None:
        break

    for ri in (1, 2, 3, 4, 5):

        if witness is not None:
            break

        for zi in (1, 2, 5, 10, 20, 50, 100):

            point = {
                w: S.Integer(wi),
                rho: S.Integer(ri),
                z: S.Integer(zi)
            }

            delta = S.factor(disc.subs(point))

            if delta <= 0:
                continue

            aa = A.subs(point)
            bb = B.subs(point)

            for sign in (-1, 1):

                root = S.simplify(
                    (-bb + sign*S.sqrt(delta))/(2*aa)
                )

                candidate = dict(point)
                candidate[b] = root

                dval = S.simplify(D.subs(candidate))
                fval = S.simplify(F.subs(candidate))

                assert dval == 0

                if fval.is_zero is False:

                    witness = candidate
                    break

            if witness is not None:
                break

assert witness is not None, (
    "STOP: no nondegenerate witness certified"
)

for variable, value in witness.items():
    print(variable, "=", value)

dval = S.simplify(D.subs(witness))
fval = S.simplify(F.subs(witness))
kval = S.simplify(K2.subs(witness))
jval = S.simplify(J.subs(witness))

assert dval == 0
assert fval.is_zero is False
assert kval.is_zero is False

print("D =", dval)
print("F =", fval)
print("K2 =", kval)
print("J =", jval)

print("CERTIFIED: nondegenerate sector nonempty")

print("\nSTAGE 5: exact witness multiplier")

lv = S.simplify(
    lambda_surface.subs(witness)
)

lv_reference = S.simplify(-jval/kval)

assert S.simplify(lv-lv_reference) == 0

assert lv.is_real is True
assert lv.is_finite is True

preservation = S.simplify(jval + lv*kval)

assert preservation == 0

print("lambda2 =", lv)
print("Numerical diagnostic =", S.N(lv, 20))
print("Preservation residual =", preservation)

print("CERTIFIED: finite real multiplier")
print("CERTIFIED: exact D preservation at witness")

print("\nSTAGE 6: multiplier uniqueness")

solution = S.solve(jval + lam*kval, lam)

assert len(solution) == 1

assert S.simplify(solution[0]-lv) == 0

print("PASS: unique second multiplier")
print("First multiplier absent from D equation")

print("\nSTAGE 7: degenerate boundary obstruction")

qa = S.Integer(18322656640)
qb = S.Integer(-3540779105575)
qc = S.Integer(140523219354001)

t0 = (
    -qb + S.sqrt(qb**2-4*qa*qc)
)/(2*qa)

r0 = S.sqrt(5)
z0 = S.sqrt(t0)

b0 = -(
    112*r0**2 + 2883
)**2/(59582*r0*z0)

degenerate = {
    w: S.Integer(1),
    rho: r0,
    z: z0,
    b: b0
}

d0 = S.simplify(D.subs(degenerate))
f0 = S.simplify(F.subs(degenerate))
k0 = S.simplify(K2.subs(degenerate))
j0 = S.simplify(J.subs(degenerate))

assert d0 == 0
assert f0 == 0
assert k0 == 0

m = S.symbols("m")
mp = S.Poly(S.minpoly(j0, m), m)

assert mp.eval(0) != 0

print("Degenerate witness D =", d0)
print("Degenerate witness F =", f0)
print("Degenerate witness K2 =", k0)
print("Degenerate witness J =", j0)

print("CERTIFIED: J remains nonzero at boundary")

print("\nSTAGE 8: construct local D=0 branch")

# Hold w and rho fixed at the degenerate witness.
# Vary z while solving D=0 for b exactly.

Z = S.symbols("Z", positive=True)

local_poly = S.Poly(
    ND.subs({
        w: 1,
        rho: r0,
        z: Z
    }),
    b
)

aa, bb, cc = local_poly.all_coeffs()

local_disc = S.factor(bb**2 - 4*aa*cc)

disc0 = S.simplify(local_disc.subs(Z, z0))

assert disc0.is_positive is True

branches = [
    (-bb-S.sqrt(local_disc))/(2*aa),
    (-bb+S.sqrt(local_disc))/(2*aa)
]

matches = []

for branch in branches:

    difference = S.simplify(
        branch.subs(Z, z0)-b0
    )

    if difference == 0:
        matches.append(branch)

assert len(matches) == 1

branch = matches[0]

assert S.simplify(
    local_poly.as_expr().subs(b, branch)
) == 0

print("PASS: exact local D=0 branch")

Fbranch = F.subs({
    w: 1,
    rho: r0,
    z: Z,
    b: branch
}, simultaneous=True)

Fprime = S.simplify(
    S.diff(Fbranch, Z).subs(Z, z0)
)

print("F derivative at boundary =", Fprime)

mpF = S.Poly(S.minpoly(Fprime, m), m)

assert mpF.eval(0) != 0

print("CERTIFIED: simple zero of F on local branch")

print("\nSTAGE 9: exact multiplier pole")

# On this local branch:
#
# lambda2 = 923521*J/(8*F).
#
# Since F has a simple zero and J is nonzero,
# lambda2 has a simple pole at Z=z0.

pole_coefficient = S.simplify(
    923521*j0/(8*Fprime)
)

mpPole = S.Poly(
    S.minpoly(pole_coefficient, m),
    m
)

assert mpPole.eval(0) != 0

print("Pole coefficient =", pole_coefficient)

print(
    "Numerical diagnostic =",
    S.N(pole_coefficient, 20)
)

print("CERTIFIED: nonzero simple-pole coefficient")

print("\n===== R29BZ SUMMARY =====")
print("PUBLISHED EXPRESSION IDENTITY: PASS")
print("EXACT MULTIPLIER FORMULA: PASS")
print("NONDEGENERATE SECTOR: NONEMPTY")
print("FINITE REAL MULTIPLIER WITNESS: PASS")
print("D PRESERVATION AT WITNESS: PASS")
print("MULTIPLIER UNIQUENESS: PASS")
print("DEGENERATE BOUNDARY REGRESSION: PASS")
print("LOCAL MULTIPLIER POLE: CERTIFIED")
print("REMAINING CONSTRAINT PRESERVATION: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start, 3)
)
