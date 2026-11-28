import sympy as S
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BP ===", flush=True)
print("EXACT PRIMARY-BRACKET REDUCTION")

w = S.symbols("w", real=True, nonzero=True)
rho, z, b = S.symbols("rho z b", real=True)

# Exact numerators reproduced by R29BO.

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

NK = (
    3694084*b**2*w**4
    + 3813248*b*rho*w**4*z
    - 802816*rho**4*w**6
    + 802816*rho**4*w**4
    + 476656*rho**2*w**6
    - 41330688*rho**2*w**4
    + 41330688*rho**2*w**2
    + 3813248*w**4*z**2
    + 19393941*w**4
    - 531948096*w**2
    + 531948096
)

D = ND/(14776336*w**2)
K2 = NK/(7388168*w**2)

print("\nSTAGE 1: exact bracket decomposition")

E = S.factor(K2 - 2*D)

print("K2 - 2*D =", E)

assert S.cancel(K2 - 2*D - E) == 0

print("PASS: exact decomposition")

print("\nSTAGE 2: restricted D=0 reduction")

G = S.groebner(
    [ND], b, z, rho, w,
    domain=S.QQ
)

quotients, remainder = G.reduce(NK)

remainder = S.factor(remainder)

print("Reduced K2 numerator =", remainder)

assert S.expand(
    NK - sum(
        a*g.as_expr()
        for a, g in zip(quotients, G.polys)
    ) - remainder
) == 0

print("PASS: exact polynomial reduction")

print("\nSTAGE 3: degeneracy equation")

F = S.factor(NK - ND)

print("NK - ND =", F)

assert S.expand(NK - ND - F) == 0

print("On D=0, K2=0 iff:")
print(S.Eq(F, 0))

print("\nSTAGE 4: eliminate b")

R = S.factor(S.resultant(ND, F, b))

print("Resultant in b =", R)

assert R != 0

print("PASS: resultant not identically zero")

print("\nSTAGE 5: inspect exceptional factors")

coefficient, factors = S.factor_list(R)

print("Constant coefficient:", coefficient)

for i, (factor, multiplicity) in enumerate(factors, 1):
    print(f"Factor {i}, multiplicity {multiplicity}:")
    print(factor)

print("\nSTAGE 6: quadratic discriminant")

Delta = S.factor(S.discriminant(ND, b))

print("Discriminant of D numerator in b:")
print(Delta)

print("\nSTAGE 7: exceptional rho=0 branch")

D0 = S.factor(D.subs(rho, 0))

print("D at rho=0 =", D0)

P0 = S.Poly(
    ND.subs(rho, 0),
    b, z, w
)

assert all(c > 0 for c in P0.coeffs())

assert P0.coeff_monomial(1) > 0

assert all(
    all(power % 2 == 0 for power in monomial)
    for monomial in P0.monoms()
)

print("PASS: D strictly positive at rho=0")
print("CERTIFIED: rho=0 excluded from D=0")

print("\n===== R29BP SUMMARY =====")
print("EXACT K2 REDUCTION: PASS")
print("DEGENERACY RESULTANT: CONSTRUCTED")
print("RHO=0 BRANCH: EXCLUDED")
print("GENERAL DEGENERACY CLASSIFICATION: OPEN")
print("NECESSITY OF Q PRESERVATION: OPEN")
print("FULL DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:", round(perf_counter()-start, 3))
