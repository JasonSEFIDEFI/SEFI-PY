import sympy as S
from pathlib import Path
from time import perf_counter
import hashlib

start = perf_counter()

print("=== CP098-T90C-R29CR ===")
print("DIRAC MATRIX AND REGULAR-SECTOR RANK")

folder = Path(__file__).parent
source = folder/"CP098_T90C_R29CP.py"

text = source.read_text()

marker = 'print("\\nSTAGE 1: complete canonical phase space")'

assert text.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

exec(
    compile(
        text.split(marker)[0],
        str(source),
        "exec"
    ),
    env
)

H,phi1,phi2,chi,psi,theta = (
    env[k] for k in (
        "H","phi1","phi2","chi","psi","theta"
    )
)

A,B,v,W = (
    env[k] for k in ("A","B","v","W")
)

pb = env["pb"]
check = env["check"]
simplify = env["simplify"]

g = 2*A*W/v**3

print("\nSTAGE 1: source provenance")

for name in ("CP","CQ"):
    path = folder/f"CP098_T90C_R29{name}.py"

    assert path.is_file()

    print(
        path.name,
        hashlib.sha256(path.read_bytes()).hexdigest()
    )

print("PASS: prerequisite sources located")
print("LIMIT: prior PASS logs require")
print("       isolated reproduction at Git gate")

print("\nSTAGE 2: remaining independent bracket")

Z = pb(chi,psi)

print("Raw bracket operations =",S.count_ops(Z))

Z = simplify(Z)

print("{chi,psi} =",Z)

check(
    "secondary bracket antisymmetry",
    pb(psi,chi)+Z
)

print("\nSTAGE 3: assemble exact Dirac matrix")

# Reuse verified CP and CQ identities.
# Do not repeat expensive Hamiltonian expansions.

Delta = S.Matrix([
    [0, -phi1, phi1, phi2-chi, phi2-chi],
    [phi1, 0, 0, -psi-g, -psi],
    [-phi1, 0, 0, Z, theta],
    [chi-phi2, psi+g, -Z, 0, B],
    [chi-phi2, psi, -theta, -B, 0]
])

assert Delta+Delta.T == S.zeros(5)

print("PASS: exact antisymmetric matrix")

print("\nSTAGE 4: weak matrix decomposition")

z,b,c = S.symbols("z b c",real=True)

# z represents the unrestricted weak value of Z.
# b represents B.
# c represents g.

Dw = S.Matrix([
    [0,0,0,0,0],
    [0,0,0,-c,0],
    [0,0,0,z,0],
    [0,c,-z,0,b],
    [0,0,0,-b,0]
])

assert Dw+Dw.T == S.zeros(5)

print("Weak Dirac matrix:")
S.pprint(Dw)

Dphysical = Dw.subs({
    z:Z,
    b:B,
    c:g
},simultaneous=True)

expected_remainder = S.Matrix([
    [0,-phi1,phi1,phi2-chi,phi2-chi],
    [phi1,0,0,-psi,-psi],
    [-phi1,0,0,0,theta],
    [chi-phi2,psi,0,0,0],
    [chi-phi2,psi,-theta,0,0]
])

assert (
    Delta-Dphysical-expected_remainder
).applyfunc(simplify)==S.zeros(5)

print("PASS: exact constraint-term decomposition")

check(
    "theta constraint equivalence",
    theta-2*psi+H
)

print("\nSTAGE 5: exact rank upper bound")

e = S.Matrix([0,0,0,1,0])
a = S.Matrix([0,-c,z,0,-b])

assert Dw == a*e.T-e*a.T

print("PASS: decomposable antisymmetric matrix")
print("Rank at most two for all b,c,z")

print("\nSTAGE 6: regular-sector rank")

minor = Dw.extract([1,3],[1,3])

assert minor.det() == c**2

print("Nonzero minor determinant =",minor.det())
print("When c != 0: rank exactly two")

assert Dw.rank() == 2

print("PASS: generic symbolic rank")

print("\nSTAGE 7: regular-sector null basis")

n1 = S.Matrix([1,0,0,0,0])
n2 = S.Matrix([0,z,c,0,0])
n3 = S.Matrix([0,-b,0,0,c])

N = S.Matrix.hstack(n1,n2,n3)

assert (Dw*N).applyfunc(S.expand)==S.zeros(5,3)

basis_minor = N.extract([0,2,4],[0,1,2])

assert basis_minor.det()==c**2

print("Null basis:")
S.pprint(N)

print("PASS: three independent null directions")
print("      when c != 0")

print("\nSTAGE 8: multiplier consistency")

l1,l2 = S.symbols(
    "lambda1 lambda2",real=True
)

rates = Dw*S.Matrix([l1,l2,0,0,1])

expected = S.Matrix([0,0,0,b+c*l2,0])

assert rates==expected

assert rates.subs(
    l2,-b/c
).applyfunc(S.cancel)==S.zeros(5,1)

print("PASS: regular-sector multiplier")
print("lambda2 = -B/g")
print("lambda1 remains undetermined")
print("at this preservation level")

print("\nSTAGE 9: degenerate-sector classification")

Dzero = Dw.subs(c,0)

assert Dzero.extract(
    [2,3],[2,3]
).det()==z**2

assert Dzero.extract(
    [3,4],[3,4]
).det()==b**2

assert Dzero.subs({
    b:0,z:0
})==S.zeros(5)

assert rates.subs(c,0)==S.Matrix([
    0,0,0,b,0
])

print("At g=0:")
print("  preservation requires B=0")
print("  rank two if Z != 0")
print("  rank zero if Z = 0")
print("LIMIT: additional degenerate constraints")
print("       may change the full classification")

print("\nSTAGE 10: conditional degree count")

phase_dimension = 30
constraint_count = 5
second_class = 2
first_class = constraint_count-second_class

reduced_dimension = (
    phase_dimension
    -2*first_class
    -second_class
)

assert reduced_dimension==22

print("Conditional first-class count =",first_class)
print("Conditional second-class count =",second_class)
print("Conditional reduced dimension =",reduced_dimension)
print("Conditional configuration DOF =",reduced_dimension//2)

print("LIMIT: constraint-gradient independence")
print("       must be independently established")
print("LIMIT: original action equivalence remains open")

print("\n===== R29CR SUMMARY =====")
print("SOURCE PROVENANCE: RECORDED")
print("REMAINING SECONDARY BRACKET: PASS")
print("EXACT DIRAC MATRIX ASSEMBLY: PASS")
print("WEAK MATRIX DECOMPOSITION: PASS")
print("REGULAR-SECTOR MATRIX RANK: TWO")
print("REGULAR-SECTOR NULLITY: THREE")
print("NULL BASIS INDEPENDENCE: PASS")
print("REGULAR MULTIPLIER CONSISTENCY: PASS")
print("DEGENERATE RANK CONDITIONS: PASS")
print("CONSTRAINT GRADIENT INDEPENDENCE: OPEN")
print("PHYSICAL DOF COUNT: CONDITIONAL")
print("DEGENERATE BRANCH CLOSURE: OPEN")
print("ORIGINAL ACTION EQUIVALENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
