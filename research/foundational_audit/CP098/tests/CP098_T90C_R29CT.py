import sympy as S
from pathlib import Path
from time import perf_counter
import hashlib

start = perf_counter()

print("=== CP098-T90C-R29CT ===")
print("REGULAR-SECTOR CONSTRAINT CLOSURE")

folder = Path(__file__).parent

print("\nSTAGE 1: prerequisite provenance")

for name in ("CP","CQ","CR","CS"):
    path = folder/f"CP098_T90C_R29{name}.py"
    assert path.is_file()
    print(
        path.name,
        hashlib.sha256(path.read_bytes()).hexdigest()
    )

print("PASS: prerequisite sources located")
print("LIMIT: isolated reproduction at Git gate")

print("\nSTAGE 2: exact abstract constraint algebra")

f1,f2,ch,ps,H = S.symbols(
    "phi1 phi2 chi psi H",real=True
)

b = S.Symbol("B",real=True)
g = S.Symbol("g",real=True,nonzero=True)
l1 = S.Symbol("lambda1",real=True)

theta = 2*ps-H

constraints = S.Matrix([f1,f2,ch,ps,H])

# Strong identities verified in CP, CQ, CR, CS.

Delta = S.Matrix([
    [0,-f1,f1,f2-ch,f2-ch],
    [f1,0,0,-ps-g,-ps],
    [-f1,0,0,ps+2*g,theta],
    [ch-f2,ps+g,-ps-2*g,0,b],
    [ch-f2,ps,-theta,-b,0]
])

assert Delta+Delta.T==S.zeros(5)

zero_surface = {
    f1:0,f2:0,ch:0,ps:0,H:0
}

Dw = Delta.subs(
    zero_surface,
    simultaneous=True
)

assert Dw.rank()==2

print("PASS: exact abstract matrix")
print("PASS: regular weak rank two")

print("\nSTAGE 3: regular multiplier substitution")

l2 = -b/g

coeff = S.Matrix([l1,l2,0,0,1])

rates = (Delta*coeff).applyfunc(S.cancel)

expected = S.Matrix([
    f2-ch+b*f1/g,
    l1*f1-ps,
    theta-l1*f1,
    l1*(ch-f2)-b*ps/g,
    l1*(ch-f2)-b*ps/g
])

assert (
    rates-expected
).applyfunc(S.cancel)==S.zeros(5,1)

assert rates.subs(
    zero_surface,
    simultaneous=True
)==S.zeros(5,1)

print("PASS: multiplier-substituted rates")
print("PASS: all five weak rates vanish")

print("\nSTAGE 4: phase-dependent multiplier correction")

# Represent the unknown exact brackets
# {C_i, B/g} without assigning their values.
#
# Leibniz rule:
# {C_i,H-(B/g)*phi2}
# = {C_i,H}-(B/g)*{C_i,phi2}
#   -phi2*{C_i,B/g}

k = S.Matrix(
    S.symbols("k0:5",real=True)
)

effective_rates = rates-f2*k

assert effective_rates.subs(
    zero_surface,
    simultaneous=True
)==S.zeros(5,1)

print("PASS: phase-dependent multiplier terms")
print("      vanish on the constraint surface")

print("\nSTAGE 5: explicit ideal membership")

# Construct M such that C_dot = M*C.
# No division by any constraint is used.

M = S.Matrix([
    [b/g,1,-1,0,0],
    [l1,0,0,-1,0],
    [-l1,0,0,2,-1],
    [0,-l1,l1,-b/g,0],
    [0,-l1,l1,-b/g,0]
])

e2 = S.Matrix([0,1,0,0,0])

Meffective = M-k*e2.T

assert (
    rates-M*constraints
).applyfunc(S.cancel)==S.zeros(5,1)

assert (
    effective_rates-Meffective*constraints
).applyfunc(S.cancel)==S.zeros(5,1)

print("PASS: exact constraint ideal membership")
print("C_dot = M_effective*C")

print("\nSTAGE 6: first-class combinations")

# F1 = phi1
# F2 = chi + 2*phi2
# F3 = H - (B/g)*phi2

N = S.Matrix([
    [1,0,0],
    [0,2,-b/g],
    [0,1,0],
    [0,0,0],
    [0,0,1]
])

assert (
    Dw*N
).applyfunc(S.cancel)==S.zeros(5,3)

first_class_brackets = Delta*N

# Include the derivative correction for F3.

first_class_brackets[:,2] = (
    first_class_brackets[:,2]-f2*k
)

assert first_class_brackets.subs(
    zero_surface,
    simultaneous=True
).applyfunc(S.cancel)==S.zeros(5,3)

print("PASS: all first-class combinations")
print("      commute weakly with all five constraints")

print("\nSTAGE 7: second-class bracket inverse")

D2 = Dw.extract([1,3],[1,3])

assert D2==S.Matrix([
    [0,-g],
    [g,0]
])

D2inv = S.Matrix([
    [0,1/g],
    [-1/g,0]
])

assert D2*D2inv==S.eye(2)
assert D2inv*D2==S.eye(2)

print("PASS: exact second-class inverse")

print("\nSTAGE 8: weak Dirac bracket reduction")

# Dirac bracket with second-class pair
# (phi2,psi):
#
# Delta_D = Delta
#           - Delta[:,S]*D2inv*Delta[S,:]

indices = [1,3]

left = Dw.extract(
    list(range(5)),indices
)

right = Dw.extract(
    indices,list(range(5))
)

Ddirac = (
    Dw-left*D2inv*right
).applyfunc(S.cancel)

assert Ddirac==S.zeros(5)

print("PASS: reduced weak constraint algebra")
print("      vanishes under Dirac bracket")

print("\nSTAGE 9: invertible constraint basis")

# New basis:
# F1,F2,F3,phi2,psi

basis = S.Matrix([
    [1,0,0,0,0],
    [0,2,1,0,0],
    [0,-b/g,0,0,1],
    [0,1,0,0,0],
    [0,0,0,1,0]
])

assert basis.det()**2==1

new_matrix = (
    basis*Dw*basis.T
).applyfunc(S.cancel)

expected_matrix = S.zeros(5)
expected_matrix[3,4] = -g
expected_matrix[4,3] = g

assert new_matrix==expected_matrix

print("PASS: invertible constraint basis")
print("PASS: first/second-class separation")

print("\nSTAGE 10: local dimension accounting")

phase_dimension = 30
independent_constraints = 5
first_class = 3
second_class = 2

surface_dimension = (
    phase_dimension-independent_constraints
)

reduced_dimension = (
    phase_dimension
    -2*first_class
    -second_class
)

assert surface_dimension==25
assert reduced_dimension==22
assert reduced_dimension//2==11

print("Constraint surface dimension = 25")
print("Local reduced dimension = 22")
print("Local canonical-pair count = 11")

print("\nSTAGE 11: scope and stop gates")

print("Domain assumptions:")
print("  v > 0")
print("  W > 0")
print("  C != 0")
print("  g != 0")
print("  smooth canonical Hamiltonian")
print("  finite smooth multiplier")

print("Closure established for candidate")
print("Hamiltonian and specified primary set.")

print("LIMIT: original action equivalence open")
print("LIMIT: primary-set completeness relative")
print("       to original action remains open")
print("LIMIT: no global gauge quotient asserted")
print("LIMIT: degenerate-sector closure open")

print("\n===== R29CT SUMMARY =====")
print("PREREQUISITE PROVENANCE: RECORDED")
print("EXACT ABSTRACT ALGEBRA: PASS")
print("REGULAR MULTIPLIER CONSISTENCY: PASS")
print("PHASE-DEPENDENT CORRECTIONS: PASS")
print("CONSTRAINT IDEAL MEMBERSHIP: PASS")
print("REGULAR FIRST-CLASS COMBINATIONS: PASS")
print("SECOND-CLASS BRACKET INVERSE: PASS")
print("WEAK DIRAC BRACKET REDUCTION: PASS")
print("INVERTIBLE CONSTRAINT BASIS: PASS")
print("REGULAR CANDIDATE HAMILTONIAN CLOSURE: PASS")
print("LOCAL REDUCED DIMENSION: 22")
print("LOCAL CANONICAL-PAIR COUNT: 11")
print("ORIGINAL ACTION EQUIVALENCE: OPEN")
print("DEGENERATE SECTOR CLOSURE: OPEN")
print("GLOBAL GAUGE QUOTIENT: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
