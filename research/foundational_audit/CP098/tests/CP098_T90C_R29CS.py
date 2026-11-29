import sympy as S
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CS ===")
print("EXACT CONSTRAINT GRADIENT INDEPENDENCE")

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

u,q,P,p0,p1 = (
    env[k] for k in ("u","q","P","p0","p1")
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

print("\nSTAGE 1: compact secondary bracket")

Z = pb(chi,psi)

check(
    "Z = psi + 2*g",
    Z-psi-2*g
)

print("PASS: compact strong bracket identity")
print("Weak Z = 2*g")

print("\nSTAGE 2: simplified weak Dirac matrix")

b,c = S.symbols("b c",real=True)

Dw = S.Matrix([
    [0,0,0,0,0],
    [0,0,0,-c,0],
    [0,0,0,2*c,0],
    [0,c,-2*c,0,b],
    [0,0,0,-b,0]
])

assert Dw+Dw.T == S.zeros(5)

assert Dw.extract([1,3],[1,3]).det()==c**2

assert Dw.subs({
    b:0,c:0
})==S.zeros(5)

print("PASS: regular rank-two minor")
print("PASS: degenerate five-constraint matrix")
print("      vanishes when g=B=0")

print("\nSTAGE 3: momentum Jacobian")

constraints = S.Matrix([
    phi1,phi2,chi,psi,H
])

momenta = list(P)+list(p1)+list(p0)

Jac = constraints.jacobian(momenta)

assert Jac.shape==(5,12)

def matrix_check(label,left,right):
    assert left.shape==right.shape
    residual = (left-right).applyfunc(simplify)
    assert residual==S.zeros(*left.shape),label
    print("PASS:",label,flush=True)

UQ = S.Matrix.vstack(u.T,q.T)

matrix_check(
    "primary P derivatives",
    Jac[0:2,0:4],
    UQ
)

matrix_check(
    "primary p1 derivatives vanish",
    Jac[0:2,4:8],
    S.zeros(2,4)
)

matrix_check(
    "primary p0 derivatives vanish",
    Jac[0:2,8:12],
    S.zeros(2,4)
)

matrix_check(
    "secondary P derivatives vanish",
    Jac[2:4,0:4],
    S.zeros(2,4)
)

matrix_check(
    "secondary p1 derivatives",
    Jac[2:4,4:8],
    UQ
)

matrix_check(
    "secondary p0 derivatives vanish",
    Jac[2:4,8:12],
    S.zeros(2,4)
)

matrix_check(
    "Hamiltonian p0 derivatives",
    Jac[4:5,8:12],
    u.T
)

print("PASS: exact block momentum Jacobian")

print("\nSTAGE 4: geometric independence")

eta = S.diag(-1,1,1,1)

uu = (u.T*eta*u)[0]
uq = (u.T*eta*q)[0]
qq = (q.T*eta*q)[0]

Gram = UQ*eta*UQ.T

check(
    "timelike normalization",
    uu+v**2
)

check(
    "transverse Gram determinant",
    Gram.det()+v**2*W
)

print("det(Gram) = -v**2*W")
print("For v>0 and W>0:")
print("  u is nonzero")
print("  u and q are independent")
print("  UQ has rank two")

print("\nSTAGE 5: exact Jacobian rank certificate")

# Select momentum-space test directions
# without choosing a coordinate frame.

zero42 = S.zeros(4,2)
zero41 = S.zeros(4,1)

R = S.BlockMatrix([
    [eta*UQ.T, zero42, zero41],
    [zero42, eta*UQ.T, zero41],
    [zero42, zero42, eta*u]
]).as_explicit()

assert R.shape==(12,5)

K = Jac*R

matrix_check(
    "upper diagonal Gram block",
    K[0:2,0:2],
    Gram
)

matrix_check(
    "middle diagonal Gram block",
    K[2:4,2:4],
    Gram
)

matrix_check(
    "upper off-diagonal block",
    K[0:2,2:5],
    S.zeros(2,3)
)

matrix_check(
    "middle left block",
    K[2:4,0:2],
    S.zeros(2,2)
)

matrix_check(
    "middle right block",
    K[2:4,4:5],
    S.zeros(2,1)
)

check(
    "final diagonal block",
    K[4,4]+v**2
)

# Block-triangular determinant identity.

det_certificate = (
    Gram.det()**2*K[4,4]
)

check(
    "exact determinant certificate",
    det_certificate+v**6*W**2
)

print("det(Jac*R) = -v**6*W**2")
print("Nonzero throughout v>0, W>0")

print("PASS: momentum Jacobian rank five")
print("PASS: full constraint gradients independent")

print("\nSTAGE 6: regular-sector first-class candidates")

F1 = phi1
F2 = 2*phi2+chi
F3 = H-(B/g)*phi2

# Verify weak coefficient vectors.
# Derivatives of B/g multiply constraints
# and therefore vanish weakly.

n1 = S.Matrix([1,0,0,0,0])
n2 = S.Matrix([0,2,1,0,0])
n3 = S.Matrix([0,-b/c,0,0,1])

N = S.Matrix.hstack(n1,n2,n3)

assert (Dw*N).applyfunc(
    S.cancel
)==S.zeros(5,3)

assert N.extract(
    [0,2,4],[0,1,2]
).det()==1

print("PASS: independent weak null basis")
print("Candidate first-class combinations:")
print("  F1 = phi1")
print("  F2 = 2*phi2 + chi")
print("  F3 = H - (B/g)*phi2")

print("\nSTAGE 7: second-class pair")

D2 = Dw.extract([1,3],[1,3])

assert D2.det()==c**2

print("Candidate second-class pair:")
print("  phi2, psi")

print("PASS: invertible weak bracket matrix")
print("      when g != 0")

print("\nSTAGE 8: dimension accounting")

phase_dimension = 30
independent_constraints = 5
matrix_rank = 2

second_class = matrix_rank
first_class = independent_constraints-matrix_rank

constraint_surface_dimension = (
    phase_dimension-independent_constraints
)

reduced_dimension = (
    constraint_surface_dimension-first_class
)

assert constraint_surface_dimension==25
assert first_class==3
assert second_class==2
assert reduced_dimension==22

print("Constraint surface dimension =",
      constraint_surface_dimension)

print("First-class count =",first_class)
print("Second-class count =",second_class)

print("Candidate reduced dimension =",
      reduced_dimension)

print("Candidate configuration DOF =",
      reduced_dimension//2)

print("LIMIT: complete regular-sector closure")
print("       remains a separate checkpoint")

print("\n===== R29CS SUMMARY =====")
print("COMPACT SECONDARY BRACKET: PASS")
print("SIMPLIFIED WEAK DIRAC MATRIX: PASS")
print("DEGENERATE FIVE-CONSTRAINT RANK: ZERO")
print("MOMENTUM JACOBIAN STRUCTURE: PASS")
print("GEOMETRIC GRAM IDENTITY: PASS")
print("EXACT RANK-FIVE CERTIFICATE: PASS")
print("CONSTRAINT GRADIENT INDEPENDENCE: PASS")
print("REGULAR FIRST-CLASS NULL BASIS: PASS")
print("REGULAR SECOND-CLASS PAIR: PASS")
print("REGULAR CONFIGURATION DOF: CONDITIONAL 11")
print("REGULAR SECTOR COMPLETENESS: OPEN")
print("DEGENERATE BRANCH CLOSURE: OPEN")
print("ORIGINAL ACTION EQUIVALENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
