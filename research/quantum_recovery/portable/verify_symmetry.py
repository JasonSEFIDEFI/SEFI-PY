import sympy as s

I = s.I
d = 4

def clean(M):
    return M.applyfunc(s.simplify)

def equal(A, B):
    assert clean(A-B) == s.zeros(*A.shape)

R = s.zeros(d)

for j in range(d):
    R[j,d-1-j] = 1

U = s.Matrix([
    [1, I, 0, 0],
    [0, 0, 1, I],
    [0, 0, 1,-I],
    [1,-I, 0, 0]
])/s.sqrt(2)

equal(R*R, s.eye(d))
equal(U.H*U, s.eye(d))
equal(R*U.conjugate(), U)

print("Antiunitary involution: PASS")
print("Orthonormal real basis: PASS")

# General real symmetric matrix.

variables = s.symbols("r0:10", real=True)
A = s.zeros(d)

k = 0
for i in range(d):
    for j in range(i,d):
        A[i,j] = A[j,i] = variables[k]
        k += 1

C = clean(U*A*U.H)

equal(C.H, C)
equal(R*C.conjugate()*R, C)

constraints = [
    s.simplify(C[j,j]-1)
    for j in range(d)
]

M, rhs = s.linear_eq_to_matrix(
    constraints, variables
)

assert M.rank() == 2
assert M.row_join(rhs).rank() == 2

assert s.simplify(
    C[0,0]-(A[0,0]+A[1,1])/2
) == 0

assert s.simplify(
    C[1,1]-(A[2,2]+A[3,3])/2
) == 0

assert s.simplify(C[0,0]-C[3,3]) == 0
assert s.simplify(C[1,1]-C[2,2]) == 0

print("Independent diagonal constraints:", M.rank())

# Verify the converse transformation.

real_coordinates = clean(U.H*C*U)

equal(real_coordinates, A)
equal(real_coordinates.conjugate(), real_coordinates)

print("Real-coordinate equivalence: PASS")

# Rank restriction for extreme feasible matrices:
# r(r+1)/2 <= number of independent constraints.

admissible_ranks = [
    r for r in range(1,d+1)
    if r*(r+1)//2 <= M.rank()
]

assert admissible_ranks == [1]

print("Admissible extreme ranks:", admissible_ranks)

# Explicit rank-one representation.

a,b,c,e = s.symbols("a b c e", real=True)

v = clean(U*s.Matrix([a,b,c,e]))
V = clean(v*v.H)

equal(R*v.conjugate(), v)
equal(R*V.conjugate()*R, V)

assert s.simplify(
    V[0,0]-(a*a+b*b)/2
) == 0

assert s.simplify(
    V[1,1]-(c*c+e*e)/2
) == 0

print("Rank-one phase representation: PASS")

# Verify reversal symmetry of rectangular labels.

x,y = s.symbols("x y", real=True)

labels = [
    s.Matrix([0,0]),
    s.Matrix([x,0]),
    s.Matrix([0,y]),
    s.Matrix([x,y])
]

for j in range(d):
    equal(
        labels[j]+labels[d-1-j],
        s.Matrix([x,y])
    )

for j in range(d):
    for k in range(d):
        equal(
            labels[d-1-j]-labels[d-1-k],
            -(labels[j]-labels[k])
        )

print("Rectangular reversal geometry: PASS")

# Confirm that the asymmetric witness lies
# outside the reversal-symmetric family.

B = s.Matrix([
    [1,0],
    [0,1],
    [1/s.sqrt(2),1/s.sqrt(2)],
    [1/s.sqrt(2),I/s.sqrt(2)]
])

P = clean(B*(B.H*B).inv()*B.H)

G = clean(
    s.eye(d)
    + s.Rational(1,4)*(P-s.diag(*P.diagonal()))
)

defect = clean(G-R*G.conjugate()*R)
defect_squared = s.simplify(
    s.trace(defect.H*defect)
)

assert defect_squared.is_positive

print("Asymmetric reversal defect squared:",
      defect_squared)

print()
print("AQS-010C: PASS")
print("Historical certificates required: NONE")
print("Numerical optimization required: NONE")
print("Scientific novelty established: FALSE")
