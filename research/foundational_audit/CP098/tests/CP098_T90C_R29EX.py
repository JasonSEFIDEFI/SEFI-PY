import sympy as S
import hashlib

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EX =====")
print("FULL CANONICAL GRAM RECONSTRUCTION")
print("SymPy:", S.__version__)


def red(expr):
    return S.factor(S.cancel(expr))


def check(label, condition):
    assert condition, label
    print("PASS:", label, flush=True)


def matrix_zero(matrix):
    return all(red(x) == 0 for x in matrix)


print("\nSTAGE 1: verified research baseline")

directory = Path(__file__).resolve().parent

expected = {
    "ER": (
        "0315f3908f8b460764dbfc907fb9ff19e"
        "7e76d9229d8e3cb502fd11249d393df"
    ),
    "EW": (
        "d362eb81fc74961416496dbf74e7e3459"
        "a4e226d528b1fb3724f8f7d4d376217"
    )
}

for ID, digest in expected.items():

    source = directory / (
        f"CP098_T90C_R29{ID}.py"
    )

    check(
        f"R29{ID} source integrity",
        hashlib.sha256(
            source.read_bytes()
        ).hexdigest() == digest
    )


print("\nSTAGE 2: canonical Gram construction")

K, N, c = S.symbols(
    "K N c", positive=True
)

r, y, z, h, e, T = S.symbols(
    "r y z h e T", real=True
)

alpha, beta, gamma, b, d = S.symbols(
    "alpha beta gamma b d", real=True
)

eta = S.diag(-1, 1, 1, 1)

# Canonical vector order:
#
# U = u
# Q = q
# V = eta*P
# L = eta*p1
# Z = eta*p0
#
# Adapted proper-time gauge:
#
# U.U = -1
# U.Q = 0
# Q.Q = K > 0
#
# Primary and secondary constraints:
#
# U.V = Q.V = U.L = Q.L = 0
#
# H = B = 0 imply:
#
# U.Z = -T
# Q.Z = -K*r/(2*c)

G5 = S.Matrix([
    [-1, 0, 0, 0, -T],
    [0, K, 0, 0, -K*r/(2*c)],
    [0, 0, N, r, y],
    [0, 0, r, z, h],
    [-T, -K*r/(2*c), y, h, e]
])

check("full Gram matrix symmetric", G5 == G5.T)

print("Full canonical Gram matrix:")
S.pprint(G5)


print("\nSTAGE 3: longitudinal-normal decomposition")

A = G5[:2, :2]
B = G5[:2, 2:]
D = G5[2:, 2:]

normal = (
    D - B.T*A.inv()*B
).applyfunc(red)

et = e + T**2 - K*r**2/(4*c**2)

normal_expected = S.Matrix([
    [N, r, y],
    [r, z, h],
    [y, h, et]
])

check(
    "normal Gram Schur complement",
    matrix_zero(normal-normal_expected)
)

P = S.eye(5)

P[:2, 2:] = -A.inv()*B

block = S.diag(A, normal)

check(
    "exact block congruence",
    matrix_zero(P.T*G5*P-block)
)

check(
    "congruence transformation invertible",
    P.det() == 1
)

print(
    "Full Gram matrix is congruent to "
    "diag(-1,K,normal)."
)


print("\nSTAGE 4: regularized Gram embedding")

embedding = {
    r: N*alpha,
    y: N*beta,
    z: N*(alpha**2+gamma),
    h: N*(alpha*beta+b),
    e: (
        N*(beta**2+d)
        -T**2
        +K*N**2*alpha**2/(4*c**2)
    )
}

G5reg = G5.subs(
    embedding, simultaneous=True
).applyfunc(red)

G3reg = normal.subs(
    embedding, simultaneous=True
).applyfunc(red)

expected3 = N*S.Matrix([
    [1, alpha, beta],
    [alpha, alpha**2+gamma, alpha*beta+b],
    [beta, alpha*beta+b, beta**2+d]
])

check(
    "regularized normal Gram embedding",
    matrix_zero(G3reg-expected3)
)

Schur = S.Matrix([
    [gamma, b],
    [b, d]
])

R = gamma*d-b**2

C = S.Matrix([
    [1, -alpha, -beta],
    [0, 1, 0],
    [0, 0, 1]
])

check(
    "regularized Schur congruence",
    matrix_zero(
        C.T*G3reg*C
        -N*S.diag(1, Schur)
    )
)

check(
    "normal determinant factorization",
    red(G3reg.det()-N**3*R) == 0
)

check(
    "full determinant factorization",
    red(G5reg.det()+K*N**3*R) == 0
)

print("det(G3) = N^3*(gamma*d-b^2)")
print("det(G5) = -K*N^3*(gamma*d-b^2)")


print("\nSTAGE 5: complete inertia decomposition")

# Two successive invertible congruences give:
#
# G5reg ~ diag(-1,K,N,N*Schur)
#
# Since K,N>0:
#
# negative inertia = 1 + negative inertia(Schur)
# positive inertia = 2 + positive inertia(Schur)
# rank = 3 + rank(Schur)

P5 = P.subs(
    embedding, simultaneous=True
)

C5 = S.diag(S.eye(2), C)

F = P5*C5

target = S.diag(
    -1, K, N, N*Schur
)

check(
    "full inertia congruence",
    matrix_zero(F.T*G5reg*F-target)
)

check(
    "full congruence invertible",
    red(F.det()-1) == 0
)

print("rank(G5) = 3 + rank(Schur)")

print(
    "Minkowski realizability requires "
    "Schur PSD and rank(Schur)<=1."
)

print(
    "Equivalent scalar conditions:"
)

print("gamma >= 0")
print("d >= 0")
print("gamma*d-b^2 = 0")


print("\nSTAGE 6: constructive open-chart lift")

# gamma>0 and R=0:
#
# d=b^2/gamma
#
# Construct explicit Minkowski vectors
# without imposing any additional geometry.

g = S.Symbol("g", positive=True)

U = S.Matrix([1, 0, 0, 0])

Q = S.Matrix([
    0, S.sqrt(K), 0, 0
])

V = S.Matrix([
    0, 0, S.sqrt(N), 0
])

L = S.Matrix([
    0,
    0,
    S.sqrt(N)*alpha,
    S.sqrt(N)*S.sqrt(g)
])

Z = S.Matrix([
    T,
    -S.sqrt(K)*N*alpha/(2*c),
    S.sqrt(N)*beta,
    S.sqrt(N)*b/S.sqrt(g)
])

Wopen = S.Matrix.hstack(U, Q, V, L, Z)

Gopen = G5reg.subs({
    gamma: g,
    d: b**2/g
}, simultaneous=True)

check(
    "explicit open-chart Minkowski lift",
    matrix_zero(
        Wopen.T*eta*Wopen-Gopen
    )
)

check(
    "open-chart four-vector independence",
    red(
        Wopen[:, :4].det()
        -S.sqrt(K)*N*S.sqrt(g)
    ) == 0
)

print("Open-chart rank: 4")
print("Open-chart inertia: (3 positive,1 negative,1 zero)")


print("\nSTAGE 7: constructive boundary lift")

# gamma=0 and R=0 imply b=0.
#
# If d>0, the missing normal direction
# is carried by Z rather than L.

dp = S.Symbol("dp", positive=True)

Lb = S.Matrix([
    0,
    0,
    S.sqrt(N)*alpha,
    0
])

Zb = S.Matrix([
    T,
    -S.sqrt(K)*N*alpha/(2*c),
    S.sqrt(N)*beta,
    S.sqrt(N)*S.sqrt(dp)
])

Wboundary = S.Matrix.hstack(
    U, Q, V, Lb, Zb
)

Gboundary = G5reg.subs({
    gamma: 0,
    b: 0,
    d: dp
}, simultaneous=True)

check(
    "explicit boundary Minkowski lift",
    matrix_zero(
        Wboundary.T*eta*Wboundary-Gboundary
    )
)

check(
    "boundary four-vector independence",
    red(
        Wboundary[:, [0,1,2,4]].det()
        -S.sqrt(K)*N*S.sqrt(dp)
    ) == 0
)

print("Boundary rank: 4")
print("No division by gamma required.")


print("\nSTAGE 8: constructive rank-one lift")

# gamma=b=d=0:
#
# The normal Gram matrix has rank one.
# The full canonical Gram matrix has rank three.

Z1 = Zb.subs(dp, 0)

Wrank1 = S.Matrix.hstack(
    U, Q, V, Lb, Z1
)

Grank1 = G5reg.subs({
    gamma: 0,
    b: 0,
    d: 0
}, simultaneous=True)

check(
    "explicit rank-one Minkowski lift",
    matrix_zero(
        Wrank1.T*eta*Wrank1-Grank1
    )
)

check(
    "rank-one normal Gram rank",
    G3reg.subs({
        gamma: 0,
        b: 0,
        d: 0
    }).rank() == 1
)

check(
    "rank-one full Gram rank",
    Grank1.rank() == 3
)

print("Rank-one full inertia: (2 positive,1 negative,2 zero)")


print("\nSTAGE 9: exact rational inertia regressions")

def inertia(M):

    # Exact symmetric congruence elimination.
    #
    # Return positive, negative, zero counts.

    M = M.applyfunc(red)

    positive = 0
    negative = 0
    zero = 0

    while M.rows:

        size = M.rows

        pivot = next(
            (
                i for i in range(size)
                if M[i,i] != 0
            ),
            None
        )

        if pivot is None:

            pair = next(
                (
                    (i,j)
                    for i in range(size)
                    for j in range(i+1,size)
                    if M[i,j] != 0
                ),
                None
            )

            if pair is None:
                zero += size
                break

            i,j = pair

            transform = S.eye(size)
            transform[j,i] = 1

            M = (
                transform.T*M*transform
            ).applyfunc(red)

            pivot = i

        order = [pivot] + [
            i for i in range(size)
            if i != pivot
        ]

        M = M.extract(order,order)

        a = M[0,0]

        if a > 0:
            positive += 1
        elif a < 0:
            negative += 1
        else:
            raise AssertionError(
                "Unresolved exact pivot"
            )

        if size == 1:
            break

        v = M[1:,0]

        M = (
            M[1:,1:] - v*v.T/a
        ).applyfunc(red)

    return positive, negative, zero


base = {
    K: S.Rational(3,2),
    N: S.Rational(5,3),
    c: S.Rational(7,4),
    alpha: S.Rational(2,3),
    beta: -S.Rational(4,5),
    T: S.Rational(9,2)
}

cases = [
    (
        "rank-one admissible",
        0,0,0,
        (2,1,2), True
    ),
    (
        "open-chart rank-two admissible",
        2,3,S.Rational(9,2),
        (3,1,1), True
    ),
    (
        "boundary rank-two admissible",
        0,0,3,
        (3,1,1), True
    ),
    (
        "positive determinant rank obstruction",
        2,0,3,
        (4,1,0), False
    ),
    (
        "negative determinant obstruction",
        2,3,1,
        (3,2,0), False
    ),
    (
        "negative diagonal obstruction",
        -2,0,0,
        (2,2,1), False
    ),
    (
        "negative semidefinite obstruction",
        -2,0,-3,
        (2,3,0), False
    ),
    (
        "zero diagonal nonzero cross term",
        0,1,0,
        (3,2,0), False
    )
]

for name, gv, bv, dv, expected_i, admissible in cases:

    M = G5reg.subs({
        **base,
        gamma: gv,
        b: bv,
        d: dv
    })

    actual = inertia(M)

    check(
        f"{name}: exact inertia",
        actual == expected_i
    )

    p, q, null = actual

    minkowski = p <= 3 and q <= 1

    scalar = (
        gv >= 0
        and dv >= 0
        and gv*dv-bv**2 == 0
    )

    check(
        f"{name}: realizability equivalence",
        minkowski == scalar == admissible
    )

    print("  Inertia:", actual)


print("\nSTAGE 10: canonical covector recovery")

# The canonical momenta are covectors.
#
# P=eta*V
# p1=eta*L
# p0=eta*Z

Pcov = eta*V
p1cov = eta*L
p0cov = eta*Z

def contraction(cov, vec):
    return (cov.T*vec)[0]

check(
    "primary phi1",
    red(contraction(Pcov,U)) == 0
)

check(
    "primary phi2",
    red(contraction(Pcov,Q)) == 0
)

check(
    "secondary chi",
    red(contraction(p1cov,U)) == 0
)

check(
    "secondary psi at A=0",
    red(contraction(p1cov,Q)) == 0
)

check(
    "Hamiltonian longitudinal contraction",
    red(contraction(p0cov,U)+T) == 0
)

check(
    "B longitudinal contraction",
    red(
        contraction(p0cov,Q)
        +K*N*alpha/(2*c)
    ) == 0
)

check(
    "momentum norm recovery",
    red(
        (Pcov.T*eta*Pcov)[0]-N
    ) == 0
)

check(
    "mixed momentum invariant recovery",
    red(
        (Pcov.T*eta*p1cov)[0]-N*alpha
    ) == 0
)


print("\nSTAGE 11: theorem and interpretation")

print(
    "For K,N,c>0, the specified canonical "
    "Gram matrix is realizable in real "
    "four-dimensional Minkowski space iff"
)

print("gamma >= 0, d >= 0, gamma*d-b^2 = 0.")

print(
    "Necessity follows from exact congruence "
    "and Minkowski inertia bounds."
)

print(
    "Sufficiency follows from the explicit "
    "open-chart, boundary, and rank-one lifts."
)

print(
    "This theorem establishes pointwise "
    "algebraic reconstruction."
)

print(
    "It does not establish that the "
    "reconstructed vectors satisfy their "
    "canonical differential equations."
)

print(
    "Trajectory reconstruction requires "
    "a separate moving-frame theorem."
)

print(
    "The existence of a persistent compatible "
    "scalar trajectory remains open."
)


print("\n===== R29EX SUMMARY =====")

print("SOURCE INTEGRITY: PASS")
print("FULL CANONICAL GRAM: PASS")
print("LONGITUDINAL-NORMAL DECOMPOSITION: PASS")
print("REGULARIZED GRAM EMBEDDING: PASS")
print("DETERMINANT FACTORIZATION: PASS")
print("INERTIA CONGRUENCE: PASS")
print("OPEN-CHART LIFT: PASS")
print("BOUNDARY LIFT: PASS")
print("RANK-ONE LIFT: PASS")
print("EXACT INERTIA REGRESSIONS: PASS")
print("CANONICAL COVECTOR RECOVERY: PASS")
print("POINTWISE RECONSTRUCTION: ESTABLISHED")
print("TRAJECTORY RECONSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("GLOBAL CLASSIFICATION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
