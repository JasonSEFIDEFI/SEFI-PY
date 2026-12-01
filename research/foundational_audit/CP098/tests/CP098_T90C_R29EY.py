import sympy as S
import hashlib

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EY =====")
print("EXACT MOVING-FRAME DYNAMICS")
print("SymPy:", S.__version__)


def red(expr):
    return S.factor(S.cancel(expr))


def check(label, condition):
    assert condition, label
    print("PASS:", label, flush=True)


def matrix_zero(M):
    return all(red(x) == 0 for x in M)


print("\nSTAGE 1: predecessor provenance")

directory = Path(__file__).resolve().parent

for ID in ("EC", "EJ", "ER", "EW", "EX"):

    source = directory / (
        f"CP098_T90C_R29{ID}.py"
    )

    check(
        f"R29{ID} source available",
        source.is_file()
    )

    print(
        f"R29{ID} SHA256:",
        hashlib.sha256(
            source.read_bytes()
        ).hexdigest()
    )


print("\nSTAGE 2: symbolic canonical variables")

K, N, c = S.symbols(
    "K N c", positive=True
)

r, y, z, h, e, T = S.symbols(
    "r y z h e T", real=True
)

lam = S.Symbol("lambda", real=True)

s, w = S.symbols(
    "s w", positive=True
)

ps, pw = S.symbols(
    "ps pw", real=True
)

eta = S.diag(-1, 1, 1, 1)

G = S.Matrix([
    [-1, 0, 0, 0, -T],
    [0, K, 0, 0, -K*r/(2*c)],
    [0, 0, N, r, y],
    [0, 0, r, z, h],
    [-T, -K*r/(2*c), y, h, e]
])

print("Canonical Gram matrix:")
S.pprint(G)


print("\nSTAGE 3: moving-frame generator")

# F = [U,Q,V,L,Z]
#
# U' = Q
# Q' = K*U + lambda*Q - K*V/(2*c)
# V' = -L - lambda*V + N*Q/(2*c)
# L' = -Z - K*V + T*U
# Z' = 0

A = S.Matrix([
    [0, K, 0, T, 0],
    [1, lam, N/(2*c), 0, 0],
    [0, -K/(2*c), -lam, -K, 0],
    [0, 0, -1, 0, 0],
    [0, 0, 0, -1, 0]
])

print("Moving-frame generator:")
S.pprint(A)

check(
    "constant canonical translation momentum",
    A[:,4] == S.zeros(5,1)
)

check(
    "moving-frame generator traceless",
    red(S.trace(A)) == 0
)


print("\nSTAGE 4: independent Gram differentiation")

gram_frame_rate = (
    A.T*G + G*A
).applyfunc(red)

check(
    "Gram derivative symmetric",
    gram_frame_rate == gram_frame_rate.T
)

rates = {
    K: 2*lam*K,
    N: -2*r-2*lam*N,
    r: -z-y-lam*r-K*N,
    z: -2*h-2*K*r,
    y: -h-lam*y-K*N*r/(4*c**2),
    h: -e-K*y-T**2,
    e: S.Integer(0),
    c: c*pw/w,
    T: K*r/(2*c)
}


def derivative(expr, field):

    return red(sum(
        S.diff(expr, variable)*rate
        for variable, rate in field.items()
    ))


gram_scalar_rate = G.applyfunc(
    lambda expr: derivative(expr, rates)
)

print("Frame-derived Gram derivative:")
S.pprint(gram_frame_rate)

print("Scalar-derived Gram derivative:")
S.pprint(gram_scalar_rate)


print("\nSTAGE 5: component-by-component audit")

defect = (
    gram_scalar_rate-gram_frame_rate
).applyfunc(red)

labels = ("U", "Q", "V", "L", "Z")

nonzero = []

for i in range(5):
    for j in range(i,5):

        name = f"{labels[i]}.{labels[j]}"

        if defect[i,j] == 0:

            print("PASS:", name)

        else:

            nonzero.append((i,j))

            print("CONDITIONAL:", name)
            S.pprint(defect[i,j])

check(
    "only Q.Z compatibility remains",
    nonzero == [(1,4)]
)

Ystar = (
    -c*T
    -K*N/2
    -z/2
    -pw*r/(2*w)
)

D = K*(y-Ystar)/c

check(
    "Q.Z defect equals canonical D",
    red(defect[1,4]-D) == 0
)

expected_defect = S.zeros(5)

expected_defect[1,4] = D
expected_defect[4,1] = D

check(
    "complete Gram defect decomposition",
    matrix_zero(defect-expected_defect)
)

check(
    "full Gram evolution on D=0",
    matrix_zero(
        defect.subs(y,Ystar)
    )
)


print("\nSTAGE 6: internal energy derivative")

# Restricted persistent sector:
#
# IA = -3/2
# pA = 0
# c = 31*w/8
#
# M = 17/8 + (s^2+w^2+ps^2+pw^2)/2
#
# T = M - K*N/(4*c)

c_phys = S.Rational(31,8)*w

M = (
    S.Rational(17,8)
    +(s**2+w**2+ps**2+pw**2)/2
)

T_phys = M-K*N/(4*c_phys)

internal_field = {
    K: 2*lam*K,
    N: -2*r-2*lam*N,
    s: ps,
    ps: -s,
    w: pw,
    pw: -w-2*K*N/(31*w**2)
}

T_rate = derivative(
    T_phys,
    internal_field
)

check(
    "derived longitudinal energy rate",
    red(
        T_rate-K*r/(2*c_phys)
    ) == 0
)

check(
    "derived coupling coefficient rate",
    red(
        derivative(c_phys,internal_field)
        -c_phys*pw/w
    ) == 0
)

Ystar_phys = red(
    Ystar.subs(T,T_phys).subs(c,c_phys)
)

Ystar_reference = (
    -c_phys*M
    -K*N/4
    -z/2
    -pw*r/(2*w)
)

check(
    "compatibility target matches EC reduction",
    red(
        Ystar_phys-Ystar_reference
    ) == 0
)


print("\nSTAGE 7: determinant propagation")

# For G' = A.T*G + G*A,
# Jacobi's polynomial identity gives
#
# det(G)' = 2*trace(A)*det(G)
#
# without requiring G to be invertible.

adjG = G.adjugate()

det_frame_rate = red(
    S.trace(adjG*gram_frame_rate)
)

check(
    "division-free determinant propagation",
    red(
        det_frame_rate
        -2*S.trace(A)*G.det()
    ) == 0
)

check(
    "full determinant constant on frame flow",
    det_frame_rate == 0
)

det_scalar_rate = red(
    S.trace(adjG*gram_scalar_rate)
)

check(
    "scalar determinant defect identity",
    red(
        det_scalar_rate
        -2*adjG[1,4]*D
    ) == 0
)

check(
    "scalar determinant preservation on D=0",
    red(
        det_scalar_rate.subs(y,Ystar)
    ) == 0
)


print("\nSTAGE 8: normal Gram propagation")

Gnormal = S.Matrix([
    [N, r, y],
    [r, z, h],
    [
        y,
        h,
        e+T**2-K*r**2/(4*c**2)
    ]
])

Anormal = S.Matrix([
    [-lam, -K, -K*r/(4*c**2)],
    [-1, 0, 0],
    [0, -1, 0]
])

normal_scalar_rate = Gnormal.applyfunc(
    lambda expr: derivative(expr,rates)
)

normal_frame_rate = (
    Anormal.T*Gnormal
    +Gnormal*Anormal
).applyfunc(red)

normal_defect = (
    normal_scalar_rate-normal_frame_rate
).applyfunc(red)

normal_expected = S.diag(
    0,0,r*D/c
)

check(
    "normal Gram defect matches EJ",
    matrix_zero(
        normal_defect-normal_expected
    )
)

check(
    "normal Gram congruence on D=0",
    matrix_zero(
        normal_defect.subs(y,Ystar)
    )
)

delta = N*z-r**2

normal_det_rate = derivative(
    Gnormal.det(),
    rates
)

check(
    "normal determinant propagation",
    red(
        normal_det_rate
        +2*lam*Gnormal.det()
        -delta*r*D/c
    ) == 0
)


print("\nSTAGE 9: explicit vector regression")

# Exact rational Minkowski vectors.
# No numerical tolerances.

F0 = S.Matrix([
    [1,0,0,0,3],
    [0,2,0,0,-1],
    [0,0,3,1,2],
    [0,0,0,2,4]
])

G0 = F0.T*eta*F0

K0 = G0[1,1]
N0 = G0[2,2]
r0 = G0[2,3]

# Choose c so that Q.Z = -K*r/(2*c).

c0 = red(
    -K0*r0/(2*G0[1,4])
)

values = {
    K: K0,
    N: N0,
    r: r0,
    c: c0,
    T: -G0[0,4],
    y: G0[2,4],
    z: G0[3,3],
    h: G0[3,4],
    e: G0[4,4],
    lam: S.Rational(2,5)
}

check(
    "exact canonical Gram witness",
    matrix_zero(
        G.subs(values)-G0
    )
)

A0 = A.subs(values)

Fdot0 = F0*A0

Gdot_direct = (
    Fdot0.T*eta*F0
    +F0.T*eta*Fdot0
)

check(
    "direct vector derivative regression",
    matrix_zero(
        Gdot_direct
        -gram_frame_rate.subs(values)
    )
)

check(
    "four-dimensional Gram rank",
    G0.rank() == 4
)

check(
    "rank-deficient determinant identity",
    red(
        S.trace(
            G0.adjugate()*Gdot_direct
        )
    ) == 0
)


print("\nSTAGE 10: finite frame transport regression")

# Frozen generator used only as an
# algebraic transport regression.
#
# This is NOT a solution of the
# nonlinear canonical system.

t = S.Symbol("t", real=True)

# Simple nilpotent generator.

J = S.zeros(5)

J[1,0] = 1
J[2,1] = 1

check(
    "nilpotent regression generator",
    J**3 == S.zeros(5)
)

Phi = S.eye(5)+t*J+t**2*J**2/2

check(
    "exact fundamental matrix equation",
    matrix_zero(
        Phi.diff(t)-Phi*J
    )
)

check(
    "transport matrix invertible",
    red(Phi.det()-1) == 0
)

Ft = F0*Phi

Gt = Ft.T*eta*Ft

check(
    "finite Gram congruence",
    matrix_zero(
        Gt-Phi.T*G0*Phi
    )
)

check(
    "finite Gram evolution",
    matrix_zero(
        Gt.diff(t)-J.T*Gt-Gt*J
    )
)

check(
    "finite transport rank preservation",
    all(
        Ft.subs(t,t0).rank() == 4
        for t0 in (
            -2,
            -S.Rational(1,3),
            0,
            S.Rational(1,3),
            2
        )
    )
)


print("\nSTAGE 11: conditional reconstruction principle")

print(
    "For a compatible scalar trajectory "
    "with D=0, the full Gram matrix "
    "satisfies the moving-frame equation."
)

print(
    "Given an initial Minkowski lift F0, "
    "the linear frame equation F'=F*A "
    "has a unique local solution for "
    "continuous coefficients."
)

print(
    "Its Gram matrix obeys the same "
    "linear matrix differential equation "
    "as the prescribed scalar Gram matrix."
)

print(
    "ODE uniqueness therefore supplies "
    "a conditional Gram trajectory lift."
)

print(
    "This does not yet independently "
    "verify every original Hamiltonian "
    "equation or constraint."
)


print("\n===== R29EY SUMMARY =====")

print("PREDECESSOR PROVENANCE: RECORDED")
print("MOVING-FRAME GENERATOR: PASS")
print("GRAM DERIVATIVE: PASS")
print("COMPONENTWISE AUDIT: PASS")
print("CANONICAL DEFECT DECOMPOSITION: PASS")
print("INTERNAL ENERGY DERIVATIVE: PASS")
print("FULL DETERMINANT PROPAGATION: PASS")
print("NORMAL GRAM PROPAGATION: PASS")
print("DIRECT VECTOR REGRESSION: PASS")
print("FINITE TRANSPORT REGRESSION: PASS")
print("CONDITIONAL GRAM TRAJECTORY LIFT: ESTABLISHED")
print("FULL HAMILTONIAN RECONSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("GLOBAL CLASSIFICATION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)

print("R29EY: PASS")
