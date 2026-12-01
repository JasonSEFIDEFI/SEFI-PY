import sympy as S
import hashlib

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EZ =====")
print("ORIGINAL HAMILTONIAN RECONSTRUCTION")
print("SymPy:", S.__version__)


def red(expr):
    return S.factor(S.cancel(expr))


def check(label, condition):
    assert condition, label
    print("PASS:", label, flush=True)


def matrix_zero(M):
    return all(red(x) == 0 for x in M)


print("\nSTAGE 1: source integrity")

directory = Path(__file__).resolve().parent

expected = {
    "R27U":
        "6c4af4e7a1284623d7da42bc638bf973f"
        "a60d06eaf6aff31b540f22e37c22ac5",

    "R29EX":
        "760c1e483385d98cce4c7acca0ccc6603"
        "6d4778ee978113c8db4b37743d3f5fa",

    "R29EY":
        "f3ff3efd147f57ccce144bb9567e1bef3"
        "077f904ef043e9b280c5d1e0329516b"
}

for ID, digest in expected.items():

    source = directory / f"CP098_T90C_{ID}.py"

    check(
        f"{ID} source integrity",
        hashlib.sha256(
            source.read_bytes()
        ).hexdigest() == digest
    )


print("\nSTAGE 2: unrestricted canonical Hamiltonian")

eta = S.diag(-1,1,1,1)

X = S.Matrix(S.symbols("X0:4", real=True))
u = S.Matrix(S.symbols("u0:4", real=True))
q = S.Matrix(S.symbols("q0:4", real=True))

p0 = S.Matrix(S.symbols("p0_0:4", real=True))
p1 = S.Matrix(S.symbols("p1_0:4", real=True))
P = S.Matrix(S.symbols("P0:4", real=True))

IA, IS, IW = S.symbols(
    "IA IS IW", real=True
)

pA, pS, pW = S.symbols(
    "pA pS pW", real=True
)

a, lam = S.symbols(
    "a lambda", real=True
)


def dot(x,y):
    return (x.T*eta*y)[0]


def contract(cov,vec):
    return (cov.T*vec)[0]


def grad(expr,vec):
    return S.Matrix([
        S.diff(expr,x) for x in vec
    ])


s2 = -dot(u,u)
v = S.sqrt(s2)

longitudinal = dot(u,q)

W = dot(q,q)+longitudinal**2/s2

P2 = dot(P,P)

A = (3+2*IA)*IS

C = (
    2+IA+S.Rational(3,2)*IA**2
)*IW

M = 1+(
    IA**2+IS**2+IW**2
    +pA**2+pS**2+pW**2
)/2

phi1 = contract(P,u)
phi2 = contract(P,q)

H = (
    contract(p0,u)
    +contract(p1,q)
    -v*W*P2/(4*C)
    +A*W/v**3
    +v*M
)

HT = H+a*phi1+lam*phi2

print("Canonical dimension: 30")
print("Primary constraints: phi1, phi2")
print("Unrestricted Hamiltonian constructed.")


print("\nSTAGE 3: differentiate before restriction")

Xdot = grad(HT,p0)
udot = grad(HT,p1)
qdot = grad(HT,P)

p0dot = -grad(HT,X)
p1dot = -grad(HT,u)
Pdot = -grad(HT,q)

internal_coordinates = S.Matrix([IA,IS,IW])
internal_momenta = S.Matrix([pA,pS,pW])

Idot = grad(HT,internal_momenta)
pidot = -grad(HT,internal_coordinates)

check(
    "translation equation",
    Xdot == u
)

check(
    "first worldline equation",
    udot == q
)

check(
    "translation momentum conservation",
    p0dot == S.zeros(4,1)
)

print(
    "All canonical derivatives obtained "
    "before imposing the sector."
)


print("\nSTAGE 4: adapted-frame restriction")

# Lorentz-adapted representative:
#
# u = (1,0,0,0)
# q = (0,k,0,0), k>0
#
# Thus v=1, u.q=0, W=k^2.
#
# The primary constraints give P0=P1=0.
# The secondary constraints at A=0 give
# p1_0=p1_1=0.
#
# No restriction is imposed before
# differentiating the Hamiltonian.

k = S.Symbol("k", positive=True)

w, sigma = S.symbols(
    "w sigma", positive=True
)

ps, pw = S.symbols(
    "ps pw", real=True
)

P2n, P3n = S.symbols(
    "P2n P3n", real=True
)

L2n, L3n = S.symbols(
    "L2n L3n", real=True
)

Z0n, Z1n, Z2n, Z3n = S.symbols(
    "Z0n Z1n Z2n Z3n", real=True
)

restriction = {
    u[0]:1,
    u[1]:0,
    u[2]:0,
    u[3]:0,

    q[0]:0,
    q[1]:k,
    q[2]:0,
    q[3]:0,

    P[0]:0,
    P[1]:0,
    P[2]:P2n,
    P[3]:P3n,

    p1[0]:0,
    p1[1]:0,
    p1[2]:L2n,
    p1[3]:L3n,

    p0[0]:Z0n,
    p0[1]:Z1n,
    p0[2]:Z2n,
    p0[3]:Z3n,

    IA:-S.Rational(3,2),
    IS:sigma,
    IW:w,

    pA:0,
    pS:ps,
    pW:pw
}


def restrict(expr):
    return red(
        expr.subs(
            restriction,
            simultaneous=True
        )
    )


def restrict_matrix(mat):
    return mat.applyfunc(restrict)


K = k**2

N = P2n**2+P3n**2

c = S.Rational(31,8)*w

mass = (
    S.Rational(17,8)
    +(sigma**2+w**2+ps**2+pw**2)/2
)

T = mass-K*N/(4*c)

U = restrict_matrix(u)
Q = restrict_matrix(q)
V = restrict_matrix(eta*P)
L = restrict_matrix(eta*p1)
Z = restrict_matrix(eta*p0)

check("proper-time gauge", restrict(v) == 1)

check(
    "longitudinal orthogonality",
    restrict(longitudinal) == 0
)

check(
    "restricted curvature invariant",
    restrict(W) == K
)

check(
    "restricted coupling coefficient",
    restrict(C) == c
)

check(
    "restricted internal energy",
    red(restrict(M)-mass) == 0
)

check(
    "persistent sector A=0",
    restrict(A) == 0
)

check(
    "restricted Hamiltonian",
    red(restrict(H)-Z0n-T) == 0
)


print("\nSTAGE 5: proper-time multiplier")

# EY predicts U.Q=0 is preserved
# by choosing a=K.

qdot_restricted = restrict_matrix(qdot)

gauge_rate = red(
    dot(Q,Q)+dot(U,qdot_restricted)
)

check(
    "longitudinal gauge derivative",
    red(gauge_rate-K+a) == 0
)

a_required = S.solve(gauge_rate,a)

check(
    "unique proper-time multiplier",
    a_required == [K]
)


def gauge_matrix(mat):
    return mat.subs(a,K).applyfunc(red)


print("\nSTAGE 6: original geometric equations")

Udot = gauge_matrix(
    restrict_matrix(udot)
)

Qdot = gauge_matrix(
    restrict_matrix(qdot)
)

Vdot = gauge_matrix(
    restrict_matrix(eta*Pdot)
)

Ldot = gauge_matrix(
    restrict_matrix(eta*p1dot)
)

Zdot = gauge_matrix(
    restrict_matrix(eta*p0dot)
)

check(
    "original U equation matches EY",
    matrix_zero(Udot-Q)
)

check(
    "original Q equation matches EY",
    matrix_zero(
        Qdot-K*U-lam*Q+K*V/(2*c)
    )
)

check(
    "original V equation matches EY",
    matrix_zero(
        Vdot+L+lam*V-N*Q/(2*c)
    )
)

check(
    "original L equation matches EY",
    matrix_zero(
        Ldot+Z+K*V-T*U
    )
)

check(
    "original Z equation matches EY",
    Zdot == S.zeros(4,1)
)

print(
    "All five canonical vector equations "
    "match the reconstructed moving frame."
)


print("\nSTAGE 7: original internal equations")

Irate = restrict_matrix(Idot)
pirate = restrict_matrix(pidot)

check(
    "IA remains constant at pA=0",
    Irate[0] == 0
)

check(
    "IS derivative",
    red(Irate[1]-ps) == 0
)

check(
    "IW derivative",
    red(Irate[2]-pw) == 0
)

check(
    "pS derivative",
    red(pirate[1]+sigma) == 0
)

check(
    "pW derivative",
    red(
        pirate[2]+w
        +2*K*N/(31*w**2)
    ) == 0
)

Qcompat = (
    S.Rational(3,2)
    -2*K*sigma
    +56*K*N/(961*w)
)

check(
    "pA derivative equals Q compatibility",
    red(pirate[0]-Qcompat) == 0
)

print("pA'=Qcompat")

sigma_required = (
    S.Rational(3,4)/K
    +28*N/(961*w)
)

check(
    "persistent internal-sector condition",
    red(
        pirate[0].subs(
            sigma,sigma_required
        )
    ) == 0
)


print("\nSTAGE 8: preservation of Q compatibility")

r = dot(V,L)

field = {
    k:lam*k,

    P2n:Vdot[2],
    P3n:Vdot[3],

    sigma:ps,
    w:pw
}


def derivative(expr,field):
    return red(sum(
        S.diff(expr,var)*rate
        for var,rate in field.items()
    ))


Qrate = derivative(
    Qcompat,field
)

lambda_required = (
    -ps/(2*sigma)
    -28*r/(961*w*sigma)
    -14*N*pw/(961*w**2*sigma)
)

check(
    "exact Q derivative decomposition",
    red(
        Qrate
        +4*K*sigma*(
            lam-lambda_required
        )
    ) == 0
)

check(
    "unique Q-preserving multiplier",
    red(
        Qrate.subs(
            lam,lambda_required
        )
    ) == 0
)


print("\nSTAGE 9: Lorentz covariance audit")

# The Hamiltonian depends on Lorentz scalars
# and canonical covector-vector contractions.
#
# Verify exact covariance under a rational
# Lorentz boost and a spatial rotation.

boost = S.Matrix([
    [S.Rational(5,3),S.Rational(4,3),0,0],
    [S.Rational(4,3),S.Rational(5,3),0,0],
    [0,0,1,0],
    [0,0,0,1]
])

rotation = S.Matrix([
    [1,0,0,0],
    [0,0,-1,0],
    [0,1,0,0],
    [0,0,0,1]
])

for name, Lambda in (
    ("rational boost",boost),
    ("spatial rotation",rotation)
):

    check(
        f"{name}: metric preservation",
        matrix_zero(
            Lambda.T*eta*Lambda-eta
        )
    )

    check(
        f"{name}: canonical pairing",
        red(
            contract(
                Lambda.inv().T*P,u
            )
            -contract(
                P,Lambda.inv()*u
            )
        ) == 0
    )

    check(
        f"{name}: vector norm",
        red(
            dot(Lambda*u,Lambda*u)
            -dot(u,u)
        ) == 0
    )

    check(
        f"{name}: covector norm",
        red(
            dot(
                Lambda.inv().T*P,
                Lambda.inv().T*P
            )
            -dot(P,P)
        ) == 0
    )

    check(
        f"{name}: simultaneous contraction",
        red(
            contract(
                Lambda.inv().T*P,
                Lambda*u
            )
            -contract(P,u)
        ) == 0
    )

    check(
        f"{name}: reconstructed Q equation",
        matrix_zero(
            Lambda*Qdot
            -K*Lambda*U
            -lam*Lambda*Q
            +K*Lambda*V/(2*c)
        )
    )

    check(
        f"{name}: reconstructed L equation",
        matrix_zero(
            Lambda*Ldot
            +Lambda*Z
            +K*Lambda*V
            -T*Lambda*U
        )
    )


print("\nSTAGE 10: exact Hamiltonian constraint")

# H=0 fixes the longitudinal energy.

check(
    "H=0 longitudinal reconstruction",
    red(
        restrict(H).subs(Z0n,-T)
    ) == 0
)

# All remaining primary and secondary
# contractions are satisfied by the lift.

check(
    "primary phi1",
    restrict(phi1) == 0
)

check(
    "primary phi2",
    restrict(phi2) == 0
)

check(
    "secondary chi",
    restrict(contract(p1,u)) == 0
)

psi = (
    contract(p1,q)
    +2*A*W/v**3
)

check(
    "secondary psi",
    restrict(psi) == 0
)


print("\nSTAGE 11: reconstruction scope")

print(
    "The original Hamiltonian vector field "
    "was differentiated before restriction."
)

print(
    "Its geometric equations agree with "
    "the EY moving-frame system in an "
    "adapted Lorentz frame."
)

print(
    "The internal equations agree with "
    "the persistent-sector scalar field."
)

print(
    "The conditions a=K and Qcompat=0 "
    "preserve the proper-time gauge and "
    "the restricted internal sector."
)

print(
    "The Q-preserving lambda multiplier "
    "was independently recovered."
)

print(
    "Complete trajectory reconstruction "
    "still requires the final constraint "
    "and sufficiency audit."
)


print("\n===== R29EZ SUMMARY =====")

print("SOURCE INTEGRITY: PASS")
print("UNRESTRICTED HAMILTONIAN: CONSTRUCTED")
print("DIFFERENTIATION BEFORE RESTRICTION: PASS")
print("PROPER-TIME MULTIPLIER: PASS")
print("CANONICAL GEOMETRIC EQUATIONS: PASS")
print("CANONICAL INTERNAL EQUATIONS: PASS")
print("Q COMPATIBILITY: PASS")
print("Q-PRESERVING MULTIPLIER: PASS")
print("LORENTZ COVARIANCE REGRESSIONS: PASS")
print("PRIMARY CONSTRAINT RECOVERY: PASS")
print("SECONDARY CONSTRAINT RECOVERY: PASS")
print("HAMILTONIAN CONSTRAINT RECOVERY: PASS")
print("FULL SUFFICIENCY AUDIT: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("GLOBAL CLASSIFICATION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)

print("R29EZ: PASS")
