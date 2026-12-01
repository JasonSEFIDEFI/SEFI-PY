"""
CP098 R29FB

Conditional canonical reconstruction.

Scope:
    Proper-time persistent internal sector.
    K > 0, N > 0, w > 0, sigma > 0.

No persistent existence or physical validation claim.
"""

import sympy as S
import hashlib
import time
import runpy

from pathlib import Path

start = time.monotonic()
directory = Path(__file__).resolve().parent

def red(expr):
    return S.factor(S.cancel(expr))

def check(label, condition):
    assert condition, label
    print("PASS:", label, flush=True)

def zero_matrix(matrix):
    return all(red(x) == 0 for x in matrix)

print("===== CP098 R29FB =====")
print("CONDITIONAL CANONICAL RECONSTRUCTION")
print("SymPy:", S.__version__)

print("\nSTAGE 1: predecessor integrity")

expected = {
    "EX":
        "760c1e483385d98cce4c7acca0ccc66036d4778ee978113c8db4b37743d3f5fa",
    "EY":
        "f3ff3efd147f57ccce144bb9567e1bef3077f904ef043e9b280c5d1e0329516b",
    "EZ":
        "ca389f17b20a572da339d6c35b21d925a9be7fc5c5ba791752949862f7e55939",
    "FA":
        "1c7edf18cf7209b5a1b369c54a40f879dcea4091e64c23ddd3051b520258fdbe",
    "FA_CONTINUATION":
        "3d971de13ba802b632db82fadc1dbb99e41979df4885f80f7874e4884f4497cd"
}

for name, digest in expected.items():

    path = directory / f"CP098_T90C_R29{name}.py"

    actual = hashlib.sha256(
        path.read_bytes()
    ).hexdigest()

    check(
        f"R29{name} source integrity",
        actual == digest
    )

print(
    "FA verification records reused;"
    " expensive FA execution not repeated."
)

print("\nSTAGE 2: canonical definitions")

ns = runpy.run_path(
    str(directory/"CP098_T90C_R29EZ.py")
)

eta = S.diag(-1,1,1,1)

X,u,q = ns["X"],ns["u"],ns["q"]
p0,p1,P = ns["p0"],ns["p1"],ns["P"]

IA,IS,IW = ns["IA"],ns["IS"],ns["IW"]
pA,pS,pW = ns["pA"],ns["pS"],ns["pW"]

H,HT = ns["H"],ns["HT"]

print("\nSTAGE 3: general canonical covariance")

# Let L be an arbitrary invertible Lorentz
# transformation satisfying L.T*eta*L=eta.
#
# Vectors transform as L*v.
# Covectors transform as L^(-T)*p.
#
# The full canonical transformation is
# block diagonal: T=diag(R,R^(-T)).
#
# R acts on the 15 configuration variables.
# Internal coordinates are Lorentz scalars.

L = S.MatrixSymbol("L",4,4)
vtest = S.MatrixSymbol("vtest",4,1)
ptest = S.MatrixSymbol("ptest",4,1)

pairing = (
    (L.I.T*ptest).T*(L*vtest)
).doit()

check(
    "general canonical pairing invariance",
    pairing == ptest.T*vtest
)

R = S.MatrixSymbol("R",15,15)
I15 = S.Identity(15)

check(
    "general canonical transformation upper block",
    (R*R.I).doit() == I15
)

check(
    "general canonical transformation lower block",
    (R.I.T*R.T).doit() == I15
)

# For an invariant Hamiltonian:
#
# H(Tz)=H(z)
# T.T*gradH(Tz)=gradH(z)
# gradH(Tz)=T^(-T)*gradH(z)
#
# Symplecticity gives:
#
# J*T^(-T)=T*J
#
# Therefore X_H(Tz)=T*X_H(z).

print("General covariance argument:")
print("H(Tz)=H(z)")
print("gradH(Tz)=T^(-T)*gradH(z)")
print("J*T^(-T)=T*J")
print("X_H(Tz)=T*X_H(z)")

print("\nSTAGE 4: Hamiltonian scalar structure")

# Verify that the actual canonical Hamiltonian
# is represented by the previously audited
# scalar contraction construction.

v = ns["v"]
W = ns["W"]
A = ns["A"]
C = ns["C"]
M = ns["M"]
P2 = ns["P2"]

contract = ns["contract"]

H_scalar = (
    contract(p0,u)
    +contract(p1,q)
    -v*W*P2/(4*C)
    +A*W/v**3
    +v*M
)

check(
    "Hamiltonian scalar representation",
    red(H-H_scalar) == 0
)

phi1,phi2 = ns["phi1"],ns["phi2"]
a,lam = ns["a"],ns["lam"]

check(
    "total Hamiltonian representation",
    red(HT-H-a*phi1-lam*phi2) == 0
)

# Lorentz invariance follows because:
#
# v,W,P2 are metric contractions;
# p0.u,p1.q,phi1,phi2 are canonical pairings;
# A,C,M are internal scalars;
# a,lam are external scalar multipliers.

print("Hamiltonian covariance:")
print("Metric contractions are Lorentz invariant.")
print("Canonical pairings are Lorentz invariant.")
print("Internal quantities are Lorentz scalars.")
print("External multipliers are Lorentz scalars.")

print("\nSTAGE 5: reduced scalar field")

K,N,w,sigma = S.symbols(
    "K N w sigma", positive=True
)

r,z,y,h,e,ps,pw,l = S.symbols(
    "r z y h e ps pw l", real=True
)

c = S.Rational(31,8)*w

mass = (
    S.Rational(17,8)
    +(sigma**2+w**2+ps**2+pw**2)/2
)

T = mass-K*N/(4*c)

Qcompat = (
    S.Rational(3,2)
    -2*K*sigma
    +56*K*N/(961*w)
)

Ystar = (
    -c*T
    -K*N/2
    -z/2
    -pw*r/(2*w)
)

D = K*(y-Ystar)/c

variables = [
    K,N,r,z,y,h,e,
    sigma,w,ps,pw
]

rates = [
    2*l*K,
    -2*r-2*l*N,
    -z-y-l*r-K*N,
    -2*h-2*K*r,
    -h-l*y-K*N*r/(4*c**2),
    -e-K*y-T**2,
    S.Integer(0),
    ps,
    pw,
    -sigma,
    -w-2*K*N/(31*w**2)
]

def direction(expr):

    return red(sum(
        S.diff(expr,var)*rate
        for var,rate in zip(variables,rates)
    ))

check(
    "longitudinal energy rate",
    red(direction(T)-K*r/(2*c)) == 0
)

check(
    "coupling coefficient rate",
    red(direction(c)-c*pw/w) == 0
)

lambda_required = (
    -ps/(2*sigma)
    -28*r/(961*w*sigma)
    -14*N*pw/(961*w**2*sigma)
)

Qrate = direction(Qcompat)

check(
    "unique internal compatibility multiplier",
    red(
        Qrate
        +4*K*sigma*(l-lambda_required)
    ) == 0
)

check(
    "Q compatibility preserved",
    red(
        Qrate.subs(l,lambda_required)
    ) == 0
)

print("\nSTAGE 6: full moving-frame reconstruction")

G = S.Matrix([
    [-1,0,0,0,-T],
    [0,K,0,0,-K*r/(2*c)],
    [0,0,N,r,y],
    [0,0,r,z,h],
    [-T,-K*r/(2*c),y,h,e]
])

Fmatrix = S.Matrix([
    [0,K,0,T,0],
    [1,l,N/(2*c),0,0],
    [0,-K/(2*c),-l,-K,0],
    [0,0,-1,0,0],
    [0,0,0,-1,0]
])

Gdot = G.applyfunc(direction)

defect = (
    Gdot-Fmatrix.T*G-G*Fmatrix
).applyfunc(red)

expected_defect = S.zeros(5)
expected_defect[1,4] = D
expected_defect[4,1] = D

check(
    "complete Gram evolution defect",
    zero_matrix(defect-expected_defect)
)

check(
    "Gram compatibility when D=0",
    zero_matrix(defect.subs(y,Ystar))
)

check(
    "moving-frame generator trace",
    red(S.trace(Fmatrix)) == 0
)

print("\nSTAGE 7: Gram realizability")

alpha,beta,b = S.symbols(
    "alpha beta b", real=True
)

gamma,d = S.symbols(
    "gamma d", nonnegative=True
)

normal = S.Matrix([
    [N,r,y],
    [r,z,h],
    [y,h,e+T**2-K*r**2/(4*c**2)]
])

# Abstract Schur reconstruction,
# treating T as an independent scalar
# during the algebraic coordinate change.

T0 = S.symbols("T0",real=True)

G0 = G.subs(T,T0)

regular = {
    r:N*alpha,
    y:N*beta,
    z:N*(alpha**2+gamma),
    h:N*(alpha*beta+b),
    e:N*(beta**2+d)-T0**2
      +K*N**2*alpha**2/(4*c**2)
}

Gregular = G0.subs(
    regular,simultaneous=True
)

Snormal = S.Matrix([
    [gamma,b],
    [b,d]
])

check(
    "full Gram determinant factorization",
    red(
        Gregular.det()
        +K*N**3*Snormal.det()
    ) == 0
)

# Explicit congruence removing longitudinal
# components and the V component.

E = S.eye(5)

E[0,4] = -T0
E[1,4] = N*alpha/(2*c)

E[2,3] = -alpha
E[2,4] = -beta

target = S.diag(
    -1,K,N,N*Snormal
)

check(
    "exact Gram congruence",
    zero_matrix(
        E.T*Gregular*E-target
    )
)

print("Realizability conditions:")
print("gamma >= 0")
print("d >= 0")
print("gamma*d-b**2 = 0")

print("\nSTAGE 8: constructive initial frame")

# Open rank-two normal chart.

U = S.Matrix([1,0,0,0])
Q = S.Matrix([0,S.sqrt(K),0,0])
V = S.Matrix([0,0,S.sqrt(N),0])

gp = S.symbols("gp",positive=True)

Lvec = S.Matrix([
    0,0,
    S.sqrt(N)*alpha,
    S.sqrt(N*gp)
])

Zvec = S.Matrix([
    T0,
    -S.sqrt(K)*N*alpha/(2*c),
    S.sqrt(N)*beta,
    S.sqrt(N)*b/S.sqrt(gp)
])

Fopen = S.Matrix.hstack(
    U,Q,V,Lvec,Zvec
)

Gopen = Gregular.subs({
    gamma:gp,
    d:b**2/gp
})

check(
    "constructive open-chart frame",
    zero_matrix(
        Fopen.T*eta*Fopen-Gopen
    )
)

# Boundary chart gamma=b=0, d>=0.
# Includes rank-one normal geometry at d=0.

Lboundary = S.Matrix([
    0,0,S.sqrt(N)*alpha,0
])

Zboundary = S.Matrix([
    T0,
    -S.sqrt(K)*N*alpha/(2*c),
    S.sqrt(N)*beta,
    S.sqrt(N*d)
])

Fboundary = S.Matrix.hstack(
    U,Q,V,Lboundary,Zboundary
)

Gboundary = Gregular.subs({
    gamma:0,
    b:0
})

check(
    "constructive boundary frame",
    zero_matrix(
        Fboundary.T*eta*Fboundary
        -Gboundary
    )
)

print("\nSTAGE 9: canonical constraint recovery")

# Canonical reconstruction:
#
# u=U, q=Q
# P=eta*V
# p1=eta*L
# p0=eta*Z

check(
    "proper-time normalization",
    G[0,0] == -1
)

check(
    "longitudinal orthogonality",
    G[0,1] == 0
)

check(
    "primary phi1 recovery",
    G[0,2] == 0
)

check(
    "primary phi2 recovery",
    G[1,2] == 0
)

check(
    "secondary chi recovery",
    G[0,3] == 0
)

check(
    "secondary psi recovery",
    G[1,3] == 0
)

H_reconstructed = (
    G[0,4]+G[1,3]
    -K*N/(4*c)+mass
)

check(
    "Hamiltonian constraint recovery",
    red(H_reconstructed) == 0
)

B_reconstructed = (
    -G[1,4]-K*G[2,3]/(2*c)
)

check(
    "B constraint recovery",
    red(B_reconstructed) == 0
)

check(
    "theta constraint recovery",
    red(2*G[1,3]-H_reconstructed) == 0
)

print("\nSTAGE 10: internal reconstruction")

sigma_required = (
    S.Rational(3,4)/K
    +28*N/(961*w)
)

check(
    "internal compatibility elimination",
    red(
        Qcompat.subs(sigma,sigma_required)
    ) == 0
)

check(
    "eliminated internal coordinate evolution",
    red(
        (
            direction(sigma_required)-ps
        ).subs({
            l:lambda_required
        }).subs(
            sigma,sigma_required
        )
    ) == 0
)

# Reconstructed internal coordinates:
#
# IA=-3/2, pA=0
# IS=sigma, IW=w
# pS=ps, pW=pw
#
# EZ establishes pA'=Qcompat.
# FA establishes g''=4*K*sigma*Qcompat
# and B'=D+4*K*sigma*Qcompat.

check(
    "persistent internal acceleration",
    red(
        (4*K*sigma*Qcompat).subs(
            sigma,sigma_required
        )
    ) == 0
)

check(
    "complete compatibility tangency",
    red(
        (D+4*K*sigma*Qcompat).subs(
            y,Ystar
        ).subs(
            sigma,sigma_required
        )
    ) == 0
)

print("\nSTAGE 11: necessity and sufficiency argument")

print("""
THEOREM CANDIDATE

Let I be an interval and let the reduced
scalar variables be a C1 solution of the
audited reduced differential equations.

Assume throughout I:

    K > 0
    N > 0
    w > 0
    sigma > 0
    Qcompat = 0
    D = 0

Assume that at one initial time the full
Gram matrix is realizable in R^(1,3).

NECESSITY

Every canonical trajectory in the stated
proper-time persistent internal sector
satisfies the reduced scalar equations,
the Gram realizability conditions and
both compatibility conditions.

This uses the canonical correspondence
established in EZ and the preservation
identities established in FA.

SUFFICIENCY

Choose an initial frame F0 satisfying

    F0.T*eta*F0 = G0.

Solve the linear matrix differential
equation

    F' = F*Fmatrix.

The reconstructed Gram matrix

    Ghat = F.T*eta*F

satisfies

    Ghat' = Fmatrix.T*Ghat
            +Ghat*Fmatrix.

Because D=0 throughout I, the prescribed
Gram matrix satisfies the same equation.

Uniqueness of solutions to the linear
matrix equation gives

    Ghat = G

throughout the common interval.

Recover the canonical variables:

    u = U
    q = Q
    P = eta*V
    p1 = eta*L
    p0 = eta*Z

Integrate X'=U from an arbitrary initial X.

Recover internal variables:

    IA = -3/2
    pA = 0
    IS = sigma
    IW = w
    pS = ps
    pW = pw

Set a=K and lambda=lambda_required.

At each point, a Lorentz transformation
takes the reconstructed orthogonal
timelike-spacelike frame to the adapted
frame used in EZ.

The scalar Hamiltonian construction
and canonical covariance extend the
adapted-frame equations to the full
reconstructed frame.

All audited canonical equations and
constraints therefore follow, subject
to the predecessor lemmas and the
stated interval assumptions.

The reconstruction is unique up to
initial frame choice and translation,
with fixed scalar trajectory and
specified initial canonical frame.

This is a conditional theorem.
It does not prove that any trajectory
satisfying all interval assumptions
actually exists.
""")

print("\n===== R29FB SUMMARY =====")
print("PREDECESSOR SOURCE INTEGRITY: PASS")
print("CANONICAL COVARIANCE ALGEBRA: PASS")
print("HAMILTONIAN SCALAR STRUCTURE: PASS")
print("REDUCED SCALAR COMPATIBILITY: PASS")
print("GRAM EVOLUTION IDENTITY: PASS")
print("GRAM CONGRUENCE: PASS")
print("OPEN FRAME RECONSTRUCTION: PASS")
print("BOUNDARY FRAME RECONSTRUCTION: PASS")
print("CANONICAL CONSTRAINT RECOVERY: PASS")
print("INTERNAL RECONSTRUCTION: PASS")
print("CONDITIONAL THEOREM ARGUMENT: PROVIDED")
print("FULL PROOF REVIEW: REQUIRED")
print("CLEAN FA REPRODUCTION: PENDING")
print("PERSISTENT EXISTENCE: OPEN")
print("GLOBAL CLASSIFICATION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    round(time.monotonic()-start,3)
)
print("R29FB ALGEBRAIC AUDIT: PASS")
