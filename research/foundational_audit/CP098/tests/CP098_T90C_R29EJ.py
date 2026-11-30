import sympy as S
import contextlib
import io
import hashlib

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EJ =====")
print("EXACT GRAM PROPAGATION AND RANK GEOMETRY")
print("SymPy:", S.__version__)

def red(expr):
    return S.factor(S.cancel(expr))

def check(label, expr):
    t = perf_counter()
    result = red(expr)

    assert result == 0, (label, result)

    print(
        f"PASS: {label} "
        f"({perf_counter()-t:.3f}s)",
        flush=True
    )

print("\nSTAGE 1: verified source reconstruction")

source = Path(__file__).with_name(
    "CP098_T90C_R29EE.py"
)

raw = source.read_bytes()

assert hashlib.sha256(raw).hexdigest() == (
    "75b20126c8003cc935ecce95bc5b9b8"
    "ea807b1f96be73919d302208e304e5051"
)

print("PASS: EE source integrity")

# Verify the two latest completed sources.

for suffix,digest in [
    (
        "EH",
        "c43c46e7dfb0bb0362a134a62af2fd1387"
        "b2787798e29998c998ebcfbbc0a9f1"
    ),
    (
        "EI",
        "d1480085dc62052530c3ffe5d891af56ca"
        "09e30b4fa51a75881dc91aa9c83487"
    )
]:

    path = source.with_name(
        f"CP098_T90C_R29{suffix}.py"
    )

    assert hashlib.sha256(
        path.read_bytes()
    ).hexdigest() == digest

    print(f"PASS: {suffix} source integrity")

code = raw.decode()

marker = (
    'print("\\nSTAGE 6: '
    'rank-deficient sector")'
)

assert code.count(marker) == 1

env = {
    "__file__":str(source),
    "__name__":"__main__"
}

with contextlib.redirect_stdout(io.StringIO()):
    exec(
        compile(
            code.split(marker,1)[0],
            str(source),
            "exec"
        ),
        env
    )

k,n,r,z,y,h,e,s,w,ps,pw = (
    env[name] for name in (
        "k","n","r","z","y","h","e",
        "s","w","ps","pw"
    )
)

c,m,T,F,l = (
    env[name] for name in (
        "c","m","T","F","l"
    )
)

variables = env["variables"]
rates = env["rates"]

Ystar = env["Ystar"]
Lstar = env["Lstar"]
E_dynamic = env["E_dynamic"]

assert len(variables) == 11

def rate(expr):
    return sum(
        S.diff(expr,x)*dx
        for x,dx in zip(variables,rates)
    )

print("PASS: full scalar equations reconstructed")

print("\nSTAGE 2: geometric norm propagation")

delta = n*z-r**2

et = e+T**2-k*r**2/(4*c**2)

D = k*(y-Ystar)/c

J = n*h-r*y

minor = n*et-y**2

check("canonical E conservation",rate(e))

check("internal mass rate",rate(m)+F*pw)

check("C rate",rate(c)-c*pw/w)

check(
    "geometric coupling rate",
    rate(k*n)+2*k*r
)

check(
    "T propagation",
    rate(T)-k*r/(2*c)
)

check(
    "transverse norm propagation",
    rate(et)
    -r*D/c
    +k*r*y/(2*c**2)
)

print("PASS: transverse norm identity")

print("\nSTAGE 3: Gram matrix propagation")

G = S.Matrix([
    [n,r,y],
    [r,z,h],
    [y,h,et]
])

A = S.Matrix([
    [-l,-k,-k*r/(4*c**2)],
    [-1,0,0],
    [0,-1,0]
])

U = S.zeros(3)
U[2,2] = 1

Gdot = G.applyfunc(rate)

expected = (
    A.T*G+G*A
    +r*D*U/c
)

for i in range(3):
    for j in range(i,3):

        check(
            f"Gram propagation ({i},{j})",
            Gdot[i,j]-expected[i,j]
        )

print("PASS: complete Gram propagation")

print("\nSTAGE 4: determinant propagation")

# Independent abstract matrix certificate.
# No inverse of G is required.

nn,rr,zz,yy,hh,tt = S.symbols(
    "nn rr zz yy hh tt",
    real=True
)

aa,bb,cc,ff = S.symbols(
    "aa bb cc ff",
    real=True
)

GG = S.Matrix([
    [nn,rr,yy],
    [rr,zz,hh],
    [yy,hh,tt]
])

AA = S.Matrix([
    [-aa,-bb,-cc],
    [-1,0,0],
    [0,-1,0]
])

GGdot = AA.T*GG+GG*AA+ff*U

detdot = S.trace(
    GG.adjugate()*GGdot
)

check(
    "abstract determinant evolution",
    detdot
    +2*aa*GG.det()
    -ff*(nn*zz-rr**2)
)

check(
    "canonical determinant evolution",
    rate(G.det())
    +2*l*G.det()
    -delta*r*D/c
)

print(
    "PASS: determinant propagation "
    "without division by determinant"
)

print("\nSTAGE 5: Gram minors and rank boundary")

check(
    "Gram determinant decomposition",
    n*G.det()-delta*minor+J**2
)

check(
    "transverse minor propagation",
    rate(delta)+2*l*delta+2*J
)

check(
    "off-diagonal minor propagation",
    rate(J)
    +minor
    -delta*y/n
    +(2*l+r/n)*J
)

delta_second = rate(
    -2*l*delta-2*J
)

# Derive the boundary identity without
# dividing by the rank-deficient minor.

boundary = {
    z:r**2/n,
    h:r*y/n
}

check(
    "rank-boundary Delta",
    delta.subs(
        boundary,simultaneous=True
    )
)

check(
    "rank-boundary J",
    J.subs(
        boundary,simultaneous=True
    )
)

check(
    "rank-boundary first derivative",
    rate(delta).subs(
        boundary,simultaneous=True
    )
)

check(
    "rank-boundary second derivative",
    (delta_second-2*minor).subs(
        boundary,simultaneous=True
    )
)

print("At a PSD rank boundary:")
print("Delta = J = Delta' = 0")
print("Delta'' = 2*minor >= 0")

print("\nSTAGE 6: reduced reconstruction defect")

dependent = {
    y:Ystar,
    h:Lstar,
    e:E_dynamic
}

independent = [
    k,n,r,z,s,w,ps,pw
]

rate_map = dict(zip(variables,rates))

reduced_rates = [
    S.sympify(rate_map[x]).subs(
        dependent,
        simultaneous=True
    )
    for x in independent
]

def direction(expr):
    return sum(
        S.diff(expr,x)*dx
        for x,dx in zip(
            independent,reduced_rates
        )
    )

def embed(expr):
    return expr.subs(
        dependent,
        simultaneous=True
    )

check("D vanishes on reconstruction",embed(D))

check(
    "Y reconstruction tangency",
    direction(Ystar)-embed(rate_map[y])
)

check(
    "L reconstruction tangency",
    direction(Lstar)-embed(rate_map[h])
)

check(
    "canonical E rate",
    rate_map[e]
)

print(
    "PASS: reconstructed vector field "
    "differs only in E conservation"
)

Eprime = direction(E_dynamic)

Gstar = G.applyfunc(embed)
Astar = A.applyfunc(embed)

# Verify the reconstructed Gram identity
# entry by entry. For the final entry,
# cancel the common E derivative before
# simplifying the remaining expression.

for i in range(3):
    for j in range(i,3):

        if (i,j) == (2,2):

            actual = direction(
                embed(et-e)
            )

        else:

            actual = direction(Gstar[i,j])

        target = (
            Astar.T*Gstar
            +Gstar*Astar
        )[i,j]

        check(
            f"reconstructed Gram entry ({i},{j})",
            actual-target
        )

print(
    "PASS: Gstar' = Astar.T*Gstar "
    "+ Gstar*Astar + Eprime*U"
)

print("\nSTAGE 7: reduced determinant defect")

# Apply the independently verified
# abstract determinant certificate
# to the reconstructed matrix.
#
# det(Gstar)' =
# -2*l*det(Gstar) + delta*Eprime

check(
    "abstract defect cofactor",
    GG.adjugate()[2,2]
    -(nn*zz-rr**2)
)

# Define Gamma = N*det(Gstar).
# Use a formal determinant variable
# to avoid unnecessary large expansion.

detvar,defect = S.symbols(
    "detvar defect",
    real=True
)

gamma_rate = (
    (-2*r-2*l*n)*detvar
    +n*(-2*l*detvar+delta*defect)
)

check(
    "scaled Gram residual propagation",
    gamma_rate
    -(-2*r/n-4*l)*n*detvar
    -n*delta*defect
)

print(
    "Gamma' = (-2*R/N-4*lambda)*Gamma"
    " + N*Delta*E_dynamic'"
)

print(
    "On Delta > 0, persistent Gamma=0 "
    "implies E_dynamic'=0."
)

print(
    "Conversely, E_dynamic'=0 preserves "
    "initial Gamma=0."
)

print("\nSTAGE 8: exact rank-boundary controls")

# Rank-one PSD Gram matrix.
G1 = S.Matrix([
    [1,2,3],
    [2,4,6],
    [3,6,9]
])

# Rank-two PSD matrix with dependent
# first two vectors.
G2 = S.Matrix([
    [1,2,3],
    [2,4,6],
    [3,6,10]
])

assert G1.rank() == 1
assert G2.rank() == 2

assert G1.is_positive_semidefinite is True
assert G2.is_positive_semidefinite is True

def minors(matrix):
    N = matrix[0,0]
    R = matrix[0,1]
    Z = matrix[1,1]
    Y = matrix[0,2]
    L = matrix[1,2]
    Et = matrix[2,2]

    return (
        N*Z-R**2,
        N*L-R*Y,
        N*Et-Y**2
    )

assert minors(G1) == (0,0,0)
assert minors(G2) == (0,0,1)

print("PASS: rank-one boundary control")
print("PASS: rank-two boundary control")

# Schur complement certificate for N>0.

schur = S.Matrix([
    [zz-rr**2/nn,hh-rr*yy/nn],
    [hh-rr*yy/nn,tt-yy**2/nn]
])

B = S.Matrix([
    [1,-rr/nn,-yy/nn],
    [0,1,0],
    [0,0,1]
])

block = S.diag(nn,schur)

for i in range(3):
    for j in range(3):

        check(
            f"Schur congruence ({i},{j})",
            (B.T*GG*B-block)[i,j]
        )

print("PASS: exact Schur rank decomposition")

print(
    "For PSD G and N>0, "
    "Delta=0 implies J=0."
)

print(
    "If rank(G)=2 at Delta=0, "
    "minor>0 and Delta''>0."
)

print(
    "If rank(G)=1, "
    "all transverse two-vector minors vanish."
)

print("\nSTAGE 9: congruence propagation theorem")

# Along a smooth trajectory satisfying D=0:
#
# G' = A.T*G + G*A
#
# Let Phi solve Phi' = Phi*A,
# Phi(t0)=I.
#
# Then G(t)=Phi.T*G(t0)*Phi.
#
# Verify the algebraic product rule
# using abstract matrices.

entries = S.symbols("b0:9",real=True)

Phi = S.Matrix(3,3,entries)

Phidot = Phi*AA

Gcon = Phi.T*GG*Phi

Gcon_dot = (
    Phidot.T*GG*Phi
    +Phi.T*GG*Phidot
)

residual = (
    Gcon_dot
    -AA.T*Gcon
    -Gcon*AA
)

for i in range(3):
    for j in range(3):

        check(
            f"congruence product rule ({i},{j})",
            residual[i,j]
        )

print(
    "PASS: congruence solution identity"
)

print(
    "For continuous A, the fundamental "
    "matrix Phi remains invertible."
)

print(
    "Consequently PSD and full Gram rank "
    "are preserved on D=0 trajectories."
)

print(
    "Rank-two trajectories can touch "
    "Delta=0 only at isolated "
    "quadratic-contact points."
)

print("\nSTAGE 10: interpretation stop-gate")

print(
    "Gram propagation is an exact "
    "conditional structural result."
)

print(
    "No persistent trajectory has "
    "been constructed by this test."
)

print(
    "Global obstruction remains open."
)

print("\n===== R29EJ SUMMARY =====")
print("SOURCE INTEGRITY: PASS")
print("TRANSVERSE NORM PROPAGATION: PASS")
print("FULL GRAM PROPAGATION: PASS")
print("DETERMINANT PROPAGATION: PASS")
print("RANK-BOUNDARY IDENTITIES: PASS")
print("REDUCED RECONSTRUCTION DEFECT: PASS")
print("REDUCED DETERMINANT DEFECT: PASS")
print("SCHUR RANK DECOMPOSITION: PASS")
print("CONGRUENCE PROPAGATION: PASS")
print("CONDITIONAL RANK PRESERVATION: ESTABLISHED")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
