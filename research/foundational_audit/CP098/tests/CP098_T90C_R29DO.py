"""
CP098 R29DO
Constraint-rank stratification.

Five-constraint Poisson matrix.
Persistent-sector Jacobi reductions.
Exact rank certificates.
Independent canonical bracket regression.

Instantaneous rank is not identified with
physical gauge freedom at a singular stratum.
"""

import sympy as S

from pathlib import Path
from functools import lru_cache
from itertools import combinations
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DO =====")
print("CONSTRAINT-RANK STRATIFICATION")
print("SymPy:", S.__version__)


def reduce(expr):
    return S.factor(S.cancel(expr))


def check(label,residual):

    value = reduce(residual)

    if value != 0:
        raise AssertionError(
            f"{label}: {value}"
        )

    print("PASS:",label,flush=True)


def check_matrix(label,matrix):

    for i,value in enumerate(matrix):

        residual = reduce(value)

        if residual != 0:
            raise AssertionError(
                f"{label}, index {i}: {residual}"
            )

    print("PASS:",label,flush=True)


# ---------------------------------------------------
# STAGE 1: five-constraint Poisson matrix
# ---------------------------------------------------

print("\nSTAGE 1: Poisson matrix reconstruction")

g,B = S.symbols("g B",real=True)

Delta = S.Matrix([
    [0,0,0,0,0],
    [0,0,0,-g,0],
    [0,0,0,2*g,0],
    [0,g,-2*g,0,B],
    [0,0,0,-B,0]
])

check_matrix(
    "antisymmetry",
    Delta+Delta.T
)

e = S.Matrix([0,0,0,1,0])
k = S.Matrix([0,g,-2*g,0,B])

check_matrix(
    "rank-two exterior decomposition",
    Delta-(e*k.T-k*e.T)
)

print("CONSTRAINT ORDER:")
print("phi1, phi2, chi, psi, H")

print("WEAK POISSON MATRIX:")
print(Delta)


# ---------------------------------------------------
# STAGE 2: exact rank certificates
# ---------------------------------------------------

print("\nSTAGE 2: exact rank certificates")

indices = range(5)

count = 0

for rows in combinations(indices,3):

    for cols in combinations(indices,3):

        minor = Delta.extract(rows,cols).det()

        assert reduce(minor) == 0

        count += 1

print("ALL THIRD-ORDER MINORS VANISH:",count)

check(
    "regular g minor",
    Delta.extract([1,3],[1,3]).det()-g**2
)

check(
    "nonzero B minor",
    Delta.extract([3,4],[3,4]).det()-B**2
)

check_matrix(
    "zero-rank stratum",
    Delta.subs({g:0,B:0})
)

print("RANK 2: (g,B)!=(0,0)")
print("RANK 0: g=B=0")
print("OTHER RANKS: EXCLUDED")


# ---------------------------------------------------
# STAGE 3: kernel certificates
# ---------------------------------------------------

print("\nSTAGE 3: kernel certificates")

n1 = S.Matrix([1,0,0,0,0])
n2 = S.Matrix([0,2,1,0,0])
n3 = S.Matrix([0,-B,0,0,g])

N = S.Matrix.hstack(n1,n2,n3)

check_matrix(
    "regular kernel basis",
    Delta*N
)

check(
    "regular kernel independence minor",
    N.extract([0,2,4],[0,1,2]).det()-g
)

print("REGULAR NULLITY: 3")

# Algebraic stratum g=0, B!=0.
# This stratum fails primary consistency.

NB = S.eye(5)[:,0:3]

check_matrix(
    "g=0 nonzero-B kernel",
    Delta.subs(g,0)*NB
)

assert NB.rank() == 3

print("g=0, B!=0: ALGEBRAIC RANK 2")
print("g=0, B!=0: DYNAMICALLY INCONSISTENT")

# At g=B=0 the entire ambient coefficient
# space is the instantaneous kernel.

assert Delta.subs({g:0,B:0}).rank() == 0

print("DEGENERATE INSTANTANEOUS NULLITY: 5")
print("ADDITIONAL GAUGE FREEDOM: NOT INFERRED")


# ---------------------------------------------------
# STAGE 4: canonical source reconstruction
# ---------------------------------------------------

print("\nSTAGE 4: canonical source reconstruction")

folder = Path(__file__).parent

source = folder/"CP098_T90C_R29DI.py"

text = source.read_text()

marker = (
    'print("\\nSTAGE 2: exact local '
    'gradients and Hessians")'
)

assert text.count(marker) == 1

env = {
    "__file__":str(source),
    "__name__":"__main__"
}

exec(
    compile(
        text.split(marker)[0],
        str(source),
        "exec"
    ),
    env
)

z = env["z"]
Omega = env["Omega"]

u,q = env["u"],env["q"]

gc = env["g"]
Hc = env["H"]
Bc = env["B"]

P1 = env["phi1"]
P2 = env["phi2"]

chic = env["chi"]
psic = env["psi"]

vc = env["v"]

IAc = env["IA"]
ISc = env["IS"]

at = env["at"]

eta = S.diag(-1,1,1,1)

d = (u.T*eta*q)[0]


@lru_cache(None)
def gradient(expr):

    return S.Matrix([
        S.diff(expr,var)
        if expr.has(var)
        else S.Integer(0)
        for var in z
    ])


def pb(f,h):

    return (
        gradient(f).T
        *Omega
        *gradient(h)
    )[0]


def pb_at(f,h):

    gf = gradient(f).applyfunc(at)
    gh = gradient(h).applyfunc(at)

    return reduce(
        (gf.T*Omega*gh)[0]
    )


# ---------------------------------------------------
# STAGE 5: strong factorization
# ---------------------------------------------------

print("\nSTAGE 5: strong bracket factorization")

print("Computing {g,psi}",flush=True)

gpsi = pb(gc,psic)

check(
    "strong g-psi factorization",
    gpsi-5*d*gc/vc**2
)

print("STRONG IDENTITY:")
print("{g,psi}=5*d*g/v**2")

check(
    "strong g-chi identity",
    pb(gc,chic)+3*gc
)

check(
    "strong g-phi1 identity",
    pb(gc,P1)
)

check(
    "strong g-phi2 identity",
    pb(gc,P2)-2*gc
)

check(
    "strong H-phi1 identity",
    pb(Hc,P1)-chic+P2
)

check(
    "strong H-phi2 identity",
    pb(Hc,P2)-psic
)

# Apply Jacobi using the verified strong
# identities rather than expanding the
# full nested canonical expressions.

V1_reduced = -3*gc-2*gc

check(
    "strong Jacobi V1",
    V1_reduced+5*gc
)

V = S.Symbol("V",real=True)

V2_reduced = 2*V+5*d*gc/vc**2

print("STRONG JACOBI IDENTITIES:")
print("{V,phi1}=-5*g")
print("{V,phi2}=2*V+5*d*g/v**2")


# ---------------------------------------------------
# STAGE 6: both degeneracy branches
# ---------------------------------------------------

print("\nSTAGE 6: degeneracy branch restrictions")

for label,conditions in [
    (
        "fixed IA",
        {IAc:-S.Rational(3,2),V:0}
    ),
    (
        "fixed IS",
        {ISc:0,V:0}
    )
]:

    check(
        label+" V1 vanishes",
        V1_reduced.subs(conditions)
    )

    check(
        label+" V2 vanishes",
        V2_reduced.subs(conditions)
    )

print("ON g=V=0:")
print("V1=V2=0")

print("PERSISTENT FIRST-ROW CONDITION:")
print("{V,H}=0")


# ---------------------------------------------------
# STAGE 7: additional Jacobi reduction for D1
# ---------------------------------------------------

print("\nSTAGE 7: D1 Jacobi reduction")

# D={B,H}, V={g,H}
#
# Earlier strong identities:
#
# {B,phi1}=theta-psi-3*g
# {B,phi2}=B+V
# {theta,H}=2*B
# {psi,H}=B
#
# F=chi+2*phi2
# {F,psi}=-psi
# {F,H}=-H
#
# Therefore {B,F}=2*B.
# Consequently {B,chi}=-2*V.
#
# Jacobi then gives:
# {D,phi1}=-6*V.

aB,aV = S.symbols("B V",real=True)

Bchi = 2*aB-2*(aB+aV)

check(
    "Jacobi B-chi reduction",
    Bchi+2*aV
)

D1 = (
    2*aB-aB-3*aV
    +Bchi-(aB+aV)
)

check(
    "Jacobi D1 reduction",
    D1+6*aV
)

check(
    "persistent D1 restriction",
    D1.subs(aV,0)
)

print("INHERITED STRONG IDENTITY:")
print("{D,phi1}=-6*V")

print("ON V=0: D1=0")

# This identity is derived from prior
# strong brackets, not independently
# recomputed globally in this checkpoint.


# ---------------------------------------------------
# STAGE 8: persistent multiplier rank
# ---------------------------------------------------

print("\nSTAGE 8: persistent multiplier rank")

VH,DH,D2 = S.symbols(
    "VH DH D2",real=True
)

a,l = S.symbols("a l",real=True)

M = S.Matrix([
    [0,0],
    [0,D2]
])

rhs = -S.Matrix([VH,DH])

check(
    "persistent determinant vanishes",
    M.det()
)

check_matrix(
    "persistent multiplier equations",
    M*S.Matrix([a,l])-rhs
    -S.Matrix([VH,DH+D2*l])
)

print("REDUCED PERSISTENT MATRIX:")
print(M)

print("PERSISTENT COMPATIBILITY:")
print("VH=0")
print("DH+D2*l=0")

check_matrix(
    "conditional secondary multiplier",
    (
        M*S.Matrix([a,-DH/D2])-rhs
    ).subs(VH,0)
)

assert M.subs(D2,1).rank() == 1
assert M.subs(D2,0).rank() == 0

print("MAXIMUM PERSISTENT TANGENCY RANK: 1")

print("IF VH!=0: INCONSISTENT")
print("IF VH=0 AND D2!=0: l=-DH/D2")
print("IF VH=0 AND D2=0: REQUIRE DH=0")

print("PRIMARY MULTIPLIER a:")
print("UNDETERMINED AT THIS TANGENCY ORDER")


# ---------------------------------------------------
# STAGE 9: higher-order contact consequence
# ---------------------------------------------------

print("\nSTAGE 9: higher-order contact consequence")

l0,a0 = S.symbols("l0 a0",real=True)

# R29DM:
# 2*V2*l0**2
# +(D2+2*VH+2*a0*V1)*l0
# +DH+a0*D1=0
#
# On g=V=0:
# V1=V2=D1=0.

V1,V2,D1s = S.symbols(
    "V1 V2 D1",real=True
)

poly = (
    2*V2*l0**2
    +(D2+2*VH+2*a0*V1)*l0
    +DH+a0*D1s
)

reduced = poly.subs({
    V1:0,V2:0,D1s:0
})

check(
    "higher-order polynomial becomes linear",
    reduced-((D2+2*VH)*l0+DH)
)

print("REDUCED CONTACT COMPATIBILITY:")
print(reduced)

check(
    "persistent limit of contact condition",
    reduced.subs(VH,0)-(D2*l0+DH)
)

print("PERSISTENT LIMIT: CONSISTENT WITH STAGE 8")


# ---------------------------------------------------
# STAGE 10: exact crossing rank regression
# ---------------------------------------------------

print("\nSTAGE 10: exact crossing rank regression")

check(
    "crossing g",
    at(gc)
)

check(
    "crossing B",
    at(Bc)
)

Vw = pb_at(gc,Hc)

check(
    "crossing V",
    Vw-1
)

check(
    "crossing g-psi",
    at(gpsi)
)

constraints = [
    P1,P2,chic,psic,Hc
]

actual = S.Matrix(
    5,5,
    lambda i,j:
        pb_at(constraints[i],constraints[j])
)

check_matrix(
    "actual canonical crossing Poisson matrix",
    actual
)

assert actual.rank() == 0

jacobian = S.Matrix(
    constraints
).jacobian(z).applyfunc(at)

assert jacobian.rank() == 5

print("CROSSING POISSON RANK:",actual.rank())
print("CROSSING CONSTRAINT JACOBIAN RANK:",5)
print("CROSSING RATE:",Vw)

print(
    "POISSON RANK LOSS DOES NOT IMPLY "
    "LOSS OF CONSTRAINT INDEPENDENCE"
)


print("\n===== R29DO SUMMARY =====")
print("POISSON MATRIX DECOMPOSITION: PASS")
print("ALL THIRD-ORDER MINORS: PASS")
print("RANK STRATIFICATION: PASS")
print("REGULAR KERNEL CERTIFICATES: PASS")
print("STRONG G-PSI FACTORIZATION: PASS")
print("STRONG V JACOBI REDUCTIONS: PASS")
print("BOTH DEGENERACY BRANCHES: PASS")
print("D1 JACOBI REDUCTION: PASS")
print("PERSISTENT TANGENCY RANK BOUND: PASS")
print("HIGHER-ORDER LINEAR COMPATIBILITY: PASS")
print("EXACT CROSSING RANK REGRESSION: PASS")
print("PERSISTENT SECTOR NONEMPTINESS: OPEN")
print("SINGULAR PHYSICAL GAUGE COUNT: OPEN")
print("GLOBAL DYNAMICS: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

