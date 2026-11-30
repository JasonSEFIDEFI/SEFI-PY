"""
CP098 R29DN
Persistent degenerate-sector compatibility.

Necessary invariant-sector conditions.
Exact multiplier rank classification.
Jacobi reductions of canonical tangency brackets.

No assumption that the persistent sector is nonempty.
No division by g or V.
"""

import sympy as S
from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DN =====")
print("PERSISTENT DEGENERATE SECTORS")
print("SymPy:", S.__version__)


def check(label, residual):

    value = S.factor(S.cancel(residual))

    if value != 0:
        raise AssertionError(
            f"{label}: {value}"
        )

    print("PASS:", label, flush=True)


def check_matrix(label, matrix):

    for i,value in enumerate(matrix):

        if S.factor(S.cancel(value)) != 0:
            raise AssertionError(
                f"{label}, index {i}: {value}"
            )

    print("PASS:", label, flush=True)


# ---------------------------------------------------
# STAGE 1: necessary persistent-sector conditions
# ---------------------------------------------------

print("\nSTAGE 1: persistent-sector conditions")

g,B,V,D,a,l = S.symbols(
    "g B V D a l", real=True
)

p1,p2,chi,psi,H,theta = S.symbols(
    "phi1 phi2 chi psi H theta",
    real=True
)

gdot = V+2*l*g

Bdot = (
    D+a*(theta-psi-3*g)
    +l*(B+V)
)

psidot = (
    B+a*(chi-p2)+l*(psi+g)
)

base = {
    p1:0,p2:0,chi:0,
    psi:0,H:0,theta:0,g:0
}

check(
    "persistent g requires V=0",
    gdot.subs(base)-V
)

check(
    "persistent psi requires B=0",
    psidot.subs(base)-B
)

check(
    "persistent B requires D=0",
    Bdot.subs({
        **base,B:0,V:0
    })-D
)

print("NECESSARY PERSISTENT CONDITIONS:")
print("phi1 = phi2 = chi = psi = H = 0")
print("g = B = V = D = 0")


# ---------------------------------------------------
# STAGE 2: multiplier tangency system
# ---------------------------------------------------

print("\nSTAGE 2: multiplier tangency system")

VH,V1,V2,DH,D1,D2 = S.symbols(
    "VH V1 V2 DH D1 D2",
    real=True
)

M = S.Matrix([
    [V1,V2],
    [D1,D2]
])

rhs = -S.Matrix([VH,DH])

multipliers = S.Matrix([a,l])

rates = S.Matrix([
    VH+a*V1+l*V2,
    DH+a*D1+l*D2
])

check_matrix(
    "persistent tangency representation",
    rates-(M*multipliers-rhs)
)

det = S.factor(M.det())

check(
    "tangency determinant",
    det-(V1*D2-V2*D1)
)

numerator = M.adjugate()*rhs

check_matrix(
    "adjugate multiplier certificate",
    M*numerator-det*rhs
)

print("TANGENCY MATRIX:")
print(M)

print("TANGENCY DETERMINANT:",det)

print("UNIQUE MULTIPLIER NUMERATORS:")
print(numerator)


# ---------------------------------------------------
# STAGE 3: complete rank classification
# ---------------------------------------------------

print("\nSTAGE 3: rank classification")


def classify(matrix,target):

    rank = matrix.rank()

    augmented_rank = (
        matrix.row_join(target).rank()
    )

    if augmented_rank > rank:

        return (
            "INCONSISTENT",
            rank,augmented_rank,None
        )

    solution = S.linsolve(
        (matrix,target),(a,l)
    )

    label = {
        2:"UNIQUE",
        1:"ONE_FREE_MULTIPLIER",
        0:"TWO_FREE_MULTIPLIERS"
    }[rank]

    return (
        label,rank,
        augmented_rank,solution
    )


cases = [
    (
        [[1,2],[3,4]],
        [5,6],
        "UNIQUE"
    ),
    (
        [[1,2],[2,4]],
        [3,6],
        "ONE_FREE_MULTIPLIER"
    ),
    (
        [[1,2],[2,4]],
        [3,7],
        "INCONSISTENT"
    ),
    (
        [[0,0],[0,0]],
        [0,0],
        "TWO_FREE_MULTIPLIERS"
    ),
    (
        [[0,0],[0,0]],
        [1,0],
        "INCONSISTENT"
    )
]

for entries,target,expected in cases:

    matrix = S.Matrix(entries)
    target = S.Matrix(target)

    label,rank,augmented,solution = (
        classify(matrix,target)
    )

    assert label == expected

    if solution is not None:

        for candidate in solution:

            check_matrix(
                "exact solution "+label,
                matrix*S.Matrix(candidate)
                -target
            )

    print(
        "PASS:",label,
        "rank =",rank,
        "augmented rank =",augmented
    )

print("ALL RANK CLASSES VERIFIED")


# ---------------------------------------------------
# STAGE 4: persistent internal branches
# ---------------------------------------------------

print("\nSTAGE 4: internal branch conditions")

IA,IS,IW,pA,pS,pW = S.symbols(
    "IA IS IW pA pS pW",real=True
)

v = S.Symbol("v",positive=True)
W = S.Symbol("W",positive=True)

A = (3+2*IA)*IS

Adot = v*(
    2*IS*pA+(3+2*IA)*pS
)

g_internal = 2*A*W/v**3

check(
    "degeneracy factorization",
    g_internal
    -2*(3+2*IA)*IS*W/v**3
)

check(
    "fixed IA branch derivative",
    Adot.subs(IA,-S.Rational(3,2))
    -2*v*IS*pA
)

check(
    "fixed IS branch derivative",
    Adot.subs(IS,0)
    -v*(3+2*IA)*pS
)

check(
    "intersection derivative",
    Adot.subs({
        IA:-S.Rational(3,2),
        IS:0
    })
)

print("BRANCH A: IA=-3/2, IS!=0")
print("PERSISTENCE REQUIRES pA=0")

print("BRANCH S: IS=0, IA!=-3/2")
print("PERSISTENCE REQUIRES pS=0")

print("INTERSECTION: IA=-3/2, IS=0")
print("FIRST DERIVATIVE ALONE INSUFFICIENT")


# ---------------------------------------------------
# STAGE 5: canonical source reconstruction
# ---------------------------------------------------

print("\nSTAGE 5: canonical source reconstruction")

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

Hc = env["H"]
Bc = env["B"]
gc = env["g"]

P1 = env["phi1"]
P2 = env["phi2"]

chic = env["chi"]
psic = env["psi"]
thetac = env["theta"]

at = env["at"]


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

    return S.factor(
        (gf.T*Omega*gh)[0]
    )


def reduce(expr):

    return S.factor(
        S.cancel(expr)
    )


# ---------------------------------------------------
# STAGE 6: Jacobi bracket reductions
# ---------------------------------------------------

print("\nSTAGE 6: Jacobi bracket reductions")

# Strong identities established in earlier checkpoints:
#
# {g,phi1}=0
# {g,phi2}=2*g
# {phi1,H}=phi2-chi
# {phi2,H}=-psi
#
# Jacobi:
# {{f,h},k}={{f,k},h}+{f,{h,k}}

print("Checking {g,phi1}",flush=True)

check(
    "strong g-phi1 identity",
    pb(gc,P1)
)

print("Checking {g,phi2}",flush=True)

check(
    "strong g-phi2 identity",
    pb(gc,P2)-2*gc
)

print("Checking {g,chi}",flush=True)

gchi = reduce(pb(gc,chic))

print("{g,chi} =",gchi)

# {V,phi1}={g,chi-phi2}

V1_reduced = reduce(
    gchi-2*gc
)

check(
    "corrected strong g-chi identity",
    gchi+3*gc
)

check(
    "corrected strong Jacobi reduction V1",
    V1_reduced+5*gc
)

check(
    "weak Jacobi reduction V1 at crossing",
    at(V1_reduced)
)

# Independent verification of the weak identity
# on both algebraic degeneracy branches.

IAc = env["IA"]
ISc = env["IS"]

check(
    "weak V1 on fixed IA branch",
    V1_reduced.subs(
        IAc,-S.Rational(3,2)
    )
)

check(
    "weak V1 on fixed IS branch",
    V1_reduced.subs(ISc,0)
)

print("CORRECTED STRONG IDENTITY: V1=-5*g")
print("WEAK IDENTITY ON g=0: V1=0")

# {V,phi2}=2*V+{g,psi}

print("Checking {g,psi}",flush=True)

gpsi = reduce(pb(gc,psic))

print("{g,psi} =",gpsi)

print(
    "Checking second Jacobi identity at witness",
    flush=True
)

def directional_hessian(expr,direction):

    active = [
        (var,value)
        for var,value in zip(z,direction)
        if value != 0 and expr.has(var)
    ]

    return S.Matrix([
        reduce(sum(
            value*at(S.diff(expr,var,other))
            for other,value in active
        ))
        if expr.has(var)
        else S.Integer(0)
        for var in z
    ])


def nested_bracket_at(f,h,k):

    gf = gradient(f).applyfunc(at)
    gh = gradient(h).applyfunc(at)
    gk = gradient(k).applyfunc(at)

    direction = Omega*gk

    df = directional_hessian(f,direction)
    dh = directional_hessian(h,direction)

    return reduce(
        (df.T*Omega*gh)[0]
        +(gf.T*Omega*dh)[0]
    )


V1_direct = nested_bracket_at(gc,Hc,P1)

check(
    "direct canonical V1 witness regression",
    V1_direct+5*at(gc)
)

V2_direct = nested_bracket_at(gc,Hc,P2)

check(
    "direct canonical V2 witness regression",
    V2_direct
    -2*pb_at(gc,Hc)
    -at(gpsi)
)

print("DIRECT V1 AT WITNESS =",V1_direct)
print("DIRECT V2 AT WITNESS =",V2_direct)


print(
    "Jacobi reduction:",
    "{V,phi2}=2*V+{g,psi}"
)

print(
    "ON PERSISTENT SECTOR:",
    "V1=0, V2={g,psi}"
)


# ---------------------------------------------------
# STAGE 7: reduced tangency classification
# ---------------------------------------------------

print("\nSTAGE 7: reduced tangency classification")

Mr = M.subs(V1,0)

check(
    "reduced determinant",
    Mr.det()+V2*D1
)

print("REDUCED TANGENCY MATRIX:")
print(Mr)

print("REDUCED DETERMINANT:",Mr.det())

# If V2 and D1 are both nonzero:
#
# l=-VH/V2
# a=-(DH+D2*l)/D1

lr = -VH/V2

ar = -(DH+D2*lr)/D1

check_matrix(
    "conditional unique multiplier solution",
    Mr*S.Matrix([ar,lr])-rhs
)

print("CONDITIONAL UNIQUE l:",lr)
print("CONDITIONAL UNIQUE a:",ar)

# If V2=0, the first row vanishes.
# Then VH must also vanish.

check(
    "zero V2 first-row obstruction",
    rates[0].subs({
        V1:0,V2:0
    })-VH
)

print("IF V2=0 AND VH!=0:")
print("PERSISTENT TANGENCY IMPOSSIBLE")


# ---------------------------------------------------
# STAGE 8: distinguish crossing from persistence
# ---------------------------------------------------

print("\nSTAGE 8: exact crossing exclusion")

Vw = pb_at(gc,Hc)
Dw = pb_at(Bc,Hc)

check(
    "R29DE crossing V",
    Vw-1
)

check(
    "R29DE crossing D",
    Dw-S.Rational(73,16)
)

assert Vw != 0

print("CROSSING WITNESS V =",Vw)
print("CROSSING WITNESS D =",Dw)

print(
    "R29DE WITNESS EXCLUDED FROM "
    "PERSISTENT SECTOR: PASS"
)


# ---------------------------------------------------
# STAGE 9: analytic branch separation
# ---------------------------------------------------

print("\nSTAGE 9: analytic branch separation")

t = S.Symbol("tau",real=True)

# If two real-analytic functions have product
# identically zero on a connected interval,
# at least one factor is identically zero.
#
# Polynomial regressions illustrate the algebraic
# counterpart of this identity-theorem argument.

polynomials = [
    S.Integer(0),
    t,
    t**2-1,
    t**3+2*t+1
]

for f in polynomials:

    for h in polynomials:

        product = S.expand(f*h)

        assert (
            product == 0
        ) == (
            f == 0 or h == 0
        )

print("POLYNOMIAL ZERO-PRODUCT REGRESSION: PASS")

print(
    "ANALYTIC PERSISTENCE REQUIRES "
    "A FIXED ZERO FACTOR"
)

print("IA IDENTICALLY -3/2 OR IS IDENTICALLY 0")
print("ANALYTIC IDENTITY THEOREM: EXTERNAL ARGUMENT")


print("\n===== R29DN SUMMARY =====")
print("NECESSARY PERSISTENT CONDITIONS: PASS")
print("MULTIPLIER TANGENCY SYSTEM: PASS")
print("ALL MULTIPLIER RANK CLASSES: PASS")
print("INTERNAL BRANCH CONDITIONS: PASS")
print("STRONG CANONICAL BRACKET REGRESSIONS: PASS")
print("CORRECTED STRONG JACOBI REDUCTION: PASS")
print("WEAK DEGENERATE-SECTOR REDUCTION: PASS")
print("BOTH ALGEBRAIC DEGENERACY BRANCHES: PASS")
print("DIRECT NESTED BRACKET REGRESSIONS: PASS")
print("REDUCED TANGENCY CLASSIFICATION: PASS")
print("TRANSVERSE WITNESS EXCLUSION: PASS")
print("ANALYTIC BRANCH SEPARATION: CONDITIONAL")
print("PERSISTENT SECTOR NONEMPTINESS: OPEN")
print("FULL INVARIANCE: OPEN")
print("HIGHER TANGENCY CONDITIONS: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

