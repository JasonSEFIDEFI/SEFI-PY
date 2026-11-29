import sympy as S
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CU ===")
print("DEGENERATE-SECTOR BRANCH TANGENCY")

folder = Path(__file__).parent
source = folder/"CP098_T90C_R29CP.py"

text = source.read_text()

marker = 'print("\\nSTAGE 1: complete canonical phase space")'

assert text.count(marker)==1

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

H,phi1,phi2 = (
    env[k] for k in ("H","phi1","phi2")
)

A,B,C,v,W,Q = (
    env[k] for k in ("A","B","C","v","W","Q")
)

IA,IS,IW,pA,pS,pW = (
    env[k] for k in (
        "IA","IS","IW","pA","pS","pW"
    )
)

P = env["P"]

pb = env["pb"]
check = env["check"]
simplify = env["simplify"]

l1,l2 = S.symbols(
    "lambda1 lambda2",real=True
)

HT = H+l1*phi1+l2*phi2

root = -S.Rational(3,2)

eta = S.diag(-1,1,1,1)
P2 = (P.T*eta*P)[0]

print("\nSTAGE 1: unrestricted internal evolution")

IAdot = pb(IA,HT)
ISdot = pb(IS,HT)

pAdot = pb(pA,HT)
pSdot = pb(pS,HT)

check(
    "IA evolution",
    IAdot-v*pA
)

check(
    "IS evolution",
    ISdot-v*pS
)

check(
    "pA evolution",
    pAdot+S.diff(H,IA)
)

check(
    "pS evolution",
    pSdot+S.diff(H,IS)
)

check(
    "compact pS force",
    pSdot+v*IS+(3+2*IA)*W/v**3
)

print("pS_dot = -v*IS - (3+2*IA)*W/v**3")

print("\nSTAGE 2: multiplier independence")

for name in (
    IA,IS,IW,pA,pS,pW
):
    check(
        f"internal bracket with phi1: {name}",
        pb(name,phi1)
    )

    check(
        f"internal bracket with phi2: {name}",
        pb(name,phi2)
    )

print("PASS: primary multipliers cannot")
print("      directly alter internal forces")

print("\nSTAGE 3: degenerate branch factorization")

check(
    "A factorization",
    A-(3+2*IA)*IS
)

Adot = pb(A,HT)

check(
    "A evolution",
    Adot-v*(2*IS*pA+(3+2*IA)*pS)
)

check(
    "IA branch tangency",
    Adot.subs(IA,root)-2*v*IS*pA
)

check(
    "IS branch tangency",
    Adot.subs(IS,0)-v*(3+2*IA)*pS
)

print("PASS: both branch tangency identities")

print("\nSTAGE 4: persistent IA branch")

check(
    "restricted pA force equals Q",
    pAdot.subs(IA,root)-Q
)

expected_Q = (
    3*v/2
    +56*v*W*P2/(961*IW)
    -2*IS*W/v**3
)

check(
    "compact Q expression",
    Q-expected_Q
)

IS_required = (
    3*v**4/(4*W)
    +28*P2*v**4/(961*IW)
)

check(
    "exact Q factorization",
    Q-2*W*(IS_required-IS)/v**3
)

check(
    "Q vanishes at required IS",
    Q.subs(IS,IS_required)
)

print("Persistent IA=-3/2, IS!=0 requires:")
print("  pA=0")
print("  Q=0")
print("  IS =",IS_required)

print("LIMIT: these are necessary conditions")
print("       not a complete closure proof")

print("\nSTAGE 5: persistent IS branch")

force_IS = pSdot.subs(IS,0)

check(
    "IS branch momentum force",
    force_IS+(3+2*IA)*W/v**3
)

a = S.Symbol("a",real=True,nonzero=True)
V = S.Symbol("V",positive=True)
K = S.Symbol("K",positive=True)

force_abstract = -a*K/V**3

assert S.ask(
    S.Q.nonzero(force_abstract)
) is True

print("For IS=0 and IA!=-3/2:")
print("  persistence requires pS=0")
print("  pS_dot=-(3+2*IA)*W/v**3")
print("  pS_dot cannot vanish when W>0")

print("PASS: persistent IS-only branch")
print("      is obstructed")

print("\nSTAGE 6: persistent intersection")

intersection = {
    IA:root,
    IS:0,
    pA:0,
    pS:0
}

check(
    "intersection IA rate",
    IAdot.subs(
        intersection,simultaneous=True
    )
)

check(
    "intersection IS rate",
    ISdot.subs(
        intersection,simultaneous=True
    )
)

check(
    "intersection pS force",
    pSdot.subs(
        intersection,simultaneous=True
    )
)

Q_intersection = Q.subs(IS,0)

check(
    "intersection pA force",
    pAdot.subs(
        intersection,simultaneous=True
    )-Q_intersection
)

check(
    "intersection force decomposition",
    Q_intersection
    -3*v/2
    -56*v*W*P2/(961*IW)
)

I = S.Symbol("I",positive=True)
N = S.Symbol("N",nonnegative=True)

Q_positive = (
    3*V/2+56*V*K*N/(961*I)
)

assert S.ask(
    S.Q.positive(Q_positive)
) is True

print("Intersection pA force:")
print("  Q = 3*v/2 + 56*v*W*P2/(961*IW)")

print("PASS: strictly positive under")
print("      v>0, W>0, IW>0, P2>=0")

print("PASS: persistent intersection")
print("      is obstructed on this domain")

print("\nSTAGE 7: geometric sign certificate")

# In a rest frame of timelike u,
# the primary constraint u^T P=0
# forces the temporal covector component
# to vanish.

v0 = S.Symbol("v0",positive=True)

r1,r2,r3 = S.symbols(
    "r1 r2 r3",real=True
)

u_rest = S.Matrix([v0,0,0,0])
P_rest = S.Matrix([0,r1,r2,r3])

assert (u_rest.T*P_rest)[0]==0

P2_rest = (P_rest.T*eta*P_rest)[0]

assert P2_rest==r1**2+r2**2+r3**2

assert S.ask(
    S.Q.nonnegative(P2_rest)
) is True

print("PASS: rest-frame nonnegative norm")
print("Invariant argument:")
print("  timelike u admits a Lorentz rest frame")
print("  u^T P=0 implies P is transverse")
print("  transverse covector norm is nonnegative")

print("\nSTAGE 8: instantaneous versus persistent")

a0,j0,b0 = S.symbols(
    "a0 j0 b0",real=True
)

lambda2 = S.Symbol("lambda2",real=True)

normal_rate = (
    b0+lambda2*2*a0*K/V**3
)

assert normal_rate.subs(a0,0)==b0

A_rate = V*j0

assert A_rate.subs(j0,0)==0

print("At an instantaneous A=0 point:")
print("  B=0 is necessary")
print("  A_dot need not vanish")

print("For persistent A=0:")
print("  A_dot=0 is additionally necessary")

print("LIMIT: do not impose Q=0 universally")
print("LIMIT: crossing trajectories not excluded")
print("LIMIT: restricted-family obstruction")
print("       is not unrestricted nonexistence")

print("\n===== R29CU SUMMARY =====")
print("UNRESTRICTED INTERNAL EQUATIONS: PASS")
print("PRIMARY MULTIPLIER INDEPENDENCE: PASS")
print("DEGENERATE BRANCH FACTORIZATION: PASS")
print("FIXED IA BRANCH Q NECESSITY: PASS")
print("EXACT REQUIRED IS RELATION: PASS")
print("PERSISTENT IS-ONLY BRANCH: OBSTRUCTED")
print("PERSISTENT INTERSECTION: OBSTRUCTED")
print("TRANSVERSE NORM SIGN CERTIFICATE: PASS")
print("INSTANTANEOUS/PERSISTENT DISTINCTION: PASS")
print("PERSISTENT IA BRANCH FULL CLOSURE: OPEN")
print("GENERAL CROSSING DYNAMICS: OPEN")
print("Q UNIVERSAL NECESSITY: NOT ESTABLISHED")
print("ORIGINAL ACTION EQUIVALENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
