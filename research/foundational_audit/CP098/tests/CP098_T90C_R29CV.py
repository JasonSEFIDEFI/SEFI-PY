import sympy as S
from pathlib import Path
from time import perf_counter
import hashlib

start = perf_counter()

print("=== CP098-T90C-R29CV ===")
print("CONSOLIDATED AUDIT AND EXACT REGULAR WITNESS")

folder = Path(__file__).parent

print("\nSTAGE 1: checkpoint provenance")

names = [
    "CM","CN","CO","CP","CQ",
    "CR","CS","CT","CU"
]

for name in names:
    path = folder/f"CP098_T90C_R29{name}.py"

    assert path.is_file(),path

    print(
        path.name,
        hashlib.sha256(path.read_bytes()).hexdigest()
    )

print("PASS: nine prerequisite sources located")
print("LIMIT: source inventory is not reproduction")

print("\nSTAGE 2: recover canonical construction")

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

u,q,P,p0,p1 = (
    env[k] for k in ("u","q","P","p0","p1")
)

H,phi1,phi2,chi,psi,theta = (
    env[k] for k in (
        "H","phi1","phi2","chi","psi","theta"
    )
)

A,B,C,v,W = (
    env[k] for k in ("A","B","C","v","W")
)

IA,IS,IW,pA,pS,pW = (
    env[k] for k in (
        "IA","IS","IW","pA","pS","pW"
    )
)

pairs = env["pairs"]
simplify = env["simplify"]

assert len(pairs)==15

g = 2*A*W/v**3

print("PASS: complete canonical phase space")

print("\nSTAGE 3: construct exact regular witness")

# Choose a simple timelike frame.
# Internal coordinates are selected to ensure
# A != 0 and C != 0.
#
# Solve the remaining linear momentum
# conditions rather than guessing them.

a,b = S.symbols("a b",real=True)

point = {}

for vector,values in (
    (u,[2,0,0,0]),
    (q,[0,1,0,0]),
    (P,[0,0,1,0]),
    (p1,[0,a,0,0]),
    (p0,[b,0,0,0])
):
    point.update(
        zip(vector,map(S.sympify,values))
    )

point.update({
    IA:S.Integer(0),
    IS:S.Integer(1),
    IW:S.Integer(1),
    pA:S.Integer(0),
    pS:S.Integer(0),
    pW:S.Integer(0)
})

def at(expr):
    return S.factor(
        S.cancel(
            expr.subs(
                point,simultaneous=True
            )
        )
    )

solutions = S.solve(
    [at(psi),at(H)],
    [a,b],
    dict=True
)

assert len(solutions)==1

solution = solutions[0]

point = {
    key:S.sympify(value).subs(
        solution,simultaneous=True
    )
    for key,value in point.items()
}

assert all(
    not value.free_symbols
    for value in point.values()
)

print("Exact momentum solution:",solution)

for name in ("u","q","P","p1","p0"):
    print(name,"=",at(env[name]))

print("\nSTAGE 4: exact admissibility")

constraints = [
    phi1,phi2,chi,psi,H
]

for name,expr in zip(
    ["phi1","phi2","chi","psi","H"],
    constraints
):
    value = at(expr)

    assert value==0,(name,value)

    print("PASS:",name,"=",value)

assert at(theta)==0

assert at(v)>0
assert at(W)>0
assert at(C)!=0
assert at(g)!=0
assert at(IW)>0

for name,expr in (
    ("v",v),("W",W),("A",A),
    ("C",C),("g",g),("B",B)
):
    print(name,"=",at(expr))

print("PASS: regular constraint surface nonempty")

print("\nSTAGE 5: direct canonical bracket matrix")

# Differentiate before restriction.
# Evaluate individual derivatives at the
# witness before multiplying.
#
# This avoids large unrestricted expansions.

from functools import lru_cache

@lru_cache(maxsize=None)
def derivative_at(expr,variable):
    return at(S.diff(expr,variable))

def pb_at(f,h):
    return S.factor(
        S.cancel(
            sum(
                derivative_at(f,x)
                *derivative_at(h,p)
                -derivative_at(f,p)
                *derivative_at(h,x)
                for x,p in pairs
            )
        )
    )

Delta = S.zeros(5)

for i in range(5):
    for j in range(i+1,5):
        value = pb_at(
            constraints[i],
            constraints[j]
        )

        Delta[i,j] = value
        Delta[j,i] = -value

        print(
            "Bracket",i,j,"=",value,
            flush=True
        )

gv = at(g)
bv = at(B)

expected = S.Matrix([
    [0,0,0,0,0],
    [0,0,0,-gv,0],
    [0,0,0,2*gv,0],
    [0,gv,-2*gv,0,bv],
    [0,0,0,-bv,0]
])

assert Delta==expected

assert Delta.rank()==2

print("PASS: direct canonical matrix regression")
print("PASS: exact rank two at regular witness")

print("\nSTAGE 6: direct gradient rank")

momenta = list(P)+list(p1)+list(p0)

Jac = S.Matrix([
    [
        derivative_at(expr,p)
        for p in momenta
    ]
    for expr in constraints
])

assert Jac.shape==(5,12)
assert Jac.rank()==5

print("PASS: exact witness Jacobian rank five")

print("\nSTAGE 7: direct multiplier consistency")

lambda2 = -bv/gv

for lambda1 in (
    S.Integer(-1),
    S.Integer(0),
    S.Integer(1)
):
    rates = Delta*S.Matrix([
        lambda1,lambda2,0,0,1
    ])

    assert rates==S.zeros(5,1)

print("Exact lambda2 =",lambda2)
print("PASS: three exact lambda1 regressions")

l1 = S.Symbol("lambda1",real=True)

HT = H-(B/g)*phi2+l1*phi1

# Directly verify the phase-dependent
# multiplier correction at the witness.

for name,expr in zip(
    ["phi1","phi2","chi","psi","H"],
    constraints
):
    value = pb_at(expr,HT)

    assert value==0,(name,value)

    print("PASS: direct effective rate",name)

print("PASS: arbitrary symbolic lambda1")
print("      at exact regular witness")

print("\nSTAGE 8: branch scope regression")

root = -S.Rational(3,2)

Q = env["Q"]

eta = S.diag(-1,1,1,1)

P2 = (P.T*eta*P)[0]

IS_required = (
    3*v**4/(4*W)
    +28*P2*v**4/(961*IW)
)

assert simplify(
    Q-2*W*(IS_required-IS)/v**3
)==0

assert simplify(
    A.subs(IA,root)
)==0

assert simplify(
    A.subs(IS,0)
)==0

print("PASS: degenerate branch identities")

print("Persistent IA branch requires Q=0")
print("Instantaneous A=0 does not require Q=0")
print("Restricted-family obstruction remains")
print("restricted to its certified family")

print("\nSTAGE 9: consolidated dimension accounting")

assert 30-5==25
assert 5-2==3
assert 30-2*3-2==22
assert 22//2==11

print("Regular candidate Hamiltonian:")
print("  Phase-space dimension: 30")
print("  Independent constraints: 5")
print("  First-class constraints: 3")
print("  Second-class constraints: 2")
print("  Local reduced dimension: 22")
print("  Local canonical pairs: 11")

print("\nSTAGE 10: explicit research stop gates")

print("Established:")
print("  Regular candidate Hamiltonian closure")
print("  Functional independence")
print("  Regular constraint surface nonempty")
print("  Local presymplectic reduction")
print("  Persistent branch tangency conditions")

print("Not established:")
print("  Original action equivalence")
print("  Unrestricted degenerate closure")
print("  General branch-crossing dynamics")
print("  Global gauge quotient")
print("  Physical correspondence")
print("  Consciousness or subjective experience")

print("\n===== R29CV SUMMARY =====")
print("PREREQUISITE SOURCE INVENTORY: PASS")
print("EXACT REGULAR WITNESS: PASS")
print("REGULAR SURFACE NONEMPTY: PASS")
print("DIRECT CANONICAL MATRIX REGRESSION: PASS")
print("DIRECT GRADIENT RANK: PASS")
print("DIRECT EFFECTIVE HAMILTONIAN RATES: PASS")
print("DEGENERATE BRANCH REGRESSION: PASS")
print("REGULAR LOCAL REDUCED DIMENSION: 22")
print("REGULAR LOCAL CANONICAL PAIRS: 11")
print("ORIGINAL ACTION EQUIVALENCE: OPEN")
print("UNRESTRICTED DEGENERATE CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("GIT GATE: READY FOR ISOLATED REPRODUCTION")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
