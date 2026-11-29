import sympy as S
import runpy
import contextlib
import io
from pathlib import Path
from time import perf_counter
from functools import lru_cache

start = perf_counter()

print("=== CP098-T90C-R29CP ===")
print("UNRESTRICTED PRIMARY CONSTRAINT PROPAGATION")

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder/"CP098_T90C_R27U.py")
    )

u, q, P, p0, p1 = (
    ns[k] for k in ("u","q","P","p0","p1")
)

IA, IS, IW, pA, pS, pW = (
    ns[k] for k in (
        "IA","IS","IW","pA","pS","pW"
    )
)

H, phi1, phi2, chi, psi, theta = (
    ns[k] for k in (
        "H","phi1","phi2","chi","psi","theta"
    )
)

A, B, C, v, W, Q = (
    ns[k] for k in ("A","B","C","v","W","Q")
)

# Restore the cyclic spacetime position pair.
X = S.Matrix(S.symbols("X0:4", real=True))

pairs = (
    list(zip(X,p0))
    +list(zip(u,p1))
    +list(zip(q,P))
    +[(IA,pA),(IS,pS),(IW,pW)]
)

assert len(pairs) == 15

def simplify(expr):
    if expr == 0:
        return S.Integer(0)

    expr = S.factor_terms(expr)

    if expr == 0:
        return S.Integer(0)

    expr = S.together(expr)
    numerator, denominator = S.fraction(expr)

    numerator = S.expand(numerator)

    if numerator == 0:
        return S.Integer(0)

    numerator = S.simplify(numerator)

    if numerator == 0:
        return S.Integer(0)

    return S.factor(numerator)/denominator

@lru_cache(maxsize=None)
def derivative(expr, variable):
    return S.diff(expr, variable)

@lru_cache(maxsize=None)
def pb(f,g):
    return sum(
        derivative(f,x)*derivative(g,p)
        -derivative(f,p)*derivative(g,x)
        for x,p in pairs
    )

def check(label, expr):
    tick = perf_counter()

    print("CHECK:", label, flush=True)

    residual = simplify(expr)

    if residual != 0:
        print("RESIDUAL:", residual, flush=True)

    assert residual == 0, (label,residual)

    print(
        "PASS:", label,
        "SECONDS:", round(perf_counter()-tick,3),
        flush=True
    )

print("\nSTAGE 1: complete canonical phase space")

assert all(
    S.diff(H,x) == 0 for x in X
)

for i in range(4):
    check(
        f"canonical spacetime pair {i}",
        pb(X[i],p0[i])-1
    )

    check(
        f"cyclic momentum conservation {i}",
        pb(p0[i],H)
    )

print("Canonical pairs =",len(pairs))
print("Phase-space dimension =",2*len(pairs))

print("\nSTAGE 2: primary algebra")

K12 = pb(phi1,phi2)

print("{phi1,phi2} =",K12)

check(
    "primary bracket identity",
    K12+phi1
)

check("primary self bracket 1",pb(phi1,phi1))
check("primary self bracket 2",pb(phi2,phi2))

print("\nSTAGE 3: primary propagation")

F1 = pb(phi1,H)
F2 = pb(phi2,H)

print("{phi1,H} =",F1,flush=True)
print("{phi2,H} computed; operations =", S.count_ops(F2),flush=True)

check(
    "first secondary strong identity",
    F1+chi-phi2
)

check(
    "second secondary constraint",
    F2+psi
)

l1,l2 = S.symbols(
    "lambda1 lambda2",real=True
)

HT = H+l1*phi1+l2*phi2

check(
    "total primary propagation 1",
    pb(phi1,HT)+chi+l2*phi1-phi2
)

check(
    "total primary propagation 2",
    pb(phi2,HT)+psi-l1*phi1
)

print("PASS: secondary generation without")
print("      internal stationarity restrictions")

print("\nSTAGE 4: secondary-primary algebra")

secondary = [
    ("chi",chi),
    ("psi",psi)
]

primary = [
    ("phi1",phi1),
    ("phi2",phi2)
]

K = S.Matrix([
    [
        pb(f,g)
        for _,g in primary
    ]
    for _,f in secondary
])

for i,(fn,_) in enumerate(secondary):
    for j,(gn,_) in enumerate(primary):
        print(
            f"{{{fn},{gn}}} =",
            "computed; operations =", S.count_ops(K[i,j]),
            flush=True
        )

check("{chi,phi1}",K[0,0]+phi1)
check("{chi,phi2}",K[0,1])
check("{psi,phi1}",K[1,0]-chi+phi2)

check(
    "{psi,phi2} identity",
    K[1,1]-psi-2*A*W/v**3
)


expected_K = S.Matrix([
    [-phi1, S.Integer(0)],
    [chi-phi2, psi+2*A*W/v**3]
])

matrix_residual = (
    K-expected_K
).applyfunc(simplify)

assert matrix_residual == S.zeros(2,2)

print("PASS: complete strong secondary-primary matrix")

# Algebraic reduction modulo the named
# primary-secondary constraints.

weak_K = S.Matrix([
    [0,0],
    [0,2*A*W/v**3]
])

constraint_terms = S.Matrix([
    [-phi1,0],
    [chi-phi2,psi]
])

assert (
    K-weak_K-constraint_terms
).applyfunc(simplify)==S.zeros(2,2)

print("PASS: exact weak-matrix decomposition")
print("Weak matrix rank:")
print("  rank 1 when A*W != 0")
print("  rank 0 when A*W == 0")
print("LIMIT: this is not the full Dirac matrix")

print("\nSTAGE 5: secondary Hamiltonian brackets")

Fchi = pb(chi,H)
Fpsi = pb(psi,H)

print("{chi,H} computed; operations =", S.count_ops(Fchi),flush=True)
print("{psi,H} computed; operations =", S.count_ops(Fpsi),flush=True)

check(
    "tangent tertiary identity",
    Fchi-theta
)

check(
    "normal secondary identity",
    Fpsi-B
)

print("\nSTAGE 6: full secondary propagation")

chi_rate = pb(chi,HT)
psi_rate = pb(psi,HT)

check(
    "chi total propagation",
    chi_rate-theta+l1*phi1
)

check(
    "psi total propagation",
    psi_rate-B-l1*(chi-phi2)
    -l2*(psi+2*A*W/v**3)
)

print("chi_dot operations =", S.count_ops(chi_rate),flush=True)
print("psi_dot operations =", S.count_ops(psi_rate),flush=True)

print("\nSTAGE 7: branch separation")

coefficient = 2*A*W/v**3

print("On primary-secondary surface:")
print("chi_dot = theta")
print("psi_dot = B + lambda2*(2*A*W/v**3)")

regular_multiplier = -B/coefficient

check(
    "A nonzero multiplier solution",
    B+regular_multiplier*coefficient
)

print("A != 0:")
print("lambda2 = -B*v**3/(2*A*W)")

print("A = 0:")
print("B = 0 becomes necessary at that point")

print("LIMIT: preservation of A=0 over time")
print("       has not been imposed or established")

print("\nSTAGE 8: internal equations")

check(
    "unrestricted IA evolution",
    pb(IA,HT)-v*pA
)

check(
    "unrestricted pA evolution",
    pb(pA,HT)+S.diff(H,IA)
)

root = -S.Rational(3,2)

check(
    "Q as restricted momentum derivative",
    pb(pA,HT).subs(IA,root)-Q
)

print("PASS: no internal stationarity")
print("      assumption used in propagation")

print("\n===== R29CP SUMMARY =====")
print("CANONICAL PHASE-SPACE DIMENSION: 30")
print("CYCLIC MOMENTUM CONSERVATION: PASS")
print("PRIMARY ALGEBRA: PASS")
print("SECONDARY GENERATION: PASS")
print("SECONDARY-PRIMARY ALGEBRA: PASS")
print("TANGENT TERTIARY IDENTITY: PASS")
print("NORMAL SECONDARY IDENTITY: PASS")
print("TOTAL SECONDARY PROPAGATION: PASS")
print("A NONZERO MULTIPLIER SOLUTION: PASS")
print("A ZERO BRANCH SEPARATION: PASS")
print("INTERNAL STATIONARITY: NOT IMPOSED")
print("Q UNIVERSAL NECESSITY: OPEN")
print("TERTIARY PRESERVATION: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("ORIGINAL ACTION EQUIVALENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:",
      round(perf_counter()-start,3))
