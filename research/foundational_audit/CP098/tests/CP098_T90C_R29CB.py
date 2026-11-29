import sympy as S
from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CB ===")
print("GENERAL Q-PRESERVATION COMPATIBILITY")

folder = Path(__file__).resolve().parent

print("\nSTAGE 1: canonical definitions")

source = folder / "CP098_T90C_R29BO.py"
text = source.read_text()

marker = 'print("STAGE 1: verify family'

assert text.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

exec(
    compile(
        text.split(marker,1)[0],
        str(source),
        "exec"
    ),
    env
)

ns = env["ns"]
pairs = env["pairs"]
point = env["point"]

w, rho, z, b = (
    env[k] for k in ("w","rho","z","b")
)

H = ns["H"]
Q = ns["Q"]
phi1 = ns["phi1"]
phi2 = ns["phi2"]

assert len(pairs) == 11

@lru_cache(maxsize=None)
def at(expr):

    return S.factor(
        S.cancel(
            expr.subs(
                point,
                simultaneous=True
            )
        )
    )

@lru_cache(maxsize=None)
def diff_at(expr, variable):

    return at(S.diff(expr,variable))

def pb_at(f,g):

    terms = []

    for x,p in pairs:

        terms.append(
            diff_at(f,x)*diff_at(g,p)
            -diff_at(f,p)*diff_at(g,x)
        )

    return S.factor(S.cancel(sum(terms)))

print("\nSTAGE 2: general family conditions")

names = [
    "phi1","phi2","chi","psi",
    "theta","A","B","Q","H"
]

for name in names:

    value = at(ns[name])

    print(name,"=",value,flush=True)

    assert value == 0

print("PASS: nine general family conditions")

print("\nSTAGE 3: general canonical Q brackets")

L = pb_at(Q,H)

print("{Q,H} =",L,flush=True)

M1 = pb_at(Q,phi1)

print("{Q,phi1} =",M1,flush=True)

M2 = pb_at(Q,phi2)

print("{Q,phi2} =",M2,flush=True)

print("PASS: canonical differentiation before restriction")

assert M1 == 0, (
    "STOP: first multiplier does not vanish",
    M1
)

print("CERTIFIED: first multiplier absent")

print("\nSTAGE 4: published D expressions")

ND = (
    3694084*b**2*w**4
    +7626496*b*rho*w**4*z
    +802816*rho**4*w**4
    +476656*rho**2*w**6
    +41330688*rho**2*w**2
    +3813248*w**4*z**2
    +19393941*w**4
    +531948096
)

D = ND/(14776336*w**2)

F = (
    59582*b*rho*w**2*z
    +(112*rho**2*w**2+2883)**2
)

K2 = 2*D-8*F/923521

J = -2*w**2*(
    953312*b**2*rho*z
    +50176*b*rho**4*w**2
    +119164*b*rho**2*w**2
    +1291584*b*rho**2
    +476656*b*z**2
    +96800*rho**3*w**2*z
    +89373*rho*w**2*z
    +1768240*rho*z
)/923521

print("\nSTAGE 5: exact witness regression")

witness = {
    w:S.Integer(1),
    rho:S.Integer(1),
    z:S.Integer(100),
    b:-S.Rational(3200,31)
      -3*S.sqrt(70680867)/1922
}

Lref = (
    S.Rational(22400,29791)
    +336*S.sqrt(70680867)/923521
)

M2ref = -S.Rational(5990,961)

assert S.simplify(
    L.subs(witness)-Lref
) == 0

assert S.simplify(
    M2.subs(witness)-M2ref
) == 0

assert S.simplify(D.subs(witness)) == 0

print("PASS: exact R29CA bracket agreement")

print("\nSTAGE 6: eliminate second multiplier")

Cfull = S.factor(
    S.cancel(K2*L-J*M2)
)

Csurface = S.factor(
    S.cancel(
        -8*F*L/923521-J*M2
    )
)

assert S.cancel(
    Cfull-Csurface-2*D*L
) == 0

print("Full compatibility =",Cfull)
print("D=0 compatibility =",Csurface)

print("PASS: exact surface reduction")

lambda2 = 923521*J/(8*F)

Qresidual = S.factor(
    S.cancel(L+lambda2*M2)
)

assert S.cancel(
    Csurface
    +8*F*Qresidual/923521
) == 0

print("PASS: multiplier elimination identity")
print("Domain: w!=0, D=0, F!=0")

print("\nSTAGE 7: witness obstruction regression")

cw = S.simplify(
    Csurface.subs(witness)
)

rw = S.simplify(
    Qresidual.subs(witness)
)

reference = (
    -S.Rational(
        38616815796556445216726,
        28695297062321326905
    )
    -S.Rational(
        35937563110848049,
        925654743945849255
    )*S.sqrt(70680867)
)

assert S.simplify(rw-reference) == 0

m = S.symbols("m")

mp = S.Poly(
    S.minpoly(cw,m),
    m
)

assert mp.eval(0) != 0

print("Compatibility at witness =",cw)
print("Q residual at witness =",rw)
print("Numerical diagnostic =",S.N(rw,20))

print("CERTIFIED: exact witness incompatibility")

print("\nSTAGE 8: polynomial structure")

CN,CD = S.fraction(
    S.cancel(Csurface)
)

CN = S.factor(CN)
CD = S.factor(CD)

print("Compatibility numerator =",CN)
print("Compatibility denominator =",CD)

den_poly = S.Poly(CD,w,rho,z,b)

assert len(den_poly.terms()) == 1, (
    "STOP: denominator requires domain audit"
)

powers,coefficient = den_poly.terms()[0]

assert coefficient != 0

assert powers[1:] == (0,0,0), (
    "STOP: additional denominator exclusions"
)

print("PASS: denominator nonzero for w!=0")

P = S.Poly(CN,w,rho,z,b)

print("Total degree =",P.total_degree())
print("Degree w =",P.degree(w))
print("Degree rho =",P.degree(rho))
print("Degree z =",P.degree(z))
print("Degree b =",P.degree(b))
print("Monomial count =",len(P.terms()))

print("\nSTAGE 9: reduce modulo D")

remainder = S.factor(
    S.cancel(
        S.rem(CN,ND,b)
    )
)

quotient = S.cancel(
    (CN-remainder)/ND
)

assert S.cancel(
    CN-quotient*ND-remainder
) == 0

print("Reduced compatibility =",remainder)

RN,RD = S.fraction(
    S.cancel(remainder)
)

print("Reduced numerator =",S.factor(RN))
print("Reduced denominator =",S.factor(RD))

den = S.Poly(RD,w,rho,z,b)

assert len(den.terms()) == 1

powers,coefficient = den.terms()[0]

assert coefficient != 0
assert powers[1:] == (0,0,0)

assert S.Poly(RN,b).degree() <= 1

print("PASS: exact quadratic reduction")
print("PASS: reduced denominator domain")

print("\nSTAGE 10: reduced coefficient structure")

R = S.Poly(RN,b)

for power in range(R.degree(),-1,-1):

    coefficient = S.factor(R.nth(power))

    print(
        "b^"+str(power),
        "=",
        coefficient
    )

print("\n===== R29CB SUMMARY =====")

print("GENERAL FAMILY CONDITIONS: PASS")
print("GENERAL Q BRACKETS: COMPUTED")
print("FIRST MULTIPLIER ABSENT: CERTIFIED")
print("R29CA WITNESS AGREEMENT: PASS")
print("EXACT COMPATIBILITY CONDITION: PASS")
print("WITNESS INCOMPATIBILITY: CERTIFIED")
print("QUADRATIC REDUCTION: PASS")
print("GENERAL REAL COMPATIBILITY LOCUS: OPEN")
print("Q CONSTRAINT NECESSITY: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
