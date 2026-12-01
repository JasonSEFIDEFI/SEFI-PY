import sympy as S
import hashlib
import runpy

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29FA =====")
print("COMPLETE CONSTRAINT PRESERVATION")
print("SymPy:", S.__version__)


def red(expr):
    return S.factor(S.cancel(expr))


def check(label, condition):
    assert condition, label
    print("PASS:", label, flush=True)


print("\nSTAGE 1: verified predecessor integrity")

directory = Path(__file__).resolve().parent

expected = {
    "EX":
        "760c1e483385d98cce4c7acca0ccc6603"
        "6d4778ee978113c8db4b37743d3f5fa",

    "EY":
        "f3ff3efd147f57ccce144bb9567e1bef3"
        "077f904ef043e9b280c5d1e0329516b",

    "EZ":
        "ca389f17b20a572da339d6c35b21d925a"
        "9be7fc5c5ba791752949862f7e55939"
}

for ID, digest in expected.items():

    source = directory / (
        f"CP098_T90C_R29{ID}.py"
    )

    check(
        f"R29{ID} source integrity",
        hashlib.sha256(
            source.read_bytes()
        ).hexdigest() == digest
    )


print("\nSTAGE 2: reuse verified canonical definitions")

# Execute the verified EZ predecessor.
# This avoids silently transcribing a
# different Hamiltonian.

ns = runpy.run_path(
    str(directory / "CP098_T90C_R29EZ.py")
)

X = ns["X"]
u = ns["u"]
q = ns["q"]

p0 = ns["p0"]
p1 = ns["p1"]
P = ns["P"]

IA = ns["IA"]
IS = ns["IS"]
IW = ns["IW"]

pA = ns["pA"]
pS = ns["pS"]
pW = ns["pW"]

a = ns["a"]
lam = ns["lam"]

eta = ns["eta"]
v = ns["v"]
W = ns["W"]
A = ns["A"]
C = ns["C"]
M = ns["M"]
P2 = ns["P2"]

H = ns["H"]
HT = ns["HT"]

phi1 = ns["phi1"]
phi2 = ns["phi2"]

restrict = ns["restrict"]

k = ns["k"]
K = ns["K"]
N = ns["N"]
c = ns["c"]

w = ns["w"]
sigma = ns["sigma"]
ps = ns["ps"]
pw = ns["pw"]

T = ns["T"]

U = ns["U"]
Q = ns["Q"]
V = ns["V"]
L = ns["L"]
Z = ns["Z"]

Z0n = ns["Z0n"]
Z1n = ns["Z1n"]

dot = ns["dot"]
contract = ns["contract"]

coordinates = (
    list(X)+list(u)+list(q)
    +[IA,IS,IW]
)

momenta = (
    list(p0)+list(p1)+list(P)
    +[pA,pS,pW]
)

check(
    "15 canonical coordinate-momentum pairs",
    len(coordinates) == len(momenta) == 15
)

check(
    "30 distinct canonical symbols",
    len(set(coordinates+momenta)) == 30
)


print("\nSTAGE 3: canonical Poisson bracket")


def PB(f,g):

    return sum(
        S.diff(f,x)*S.diff(g,p)
        -S.diff(f,p)*S.diff(g,x)
        for x,p in zip(
            coordinates,momenta
        )
    )


def restricted_PB(f,g):

    # Restriction is applied to each
    # derivative, never before differentiation.

    terms = []

    for x,p in zip(coordinates,momenta):

        fx = S.diff(f,x)
        fp = S.diff(f,p)

        gx = S.diff(g,x)
        gp = S.diff(g,p)

        if fx != 0 and gp != 0:
            terms.append(
                restrict(fx)*restrict(gp)
            )

        if fp != 0 and gx != 0:
            terms.append(
                -restrict(fp)*restrict(gx)
            )

    return red(sum(terms))


check(
    "canonical coordinate bracket",
    PB(X[0],p0[0]) == 1
)

check(
    "canonical internal bracket",
    PB(IA,pA) == 1
)

check(
    "primary bracket identity",
    red(PB(phi1,phi2)+phi1) == 0
)


print("\nSTAGE 3B: optimized bracket regressions")

for name,f,gtest in (
    ("primary bracket",phi1,phi2),
    ("phi1 Hamiltonian bracket",phi1,H),
    ("phi2 Hamiltonian bracket",phi2,H),
    ("internal Hamiltonian bracket",pA,H)
):

    check(
        f"optimized {name} equivalence",
        red(
            restricted_PB(f,gtest)
            -restrict(PB(f,gtest))
        ) == 0
    )


print("\nSTAGE 4: complete constraint definitions")

chi = contract(p1,u)

psi = (
    contract(p1,q)
    +2*A*W/v**3
)

theta = (
    -contract(p0,u)
    +contract(p1,q)
    +v*W*P2/(4*C)
    +3*A*W/v**3
    -v*M
)

g = 2*A*W/v**3

check(
    "theta equals 2*psi-H",
    red(theta-2*psi+H) == 0
)

# Define B directly through the
# canonical Poisson bracket.

B = PB(psi,H)

print("Canonical B constructed from {psi,H}.")


print("\nSTAGE 5: unrestricted constraint chain")

check(
    "{phi1,H}=phi2-chi",
    red(
        PB(phi1,H)-phi2+chi
    ) == 0
)

check(
    "{phi2,H}=-psi",
    red(
        PB(phi2,H)+psi
    ) == 0
)

check(
    "{chi,H}=theta",
    red(
        PB(chi,H)-theta
    ) == 0
)

check(
    "{psi,phi1}=chi-phi2",
    red(
        PB(psi,phi1)-chi+phi2
    ) == 0
)

check(
    "{psi,phi2}=psi+g",
    red(
        PB(psi,phi2)-psi-g
    ) == 0
)

print("Verifying remaining multiplier brackets.")

check(
    "{chi,phi1}=-phi1",
    red(PB(chi,phi1)+phi1) == 0
)

check(
    "{chi,phi2}=0",
    red(PB(chi,phi2)) == 0
)

# The Hamiltonian multipliers are external
# parameters during canonical differentiation.
#
# These constituent brackets have been
# independently verified above.

H_brackets = {
    phi1: phi2-chi,
    phi2: -psi,
    chi: theta,
    psi: B
}

phi1_brackets = {
    phi1: S.Integer(0),
    phi2: phi1,
    chi: -phi1,
    psi: chi-phi2
}

phi2_brackets = {
    phi1: -phi1,
    phi2: S.Integer(0),
    chi: S.Integer(0),
    psi: psi+g
}


def total_rate(f):

    return (
        H_brackets[f]
        +a*phi1_brackets[f]
        +lam*phi2_brackets[f]
    )


check(
    "total Hamiltonian phi1 evolution",
    red(
        total_rate(phi1)
        -phi2+chi+lam*phi1
    ) == 0
)

check(
    "total Hamiltonian phi2 evolution",
    red(
        total_rate(phi2)
        +psi-a*phi1
    ) == 0
)

check(
    "total Hamiltonian chi evolution",
    red(
        total_rate(chi)
        -theta+a*phi1
    ) == 0
)

check(
    "total Hamiltonian psi evolution",
    red(
        total_rate(psi)
        -B-a*(chi-phi2)
        -lam*(psi+g)
    ) == 0
)

print("Exact total bracket linearity: PASS")


print("\nSTAGE 6: persistent-sector constraints")

r = dot(V,L)
z = dot(L,L)
y = dot(V,Z)

# H=0 fixes p0's time component.
# B=0 fixes its longitudinal component.

B_expected = (
    -k*Z1n-K*r/(2*c)
)

check(
    "restricted B longitudinal identity",
    red(
        restrict(B)-B_expected
    ) == 0
)

longitudinal_conditions = {
    Z0n: -T,
    Z1n: -k*r/(2*c)
}


def finish_sector(expr):

    return red(
        expr.subs(
            longitudinal_conditions,
            simultaneous=True
        ).subs(a,K)
    )


def on_sector(expr):

    return finish_sector(restrict(expr))


def sector_PB(f,g):

    return finish_sector(
        restricted_PB(f,g)
    )


constraints = {
    "phi1": phi1,
    "phi2": phi2,
    "chi": chi,
    "psi": psi,
    "theta": theta,
    "H": H,
    "g": g,
    "B": B
}

for name, expr in constraints.items():

    check(
        f"restricted {name}=0",
        on_sector(expr) == 0
    )


print("\nSTAGE 7: first constraint tangency")

for name, expr in (
    ("phi1",phi1),
    ("phi2",phi2),
    ("chi",chi),
    ("psi",psi),
    ("theta",theta),
    ("H",H)
):

    if name in ("phi1","phi2","chi","psi"):

        rate = on_sector(total_rate(expr))

    elif name == "H":

        rate = on_sector(
            -a*H_brackets[phi1]
            -lam*H_brackets[phi2]
        )

    elif name == "theta":

        rate = on_sector(
            2*total_rate(psi)
            +a*H_brackets[phi1]
            +lam*H_brackets[phi2]
        )

    else:

        raise AssertionError(name)

    check(
        f"{name} preserved",
        rate == 0
    )


print("\nSTAGE 8: internal compatibility and g")

Qcompat = (
    S.Rational(3,2)
    -2*K*sigma
    +56*K*N/(961*w)
)

check(
    "pA evolution equals Qcompat",
    red(
        sector_PB(pA,HT)
        -Qcompat
    ) == 0
)

check(
    "IA evolution vanishes",
    sector_PB(IA,HT) == 0
)

check(
    "g first derivative vanishes",
    sector_PB(g,HT) == 0
)

# Along a persistent trajectory, g'=0
# must itself remain zero.

gdot = PB(g,HT)

gddot_sector = sector_PB(
    gdot,HT
)

check(
    "g second derivative compatibility",
    red(
        gddot_sector
        -4*K*sigma*Qcompat
    ) == 0
)

print("g'' = 4*K*sigma*Qcompat")


print("\nSTAGE 9: B preservation defect")

# This is the expensive symbolic stage.
# Differentiate the full canonical B,
# then restrict the resulting derivatives.

# Construct the canonical directional derivative
# using the verified unrestricted Hamiltonian field.
#
# The chain rule is evaluated term by term.
# Restriction occurs only after differentiation.

print(
    "Constructing compact unrestricted B",
    flush=True
)

longitudinal = ns["longitudinal"]
s2 = ns["s2"]

Jinternal = (
    2*IS*pA+(3+2*IA)*pS
)

Bcompact = (
    -contract(p0,q)
    -v*W*dot(p1,P)/(2*C)
    +longitudinal*W*P2/(4*C*v)
    +5*A*longitudinal*W/v**5
    +longitudinal*M/v
    -2*A*W*(
        phi2+longitudinal*phi1/s2
    )/(C*v**2)
    +2*W*Jinternal/v**2
)

# Prove unrestricted equality using local
# algebraic normalization of additive terms.

print(
    "Verifying unrestricted compact B identity",
    flush=True
)

B_difference = S.expand_mul(B-Bcompact)

check(
    "compact B equals canonical bracket",
    S.simplify(B_difference) == 0
)

print(
    "Recovering verified Hamiltonian field",
    flush=True
)

coordinate_rates = (
    list(ns["Xdot"])
    +list(ns["udot"])
    +list(ns["qdot"])
    +list(ns["Idot"])
)

momentum_rates = (
    list(ns["p0dot"])
    +list(ns["p1dot"])
    +list(ns["Pdot"])
    +list(ns["pidot"])
)

variables = coordinates+momenta
rates = coordinate_rates+momentum_rates

check(
    "complete canonical vector field",
    len(variables) == len(rates) == 30
)

# Evaluate the vector field at the sector.
# This is valid because the derivatives of
# B are still taken in unrestricted variables.

active_rates = []

for var,rate in zip(variables,rates):

    rate_sector = on_sector(rate)

    if rate_sector != 0:

        active_rates.append(
            (var,rate_sector)
        )

print(
    "Active canonical rates:",
    len(active_rates),
    flush=True
)

# Differentiate each compact additive term
# separately to avoid expression explosion.

B_terms = S.Add.make_args(Bcompact)

print(
    "Compact B additive terms:",
    len(B_terms),
    flush=True
)

contributions = []

for index,term in enumerate(B_terms,1):

    print(
        f"STAGE 9: term {index}/{len(B_terms)}",
        flush=True
    )

    term_rates = []

    for var,rate_sector in active_rates:

        if not term.has(var):
            continue

        derivative_unrestricted = S.diff(
            term,var
        )

        if derivative_unrestricted == 0:
            continue

        derivative_sector = on_sector(
            derivative_unrestricted
        )

        if derivative_sector != 0:

            term_rates.append(
                derivative_sector*rate_sector
            )

    contribution = red(sum(term_rates))

    contributions.append(contribution)

    print(
        f"PASS: term {index} differentiated",
        flush=True
    )

Bdot_sector = red(sum(contributions))

print(
    "Canonical chain-rule derivative complete",
    flush=True
)

print("Restricted B derivative:")
S.pprint(Bdot_sector)

Ystar = (
    -c*T
    -K*N/2
    -z/2
    -pw*r/(2*w)
)

D = K*(y-Ystar)/c


check(
    "complete canonical B preservation identity",
    red(
        Bdot_sector-D-4*K*sigma*Qcompat
    ) == 0
)

sigma_compatibility = (
    S.Rational(3,4)/K
    +28*N/(961*w)
)

check(
    "internal compatibility elimination",
    red(
        Qcompat.subs(
            sigma,sigma_compatibility
        )
    ) == 0
)

check(
    "persistent-sector canonical B derivative",
    red(
        (Bdot_sector-D).subs(
            sigma,sigma_compatibility
        )
    ) == 0
)

print("B'=D+4*K*sigma*Qcompat")
print("B'=D conditional on Qcompat=0")

print("Persistent sector: Bdot=D")


print("\nSTAGE 10: Q-preserving multiplier")

Qrate = ns["Qrate"]

lambda_required = (
    -ps/(2*sigma)
    -28*r/(961*w*sigma)
    -14*N*pw/(961*w**2*sigma)
)

check(
    "Q-preserving multiplier recovered",
    red(
        Qrate.subs(
            lam,lambda_required
        )
    ) == 0
)

check(
    "Q derivative multiplier coefficient",
    red(
        S.diff(Qrate,lam)
        +4*K*sigma
    ) == 0
)

sigma_required = (
    S.Rational(3,4)/K
    +28*N/(961*w)
)

check(
    "Qcompat elimination",
    red(
        Qcompat.subs(
            sigma,sigma_required
        )
    ) == 0
)


print("\nSTAGE 11: exact reduced tangency conditions")

# The preceding results establish:
#
# Primary/secondary/H constraints:
#     preserved on the restricted sector.
#
# IA and pA:
#     preserved when Qcompat=0.
#
# g and g':
#     preserved when Qcompat=0.
#
# B:
#     preserved when D=0.
#
# Qcompat:
#     preserved by lambda_required.
#
# D itself must vanish along an interval.
# D=0 at a single instant is insufficient.

print("Primary and secondary tangency: established")
print("Hamiltonian tangency: established")
print("Internal-sector tangency: conditional on Qcompat=0")
print("B tangency: conditional on Qcompat=0 and D=0")
print("Qcompat tangency: unique multiplier")
print("D persistence: required along trajectory")

print(
    "No claim is made that arbitrary "
    "instantaneous admissible data "
    "generate a persistent solution."
)


print("\n===== R29FA SUMMARY =====")

print("PREDECESSOR SOURCE INTEGRITY: PASS")
print("VERIFIED EZ DEFINITIONS REUSED: PASS")
print("CANONICAL POISSON BRACKETS: PASS")
print("UNRESTRICTED CONSTRAINT CHAIN: PASS")
print("RESTRICTED CONSTRAINT RECOVERY: PASS")
print("PRIMARY CONSTRAINT TANGENCY: PASS")
print("SECONDARY CONSTRAINT TANGENCY: PASS")
print("HAMILTONIAN TANGENCY: PASS")
print("INTERNAL COMPATIBILITY: PASS")
print("G SECOND DERIVATIVE: PASS")
print("CANONICAL B DEFECT: PASS")
print("Q-PRESERVING MULTIPLIER: PASS")
print("CONDITIONAL CONSTRAINT PRESERVATION: ESTABLISHED")
print("PERSISTENT EXISTENCE: OPEN")
print("GLOBAL CLASSIFICATION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)

print("R29FA FULL: PASS")
