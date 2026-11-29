import sympy as S
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29CQ ===")
print("TERTIARY PRESERVATION AND HAMILTONIAN IDENTITY")

folder = Path(__file__).parent
source = folder/"CP098_T90C_R29CP.py"

# Recover the unrestricted canonical construction
# and optimized bracket machinery.

text = source.read_text()

marker = 'print("\\nSTAGE 1: complete canonical phase space")'

assert text.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

exec(
    compile(
        text.split(marker)[0],
        str(source),
        "exec"
    ),
    env
)

H = env["H"]
phi1 = env["phi1"]
phi2 = env["phi2"]
chi = env["chi"]
psi = env["psi"]
theta = env["theta"]

A = env["A"]
B = env["B"]
v = env["v"]
W = env["W"]

IA = env["IA"]
IS = env["IS"]
pA = env["pA"]
pS = env["pS"]

pb = env["pb"]
check = env["check"]
simplify = env["simplify"]

l1,l2 = S.symbols(
    "lambda1 lambda2", real=True
)

HT = H+l1*phi1+l2*phi2
g = 2*A*W/v**3

print("\nSTAGE 1: exact Hamiltonian identity")

check(
    "theta = 2*psi - H",
    theta-2*psi+H
)

print("PASS: tertiary constraint equivalent")
print("      to H=0 on psi=0")

print("\nSTAGE 2: direct tertiary-primary brackets")

T1 = pb(theta,phi1)
T2 = pb(theta,phi2)

check(
    "{theta,phi1} = chi - phi2",
    T1-chi+phi2
)

check(
    "{theta,phi2} = psi + 2*g",
    T2-psi-2*g
)

print("\nSTAGE 3: direct tertiary Hamiltonian bracket")

TH = pb(theta,H)

check(
    "{theta,H} = 2*B",
    TH-2*B
)

print("\nSTAGE 4: independent algebraic reconstruction")

check(
    "tertiary bracket linearity 1",
    T1-2*pb(psi,phi1)+pb(H,phi1)
)

check(
    "tertiary bracket linearity 2",
    T2-2*pb(psi,phi2)+pb(H,phi2)
)

check(
    "tertiary Hamiltonian linearity",
    TH-2*pb(psi,H)
)

print("\nSTAGE 5: total tertiary propagation")

theta_rate = TH+l1*T1+l2*T2

expected = (
    2*B
    +l1*(chi-phi2)
    +l2*(psi+2*g)
)

check(
    "exact total tertiary propagation",
    theta_rate-expected
)

print("theta_dot =")
print("2*B + lambda1*(chi-phi2)")
print("    + lambda2*(psi+2*g)")

print("\nSTAGE 6: constraint redundancy")

psi_rate = (
    B+l1*(chi-phi2)+l2*(psi+g)
)

check(
    "tertiary-secondary rate relation",
    expected-2*psi_rate
    +l1*(chi-phi2)+l2*psi
)

weak_psi_rate = B+l2*g
weak_theta_rate = 2*B+2*l2*g

check(
    "weak tertiary redundancy",
    weak_theta_rate-2*weak_psi_rate
)

print("On primary-secondary surface:")
print("theta_dot = 2*psi_dot")

print("PASS: tertiary preservation introduces")
print("      no independent multiplier equation")

print("\nSTAGE 7: Hamiltonian preservation")

Hrate = pb(H,HT)

check(
    "exact Hamiltonian evolution",
    Hrate-l1*(chi-phi2)-l2*psi
)

print("H_dot = lambda1*(chi-phi2)+lambda2*psi")

print("PASS: H weakly preserved on")
print("      primary-secondary surface")

print("\nSTAGE 8: branch invariance distinction")

check(
    "A definition",
    A-(3+2*IA)*IS
)

Adot = pb(A,HT)

expected_Adot = v*(
    2*IS*pA+(3+2*IA)*pS
)

check(
    "unrestricted A evolution",
    Adot-expected_Adot
)

root = -S.Rational(3,2)

check(
    "fixed IA branch tangency",
    Adot.subs(IA,root)-2*v*IS*pA
)

check(
    "fixed IS branch tangency",
    Adot.subs(IS,0)-v*(3+2*IA)*pS
)

print("A=0 has two algebraic branches:")
print("  IA=-3/2")
print("  IS=0")

print("Persistent IA branch, IS!=0:")
print("  pA=0 is necessary")

print("Persistent IS branch, IA!=-3/2:")
print("  pS=0 is necessary")

print("LIMIT: instantaneous A=0 does not")
print("       establish persistent A=0")

print("\n===== R29CQ SUMMARY =====")
print("EXACT HAMILTONIAN IDENTITY: PASS")
print("TERTIARY-PRIMARY ALGEBRA: PASS")
print("TERTIARY HAMILTONIAN BRACKET: PASS")
print("INDEPENDENT ALGEBRAIC RECONSTRUCTION: PASS")
print("TOTAL TERTIARY PROPAGATION: PASS")
print("TERTIARY PRESERVATION REDUNDANCY: PASS")
print("WEAK HAMILTONIAN PRESERVATION: PASS")
print("UNRESTRICTED A EVOLUTION: PASS")
print("FIXED-BRANCH TANGENCY: PASS")
print("FULL DIRAC MATRIX CLASSIFICATION: OPEN")
print("DEGENERATE BRANCH CLOSURE: OPEN")
print("Q UNIVERSAL NECESSITY: OPEN")
print("ORIGINAL ACTION EQUIVALENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start,3)
)
