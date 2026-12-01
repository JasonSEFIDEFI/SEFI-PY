import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter
from math import factorial

start = perf_counter()

print("===== CP098 R29EW =====")
print("LOCAL GEOMETRIC OBSTRUCTION THEOREM")
print("SymPy:", S.__version__)


def check(label, condition):

    assert condition, label
    print("PASS:", label, flush=True)


print("\nSTAGE 1: verified EV reconstruction")

source = Path(__file__).resolve().with_name(
    "CP098_T90C_R29EV.py"
)

raw = source.read_bytes()

check(
    "EV source integrity",
    hashlib.sha256(raw).hexdigest() ==
    (
        "2ac435772124c45c03fe6ea3fe0275"
        "b1a1db939fc5edae40af7fd2d08ff585c4"
    )
)

marker = (
    'print("\\nSTAGE 9: '
    'interpretation stop-gate")'
)

code = raw.decode()

assert code.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

with contextlib.redirect_stdout(io.StringIO()):
    exec(
        compile(
            code.split(marker, 1)[0],
            str(source),
            "exec"
        ),
        env
    )

check(
    "EV obstruction reproduced",
    env["survives"] is False
)

mp = env["mp"]
interval = env["interval"]

N0 = env["N0"]
G0 = env["G0"]

third = env["third"]

rjet = env["rjet"]
energy = env["energy"]
cjet = env["cjet"]

jets = env["jets"]
bjet = env["bjet"]
djet = env["djet"]

mul = env["mul"]
add = env["add"]
inv = env["inv"]
scale = env["scale"]

eu = env["env"]

sign_at_root = eu["sign_at_isolated_root"]


def exact_sign(value):

    return sign_at_root(
        value.as_expr(),
        mp,
        interval
    )


print("\nSTAGE 2: exact admissibility")

check("N strictly positive", exact_sign(N0) == 1)
check("gamma strictly positive", exact_sign(G0) == 1)

check(
    "initial determinant zero",
    rjet[0].is_zero
)

check(
    "initial Schur off-diagonal zero",
    bjet[0].is_zero
)

check(
    "initial Schur second diagonal zero",
    djet[0].is_zero
)

check(
    "initial rank-two PSD geometry",
    exact_sign(G0) == 1
    and exact_sign(N0) == 1
)


print("\nSTAGE 3: exact compatibility order")

for order in range(3):

    check(
        f"compatibility order {order} zero",
        cjet[order].is_zero
    )

check(
    "third derivative strictly positive",
    exact_sign(third) == 1
)

check(
    "third derivative coefficient regression",
    scale(cjet[3], factorial(3)) == third
)


print("\nSTAGE 4: general propagation lemma")

# Suppose:
#
# C(t) = c_m*t**m + O(t**(m+1))
#
# R' = L*R - gamma*C
# E' = -N*C
#
# R(0)=0.
#
# The first nonzero coefficients satisfy:
#
# R_(m+1) = -gamma_0*c_m/(m+1)
# E_(m+1) = -N_0*c_m/(m+1)

for m in range(9):

    L = S.symbols(
        f"L0:{m+1}", real=True
    )

    G = S.symbols(
        f"G0:{m+1}", real=True
    )

    N = S.symbols(
        f"N0:{m+1}", real=True
    )

    cm = S.Symbol("cm", real=True)

    R = [S.Integer(0)]*(m+2)
    E = [S.Integer(0)]*(m+2)

    C = [S.Integer(0)]*m+[cm]

    for j in range(m+1):

        r_rhs = sum(
            L[i]*R[j-i]
            -G[i]*C[j-i]
            for i in range(j+1)
        )

        e_rhs = -sum(
            N[i]*C[j-i]
            for i in range(j+1)
        )

        R[j+1] = S.expand(
            r_rhs/(j+1)
        )

        E[j+1] = S.expand(
            e_rhs/(j+1)
        )

    assert all(value == 0 for value in R[:m+1])
    assert all(value == 0 for value in E[:m+1])

    assert S.expand(
        R[m+1]+G[0]*cm/(m+1)
    ) == 0

    assert S.expand(
        E[m+1]+N[0]*cm/(m+1)
    ) == 0

    print(
        "PASS: propagation lemma order",
        m
    )

print(
    "General derivative identity:"
)

print("R^(m+1)(0) = -gamma(0)*C^(m)(0)")
print("E^(m+1)(0) = -N(0)*C^(m)(0)")

print(
    "The arbitrary-order result follows "
    "by coefficient induction."
)


print("\nSTAGE 5: exact fourth-order coefficients")

for order in range(4):

    check(
        f"Gram coefficient {order} zero",
        rjet[order].is_zero
    )

for order in range(1, 4):

    check(
        f"energy coefficient {order} zero",
        energy[order].is_zero
    )

R4 = rjet[4]
E4 = energy[4]

check(
    "Gram fourth-order coefficient",
    add(
        R4,
        scale(mul(G0, third), S.Rational(1,24))
    ).is_zero
)

check(
    "energy fourth-order coefficient",
    add(
        E4,
        scale(mul(N0, third), S.Rational(1,24))
    ).is_zero
)

check(
    "Gram fourth-order coefficient negative",
    exact_sign(R4) == -1
)

check(
    "energy fourth-order coefficient negative",
    exact_sign(E4) == -1
)

check(
    "energy-Gram coefficient ratio",
    add(
        mul(G0, E4),
        -mul(N0, R4)
    ).is_zero
)


print("\nSTAGE 6: Schur complement obstruction")

# Schur block:
#
# S = [[gamma,b],[b,d]]
#
# For gamma>0:
#
# S PSD iff d-b**2/gamma >= 0.
#
# det(S) = gamma*d-b**2.

g, b, d = S.symbols(
    "g b d", real=True
)

x, y = S.symbols(
    "x y", real=True
)

Schur = S.Matrix([
    [g,b],
    [b,d]
])

vector = S.Matrix([x,y])

quadratic = (
    vector.T*Schur*vector
)[0]

completed = (
    g*(x+b*y/g)**2
    +(d-b**2/g)*y**2
)

check(
    "Schur quadratic completion",
    S.cancel(quadratic-completed) == 0
)

negative_direction = S.Matrix([
    -b/g,
    1
])

value = (
    negative_direction.T
    *Schur
    *negative_direction
)[0]

check(
    "exact negative-direction identity",
    S.cancel(
        value-(g*d-b**2)/g
    ) == 0
)

schur_coefficient = mul(
    R4,
    inv(G0)
)

check(
    "Schur leading coefficient",
    add(
        schur_coefficient,
        scale(third, S.Rational(1,24))
    ).is_zero
)

check(
    "Schur leading coefficient negative",
    exact_sign(schur_coefficient) == -1
)

print(
    "For sufficiently small nonzero t:"
)

print("gamma(t) > 0")
print("R(t) < 0")
print("d(t)-b(t)^2/gamma(t) < 0")

print(
    "The reconstructed Gram matrix "
    "is not positive semidefinite."
)


print("\nSTAGE 7: reversing symmetry")

alpha = env["alpha"]
ps = env["ps"]
pw = env["pw"]

odd = {alpha,ps,pw}

for variable, jet in jets.items():

    for order, coefficient in enumerate(jet):

        forbidden = (
            order % 2 == 0
            if variable in odd
            else order % 2 == 1
        )

        if forbidden:

            assert coefficient.is_zero

for order in (1,3):

    assert rjet[order].is_zero
    assert energy[order].is_zero
    assert djet[order].is_zero

for order in (0,2,4):

    assert bjet[order].is_zero

print("PASS: exact trajectory jet parity")
print("PASS: determinant and energy even")
print("PASS: Schur off-diagonal odd")


print("\nSTAGE 8: approximate coefficient report")

midpoint = sum(interval)/2

for label, value in (
    ("N", N0),
    ("gamma", G0),
    ("C third derivative", third),
    ("Gram t^4 coefficient", R4),
    ("Energy t^4 coefficient", E4),
    ("Schur t^4 coefficient", schur_coefficient)
):

    print(
        label,
        "=",
        S.N(
            value.as_expr().subs(
                mp.gen,
                midpoint
            ),
            15
        )
    )

print(
    "Approximate values are descriptive; "
    "all signs were certified exactly."
)


print("\nSTAGE 9: theorem and scope")

print(
    "For an analytic reconstructed "
    "trajectory with initial R=0, "
    "positive gamma and N, and first "
    "nonvanishing compatibility derivative "
    "of order m, the first nonvanishing "
    "Gram and energy derivatives occur "
    "at order m+1."
)

print(
    "For odd m and positive compatibility "
    "derivative, the Gram determinant "
    "becomes negative in both time "
    "directions."
)

print(
    "For even m, the leading determinant "
    "term changes sign across the "
    "initial state."
)

print(
    "For the EU algebraic state, "
    "m=3 and the derivative is positive."
)

print(
    "Hence no persistent PSD canonical "
    "trajectory can pass through this "
    "specific state."
)

print(
    "The reconstructed rational field "
    "is locally analytic on the positive "
    "regular domain established in ER."
)

print(
    "The theorem does not classify "
    "all possible initial states."
)

print(
    "Persistent existence elsewhere "
    "remains open."
)


print("\n===== R29EW SUMMARY =====")

print("SOURCE INTEGRITY: PASS")
print("EV INDEPENDENT RECONSTRUCTION: PASS")
print("EXACT INITIAL ADMISSIBILITY: PASS")
print("COMPATIBILITY ORDER: 3")
print("GENERAL PROPAGATION LEMMA: VERIFIED")
print("FOURTH-ORDER GRAM COEFFICIENT: NEGATIVE")
print("FOURTH-ORDER ENERGY COEFFICIENT: NEGATIVE")
print("SCHUR COMPLEMENT OBSTRUCTION: PASS")
print("REVERSING SYMMETRY: PASS")
print("TWO-SIDED LOCAL OBSTRUCTION: ESTABLISHED")
print("EU STATE PERSISTENT EXISTENCE: EXCLUDED")
print("GENERAL PERSISTENT EXISTENCE: OPEN")
print("GLOBAL CLASSIFICATION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
