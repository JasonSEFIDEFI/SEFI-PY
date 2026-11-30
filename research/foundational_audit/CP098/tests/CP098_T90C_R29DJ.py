"""
CP098 R29DJ
Numerical reconstruction of the canonical crossing.

Original R27U Hamiltonian.
Exact initial data and Taylor coefficients from R29DI.

Integrate both sides of x=g=0 using the regular-singular
system, without evaluating its singular RHS at x=0.

Numerical convergence evidence, not an existence proof.
"""

import sympy as S
import numpy as np

from scipy.integrate import solve_ivp
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DJ =====")
print("INDEPENDENT NUMERICAL CROSSING RECONSTRUCTION")
print("SymPy:", S.__version__)
print("NumPy:", np.__version__)

folder = Path(__file__).parent

# ---------------------------------------------------
# STAGE 1: load canonical definitions and witness
# ---------------------------------------------------

print("\nSTAGE 1: canonical source reconstruction")

source = folder/"CP098_T90C_R29DI.py"
text = source.read_text()

marker = 'print("\\nSTAGE 2: exact local gradients and Hessians")'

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

z = env["z"]
point = env["point"]
Omega = env["Omega"]

H = env["H"]
B = env["B"]
g = env["g"]

phi1 = env["phi1"]
phi2 = env["phi2"]
chi = env["chi"]
psi = env["psi"]
theta = env["theta"]

v = env["v"]
W = env["W"]
C = env["C"]

assert len(z) == 30

Om = np.asarray(Omega,dtype=float)

z0 = np.array(
    [float(point[a]) for a in z]
)

l0 = -73/32
l1 = 20687/3072

# Exact R29DI coefficients in canonical source order.

z1 = np.array([
    2,0,0,0,
    0,1,0,0,
    0,-73/32,0,0,
    2,0,0,
    0,0,0,0,
    0,-1,0,0,
    0,0,0,0,
    11/4,-2,-2
],dtype=float)

z2 = np.array([
    51/8,1/2,0,0,
    0,131/64,0,0,
    0,-4001/3072,0,0,
    73/8,-2,-2,
    0,0,0,0,
    1/2,-73/32,0,0,
    0,0,0,0,
    939/128,-53/8,-51/8
],dtype=float)

assert z0.shape == z1.shape == z2.shape == (30,)

print("CANONICAL PHASE DIMENSION: 30")
print("AUGMENTED DIMENSION: 31")
print("INITIAL MULTIPLIER:",l0)
print("FIRST MULTIPLIER COEFFICIENT:",l1)


# ---------------------------------------------------
# STAGE 2: numerical canonical kernels
# ---------------------------------------------------

print("\nSTAGE 2: compile numerical canonical kernels")


def gradient(expr):

    return S.Matrix([
        S.diff(expr,a)
        if expr.has(a) else S.Integer(0)
        for a in z
    ])


def compile_gradient(label,expr):

    print("Compiling gradient:",label,flush=True)

    grad = gradient(expr)

    fn = S.lambdify(
        z,grad,
        modules="numpy",
        cse=True
    )

    def evaluate(state):

        return np.asarray(
            fn(*state),dtype=float
        ).reshape(30)

    return evaluate


gradH = compile_gradient("H",H)
gradB = compile_gradient("B",B)
gradg = compile_gradient("g",g)
gradp = compile_gradient("phi2",phi2)

labels = [
    "phi1","phi2","chi","psi",
    "H","theta","g","B","v","W","C"
]

expressions = [
    phi1,phi2,chi,psi,
    H,theta,g,B,v,W,C
]

observables = S.lambdify(
    z,S.Matrix(expressions),
    modules="numpy",
    cse=True
)


def observe(state):

    return np.asarray(
        observables(*state),dtype=float
    ).reshape(len(labels))


def canonical(state,lam):

    gh = gradH(state)
    gp = gradp(state)

    XH = Om @ gh
    XP = Om @ gp

    F = XH + lam*XP

    V = float(gradg(state) @ XH)
    D = float(gradB(state) @ XH)

    return F,V,D


F0,V0,D0 = canonical(z0,l0)

np.testing.assert_allclose(
    V0,1,rtol=0,atol=1e-12
)

np.testing.assert_allclose(
    D0,73/16,rtol=0,atol=1e-12
)

np.testing.assert_allclose(
    F0,z1,rtol=0,atol=1e-12
)

np.testing.assert_allclose(
    observe(z0)[:8],
    np.zeros(8),
    rtol=0,atol=1e-12
)

print("INITIAL CANONICAL VECTOR FIELD: PASS")
print("INITIAL V AND D REGRESSION: PASS")
print("INITIAL CONSTRAINT REGRESSION: PASS")


# ---------------------------------------------------
# STAGE 3: regular-singular evolution
# ---------------------------------------------------

print("\nSTAGE 3: regular-singular evolution")


def rhs(x,y):

    if x == 0:
        raise RuntimeError(
            "Singular coordinate evaluated at zero"
        )

    state = y[:30]
    lam = y[30]

    F,V,D = canonical(state,lam)

    U = V + 2*x*lam

    if abs(U) < 1e-8:
        raise RuntimeError(
            "Transversality lost"
        )

    phase_rate = F/U

    multiplier_rate = -(
        D+2*V*lam+x*lam**2
    )/(x*U)

    result = np.concatenate([
        phase_rate,
        [multiplier_rate]
    ])

    if not np.all(np.isfinite(result)):
        raise RuntimeError(
            "Nonfinite canonical derivative"
        )

    return result


def initial_jet(x):

    state = z0 + z1*x + z2*x*x
    lam = l0 + l1*x

    return np.concatenate([
        state,[lam]
    ])


def diagnostics(x,y):

    values = observe(y[:30])

    constraints = np.max(
        np.abs(values[:6])
    )

    coordinate_error = abs(values[6]-x)

    multiplier_error = abs(
        values[7]+y[30]*values[6]
    )

    assert values[8] > 0
    assert values[9] > 0
    assert abs(values[10]) > 1e-8

    return np.array([
        constraints,
        coordinate_error,
        multiplier_error
    ])


# ---------------------------------------------------
# STAGE 4: integrate both crossing orientations
# ---------------------------------------------------

print("\nSTAGE 4: two-sided numerical reconstruction")

TARGET = 0.01

EPSILONS = [
    1e-3,
    5e-4,
    2.5e-4,
    1.25e-4
]

results = {}

for sign in (-1,1):

    print(
        "\nCROSSING SIDE:",
        "NEGATIVE" if sign < 0 else "POSITIVE"
    )

    records = []

    for eps in EPSILONS:

        xstart = sign*eps
        xend = sign*TARGET

        sol = solve_ivp(
            rhs,
            (xstart,xend),
            initial_jet(xstart),
            method="DOP853",
            rtol=1e-11,
            atol=1e-13,
            dense_output=True,
            max_step=TARGET/20
        )

        assert sol.success,sol.message

        grid = np.linspace(
            xstart,xend,101
        )

        trajectory = sol.sol(grid)

        errors = np.array([
            diagnostics(x,y)
            for x,y in zip(
                grid,trajectory.T
            )
        ])

        maxima = np.max(errors,axis=0)

        endpoint = sol.y[:,-1]

        records.append({
            "eps":eps,
            "endpoint":endpoint,
            "errors":maxima,
            "nfev":sol.nfev
        })

        print(
            f"epsilon={eps:.8e} "
            f"evaluations={sol.nfev}"
        )

        print(
            "  maximum constraint residual:",
            f"{maxima[0]:.12e}"
        )

        print(
            "  maximum coordinate residual:",
            f"{maxima[1]:.12e}"
        )

        print(
            "  maximum multiplier residual:",
            f"{maxima[2]:.12e}"
        )

        print(
            "  endpoint multiplier:",
            f"{endpoint[30]:.12e}"
        )

    results[sign] = records


# ---------------------------------------------------
# STAGE 5: initialization refinement
# ---------------------------------------------------

print("\nSTAGE 5: initialization refinement")

for sign,records in results.items():

    print("\nSIDE:",sign)

    differences = []

    for a,b in zip(records[:-1],records[1:]):

        difference = np.linalg.norm(
            a["endpoint"]-b["endpoint"],
            ord=np.inf
        )

        differences.append(difference)

        print(
            f"epsilon {a['eps']:.4e} "
            f"to {b['eps']:.4e}: "
            f"{difference:.12e}"
        )

    assert np.all(np.isfinite(differences))

    # Allow for the numerical precision floor.
    for old,new in zip(
        differences[:-1],differences[1:]
    ):

        if old > 1e-9:
            assert new < old,(
                "Endpoint refinement failed",
                sign,old,new
            )

        else:
            assert new < 1e-8

    finest = records[-1]

    assert differences[-1] < 1e-6

    assert np.max(
        finest["errors"]
    ) < 1e-7

    print("ENDPOINT REFINEMENT: PASS")
    print("FINEST CONSTRAINT TOLERANCE: PASS")


# ---------------------------------------------------
# STAGE 6: independent integration tolerance
# ---------------------------------------------------

print("\nSTAGE 6: solver tolerance refinement")

for sign,records in results.items():

    eps = EPSILONS[-1]

    refined = solve_ivp(
        rhs,
        (sign*eps,sign*TARGET),
        initial_jet(sign*eps),
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
        max_step=TARGET/40
    )

    assert refined.success,refined.message

    difference = np.linalg.norm(
        refined.y[:,-1]
        - records[-1]["endpoint"],
        ord=np.inf
    )

    print(
        f"SIDE {sign}: "
        f"tolerance difference={difference:.12e}"
    )

    assert difference < 1e-8

    print("SOLVER TOLERANCE REFINEMENT: PASS")


# ---------------------------------------------------
# STAGE 7: compare exact local trajectory jet
# ---------------------------------------------------

print("\nSTAGE 7: local Taylor consistency")

for sign in (-1,1):

    print("\nSIDE:",sign)

    errors = []

    for target in [0.004,0.002,0.001]:

        xstart = sign*1e-5
        xend = sign*target

        sol = solve_ivp(
            rhs,
            (xstart,xend),
            initial_jet(xstart),
            method="DOP853",
            rtol=1e-12,
            atol=1e-14,
            max_step=target/20
        )

        assert sol.success,sol.message

        numerical = sol.y[:,-1]

        predicted = initial_jet(xend)

        phase_error = np.linalg.norm(
            numerical[:30]-predicted[:30],
            ord=np.inf
        )

        multiplier_error = abs(
            numerical[30]-predicted[30]
        )

        errors.append([
            phase_error,multiplier_error
        ])

        print(
            f"x={xend:+.6f} "
            f"phase error={phase_error:.12e} "
            f"multiplier error={multiplier_error:.12e}"
        )

    errors = np.array(errors)

    assert np.all(np.isfinite(errors))

    assert np.all(
        errors[1:] < errors[:-1]
    )

    print("LOCAL TAYLOR CONSISTENCY: PASS")


print("\n===== R29DJ SUMMARY =====")
print("ORIGINAL CANONICAL EXPRESSIONS: PASS")
print("EXACT INITIAL DATA REGRESSION: PASS")
print("NEGATIVE-SIDE INTEGRATION: PASS")
print("POSITIVE-SIDE INTEGRATION: PASS")
print("INITIALIZATION REFINEMENT: PASS")
print("SOLVER TOLERANCE REFINEMENT: PASS")
print("NUMERICAL CONSTRAINT PRESERVATION: PASS")
print("INDEPENDENT-VARIABLE CONSISTENCY: PASS")
print("MULTIPLIER RESIDUAL CONTROL: PASS")
print("LOCAL TAYLOR CONSISTENCY: PASS")
print("ANALYTIC DOMAIN PRESERVED AT SAMPLED POINTS")
print("GAUGE: lambda1=0")
print("INTEGRATION INTERVAL: |x| <= 0.01")
print("EXACT ZERO: NOT NUMERICALLY INTEGRATED")
print("NUMERICAL EVIDENCE: NOT EXISTENCE PROOF")
print("GLOBAL EVOLUTION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

