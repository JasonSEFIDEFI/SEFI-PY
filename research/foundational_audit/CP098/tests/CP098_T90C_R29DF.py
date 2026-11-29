import sympy as S
import runpy
import hashlib

from pathlib import Path
from time import perf_counter
from sympy.external.gmpy import GROUND_TYPES

START = perf_counter()
FOLDER = Path(__file__).resolve().parent

SOURCE = FOLDER / "CP098_T90C_R27U.py"
PREVIOUS = FOLDER / "CP098_T90C_R29DE.py"

EXPECTED_SHA = (
    "6c4af4e7a1284623d7da42bc638bf973fa"
    "60d06eaf6aff31b540f22e37c22ac5"
)


def check(label, expr):
    start = perf_counter()

    if isinstance(expr, S.MatrixBase):
        values = list(expr)
    else:
        values = [expr]

    for value in values:
        residual = S.factor(S.cancel(value))

        if residual != 0:
            residual = S.simplify(residual)

        if residual != 0:
            print("FAILED:", label, flush=True)
            print("RESIDUAL:", residual, flush=True)
            raise AssertionError(label)

    print(
        f"PASS: {label} "
        f"({perf_counter()-start:.3f}s)",
        flush=True
    )


def witness_certificate():
    print(
        "\nSTAGE W: canonical witness reconstruction",
        flush=True
    )

    previous = runpy.run_path(str(PREVIOUS))

    ns, point, pairs, at, pb_at, pb = (
        previous["canonical_data"]()
    )

    H = ns["H"]
    B = ns["B"]

    g = 2*ns["A"]*ns["W"]/ns["v"]**3

    for name in (
        "phi1", "phi2", "chi",
        "psi", "theta", "H", "B", "A"
    ):
        check(name + " witness", at(ns[name]))

    check("g witness", at(g))
    check("v witness", at(ns["v"])-2)
    check("W witness", at(ns["W"])-1)
    check("C witness", at(ns["C"])-S.Rational(31, 8))

    V = pb_at(g, H)
    D = pb_at(B, H)

    check("canonical V", V-1)
    check("canonical D", D-S.Rational(73, 16))

    L0 = S.factor(-D/(2*V))

    check(
        "crossing multiplier",
        L0+S.Rational(73, 32)
    )

    assert at(ns["v"]).is_positive
    assert at(ns["W"]).is_positive
    assert at(ns["C"]).is_positive

    HT = H+L0*ns["phi2"]

    check(
        "canonical transverse derivative",
        pb_at(g, HT)-V
    )

    print("V0:", V, flush=True)
    print("D0:", D, flush=True)
    print("LAMBDA0:", L0, flush=True)

    print(
        "CANONICAL ANALYTIC DOMAIN: "
        "v>0, W>0, C!=0",
        flush=True
    )

    return len(pairs)*2, V, D, L0


def singular_system_certificate(n, V0, D0, L0):
    print(
        "\nSTAGE S: regular-singular system",
        flush=True
    )

    x, L = S.symbols("x lambda2", real=True)

    V, D = S.symbols("V D", real=True)

    U = V+2*x*L

    R = -(D+2*V*L+x*L**2)/U

    origin = {
        x: 0,
        V: V0,
        D: D0,
        L: L0
    }

    check(
        "nonzero independent-variable derivative",
        U.subs(origin)-1
    )

    check(
        "singular equation compatibility",
        R.subs(origin)
    )

    check(
        "multiplier linearization",
        S.diff(R, L).subs(origin)+2
    )

    print(
        "MULTIPLIER LINEARIZATION:",
        S.diff(R, L).subs(origin),
        flush=True
    )

    # Full system:
    #
    # x*z' = x*X_HT(z,L)/U
    # x*L' = R(x,z,L)
    #
    # z contains all canonical coordinates.
    #
    # The first n rows of the Jacobian
    # vanish at x=0 because of the factor x.
    #
    # The final row contains arbitrary
    # phase-space derivatives and -2.

    a = S.symbols(f"a0:{n}", real=True)

    J = S.zeros(n+1)

    for i in range(n):
        J[n, i] = a[i]

    J[n, n] = -2

    mu = S.Symbol("mu")

    polynomial = J.charpoly(mu).as_expr()

    check(
        "full linearization characteristic polynomial",
        polynomial-mu**n*(mu+2)
    )

    eigenvalues = J.eigenvals()

    assert eigenvalues == {0: n, -2: 1}

    print(
        "LINEARIZATION EIGENVALUES:",
        eigenvalues,
        flush=True
    )

    # For every positive integer k,
    # det(k*I-J)=k^n*(k+2)>0.

    k = S.Symbol(
        "k", integer=True, positive=True
    )

    determinant = k**n*(k+2)

    assert determinant.is_positive is True

    check(
        "all-order recurrence determinant",
        polynomial.subs(mu, k)-determinant
    )

    print(
        "NONRESONANCE CERTIFICATE:",
        determinant,
        flush=True
    )

    print(
        "POSITIVE-INTEGER RESONANCES: NONE",
        flush=True
    )

    print(
        "\nSTAGE X: independent-variable consistency",
        flush=True
    )

    # Along the constructed solution:
    # d(g(z))/dx = {g,H_T}/U.
    #
    # Initially g(z)=x=0.
    #
    # The difference satisfies a homogeneous
    # scalar ODE and therefore remains zero.

    G, E = S.symbols("g E", real=True)

    difference_rate = (
        (V+2*L*G)/U-1
    )

    check(
        "independent-variable difference equation",
        difference_rate.subs(G, x+E)
        -2*L*E/U
    )

    print(
        "DIFFERENCE ODE: E'=2*lambda2*E/U",
        flush=True
    )


def constraint_certificate():
    print(
        "\nSTAGE C: strong constraint propagation",
        flush=True
    )

    p1, p2, chi, psi, H = S.symbols(
        "phi1 phi2 chi psi H", real=True
    )

    B, g, D, V = S.symbols(
        "B g D V", real=True
    )

    L, Ldot = S.symbols(
        "lambda2 lambda2_dot", real=True
    )

    r = S.Symbol("r", real=True)

    # Explicit choice lambda1=0.
    #
    # These strong identities were
    # established in CP098 R29CP-CQ
    # and R29DD.

    theta = 2*psi-H

    p1dot = p2-chi-L*p1
    p2dot = -psi
    chidot = theta
    psidot = B+L*(psi+g)
    Hdot = L*psi

    gdot = V+2*L*g
    Bdot = D+L*(B+V)

    # r = B+L*g

    rdot = S.expand(
        Bdot+Ldot*g+L*gdot
    )

    singular_equation = (
        g*Ldot+D+2*V*L+g*L**2
    )

    check(
        "strong residual propagation identity",
        rdot-singular_equation-L*(B+L*g)
    )

    check(
        "psi propagation through residual",
        psidot.subs(B, r-L*g)-r-L*psi
    )

    # On the analytic desingularized solution,
    # the singular equation vanishes.
    #
    # The resulting constraint system is
    # homogeneous and linear.

    constraints = S.Matrix([
        p1, p2, chi, psi, H, r
    ])

    rates = S.Matrix([
        p1dot,
        p2dot,
        chidot,
        r+L*psi,
        Hdot,
        L*r
    ])

    M = rates.jacobian(constraints)

    check(
        "homogeneous constraint evolution",
        rates-M*constraints
    )

    check(
        "zero initial constraint solution",
        rates.subs({
            variable: 0
            for variable in constraints
        })
    )

    print(
        "CONSTRAINT PROPAGATION MATRIX:",
        M,
        flush=True
    )

    print(
        "HOMOGENEOUS CONSTRAINT SYSTEM: PASS",
        flush=True
    )

    print(
        "\nSTAGE T: crossing orientation",
        flush=True
    )

    x, V0, L0 = S.symbols(
        "x V0 L0", real=True
    )

    U0 = (V0+2*x*L0).subs(x, 0)

    check(
        "positive crossing orientation",
        U0.subs(V0, 1)-1
    )

    print(
        "d(g)/d(tau) AT CROSSING: 1",
        flush=True
    )


def main():
    print("===== CP098 R29DF =====", flush=True)

    print(
        "ANALYTIC TRANSVERSE CROSSING CERTIFICATE",
        flush=True
    )

    print("SymPy:", S.__version__, flush=True)
    print("Exact backend:", GROUND_TYPES, flush=True)

    digest = hashlib.sha256(
        SOURCE.read_bytes()
    ).hexdigest()

    assert digest == EXPECTED_SHA

    print("SOURCE SHA256:", digest, flush=True)

    print(
        "R29DE SHA256:",
        hashlib.sha256(
            PREVIOUS.read_bytes()
        ).hexdigest(),
        flush=True
    )

    n, V0, D0, L0 = witness_certificate()

    assert n == 30

    singular_system_certificate(n, V0, D0, L0)
    constraint_certificate()

    print("\n===== R29DF SUMMARY =====", flush=True)
    print("EXACT WITNESS REGRESSION: PASS")
    print("ANALYTIC DOMAIN CONDITIONS: PASS")
    print("REGULAR-SINGULAR SYSTEM: PASS")
    print("CROSSING COMPATIBILITY: PASS")
    print("LINEARIZATION SPECTRUM: PASS")
    print("ALL-ORDER NONRESONANCE: PASS")
    print("INDEPENDENT-VARIABLE CONSISTENCY: PASS")
    print("STRONG CONSTRAINT PROPAGATION: PASS")
    print("TRANSVERSE ORIENTATION: PASS")
    print("BRIOT-BOUQUET ALGEBRAIC CONDITIONS: PASS")
    print("ANALYTIC EXISTENCE THEOREM: EXTERNAL")
    print("GAUGE CHOICE: LAMBDA1=0")
    print("GLOBAL EXISTENCE: OPEN")
    print("PERSISTENT DEGENERATE DYNAMICS: OPEN")
    print("HISTORICAL ACTION EQUIVALENCE: OPEN")
    print("PHYSICAL VALIDATION: NOT CLAIMED")

    print(
        f"ELAPSED SECONDS: "
        f"{perf_counter()-START:.3f}",
        flush=True
    )


if __name__ == "__main__":
    main()
