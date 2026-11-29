import sympy as S
import runpy
import contextlib
import io
import hashlib
import multiprocessing as mp
import os

from pathlib import Path
from functools import lru_cache
from time import perf_counter
from sympy.external.gmpy import GROUND_TYPES

START = perf_counter()
FOLDER = Path(__file__).resolve().parent
SOURCE = FOLDER / "CP098_T90C_R27U.py"

EXPECTED_SHA = (
    "6c4af4e7a1284623d7da42bc638bf973fa"
    "60d06eaf6aff31b540f22e37c22ac5"
)


def check(label, expr):
    start = perf_counter()

    residual = S.factor_terms(expr)

    if residual != 0:
        numerator = S.fraction(
            S.together(residual)
        )[0]

        residual = S.simplify(
            S.expand(numerator)
        )

    if residual != 0:
        print("FAILED:", label, flush=True)
        print("RESIDUAL:", residual, flush=True)
        raise AssertionError(label)

    print(
        f"PASS: {label} "
        f"({perf_counter()-start:.3f}s)",
        flush=True
    )


def canonical_data():
    with contextlib.redirect_stdout(io.StringIO()):
        ns = runpy.run_path(str(SOURCE))

    X = S.Matrix(S.symbols("X0:4", real=True))

    pairs = (
        list(zip(X, ns["p0"]))
        + list(zip(ns["u"], ns["p1"]))
        + list(zip(ns["q"], ns["P"]))
        + [
            (ns["IA"], ns["pA"]),
            (ns["IS"], ns["pS"]),
            (ns["IW"], ns["pW"])
        ]
    )

    assert len(pairs) == 15

    @lru_cache(maxsize=None)
    def derivative(expr, variable):
        return S.diff(expr, variable)

    def pb(f, g):
        return S.Add(*[
            derivative(f, x)*derivative(g, p)
            - derivative(f, p)*derivative(g, x)
            for x, p in pairs
        ])

    return ns, pb


def pin(core):
    os.sched_setaffinity(0, {core})


def first_worker(core):
    pin(core)

    print(
        "STAGE P1: first-primary degeneracy algebra",
        flush=True
    )

    ns, pb = canonical_data()

    H = ns["H"]
    phi1 = ns["phi1"]
    phi2 = ns["phi2"]
    chi = ns["chi"]
    psi = ns["psi"]
    theta = ns["theta"]
    B = ns["B"]

    g = 2*ns["A"]*ns["W"]/ns["v"]**3

    check(
        "g with phi1",
        pb(g, phi1)
    )

    check(
        "psi with phi1",
        pb(psi, phi1)-chi+phi2
    )

    check(
        "B with phi1",
        pb(B, phi1)-theta+psi+3*g
    )

    print("FIRST WORKER: PASS", flush=True)


def second_worker(core):
    pin(core)

    print(
        "STAGE P2: second-primary degeneracy algebra",
        flush=True
    )

    ns, pb = canonical_data()

    H = ns["H"]
    phi2 = ns["phi2"]
    psi = ns["psi"]
    B = ns["B"]

    g = 2*ns["A"]*ns["W"]/ns["v"]**3

    check(
        "g with phi2",
        pb(g, phi2)-2*g
    )

    check(
        "psi with phi2",
        pb(psi, phi2)-psi-g
    )

    V = pb(g, H)

    check(
        "B with phi2",
        pb(B, phi2)-B-V
    )

    print("SECOND WORKER: PASS", flush=True)


def preservation_certificate():
    print(
        "\nSTAGE D1: exact preservation identities",
        flush=True
    )

    phi1, phi2, chi, psi, theta = S.symbols(
        "phi1 phi2 chi psi theta",
        real=True
    )

    B, g, D, V = S.symbols(
        "B g D V", real=True
    )

    l1, l2, dl1, dl2 = S.symbols(
        "lambda1 lambda2 dlambda1 dlambda2",
        real=True
    )

    psi_dot = (
        B
        + l1*(chi-phi2)
        + l2*(psi+g)
    )

    chi_dot = theta-l1*phi1

    phi2_dot = -psi+l1*phi1

    g_dot = V+2*l2*g

    B_dot = (
        D
        + l1*(theta-psi-3*g)
        + l2*(B+V)
    )

    primary_secondary = {
        phi1: 0,
        phi2: 0,
        chi: 0,
        psi: 0,
        theta: 0
    }

    degenerate = {
        **primary_secondary,
        B: 0,
        g: 0
    }

    check(
        "weak first preservation equation",
        psi_dot.subs(primary_secondary)
        -B-l2*g
    )

    check(
        "degenerate g derivative",
        g_dot.subs(degenerate)-V
    )

    check(
        "degenerate B derivative",
        B_dot.subs(degenerate)-D-l2*V
    )

    # Differentiate the complete strong expression
    # before imposing any constraints.

    psi_ddot = (
        B_dot
        + dl1*(chi-phi2)
        + l1*(chi_dot-phi2_dot)
        + dl2*(psi+g)
        + l2*(psi_dot+g_dot)
    )

    reduced = S.expand(
        psi_ddot.subs(degenerate)
    )

    check(
        "second preservation at degeneracy",
        reduced-D-2*l2*V
    )

    print(
        "SECOND PRESERVATION:", reduced,
        flush=True
    )

    print(
        "\nSTAGE D2: persistent degenerate sector",
        flush=True
    )

    check(
        "persistent degeneracy requires D=0",
        reduced.subs(V, 0)-D
    )

    check(
        "persistent B preservation",
        B_dot.subs(degenerate).subs(V, 0)-D
    )

    print(
        "NECESSARY PERSISTENT CONDITIONS: "
        "g=B=V=D=0",
        flush=True
    )

    print(
        "\nSTAGE D3: transverse crossing condition",
        flush=True
    )

    multiplier = -D/(2*V)

    check(
        "transverse crossing multiplier",
        reduced.subs(l2, multiplier)
    )

    check(
        "transverse derivative of g",
        g_dot.subs(degenerate)-V
    )

    check(
        "transverse derivative of B",
        B_dot.subs(degenerate)
        .subs(l2, multiplier)-D/2
    )

    print(
        "CROSSING MULTIPLIER:", multiplier,
        flush=True
    )

    print(
        "\nSTAGE D4: regular multiplier limit",
        flush=True
    )

    t = S.Symbol("t", real=True)

    V0 = S.Symbol("V0", real=True, nonzero=True)
    D0 = S.Symbol("D0", real=True)

    B2, g2 = S.symbols(
        "B2 g2", real=True
    )

    # Local differentiable crossing expansion.

    g_local = V0*t+g2*t**2
    B_local = D0*t/2+B2*t**2

    regular_multiplier = S.cancel(
        -B_local/g_local
    )

    crossing_limit = S.limit(
        regular_multiplier, t, 0
    )

    check(
        "regular multiplier crossing limit",
        crossing_limit+D0/(2*V0)
    )

    print(
        "CROSSING LIMIT:", crossing_limit,
        flush=True
    )

    print(
        "\nSTAGE D5: obstruction classification",
        flush=True
    )

    Dnz = S.Symbol(
        "D_nonzero", real=True, nonzero=True
    )

    obstruction = reduced.subs({
        V: 0,
        D: Dnz
    })

    check(
        "zero-V obstruction independent of multiplier",
        obstruction-Dnz
    )

    assert obstruction.is_zero is False

    print(
        "V=0 AND D!=0: "
        "SECOND PRESERVATION IMPOSSIBLE",
        flush=True
    )

    print(
        "V!=0: NECESSARY MULTIPLIER DETERMINED",
        flush=True
    )

    print(
        "V=D=0: HIGHER PRESERVATION REQUIRED",
        flush=True
    )


def main():
    print("===== CP098 R29DD =====", flush=True)

    print(
        "DEGENERATE CONSTRAINT PRESERVATION",
        flush=True
    )

    print("SymPy:", S.__version__, flush=True)
    print("Exact backend:", GROUND_TYPES, flush=True)

    digest = hashlib.sha256(
        SOURCE.read_bytes()
    ).hexdigest()

    print("SOURCE SHA256:", digest, flush=True)

    assert digest == EXPECTED_SHA

    cores = sorted(os.sched_getaffinity(0))

    print("AVAILABLE CORES:", cores, flush=True)

    ctx = mp.get_context("fork")

    workers = [
        ctx.Process(
            target=first_worker,
            args=(cores[0],)
        ),
        ctx.Process(
            target=second_worker,
            args=(cores[min(1, len(cores)-1)],)
        )
    ]

    for worker in workers:
        worker.start()

    for worker in workers:
        worker.join()

    for worker in workers:
        assert worker.exitcode == 0, (
            worker.pid, worker.exitcode
        )

    preservation_certificate()

    print("\n===== R29DD SUMMARY =====", flush=True)
    print("CANONICAL DEGENERACY ALGEBRA: PASS")
    print("STRONG SECOND PRESERVATION: PASS")
    print("PERSISTENT DEGENERACY CONDITIONS: PASS")
    print("TRANSVERSE CROSSING CONDITION: PASS")
    print("CONDITIONAL MULTIPLIER LIMIT: PASS")
    print("SECOND-ORDER OBSTRUCTION: PASS")
    print("ACTUAL CROSSING EXISTENCE: OPEN")
    print("HIGHER DEGENERATE PRESERVATION: OPEN")
    print("HISTORICAL ACTION EQUIVALENCE: OPEN")
    print("PHYSICAL VALIDATION: NOT CLAIMED")

    print(
        f"ELAPSED SECONDS: "
        f"{perf_counter()-START:.3f}",
        flush=True
    )


if __name__ == "__main__":
    main()
