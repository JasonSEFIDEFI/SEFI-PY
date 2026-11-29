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

    if isinstance(expr, S.MatrixBase):
        values = list(expr)
    else:
        values = [expr]

    for value in values:
        residual = S.factor_terms(value)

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
    if core is not None:
        os.sched_setaffinity(0, {core})


def primary_worker(core):
    pin(core)

    print(
        "STAGE P: canonical primary algebra",
        flush=True
    )

    ns, pb = canonical_data()

    H = ns["H"]
    p1 = ns["phi1"]
    p2 = ns["phi2"]
    chi = ns["chi"]

    F = chi + 2*p2

    l1, l2 = S.symbols(
        "lambda1 lambda2", real=True
    )

    HT = H + l1*p1 + l2*p2

    check(
        "primary-primary bracket",
        pb(p1, p2)+p1
    )

    check(
        "primary-Hamiltonian bracket",
        pb(p1, H)-p2+chi
    )

    check(
        "primary-total Hamiltonian bracket",
        pb(p1, HT)-p2+chi+l2*p1
    )

    check(
        "F-primary1 bracket",
        pb(F, p1)-p1
    )

    check(
        "F-primary2 bracket",
        pb(F, p2)
    )

    print("PRIMARY WORKER: PASS", flush=True)


def generator_worker(core):
    pin(core)

    print(
        "STAGE G: canonical generator algebra",
        flush=True
    )

    ns, pb = canonical_data()

    H = ns["H"]
    p1 = ns["phi1"]
    p2 = ns["phi2"]
    chi = ns["chi"]

    F = chi + 2*p2

    l1, l2 = S.symbols(
        "lambda1 lambda2", real=True
    )

    HT = H + l1*p1 + l2*p2

    check(
        "F-Hamiltonian strong identity",
        pb(F, H)+H
    )

    check(
        "F-total Hamiltonian strong identity",
        pb(F, HT)+H-l1*p1
    )

    check(
        "total Hamiltonian antisymmetry",
        pb(HT, HT)
    )

    print("GENERATOR WORKER: PASS", flush=True)


def action_certificate():
    print(
        "\nSTAGE A: exact action variation",
        flush=True
    )

    H, p1, p2, chi = S.symbols(
        "H phi1 phi2 chi", real=True
    )

    l1, l2, dl1, dl2 = S.symbols(
        "lambda1 lambda2 dlambda1 dlambda2",
        real=True
    )

    e0, e1, e2, e3 = S.symbols(
        "epsilon epsilon1 epsilon2 epsilon3",
        real=True
    )

    F = chi + 2*p2
    HT = H + l1*p1 + l2*p2

    G = e0*HT + e1*F + e2*p1

    explicit_dt = (
        e1*HT
        + e0*(dl1*p1 + dl2*p2)
        + e2*F
        + e3*p1
    )

    bracket = (
        e1*(-H + l1*p1)
        + e2*(p2-chi-l2*p1)
    )

    residual = S.expand(
        explicit_dt + bracket
    )

    delta1 = (
        e0*dl1
        + 2*e1*l1
        - e2*l2
        + e3
    )

    delta2 = (
        e0*dl2
        + e1*l2
        + 3*e2
    )

    check(
        "Hamiltonian coefficient cancellation",
        residual.coeff(H)
    )

    check(
        "secondary constraint cancellation",
        residual.coeff(chi)
    )

    check(
        "first multiplier coefficient",
        residual.coeff(p1)-delta1
    )

    check(
        "second multiplier coefficient",
        residual.coeff(p2)-delta2
    )

    check(
        "strong off-shell bulk action identity",
        residual-delta1*p1-delta2*p2
    )

    print("DELTA LAMBDA1:", delta1, flush=True)
    print("DELTA LAMBDA2:", delta2, flush=True)

    print(
        "\nSTAGE U: multiplier uniqueness",
        flush=True
    )

    a, b = S.symbols("a b", real=True)

    alternative = S.Poly(
        residual-a*p1-b*p2,
        p1, p2, H, chi
    )

    equations = alternative.coeffs()

    solutions = S.solve(
        equations, (a, b), dict=True
    )

    assert len(solutions) == 1

    check(
        "unique first multiplier law",
        solutions[0][a]-delta1
    )

    check(
        "unique second multiplier law",
        solutions[0][b]-delta2
    )

    print(
        "\nSTAGE B: canonical boundary identity",
        flush=True
    )

    # Generic canonical pair.
    # All partial derivatives are represented
    # by independent formal symbols.

    P, Qdot, Pdot = S.symbols(
        "P Qdot Pdot", real=True
    )

    Gq, Gp, Gt = S.symbols(
        "Gq Gp Gt", real=True
    )

    Hq, Hp = S.symbols(
        "Hq Hp", real=True
    )

    Gp_dot = S.Symbol("Gp_dot", real=True)
    multiplier_variation = S.Symbol(
        "multiplier_variation", real=True
    )

    # delta Q = Gp
    # delta P = -Gq

    delta_lagrangian = (
        -Gq*Qdot
        + P*Gp_dot
        - Hq*Gp
        + Hp*Gq
        - multiplier_variation
    )

    # Boundary term: P*delta Q - G

    boundary_derivative = (
        Pdot*Gp
        + P*Gp_dot
        - Gt
        - Gq*Qdot
        - Gp*Pdot
    )

    poisson_GH = Gq*Hp-Gp*Hq

    check(
        "generic canonical action variation",
        delta_lagrangian
        - boundary_derivative
        - Gt
        - poisson_GH
        + multiplier_variation
    )

    print(
        "BOUNDARY TERM: sum(P_i*delta Q_i)-G",
        flush=True
    )

    print(
        "\nSTAGE C: canonical composition",
        flush=True
    )

    # Independent descriptors for two
    # infinitesimal reparametrizations.

    tau = S.Symbol("tau", real=True)

    e = S.Function("epsilon")(tau)
    f = S.Function("eta")(tau)

    L1 = S.Function("lambda1")(tau)
    L2 = S.Function("lambda2")(tau)

    def laws(descriptor):
        return (
            descriptor*S.diff(L1, tau)
            + 2*S.diff(descriptor, tau)*L1
            - S.diff(descriptor, tau, 2)*L2
            + S.diff(descriptor, tau, 3),

            descriptor*S.diff(L2, tau)
            + S.diff(descriptor, tau)*L2
            + 3*S.diff(descriptor, tau, 2)
        )

    def variation_of_laws(descriptor, variation):
        V1, V2 = variation

        return (
            descriptor*S.diff(V1, tau)
            + 2*S.diff(descriptor, tau)*V1
            - S.diff(descriptor, tau, 2)*V2,

            descriptor*S.diff(V2, tau)
            + S.diff(descriptor, tau)*V2
        )

    ve = laws(e)
    vf = laws(f)

    ef = variation_of_laws(f, ve)
    fe = variation_of_laws(e, vf)

    # Convention:
    # [delta_e, delta_f] = delta_e delta_f
    #                     - delta_f delta_e

    descriptor = (
        f*S.diff(e, tau)
        - e*S.diff(f, tau)
    )

    expected = laws(descriptor)

    check(
        "lambda1 reparametrization closure",
        S.expand(ef[0]-fe[0]-expected[0])
    )

    check(
        "lambda2 reparametrization closure",
        S.expand(ef[1]-fe[1]-expected[1])
    )


def main():
    print("===== CP098 R29DC =====", flush=True)
    print(
        "HAMILTONIAN ACTION SYMMETRY",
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
            target=primary_worker,
            args=(cores[0],)
        ),
        ctx.Process(
            target=generator_worker,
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

    action_certificate()

    print("\n===== R29DC SUMMARY =====", flush=True)
    print("CANONICAL PRIMARY ALGEBRA: PASS")
    print("CANONICAL GENERATOR ALGEBRA: PASS")
    print("MULTIPLIER TRANSFORMATION LAWS: PASS")
    print("FORMAL MULTIPLIER UNIQUENESS: PASS")
    print("OFF-SHELL BULK ACTION IDENTITY: PASS")
    print("CANONICAL BOUNDARY IDENTITY: PASS")
    print("MULTIPLIER ALGEBRA CLOSURE: PASS")
    print("HAMILTONIAN ACTION SYMMETRY: PASS")
    print("DEGENERATE DYNAMICAL EXTENSION: OPEN")
    print("HISTORICAL ACTION EQUIVALENCE: OPEN")
    print("PHYSICAL VALIDATION: NOT CLAIMED")

    print(
        f"ELAPSED SECONDS: "
        f"{perf_counter()-START:.3f}",
        flush=True
    )


if __name__ == "__main__":
    main()
