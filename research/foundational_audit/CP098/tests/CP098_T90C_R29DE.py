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
    residual = S.factor(S.cancel(expr))

    if residual != 0:
        print("FAILED:", label, flush=True)
        print("RESIDUAL:", residual, flush=True)
        raise AssertionError(label)

    print("PASS:", label, flush=True)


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

    a, b = S.symbols("a b", real=True)

    point = {}

    for name, values in (
        ("u", [2, 0, 0, 0]),
        ("q", [0, 1, 0, 0]),
        ("P", [0, 0, 0, 0]),
        ("p1", [0, 0, 0, 0]),
        ("p0", [a, b, 0, 0])
    ):
        point.update(
            zip(ns[name], map(S.sympify, values))
        )

    point.update({
        ns["IA"]: -S.Rational(3, 2),
        ns["IS"]: S.Integer(1),
        ns["IW"]: S.Integer(1),
        ns["pA"]: S.Integer(1),
        ns["pS"]: S.Integer(0),
        ns["pW"]: S.Integer(0)
    })

    H0 = S.factor(
        ns["H"].subs(point, simultaneous=True)
    )

    B0 = S.factor(
        ns["B"].subs(point, simultaneous=True)
    )

    solutions = S.solve(
        [H0, B0], [a, b], dict=True
    )

    assert len(solutions) == 1

    point = {
        variable: value.subs(solutions[0])
        for variable, value in point.items()
    }

    def at(expr):
        return S.factor(
            S.cancel(
                expr.subs(point, simultaneous=True)
            )
        )

    @lru_cache(maxsize=None)
    def diff_at(expr, variable):
        return at(S.diff(expr, variable))

    def pb_at(f, g):
        return S.factor(S.cancel(S.Add(*[
            diff_at(f, x)*diff_at(g, p)
            - diff_at(f, p)*diff_at(g, x)
            for x, p in pairs
        ])))

    def pb(f, g):
        return S.Add(*[
            S.diff(f, x)*S.diff(g, p)
            - S.diff(f, p)*S.diff(g, x)
            for x, p in pairs
        ])

    return ns, point, pairs, at, pb_at, pb


def witness_worker(core, queue):
    os.sched_setaffinity(0, {core})

    print(
        "STAGE W: exact crossing witness",
        flush=True
    )

    ns, point, pairs, at, pb_at, pb = (
        canonical_data()
    )

    H = ns["H"]
    B = ns["B"]

    g = 2*ns["A"]*ns["W"]/ns["v"]**3

    print(
        "SPACETIME MOMENTUM:",
        [point[p] for p in ns["p0"]],
        flush=True
    )

    for name in (
        "phi1", "phi2", "chi", "psi",
        "theta", "H", "A", "B"
    ):
        check(name + " witness", at(ns[name]))

    check("g witness", at(g))
    check("v witness", at(ns["v"])-2)
    check("W witness", at(ns["W"])-1)

    C0 = at(ns["C"])

    assert C0.is_positive is True

    print("C:", C0, flush=True)

    A_dot = pb_at(ns["A"], H)
    V = pb_at(g, H)

    check("transverse A derivative", A_dot-4)
    check("transverse g derivative", V-1)

    assert V.is_zero is False

    D = pb_at(B, H)

    print("V:", V, flush=True)
    print("D:", D, flush=True)

    K1 = pb_at(B, ns["phi1"])
    K2 = pb_at(B, ns["phi2"])

    check("first B-primary bracket", K1)
    check("second B-primary bracket", K2-V)

    multiplier = S.factor(-D/(2*V))

    print(
        "CROSSING LAMBDA2:",
        multiplier,
        flush=True
    )

    check(
        "second-order crossing compatibility",
        D+2*multiplier*V
    )

    queue.put((V, D, multiplier))

    print("WITNESS WORKER: PASS", flush=True)


def rank_worker(core, queue):
    os.sched_setaffinity(0, {core})

    print(
        "STAGE R: degenerate surface rank",
        flush=True
    )

    ns, point, pairs, at, pb_at, pb = (
        canonical_data()
    )

    constraints = [
        ns[name] for name in (
            "phi1", "phi2", "chi", "psi", "H"
        )
    ]

    Delta = S.Matrix([
        [pb_at(f, g) for g in constraints]
        for f in constraints
    ])

    assert Delta == S.zeros(5)

    print(
        "FIVE-CONSTRAINT BRACKET RANK:",
        Delta.rank(),
        flush=True
    )

    momenta = (
        list(ns["P"])
        + list(ns["p1"])
        + list(ns["p0"])
    )

    Jac = S.Matrix(constraints).jacobian(momenta)
    Jac0 = Jac.applyfunc(at)

    assert Jac0.rank() == 5

    print(
        "MOMENTUM JACOBIAN RANK:",
        Jac0.rank(),
        flush=True
    )

    g = 2*ns["A"]*ns["W"]/ns["v"]**3

    full_constraints = constraints + [g, ns["B"]]

    coordinates = [
        variable
        for pair in pairs
        for variable in pair
    ]

    full_Jac = S.Matrix(
        full_constraints
    ).jacobian(coordinates).applyfunc(at)

    full_rank = full_Jac.rank()

    print(
        "EXTENDED SEVEN-CONSTRAINT RANK:",
        full_rank,
        flush=True
    )

    queue.put(full_rank)

    print("RANK WORKER: PASS", flush=True)


def tangent_certificate(V, D, multiplier):
    print(
        "\nSTAGE T: canonical tangent certificate",
        flush=True
    )

    ns, point, pairs, at, pb_at, pb = (
        canonical_data()
    )

    H = ns["H"]
    B = ns["B"]
    phi1 = ns["phi1"]
    phi2 = ns["phi2"]

    g = 2*ns["A"]*ns["W"]/ns["v"]**3

    l1 = S.Symbol("lambda1", real=True)

    HT = H+l1*phi1+multiplier*phi2

    for name in (
        "phi1", "phi2", "chi",
        "psi", "theta", "H"
    ):
        check(
            name + " first-order tangency",
            pb_at(ns[name], HT)
        )

    check("nonzero g crossing rate", pb_at(g, HT)-V)

    check(
        "B crossing rate",
        pb_at(B, HT)-D/2
    )

    # Evaluate the second derivative of psi
    # directly from the canonical bracket.
    #
    # The multiplier derivatives contribute
    # terms proportional to primary brackets,
    # which must vanish at the witness.

    psi = ns["psi"]

    check(
        "lambda1 derivative coefficient",
        pb_at(psi, phi1)
    )

    check(
        "lambda2 derivative coefficient",
        pb_at(psi, phi2)
    )

    # Construct the strong first derivative
    # before restriction.

    psi_rate = pb(psi, HT)

    second_rate = pb_at(psi_rate, HT)

    check(
        "direct canonical second-order tangency",
        second_rate
    )

    print(
        "SECOND-ORDER TANGENCY: PASS",
        flush=True
    )

    print(
        "\nSTAGE L: local desingularization",
        flush=True
    )

    # Introduce the regular-sector relation
    # B + lambda2*g = 0.
    #
    # Differentiate before restriction and
    # multiply the lambda2 equation by g.

    G, BB, DD, VV = S.symbols(
        "g B D V", real=True
    )

    L, Ldot = S.symbols(
        "lambda2 lambda2_dot", real=True
    )

    Gdot = VV+2*L*G
    Bdot = DD+L*(BB+VV)

    derivative = S.expand(
        Bdot+Ldot*G+L*Gdot
    )

    reduced = S.expand(
        derivative.subs(BB, -L*G)
    )

    check(
        "desingularized multiplier equation",
        reduced-(G*Ldot+DD+2*L*VV+L**2*G)
    )

    print(
        "REGULAR MULTIPLIER ODE:",
        S.solve(reduced, Ldot)[0],
        flush=True
    )

    print(
        "DESINGULARIZED EQUATION:",
        reduced,
        flush=True
    )

    check(
        "crossing compatibility regression",
        reduced.subs({
            G: 0,
            DD: D,
            VV: V,
            L: multiplier
        })
    )

    print(
        "LOCAL DESINGULARIZATION: PASS",
        flush=True
    )


def main():
    print("===== CP098 R29DE =====", flush=True)

    print(
        "EXACT TRANSVERSE CROSSING WITNESS",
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

    ctx = mp.get_context("fork")

    witness_queue = ctx.Queue()
    rank_queue = ctx.Queue()

    workers = [
        ctx.Process(
            target=witness_worker,
            args=(cores[0], witness_queue)
        ),
        ctx.Process(
            target=rank_worker,
            args=(
                cores[min(1, len(cores)-1)],
                rank_queue
            )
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

    V, D, multiplier = witness_queue.get()
    full_rank = rank_queue.get()

    tangent_certificate(V, D, multiplier)

    print("\n===== R29DE SUMMARY =====", flush=True)
    print("EXACT DEGENERATE WITNESS: PASS")
    print("NONZERO TRANSVERSE RATE: PASS")
    print("DEGENERATE BRACKET RANK: PASS")
    print("CONSTRAINT INDEPENDENCE: PASS")
    print("EXTENDED JACOBIAN RANK:", full_rank)
    print("FINITE CROSSING MULTIPLIER: PASS")
    print("FIRST-ORDER TANGENCY: PASS")
    print("SECOND-ORDER TANGENCY: PASS")
    print("DESINGULARIZED MULTIPLIER ODE: PASS")
    print("ACTUAL LOCAL SOLUTION EXISTENCE: OPEN")
    print("HIGHER-ORDER PRESERVATION: OPEN")
    print("HISTORICAL ACTION EQUIVALENCE: OPEN")
    print("PHYSICAL VALIDATION: NOT CLAIMED")

    print(
        f"ELAPSED SECONDS: "
        f"{perf_counter()-START:.3f}",
        flush=True
    )


if __name__ == "__main__":
    main()
