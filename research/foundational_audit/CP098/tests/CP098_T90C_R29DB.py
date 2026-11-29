import sympy as S
import multiprocessing as mp
import contextlib
import runpy
import hashlib
import io
import os

from pathlib import Path
from time import perf_counter
from sympy.external.gmpy import GROUND_TYPES

FOLDER = Path(__file__).resolve().parent
SOURCE = FOLDER / "CP098_T90C_R27U.py"


def load():
    with contextlib.redirect_stdout(io.StringIO()):
        ns = runpy.run_path(str(SOURCE))
    return ns


def zero(expr):
    if expr == 0:
        return True

    num, den = S.fraction(
        S.together(S.factor_terms(expr))
    )

    num = S.expand(num)

    if num == 0:
        return True

    return S.simplify(num) == 0


def check(label, expr):
    start = perf_counter()

    if isinstance(expr, S.MatrixBase):
        passed = all(zero(e) for e in expr)
    else:
        passed = zero(expr)

    if not passed:
        print("FAILED:", label, flush=True)
        print("RESIDUAL:", expr, flush=True)
        raise AssertionError(label)

    print(
        "PASS:", label,
        f"({perf_counter()-start:.3f}s)",
        flush=True
    )


def setup():
    ns = load()

    u, q, P, p0, p1 = (
        ns[k] for k in
        ("u", "q", "P", "p0", "p1")
    )

    IA, IS, IW, pA, pS, pW = (
        ns[k] for k in
        ("IA", "IS", "IW", "pA", "pS", "pW")
    )

    H, phi1, phi2, chi, psi = (
        ns[k] for k in
        ("H", "phi1", "phi2", "chi", "psi")
    )

    X = S.Matrix(S.symbols("X0:4", real=True))

    I = S.Matrix([IA, IS, IW])
    pI = S.Matrix([pA, pS, pW])

    pairs = (
        list(zip(X, p0))
        + list(zip(u, p1))
        + list(zip(q, P))
        + list(zip(I, pI))
    )

    assert len(pairs) == 15

    def pb(f, g):
        return sum(
            S.diff(f, x)*S.diff(g, p)
            - S.diff(f, p)*S.diff(g, x)
            for x, p in pairs
        )

    def pbv(vec, g):
        return S.Matrix([pb(f, g) for f in vec])

    e0, e1, e2, l1, l2 = S.symbols(
        "epsilon epsilon_d epsilon_dd lambda1 lambda2",
        real=True
    )

    HT = H + l1*phi1 + l2*phi2
    F = chi + 2*phi2

    G = e0*HT + e1*F + e2*phi1

    return locals()


def geometry_worker(core):
    os.sched_setaffinity(0, {core})

    print(
        f"GEOMETRY WORKER: CPU {core}",
        flush=True
    )

    d = setup()

    ns = d["ns"]
    X, u, q, P = (
        d[k] for k in ("X", "u", "q", "P")
    )

    pbv = d["pbv"]
    HT, G, F = (
        d[k] for k in ("HT", "G", "F")
    )

    phi1 = d["phi1"]

    e0, e1, e2, l1, l2 = (
        d[k] for k in
        ("e0", "e1", "e2", "l1", "l2")
    )

    v, W, C = (
        ns[k] for k in ("v", "W", "C")
    )

    eta = S.diag(-1, 1, 1, 1)

    j = -v*W*eta*P/(2*C) + l1*u + l2*q

    print(
        "STAGE G1: canonical velocities",
        flush=True
    )

    check("X Hamiltonian velocity", pbv(X, HT)-u)
    check("u Hamiltonian velocity", pbv(u, HT)-q)
    check("q Hamiltonian velocity", pbv(q, HT)-j)

    print(
        "STAGE G2: derivative generator",
        flush=True
    )

    check("X derivative generator", pbv(X, F))
    check("u derivative generator", pbv(u, F)-u)
    check("q derivative generator", pbv(q, F)-2*q)

    check("X primary generator", pbv(X, phi1))
    check("u primary generator", pbv(u, phi1))
    check("q primary generator", pbv(q, phi1)-u)

    print(
        "STAGE G3: full transformations",
        flush=True
    )

    check(
        "spacetime reparametrization",
        pbv(X, G)-e0*u
    )

    check(
        "velocity reparametrization",
        pbv(u, G)-e0*q-e1*u
    )

    check(
        "acceleration reparametrization",
        pbv(q, G)-e0*j-2*e1*q-e2*u
    )

    print("GEOMETRY WORKER: PASS", flush=True)


def internal_worker(core):
    os.sched_setaffinity(0, {core})

    print(
        f"INTERNAL WORKER: CPU {core}",
        flush=True
    )

    d = setup()

    ns = d["ns"]
    I, pI = d["I"], d["pI"]

    H, HT, G, F = (
        d[k] for k in ("H", "HT", "G", "F")
    )

    phi1, phi2, chi, psi = (
        d[k] for k in
        ("phi1", "phi2", "chi", "psi")
    )

    pb, pbv = d["pb"], d["pbv"]
    e0 = d["e0"]

    A, W, v = (
        ns[k] for k in ("A", "W", "v")
    )

    g = 2*A*W/v**3

    print(
        "STAGE I1: internal scalar transformations",
        flush=True
    )

    check(
        "internal Hamiltonian velocity",
        pbv(I, HT)-v*pI
    )

    check(
        "internal derivative generator",
        pbv(I, F)
    )

    check(
        "internal primary generator",
        pbv(I, phi1)
    )

    check(
        "internal scalar reparametrization",
        pbv(I, G)-e0*v*pI
    )

    print(
        "STAGE I2: internal momentum transformations",
        flush=True
    )

    force = -S.Matrix([
        S.diff(H, coordinate)
        for coordinate in I
    ])

    check(
        "internal Hamiltonian force",
        pbv(pI, HT)-force
    )

    check(
        "internal momentum derivative generator",
        pbv(pI, F)
    )

    check(
        "internal momentum primary generator",
        pbv(pI, phi1)
    )

    check(
        "internal momentum reparametrization",
        pbv(pI, G)-e0*force
    )

    print(
        "STAGE I3: first-class candidate algebra",
        flush=True
    )

    check(
        "F with phi1",
        pb(F, phi1)-phi1
    )

    check(
        "F with phi2",
        pb(F, phi2)
    )

    check(
        "F with chi",
        pb(F, chi)
    )

    check(
        "F with psi",
        pb(F, psi)+psi
    )

    check(
        "F with H",
        pb(F, H)+H
    )

    print("INTERNAL WORKER: PASS", flush=True)


def multiplier_certificate():
    print(
        "STAGE M1: phase-dependent multiplier correction",
        flush=True
    )

    # Abstract derivation: a Poisson bracket
    # acts as a derivation on products.

    c, f, df, dc, eps = S.symbols(
        "constraint multiplier df dc epsilon"
    )

    fixed_multiplier = eps*f*dc

    phase_dependent = eps*(f*dc+c*df)

    correction = phase_dependent-fixed_multiplier

    check(
        "product-rule correction",
        correction-eps*c*df
    )

    check(
        "weak multiplier correction",
        correction.subs(c, 0)
    )

    print(
        "PHASE-DEPENDENT MULTIPLIER:"
        " WEAK CORRECTION CERTIFIED",
        flush=True
    )


def main():
    start = perf_counter()

    print("===== CP098 R29DB =====", flush=True)
    print(
        "HAMILTONIAN REPARAMETRIZATION GENERATOR",
        flush=True
    )

    print("SymPy:", S.__version__, flush=True)
    print("Exact backend:", GROUND_TYPES, flush=True)

    assert GROUND_TYPES == "flint"

    print(
        "SOURCE SHA256:",
        hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        flush=True
    )

    cores = sorted(os.sched_getaffinity(0))

    assert len(cores) >= 2

    print("AVAILABLE CORES:", cores, flush=True)

    ctx = mp.get_context("fork")

    workers = [
        ctx.Process(
            target=geometry_worker,
            args=(cores[0],)
        ),
        ctx.Process(
            target=internal_worker,
            args=(cores[1],)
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

    multiplier_certificate()

    print("\n===== R29DB SUMMARY =====")
    print("GEOMETRIC TRANSFORMATIONS: PASS")
    print("INTERNAL TRANSFORMATIONS: PASS")
    print("INTERNAL MOMENTUM TRANSFORMATIONS: PASS")
    print("FIRST-CLASS CANDIDATE ALGEBRA: PASS")
    print("WEAK MULTIPLIER CORRECTION: PASS")
    print("DUAL-CORE EXECUTION: PASS")
    print("KINEMATIC GENERATOR CORRESPONDENCE: PASS")
    print("FULL HAMILTONIAN ACTION SYMMETRY: OPEN")
    print("MULTIPLIER TRANSFORMATION LAW: OPEN")
    print("DEGENERATE-SECTOR EXTENSION: OPEN")
    print("HISTORICAL ORIGINAL ACTION EQUIVALENCE: OPEN")
    print("PHYSICAL VALIDATION: NOT CLAIMED")

    print(
        "ELAPSED SECONDS:",
        round(perf_counter()-start, 3)
    )


if __name__ == "__main__":
    main()
