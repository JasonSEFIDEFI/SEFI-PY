from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from math import lcm, log10
from time import perf_counter
import importlib.util
import json
import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent.parent

spec = importlib.util.spec_from_file_location(
    "qn029", ROOT / "QN029" / "verify.py"
)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

ZERO = m.ZERO
TRAIN = 16
L = 3


def local_maps(ab, lam, exact):
    tasks = []

    for bit in (0, 1):
        oracle = m.permutation(
            2, lambda x: x ^ int(bool(bit and (x & 2)))
        )

        g = [
            m.h_layer(2, (0,)),
            oracle,
            m.h_layer(2, (0,))
        ]

        for i, j in product(range(2), repeat=2):
            e = np.zeros((2, 2), int)
            e[i, j] = 1

            tasks.append((
                g,
                np.kron(m.projector(2, 0), e),
                np.eye(4, dtype=int)
            ))

    _, _, states, _ = m.prepare(2, tasks, ab, lam, exact)

    def maps(ph, include_total=False):
        rho = states(ph)
        out = []
        tot = []

        for bit in (0, 1):
            cols = [
                rho[
                    4 * bit + k,
                    2 * bit:2 * bit + 2,
                    2 * bit:2 * bit + 2
                ].reshape(4)
                for k in range(4)
            ]

            out.append(np.stack(cols, axis=1))

            allcols = [
                (
                    rho[4 * bit + k, :2, :2]
                    + rho[4 * bit + k, 2:, 2:]
                ).reshape(4)
                for k in range(4)
            ]

            tot.append(np.stack(allcols, axis=1))

        return (out, tot) if include_total else out

    return maps


def phase(x):
    return [
        [
            m.unit_phase(
                np.cos(x[2 * t + q]),
                np.sin(x[2 * t + q])
            )
            for q in (0, 1)
        ]
        for t in range(L)
    ]


INITIAL = np.array(
    [Q(1, 2), Q(-1, 2), Q(-1, 2), Q(1, 2)],
    dtype=object
)


def power_apply(T, n, initial):
    # Integer matrix powering with exact rational normalization.
    d = lcm(*(Q(x).denominator for x in T.flat))

    A = np.array(
        [int(Q(x) * d) for x in T.flat],
        dtype=object
    ).reshape(T.shape)

    v = np.array(initial, dtype=object)
    k = n

    while k:
        if k & 1:
            v = A @ v

        k //= 2

        if k:
            A = A @ A

    return v, 2 * d**n


def scaled_fidelity(T, n):
    v, den = power_apply(T, n, [1, -1, -1, 1])
    return Q(v[0] + v[3], den)


def mean_bit_accuracy(T, V, n):
    tr = np.array([1, 0, 0, 1], dtype=object)

    assert np.array_equal(tr @ V, tr)

    W = np.zeros((5, 5), dtype=object)
    W[:4, :4] = V
    W[4, :4] = tr @ T
    W[4, 4] = 1

    v, den = power_apply(W, n, [1, -1, -1, 1, 0])

    return Q(v[4], den * n)


def numeric_score(T, n):
    v = (
        np.linalg.matrix_power(T, n)
        @ np.array(INITIAL, float)
    )

    return float(v[0] + v[3])


def optimize(ab, lam):
    start = perf_counter()
    F = local_maps(ab, lam, False)

    def obj(x):
        a, b = F([
            [
                (
                    float(np.cos(x[2 * t + q])),
                    float(np.sin(x[2 * t + q]))
                )
                for q in (0, 1)
            ]
            for t in range(L)
        ])

        return -numeric_score((a + b) / 2, TRAIN)

    # Optimize numerically, then rationalize and evaluate
    # the final witnesses exactly.

    rng = np.random.default_rng(32001)

    starts = [
        np.zeros(6),
        rng.uniform(-.6, .6, 6),
        rng.uniform(-np.pi, np.pi, 6)
    ]

    X = local_maps(ab, lam, True)
    base = [[ZERO, ZERO] for _ in range(L)]

    a, b = X(base)

    best = scaled_fidelity((a + b) / 2, TRAIN)
    pbest = base
    records = []

    for x0 in starts:
        res = minimize(
            obj,
            x0,
            method="L-BFGS-B",
            options={
                "maxiter": 100,
                "maxfun": 1000,
                "ftol": 1e-14,
                "gtol": 1e-8,
                "eps": 1e-6
            }
        )

        p = phase(res.x)
        a, b = X(p)

        f = scaled_fidelity((a + b) / 2, TRAIN)

        assert abs(float(f) + res.fun) < 1e-8

        records.append({
            "success": float(f),
            "evaluations": res.nfev,
            "optimizer_success": bool(res.success)
        })

        if f > best:
            best, pbest = f, p

    return pbest, records, perf_counter() - start


def dense_secret(bits, ab, lam, ph):
    # Independent full-register Kraus simulation.
    # All measurements are deferred until the end.

    n = len(bits) + 1
    d = 2**n

    a, b = map(float, ab)
    pz = (1 - float(lam)) / 2

    A = [
        np.diag([1, a]),
        np.array([[0, b], [0, 0]])
    ]

    Z = np.diag([1, -1])
    H = m.H / np.sqrt(2)
    I = np.eye(2)

    def full(U, q):
        return m.tensor(
            U if i == q else I
            for i in range(n)
        )

    def act(r, U):
        return U @ r @ U.T

    def noisy(r, q):
        r = sum(act(r, full(K, q)) for K in A)
        return (1 - pz) * r + pz * act(r, full(Z, q))

    v = np.zeros(d)
    v[0] = 1 / np.sqrt(2)
    v[1] = -1 / np.sqrt(2)

    r = np.outer(v, v)

    for i, bit in enumerate(bits):
        cx = np.eye(d)

        if bit:
            cx = np.zeros((d, d))

            for j in range(d):
                k = j ^ int(bool(j & (1 << (n - 1 - i))))
                cx[k, j] = 1

        for t, U in enumerate(
            (full(H, i), cx, full(H, i))
        ):
            r = act(r, U)

            for site, q in enumerate((i, n - 1)):
                r = noisy(r, q)

                c, s = map(float, ph[t][site])
                theta = np.arctan2(s, c)

                R = np.array([
                    [np.cos(theta / 2), -np.sin(theta / 2)],
                    [np.sin(theta / 2), np.cos(theta / 2)]
                ])

                r = act(r, full(R, q))

    idx = 2 * int("".join(map(str, bits)), 2)

    mean = sum(
        float(r[j, j]) * sum(
            ((j >> (n - 1 - i)) & 1) == bit
            for i, bit in enumerate(bits)
        ) / len(bits)
        for j in range(d)
    )

    return float(r[idx, idx] + r[idx + 1, idx + 1]), mean


def floor(x):
    d = 1 << 60

    return Q(
        (x * d).numerator // (x * d).denominator,
        d
    )


def logq(x):
    assert x > 0

    return log10(x.numerator) - log10(x.denominator)


def run(name, ab, lam, lengths):
    total = perf_counter()

    X = local_maps(ab, lam, True)
    base = [[ZERO, ZERO] for _ in range(L)]

    p, history, opt_seconds = optimize(ab, lam)

    (a, b), tot0 = X(base, True)

    T = (a + b) / 2
    V = (tot0[0] + tot0[1]) / 2

    (A, B), tot1 = X(p, True)

    U = (A + B) / 2
    W = (tot1[0] + tot1[1]) / 2

    # Independently verify every three-bit secret.
    # Compare both the complete-string probability
    # and the mean individual-bit accuracy.

    for ph, Ms, Mall in [
        (base, (a, b), V),
        (p, (A, B), W)
    ]:
        scores = []
        bit_scores = []

        for bits in product((0, 1), repeat=3):
            v = INITIAL.copy()

            for bit in bits:
                v = Ms[bit] @ v

            f = v[0] + v[3]
            fd, md = dense_secret(bits, ab, lam, ph)

            assert abs(float(f) - fd) < 1e-12

            scores.append(f)
            bit_scores.append(md)

        Tavg = (Ms[0] + Ms[1]) / 2

        assert sum(scores) / 8 == scaled_fidelity(Tavg, 3)

        assert abs(
            float(mean_bit_accuracy(Tavg, Mall, 3))
            - sum(bit_scores) / 8
        ) < 1e-12

    results = {}

    for n in lengths:
        f0 = scaled_fidelity(T, n)
        f1 = scaled_fidelity(U, n)

        assert 0 < f0 <= 1
        assert 0 < f1 <= 1

        gain = f1 - f0

        avg0 = mean_bit_accuracy(T, V, n)
        avg1 = mean_bit_accuracy(U, W, n)

        assert 0 <= avg0 <= 1
        assert 0 <= avg1 <= 1

        # Conservative telescoping error bound:
        # two schedules, three layers, two active qubits,
        # two bounded noise contributions per site/layer.

        delta = Q(1, 10**7)
        robust = gain - 24 * n * delta

        out = {
            "secret_bits": n,
            "physical_streaming_qubits": 2,
            "deferred_register_qubits": n + 1,
            "conditional_transfer_entries": 16,
            "shared_rotation_slots_per_bit": 6,
            "total_correction_slots_each": 6 * n,
            "trained_length": TRAIN,
            "held_out_length": n != TRAIN,

            "local_baseline_success": float(f0),
            "stationary_schedule_success": float(f1),

            "baseline_log10": logq(f0),
            "schedule_log10": logq(f1),

            "relative_success_gain_log10": logq(f1 / f0),

            "relative_success_factor_lower_exact":
                str(floor(f1 / f0)),

            "mean_bit_accuracy_baseline": float(avg0),
            "mean_bit_accuracy_schedule": float(avg1),

            "mean_bit_accuracy_gain_exact_lower":
                str(floor(avg1 - avg0)),

            "mean_bit_accuracy_robust_gain_exact_lower":
                str(floor(avg1 - avg0 - 24 * n * delta)),

            "mean_bit_accuracy_robust_gain_certified":
                avg1 - avg0 - 24 * n * delta > 0,

            "success_lower_exact": str(floor(f1)),
            "gain_lower_exact": str(floor(gain)),
            "robust_gain_lower_exact": str(floor(robust)),
            "robust_gain_certified": robust > 0,

            "per_active_site_noise_uncertainty_radius":
                str(delta)
        }

        results[str(n)] = out

        print(name, n, out, flush=True)

    out = {
        "amplitude_damping_probability": str(ab[1]**2),
        "dephasing_factor": str(lam),
        "independent_dense_Kraus_crosscheck": True,
        "training_optimizer_records": history,
        "lengths": results,
        "global_policy_optimality_certified": False
    }

    schedule = [
        [[str(c), str(s)] for c, s in row]
        for row in p
    ]

    return out, schedule, {
        "optimization_seconds": opt_seconds,
        "total_seconds": perf_counter() - total
    }


if __name__ == "__main__":
    mod = (Q(24, 25), Q(7, 25))
    weak = (Q(399, 401), Q(40, 401))

    cases = [
        (
            "moderate",
            mod,
            Q(4, 5),
            [4, 16, 32, 64, 256, 1024]
        ),
        (
            "weak",
            weak,
            Q(19, 20),
            [4, 16, 32, 64, 256, 1024]
        ),
        (
            "noiseless_control",
            ZERO,
            Q(1),
            [4, 16, 64]
        )
    ]

    results = {}
    schedules = {}
    timings = {}

    for name, *args in cases:
        results[name], schedules[name], timings[name] = run(
            name, *args
        )

    for name in ("moderate", "weak"):
        assert results[name]["lengths"]["16"][
            "robust_gain_certified"
        ]

        assert results[name]["lengths"]["64"][
            "relative_success_gain_log10"
        ] > 0

    assert all(
        v["stationary_schedule_success"] == 1
        for v in results["noiseless_control"]["lengths"].values()
    )

    assert results["weak"]["lengths"]["1024"][
        "mean_bit_accuracy_robust_gain_certified"
    ]

    Path("verification.json").write_text(
        json.dumps({
            "checkpoint": "QN032",
            "status": "PASS",
            "exact_transfer_evaluation": True,
            "results": results
        }, indent=2) + "\n"
    )

    Path("phase_schedules.json").write_text(
        json.dumps(schedules, indent=2) + "\n"
    )

    Path("benchmark_results.json").write_text(
        json.dumps(timings, indent=2) + "\n"
    )

    print(json.dumps(timings, indent=2))

    print(
        "PASS: QN032 — Streaming algorithm recovery "
        "and depth generalization"
    )
