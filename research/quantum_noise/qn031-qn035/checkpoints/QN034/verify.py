from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from time import perf_counter
import importlib.util
import json
import numpy as np

ROOT = Path(__file__).resolve().parent.parent

spec = importlib.util.spec_from_file_location(
    "qn033", ROOT / "QN033" / "verify.py"
)

m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

I = m.I
TR = m.TR

delta = Q(1, 10**7)
eps = Q(1, 10**5)


def solve2(A, b):

    det = A[0, 0]*A[1, 1] - A[0, 1]*A[1, 0]

    assert det != 0

    return np.array([
        (A[1, 1]*b[0] - A[0, 1]*b[1]) / det,
        (A[0, 0]*b[1] - A[1, 0]*b[0]) / det
    ], dtype=object)


def exact_mean(T, V, n):

    W = np.zeros((5, 5), dtype=object)

    W[:4, :4] = V
    W[4, :4] = TR @ T
    W[4, 4] = 1

    v, den = m.power(W, n, [1, -1, -1, 1, 0])

    return Q(v[4], den*n)


def finite_interval(T, V, n, k):

    # Real ancilla Bloch coordinates (x,z).
    # Reduce unconditional evolution to u -> A*u+b.

    half = Q(1, 2)

    o = np.array(
        [half, 0, 0, half],
        dtype=object
    )

    E = np.array([
        [0, half],
        [half, 0],
        [half, 0],
        [0, -half]
    ], dtype=object)

    P = np.array([
        [0, 1, 1, 0],
        [1, 0, 0, -1]
    ], dtype=object)

    A = P @ V @ E
    b = P @ V @ o

    assert np.array_equal(V @ E, E @ A)
    assert np.array_equal(V @ o, o + E @ b)

    # Exact verification of Euclidean contraction
    # on the real Bloch plane.

    G = k*k*np.eye(2, dtype=object) - A.T @ A

    assert G[0, 0] >= 0
    assert G[1, 1] >= 0

    assert (
        G[0, 0]*G[1, 1] >=
        G[0, 1]*G[1, 0]
    )

    M = np.eye(2, dtype=object) - A

    fixed = solve2(M, b)

    assert fixed @ fixed <= 1

    assert np.array_equal(
        A @ fixed + b,
        fixed
    )

    r = TR @ T
    q = r @ E

    steady = r @ (o + E @ fixed)

    initial = np.array(
        [-1, 0],
        dtype=object
    )

    center = (
        steady +
        (q @ solve2(M, initial-fixed)) / n
    )

    radius = k**n / (n*(1-k))

    if n <= 64:

        exact = exact_mean(T, V, n)

        assert center-radius <= exact <= center+radius

        return exact, exact

    return (
        max(Q(0), center-radius),
        min(Q(1), center+radius)
    )


def floor(x):

    return str(
        Q((x*(1 << 60)).__floor__(), 1 << 60)
    )


def ceil(x):

    return str(
        Q((x*(1 << 60)).__ceil__(), 1 << 60)
    )


def policies(name):

    ph = [
        [tuple(map(Q, z)) for z in row]
        for row in m.saved[name]
    ]

    active = [
        (t, q)
        for t in range(3)
        for q in range(2)
        if ph[t][q] != I
    ]

    out = []

    # Every on/off combination of the original corrections.
    # Identity operations have no additional correction cost.

    for bits in product((0, 1), repeat=len(active)):

        schedule = [[I, I] for _ in range(3)]

        for yes, (t, q) in zip(bits, active):

            if yes:
                schedule[t][q] = ph[t][q]

        mask = "".join(map(str, bits))

        out.append(
            (mask, sum(bits), schedule)
        )

    return active, out


def run(name, a, lam):

    active, pol = policies(name)

    k = max(a*a, a*lam)

    assert 0 <= k < 1

    all_rows = []
    timing = {}

    probabilities = (
        "1/1000",
        "3/1000",
        "1/50",
        "7/200",
        "1/10",
        "1/4",
        "1"
    )

    for p in map(Q, probabilities):

        started = perf_counter()

        # The candidate library is fixed before testing
        # these correction-noise probabilities.

        maps = {
            mask: (
                g,
                *m.maps(a, lam, schedule, p)
            )
            for mask, g, schedule in pol
        }

        for n in (16, 1024):

            bounds = {}

            for mask, (g, T, V) in maps.items():

                lo, hi = finite_interval(T, V, n, k)

                err = (
                    (12*delta + g*eps) *
                    (1 + 1/(1-k))
                )

                bounds[mask] = (lo, hi, err)

            zero = "0"*len(active)
            full = "1"*len(active)

            cache = {}

            def replay(mask):

                if mask not in cache:

                    g, T, V = maps[mask]

                    actual = exact_mean(T, V, n)

                    lo, hi, _ = bounds[mask]

                    assert lo <= actual <= hi

                    cache[mask] = actual

                return cache[mask]

            # Assigned cost per active control.
            # Price 1 is an intentionally extreme negative control.

            prices = (
                ("0", "1/1000", "1/200", "1")
                if p == 1
                else ("0", "1/1000", "1/200")
            )

            for price in map(Q, prices):

                intervals = {}

                for mask, (lo, hi, err) in bounds.items():

                    g = maps[mask][0]

                    intervals[mask] = (
                        max(Q(0), lo-err)-price*g,
                        min(Q(1), hi+err)-price*g
                    )

                # Maximize the certified lower utility.
                # Break ties in favor of fewer controls.

                best = min(
                    intervals,
                    key=lambda s: (
                        -intervals[s][0],
                        maps[s][0],
                        s
                    )
                )

                # Recover only when improvement over
                # the uncorrected policy is certified.

                if (
                    best != zero and
                    intervals[best][0] >
                    intervals[zero][1]
                ):

                    selected = best

                else:

                    selected = zero

                g = maps[selected][0]

                mean = replay(selected)
                bmean = replay(zero)
                fmean = replay(full)

                u = mean-price*g

                assert (
                    intervals[selected][0] <=
                    u <=
                    intervals[selected][1]
                )

                robust_gain = (
                    intervals[selected][0] -
                    intervals[zero][1]
                    if selected != zero
                    else Q(0)
                )

                assert robust_gain >= 0

                regret = (
                    max(z[1] for z in intervals.values()) -
                    intervals[selected][0]
                )

                assert regret >= 0

                row = {
                    "bits": n,

                    "gate_error_probability": str(p),

                    "cost_per_control": str(price),

                    "candidate_count": len(pol),

                    "selected_mask": selected,

                    "active_controls": g,

                    "original_active_controls": len(active),

                    "selected_accuracy": float(mean),

                    "baseline_accuracy": float(bmean),

                    "full_schedule_accuracy": float(fmean),

                    "selected_utility": float(u),

                    "baseline_utility": float(bmean),

                    "full_schedule_utility":
                        float(fmean-price*len(active)),

                    "robust_utility_gain_lower_exact":
                        floor(robust_gain),

                    "finite_library_regret_upper_exact":
                        ceil(regret),

                    "finite_library_regret_upper":
                        float(regret),

                    "action":
                        "RECOVER"
                        if selected != zero
                        else "SKIP",

                    "exact_selected_replay": True,

                    "candidate_certificates": {
                        s: {
                            "gates": maps[s][0],
                            "utility_lower": floor(z[0]),
                            "utility_upper": ceil(z[1])
                        }
                        for s, z in intervals.items()
                    }
                }

                all_rows.append(row)

                print(
                    name,
                    p,
                    n,
                    price,
                    row["action"],
                    selected,
                    "accuracy",
                    float(mean),
                    "robust_gain",
                    float(robust_gain),
                    "regret",
                    float(regret),
                    flush=True
                )

        timing[str(p)] = perf_counter()-started

    assert any(
        r["action"] == "RECOVER"
        for r in all_rows
    )

    assert any(
        r["action"] == "SKIP"
        for r in all_rows
    )

    return {
        "active_positions": active,

        "contraction_upper_exact": str(k),

        "background_uncertainty": str(delta),

        "gate_error_uncertainty": str(eps),

        "results": all_rows

    }, timing


if __name__ == "__main__":

    results = {}
    times = {}

    for name, a, lam in (
        ("moderate", Q(24, 25), Q(4, 5)),
        ("weak", Q(399, 401), Q(19, 20))
    ):

        results[name], times[name] = run(
            name, a, lam
        )

    Path("verification.json").write_text(
        json.dumps({
            "checkpoint": "QN034",
            "status": "PASS",
            "continuous_optimizer_used": False,
            "finite_library_only": True,
            "physical_validation_claim": False,
            "results": results
        }, indent=2) + "\n"
    )

    Path("benchmark_results.json").write_text(
        json.dumps(times, indent=2) + "\n"
    )

    print(
        "PASS: QN034 — Certified cost-aware "
        "recovery selection"
    )
