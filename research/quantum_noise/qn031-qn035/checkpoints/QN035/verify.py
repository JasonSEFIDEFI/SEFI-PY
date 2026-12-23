from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from functools import lru_cache
from math import lcm, isclose
import json
import numpy as np

ROOT = Path(__file__).resolve().parent.parent

I = (Q(1), Q(0))
TR = np.array([1, 0, 0, 1], dtype=object)
BASE = (I,)*6

PAR = {
    "moderate": (Q(24, 25), Q(4, 5)),
    "weak": (Q(399, 401), Q(19, 20)),
    "noiseless_control": (Q(1), Q(1))
}

D = 1 << 60


def read(k, file="verification.json"):

    return json.loads(
        (ROOT / k / file).read_text()
    )


def floor(x):

    return Q((x*D).__floor__(), D)


def ceil(x):

    return Q((x*D).__ceil__(), D)


def near(x, y, small=False):

    assert isclose(
        float(x),
        float(y),
        rel_tol=1e-10,
        abs_tol=1e-323 if small else 1e-12
    ), (float(x), y)


S = {
    name: tuple(
        tuple(map(Q, z))
        for row in ph
        for z in row
    )
    for name, ph in read(
        "QN032", "phase_schedules.json"
    ).items()
}

for ph in S.values():

    assert len(ph) == 6

    assert all(
        c*c+s*s == 1
        for c, s in ph
    )


@lru_cache(None)
def transfer(name, ph, p):

    # Independent exact Kraus/Pauli implementation.

    a, lam = PAR[name]

    id2 = np.eye(2, dtype=object)

    H = np.kron(
        np.array([[1, 1], [1, -1]], dtype=object),
        id2
    )

    J = np.array([[0, -1], [1, 0]], dtype=object)
    X = np.array([[0, 1], [1, 0]], dtype=object)
    Z = np.diag([1, -1]).astype(object)

    K = np.diag([Q(1), a]).astype(object)

    L = np.array([[0, 1], [0, 0]], dtype=object)

    def at(M, q):

        return (
            np.kron(M, id2)
            if q == 0
            else np.kron(id2, M)
        )

    def conj(M, r):

        return M @ r @ M.T

    sites = [
        tuple(at(M, q) for M in (K, L, J, X, Z))
        for q in (0, 1)
    ]

    T = np.zeros((4, 4), dtype=object)
    V = T.copy()

    for bit in (0, 1):

        C = np.zeros((4, 4), dtype=object)

        for j in range(4):

            C[j ^ int(bool(bit and j & 2)), j] = 1

        for k in range(4):

            r = np.zeros((4, 4), dtype=object)

            r[k//2, k%2] = Q(1)

            for t in range(3):

                r = (
                    conj(C, r)
                    if t == 1
                    else conj(H, r)/Q(2)
                )

                for q, (Kq, Lq, Jq, Xq, Zq) in enumerate(sites):

                    # Independent amplitude damping.

                    r = (
                        conj(Kq, r) +
                        (1-a*a)*conj(Lq, r)
                    )

                    # Independent dephasing.

                    r = (
                        (1+lam)/2*r +
                        (1-lam)/2*conj(Zq, r)
                    )

                    c, s = ph[2*t+q]

                    if (c, s) != I:

                        # Exact rational rotation.

                        r = (
                            (1+c)/2*r +
                            (1-c)/2*conj(Jq, r) +
                            s/2*(Jq @ r+r @ Jq.T)
                        )

                        # Independent Pauli-twirl
                        # depolarization representation.

                        r = (
                            (1-p)*r +
                            p/4*(
                                r +
                                conj(Jq, r) +
                                conj(Xq, r) +
                                conj(Zq, r)
                            )
                        )

            T[:, k] += (
                r[
                    2*bit:2*bit+2,
                    2*bit:2*bit+2
                ].reshape(4)/Q(2)
            )

            V[:, k] += (
                (r[:2, :2]+r[2:, 2:]).reshape(4)/Q(2)
            )

    assert np.array_equal(TR @ V, TR)

    return T, V


def action(A, n, v):

    # Exact rational powering with common denominators.

    d = lcm(*(Q(x).denominator for x in A.flat))

    B = np.array(
        [int(Q(x)*d) for x in A.flat],
        dtype=object
    ).reshape(A.shape)

    x = np.array(v, dtype=object)

    e = n

    while e:

        if e % 2:
            x = B @ x

        e //= 2

        if e:
            B = B @ B

    return x, 2*d**n


@lru_cache(None)
def exact(name, ph, p, n):

    T, V = transfer(name, ph, p)

    W = np.zeros((5, 5), dtype=object)

    W[:4, :4] = V
    W[4, :4] = TR @ T
    W[4, 4] = 1

    x, d = action(W, n, [1, -1, -1, 1, 0])

    y, e = action(T, n, [1, -1, -1, 1])

    return (
        Q(x[4], d*n),
        Q(y[0]+y[3], e)
    )


def solve(M, b):

    d = M[0, 0]*M[1, 1]-M[0, 1]*M[1, 0]

    assert d != 0

    return np.array([
        (M[1, 1]*b[0]-M[0, 1]*b[1])/d,
        (M[0, 0]*b[1]-M[1, 0]*b[0])/d
    ], dtype=object)


def kappa(name):

    a, lam = PAR[name]

    return max(a*a, a*lam)


@lru_cache(None)
def interval(name, ph, p, n):

    T, V = transfer(name, ph, p)

    k = kappa(name)

    # Independent affine coordinates:
    # rho_00 and real rho_01.

    o = np.array([0, 0, 0, 1], dtype=object)

    E = np.array([
        [1, 0],
        [0, 1],
        [0, 1],
        [-1, 0]
    ], dtype=object)

    A = (V @ E)[:2, :]
    b = (V @ o)[:2]

    assert np.array_equal(V @ E, E @ A)
    assert np.array_equal(V @ o, o+E @ b)

    G = k*k*np.eye(2, dtype=object)-A.T @ A

    assert G[0, 0] >= 0
    assert G[1, 1] >= 0

    assert (
        G[0, 0]*G[1, 1] >= G[0, 1]**2
    )

    M = np.eye(2, dtype=object)-A

    v = solve(M, b)

    assert (
        (v[0]-Q(1, 2))**2+v[1]**2 <= Q(1, 4)
    )

    assert np.array_equal(A @ v+b, v)

    r = TR @ T

    initial = np.array(
        [Q(1, 2), Q(-1, 2)],
        dtype=object
    )

    center = (
        r @ (o+E @ v) +
        (r @ E @ solve(M, initial-v))/n
    )

    radius = k**n/(n*(1-k))

    if n <= 64:

        # Independent direct recurrence instead of
        # the original transfer-matrix powering.

        rho = np.array([
            Q(1, 2),
            Q(-1, 2),
            Q(-1, 2),
            Q(1, 2)
        ], dtype=object)

        acc = Q(0)

        for _ in range(n):

            acc += r @ rho

            rho = V @ rho

        f = acc/n

        assert center-radius <= f <= center+radius

        return f, f

    return (
        max(Q(0), center-radius),
        min(Q(1), center+radius)
    )


def audit31():

    r = read("QN031")

    assert r["checkpoint"] == "QN031"
    assert r["status"] == "PASS"

    def walk(x):

        if isinstance(x, dict):

            if (
                "geometric_coordinate" in x
                and "lbfgs_analytic_gradient" in x
            ):

                yield x

            else:

                for v in x.values():
                    yield from walk(v)

        elif isinstance(x, list):

            for v in x:
                yield from walk(v)

    rows = list(walk(r))

    assert len(rows) == 7

    for x in rows:

        assert x["exact_rational_evaluation"]

        assert not x["global_schedule_optimum_certified"]

        for key in (
            "geometric_coordinate",
            "lbfgs_analytic_gradient"
        ):

            z = x[key]

            counts = z["paired_passes_per_start"]

            assert (
                len(counts) ==
                x["starts"] ==
                len(z["per_start_success"])
            )

            assert all(
                0 <= c <= x["paired_pass_budget_per_start"]
                for c in counts
            )

            assert sum(counts) == z["total_paired_passes"]

            near(
                z["best_success"],
                max(z["per_start_success"])
            )

            near(
                Q(z["best_success_exact_lower"]),
                z["best_success"]
            )

            assert z["robust_gain_certified"] == (
                Q(z["robust_gain_lower_exact"]) > 0
            )

        diff = Q(x["geometric_minus_lbfgs_exact_lower"])

        near(diff, x["geometric_minus_lbfgs"])

        near(
            diff,
            x["geometric_coordinate"]["best_success"] -
            x["lbfgs_analytic_gradient"]["best_success"]
        )

    print(
        "QN031 PASS: saved benchmark arithmetic "
        "(not independent optimizer replay)",
        flush=True
    )

    return len(rows)


def audit32():

    r = read("QN032")

    assert r["status"] == "PASS"

    count = 0

    for name, z in r["results"].items():

        for n, row in z["lengths"].items():

            n = int(n)

            f, s = exact(name, S[name], Q(0), n)

            bf, bs = exact(name, BASE, Q(0), n)

            near(f, row["mean_bit_accuracy_schedule"])
            near(bf, row["mean_bit_accuracy_baseline"])

            near(s, row["stationary_schedule_success"], True)
            near(bs, row["local_baseline_success"], True)

            d = Q(row["per_active_site_noise_uncertainty_radius"])

            assert Q(
                row["mean_bit_accuracy_gain_exact_lower"]
            ) == floor(f-bf)

            assert Q(
                row["mean_bit_accuracy_robust_gain_exact_lower"]
            ) == floor(f-bf-24*n*d)

            assert row["mean_bit_accuracy_robust_gain_certified"] == (
                f-bf > 24*n*d
            )

            assert Q(row["success_lower_exact"]) == floor(s)

            assert Q(row["gain_lower_exact"]) == floor(s-bs)

            assert Q(
                row["robust_gain_lower_exact"]
            ) == floor(s-bs-24*n*d)

            assert row["robust_gain_certified"] == (
                s-bs > 24*n*d
            )

            assert Q(
                row["relative_success_factor_lower_exact"]
            ) == floor(s/bs)

            count += 1

        print("QN032:", name, "verified", flush=True)

    assert count == 15

    print(
        "QN032 PASS:",
        count,
        "independent exact transfer replays",
        flush=True
    )

    return count


def err(name, g, d, e):

    return (
        (12*d+g*e) *
        (1+1/(1-kappa(name)))
    )


def audit33():

    r = read("QN033")

    assert r["status"] == "PASS"

    count = 0

    for name, z in r["results"].items():

        d = Q(z["background_noise_uncertainty"])
        e = Q(z["gate_error_uncertainty"])

        g = sum(v != I for v in S[name])

        assert g == z["active_controls_per_bit"]

        assert Q(
            z["contraction_upper_exact"]
        ) == kappa(name)

        penalty = (
            err(name, 0, d, e) +
            err(name, g, d, e)
        )

        assert Q(
            z["uniform_comparison_penalty_exact"]
        ) == penalty

        for row in z["results"]:

            n = row["bits"]

            p = Q(row["added_gate_error_probability"])

            f, s = exact(name, S[name], p, n)

            bf, bs = exact(name, BASE, Q(0), n)

            near(f, row["fixed_schedule_mean_accuracy"])

            near(bf, row["baseline_mean_accuracy"])

            near(f-bf, row["nominal_mean_gain"])

            near(s, row["fixed_schedule_whole_string_success"], True)

            near(bs, row["baseline_whole_string_success"], True)

            assert Q(
                row["robust_mean_gain_lower_exact"]
            ) == floor(f-bf-penalty)

            assert row["robust_mean_gain_certified"] == (
                f-bf > penalty
            )

            assert row["whole_string_robust_gain_certified"] == (
                s-bs > n*(24*d+g*e)
            )

            count += 1

        print("QN033:", name, "verified", flush=True)

    assert count == 88

    print(
        "QN033 PASS:",
        count,
        "independent noisy-control replays",
        flush=True
    )

    return count


def audit34():

    r = read("QN034")

    assert r["status"] == "PASS"

    count = 0
    certs = 0

    actions = {
        "RECOVER": 0,
        "SKIP": 0
    }

    for name, z in r["results"].items():

        d = Q(z["background_uncertainty"])

        e = Q(z["gate_error_uncertainty"])

        pos = [
            i for i, v in enumerate(S[name])
            if v != I
        ]

        assert z["active_positions"] == [
            list(divmod(i, 2))
            for i in pos
        ]

        N = len(pos)

        zero = "0"*N
        full = "1"*N

        lib = {}

        for bits in product((0, 1), repeat=N):

            ph = list(BASE)

            for yes, i in zip(bits, pos):

                if yes:
                    ph[i] = S[name][i]

            lib["".join(map(str, bits))] = (
                sum(bits),
                tuple(ph)
            )

        for row in z["results"]:

            n = row["bits"]

            p = Q(row["gate_error_probability"])

            cost = Q(row["cost_per_control"])

            saved = row["candidate_certificates"]

            assert len(lib) == row["candidate_count"]

            assert set(lib) == set(saved)

            bounds = {}

            for mask, (g, ph) in lib.items():

                lo, hi = interval(name, ph, p, n)

                u = err(name, g, d, e)

                L = max(Q(0), lo-u)-cost*g

                U = min(Q(1), hi+u)-cost*g

                assert saved[mask]["gates"] == g

                assert Q(
                    saved[mask]["utility_lower"]
                ) == floor(L)

                assert Q(
                    saved[mask]["utility_upper"]
                ) == ceil(U)

                bounds[mask] = (L, U)

                certs += 1

            best = min(
                bounds,
                key=lambda s: (
                    -bounds[s][0],
                    lib[s][0],
                    s
                )
            )

            sel = (
                best
                if (
                    best != zero and
                    bounds[best][0] > bounds[zero][1]
                )
                else zero
            )

            assert row["selected_mask"] == sel

            g, ph = lib[sel]

            f, _ = exact(name, ph, p, n)

            bf, _ = exact(name, BASE, Q(0), n)

            ff, _ = exact(name, S[name], p, n)

            near(f, row["selected_accuracy"])

            near(bf, row["baseline_accuracy"])

            near(ff, row["full_schedule_accuracy"])

            near(f-cost*g, row["selected_utility"])

            near(bf, row["baseline_utility"])

            near(ff-cost*N, row["full_schedule_utility"])

            gain = (
                bounds[sel][0]-bounds[zero][1]
                if sel != zero
                else Q(0)
            )

            regret = (
                max(U for L, U in bounds.values()) -
                bounds[sel][0]
            )

            assert Q(
                row["robust_utility_gain_lower_exact"]
            ) == floor(gain)

            assert Q(
                row["finite_library_regret_upper_exact"]
            ) == ceil(regret)

            assert row["active_controls"] == g

            assert row["action"] == (
                "RECOVER" if sel != zero else "SKIP"
            )

            actions[row["action"]] += 1

            count += 1

            print(
                "QN034",
                name,
                p,
                n,
                cost,
                "PASS",
                flush=True
            )

    assert count == 88

    print(
        "QN034 PASS:",
        count,
        "decisions;",
        certs,
        "candidate certificates",
        flush=True
    )

    return count, certs, actions


if __name__ == "__main__":

    c31 = audit31()
    c32 = audit32()
    c33 = audit33()

    c34, certs, actions = audit34()

    result = {
        "checkpoint": "QN035",
        "status": "PASS",

        "QN031_saved_arithmetic_cases": c31,

        "QN031_independent_witness_replay": False,

        "QN032_independent_exact_cases": c32,

        "QN033_independent_exact_cases": c33,

        "QN034_independent_decisions": c34,

        "QN034_candidate_certificates": certs,

        "QN034_actions": actions,

        "optimizer_rerun": False,

        "physical_validation_claim": False,

        "global_recovery_optimum_claim": False
    }

    Path("verification.json").write_text(
        json.dumps(result, indent=2)+"\n"
    )

    print(json.dumps(result, indent=2))

    print(
        "PASS: QN035 — Independent fixed-certificate "
        "milestone audit"
    )
