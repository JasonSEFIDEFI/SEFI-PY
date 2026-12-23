from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from math import lcm
import json
import numpy as np

ROOT = Path(__file__).resolve().parent.parent

prior = json.loads(
    (ROOT / "QN032" / "verification.json").read_text()
)

saved = json.loads(
    (ROOT / "QN032" / "phase_schedules.json").read_text()
)

I = (Q(1), Q(0))
BASE = [[I, I] for _ in range(3)]

TR = np.array([1, 0, 0, 1], dtype=object)
RHO = np.array([1, -1, -1, 1], dtype=object)


def maps(a, lam, phases, p):
    # Exact transfer maps with noisy active corrections.

    h = np.array([[1, 1], [1, -1]], dtype=object)
    H = np.kron(h, np.eye(2, dtype=int)).astype(object)

    T = np.zeros((4, 4), dtype=object)
    V = T.copy()

    for bit in (0, 1):

        idx = [
            j ^ int(bool(bit and (j & 2)))
            for j in range(4)
        ]

        for k, (i, j) in enumerate(
            product(range(2), repeat=2)
        ):

            r = np.zeros((4, 4), dtype=object)
            r[i, j] = Q(1)

            for t in range(3):

                if t != 1:
                    r = (H @ r @ H.T) / Q(2)
                else:
                    r = r[np.ix_(idx, idx)]

                for q, mask in enumerate((2, 1)):

                    # Amplitude damping.

                    s = np.zeros((4, 4), dtype=object)

                    for u, v in product(range(4), repeat=2):

                        u1 = bool(u & mask)
                        v1 = bool(v & mask)

                        s[u, v] += (
                            r[u, v] *
                            a**(int(u1) + int(v1))
                        )

                        if u1 and v1:
                            s[u ^ mask, v ^ mask] += (
                                r[u, v] * (1 - a*a)
                            )

                    # Dephasing.

                    for u, v in product(range(4), repeat=2):
                        if bool(u & mask) != bool(v & mask):
                            s[u, v] *= lam

                    c, z = phases[t][q]

                    if (c, z) != I:

                        assert c*c + z*z == 1

                        uu = (1 + c) / 2
                        vv = (1 - c) / 2
                        uv = z / 2

                        R = np.zeros((4, 4), dtype=object)

                        # Exact Y-axis rotation of density matrix.

                        for u in range(4):

                            if u & mask:
                                continue

                            for v in range(4):

                                if v & mask:
                                    continue

                                x = s[u, v]
                                y = s[u, v | mask]
                                w = s[u | mask, v]
                                f = s[u | mask, v | mask]

                                R[u, v] = (
                                    uu*x + vv*f - uv*(y+w)
                                )

                                R[u, v | mask] = (
                                    uv*(x-f) + uu*y - vv*w
                                )

                                R[u | mask, v] = (
                                    uv*(x-f) + uu*w - vv*y
                                )

                                R[u | mask, v | mask] = (
                                    vv*x + uu*f + uv*(y+w)
                                )

                        # Additional depolarizing noise.
                        # D_p(rho) = (1-p)rho + p I/2 Tr_site(rho)

                        s = (1-p) * R

                        for u, v in product(range(4), repeat=2):

                            if bool(u & mask) == bool(v & mask):

                                x = u & ~mask
                                y = v & ~mask

                                s[u, v] += p * (
                                    R[x, y] +
                                    R[x | mask, y | mask]
                                ) / 2

                    r = s

            T[:, k] += (
                r[
                    2*bit:2*bit+2,
                    2*bit:2*bit+2
                ].reshape(4) / Q(2)
            )

            V[:, k] += (
                (r[:2, :2] + r[2:, 2:]).reshape(4) / Q(2)
            )

    assert np.array_equal(TR @ V, TR)

    return T, V


def power(M, n, v):

    # Exact rational transfer evaluation by binary powering.

    d = lcm(*(Q(x).denominator for x in M.flat))

    A = np.array(
        [int(Q(x)*d) for x in M.flat],
        dtype=object
    ).reshape(M.shape)

    v = np.array(v, dtype=object)
    k = n

    while k:

        if k & 1:
            v = A @ v

        k //= 2

        if k:
            A = A @ A

    return v, 2*d**n


def evaluate(T, V, n):

    v, den = power(T, n, RHO)

    success = Q(v[0] + v[3], den)

    W = np.zeros((5, 5), dtype=object)

    W[:4, :4] = V
    W[4, :4] = TR @ T
    W[4, 4] = 1

    v, den = power(W, n, [1, -1, -1, 1, 0])

    mean = Q(v[4], den*n)

    assert 0 <= mean <= 1
    assert 0 <= success <= 1

    return mean, success


def dense_check(a, lam, ph, p):

    # Independent four-qubit Kraus simulation.
    # Three data qubits plus the retained ancilla.

    a, lam, p = map(float, (a, lam, p))

    Id = np.eye(2)
    H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    Z = np.diag([1, -1])
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])

    K = [
        np.diag([1, a]),
        np.array([[0, np.sqrt(1-a*a)], [0, 0]])
    ]

    def ch(r, M):
        return M @ r @ M.conj().T

    def full(M, q):

        A = np.ones((1, 1))

        for i in range(4):
            A = np.kron(A, M if i == q else Id)

        return A

    correct = 0.
    mean = 0.

    for bits in product((0, 1), repeat=3):

        v = np.zeros(16)

        v[:2] = [
            1 / np.sqrt(2),
            -1 / np.sqrt(2)
        ]

        r = np.outer(v, v).astype(complex)

        for i, bit in enumerate(bits):

            cx = np.zeros((16, 16))

            for j in range(16):

                k = j ^ int(
                    bool(bit and j & (1 << (3-i)))
                )

                cx[k, j] = 1

            for t, U in enumerate(
                (full(H, i), cx, full(H, i))
            ):

                r = ch(r, U)

                for q, site in enumerate((i, 3)):

                    r = sum(
                        ch(r, full(k, site))
                        for k in K
                    )

                    rz = ch(r, full(Z, site))

                    r = (
                        (1+lam)/2*r +
                        (1-lam)/2*rz
                    )

                    c, s = map(float, ph[t][q])

                    if ph[t][q] != I:

                        theta = np.arctan2(s, c) / 2

                        R = np.array([
                            [
                                np.cos(theta),
                                -np.sin(theta)
                            ],
                            [
                                np.sin(theta),
                                np.cos(theta)
                            ]
                        ])

                        r = ch(r, full(R, site))

                        # Independent Pauli-mixture
                        # representation of depolarization.

                        r = (
                            (1-p)*r +
                            p/4*sum(
                                ch(r, full(P, site))
                                for P in (Id, X, Y, Z)
                            )
                        )

        d = r.diagonal().real

        idx = 2*int("".join(map(str, bits)), 2)

        correct += (d[idx] + d[idx+1]) / 8

        mean += sum(
            d[j] * sum(
                ((j >> (3-i)) & 1) == b
                for i, b in enumerate(bits)
            ) / 3
            for j in range(16)
        ) / 8

    return mean, correct


def lower(x):

    d = 1 << 60

    return str(Q((x*d).__floor__(), d))


def run(name, a, lam):

    ph = [
        [tuple(map(Q, p)) for p in layer]
        for layer in saved[name]
    ]

    assert len(ph) == 3
    assert all(len(row) == 2 for row in ph)

    g = sum(z != I for row in ph for z in row)

    B, C = maps(a, lam, BASE, Q(0))

    lengths = (4, 16, 64, 1024)

    base = {
        n: evaluate(B, C, n)
        for n in lengths
    }

    T, V = maps(a, lam, ph, Q(0))

    # Reproduce saved QN032 results without reoptimization.

    for n in lengths:

        f, s = evaluate(T, V, n)

        old = prior["results"][name]["lengths"][str(n)]

        assert abs(
            float(f) - old["mean_bit_accuracy_schedule"]
        ) < 1e-10

        assert abs(
            float(s) - old["stationary_schedule_success"]
        ) < 1e-10

        assert abs(
            float(base[n][0]) -
            old["mean_bit_accuracy_baseline"]
        ) < 1e-10

    # Uniform trace-distance contraction upper bound.

    k = max(a*a, a*lam)

    assert k < 1

    # Uncertainty in each background damping dilation
    # and dephasing-error probability.

    delta = Q(1, 10**7)

    # Uncertainty in each additional gate fault probability.

    eps = Q(1, 10**5)

    b0 = 12*delta
    b1 = 12*delta + g*eps

    # Comparison error bound independent of secret length.

    penalty = (b0+b1)*(1 + 1/(1-k))

    rows = []

    probabilities = (
        "0",
        "1/10000",
        "1/1000",
        "1/200",
        "1/100",
        "1/50",
        "1/20",
        "1/10",
        "1/4",
        "1/2",
        "1"
    )

    for p in map(Q, probabilities):

        T, V = maps(a, lam, ph, p)

        # Independent checks at three noise levels.

        if p in (0, Q(1, 20), 1):

            f, s = evaluate(T, V, 3)

            df, ds = dense_check(a, lam, ph, p)

            assert abs(float(f)-df) < 1e-12
            assert abs(float(s)-ds) < 1e-12

        for n in lengths:

            f, s = evaluate(T, V, n)

            bf, bs = base[n]

            gain = f-bf
            robust = gain-penalty

            row = {
                "bits": n,

                "added_gate_error_probability": str(p),

                "active_controls_per_bit": g,

                "baseline_mean_accuracy": float(bf),

                "fixed_schedule_mean_accuracy": float(f),

                "nominal_mean_gain": float(gain),

                "uniform_robustness_penalty": float(penalty),

                "robust_mean_gain_lower_exact":
                    lower(robust),

                "robust_mean_gain_certified":
                    robust > 0,

                "baseline_whole_string_success":
                    float(bs),

                "fixed_schedule_whole_string_success":
                    float(s),

                "whole_string_robust_gain_certified":
                    s-bs > n*(b0+b1)
            }

            rows.append(row)

        print(
            name,
            str(p),
            json.dumps(rows[-1]),
            flush=True
        )

    assert any(
        r["bits"] == 1024
        and r["added_gate_error_probability"] == "0"
        and r["robust_mean_gain_certified"]
        for r in rows
    )

    assert any(
        r["bits"] == 1024
        and r["added_gate_error_probability"] == "1"
        and not r["robust_mean_gain_certified"]
        for r in rows
    )

    return {
        "active_controls_per_bit": g,

        "contraction_upper_exact": str(k),

        "background_noise_uncertainty": str(delta),

        "gate_error_uncertainty": str(eps),

        "uniform_comparison_penalty_exact": str(penalty),

        "independent_dense_check": True,

        "qn032_zero_cost_replayed": True,

        "results": rows
    }


if __name__ == "__main__":

    results = {}

    for name, a, lam in (
        ("moderate", Q(24, 25), Q(4, 5)),
        ("weak", Q(399, 401), Q(19, 20))
    ):

        results[name] = run(name, a, lam)

    Path("verification.json").write_text(
        json.dumps({
            "checkpoint": "QN033",
            "status": "PASS",
            "optimizer_rerun": False,
            "physical_validation_claim": False,
            "results": results
        }, indent=2) + "\n"
    )

    print(
        "PASS: QN033 — Fixed recovery with noisy "
        "controls and uniform robustness"
    )
