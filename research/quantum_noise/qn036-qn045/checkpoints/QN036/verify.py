from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import importlib.util
import json
import numpy as np

ROOT = Path(__file__).resolve().parent.parent

spec = importlib.util.spec_from_file_location(
    "qn035", ROOT / "QN035" / "verify.py"
)

m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

PRICE = Q(1, 1000)
N = 1024

D = Q(1, 10**7)
EPS = Q(1, 10**5)

O = np.array([0, 0, 0, 1], dtype=object)

E = np.array([
    [1, 0],
    [0, 1],
    [0, 1],
    [-1, 0]
], dtype=object)

ID = np.eye(2, dtype=object)


def norm1(v):

    return sum(abs(x) for x in v)


def inv(M):

    return np.column_stack([
        m.solve(M, ID[:, j])
        for j in range(2)
    ])


def sign(x):

    return int(x > 0)-int(x < 0)


def lower(x):

    return str(m.floor(x))


def upper(x):

    return str(m.ceil(x))


@lru_cache(None)
def model(name, p, mask):

    ph = tuple(
        z if mask[i] else m.I
        for i, z in enumerate(m.S[name])
    )

    T, V = m.transfer(name, ph, p)

    A = (V @ E)[:2, :]
    b = (V @ O)[:2]

    assert np.array_equal(V @ E, E @ A)

    assert np.array_equal(V @ O, O+E @ b)

    k = m.kappa(name)

    G = k*k*ID-A.T @ A

    assert G[0, 0] >= 0

    assert G[1, 1] >= 0

    assert (
        G[0, 0]*G[1, 1] >= G[0, 1]**2
    )

    r = m.TR @ T

    q = r @ E

    r0 = r @ O

    R = inv(ID-A)

    u = R @ b

    assert (
        (u[0]-Q(1, 2))**2+u[1]**2 <= Q(1, 4)
    )

    assert np.array_equal(A @ u+b, u)

    f = r0+q @ u

    assert 0 <= f <= 1

    return A, b, q, r0, R, u, f, ph


def toggle(mask, i):

    return tuple(
        (1-v) if j == i else v
        for j, v in enumerate(mask)
    )


def marginal(name, p, base, i):

    new = toggle(base, i)

    A, b, q, r0, R, u, f, ph = model(
        name, p, base
    )

    B, c, s, s0, S, v, g, ph2 = model(
        name, p, new
    )

    dA = B-A
    db = c-b
    dq = s-q
    dr = s0-r0

    h = dA @ u+db

    # Separate immediate readout sensitivity
    # from the effect on retained ancilla information.

    direct = dr+dq @ u

    memory = q @ R @ h

    gate_change = sum(new)-sum(base)

    linear = (
        direct+memory-PRICE*gate_change
    )

    # Exact fixed-point displacement.

    shift = v-u

    assert np.array_equal(shift, S @ h)

    exact = g-f-PRICE*gate_change

    w = dq+q @ R @ dA

    remainder = w @ shift

    assert exact == linear+remainder

    # Exact rational bound on nonlinear remainder.

    bound = (
        norm1(w)*norm1(h) /
        (1-m.kappa(name))
    )

    assert abs(remainder) <= bound

    # Independently test randomized activation of one slot.

    t = Q(1, 1000)

    At = A+t*dA

    bt = b+t*db

    ut = m.solve(ID-At, bt)

    ft = r0+t*dr+(q+t*dq) @ ut

    small_step = (
        ft-f-t*PRICE*gate_change
    )

    assert (
        abs(small_step-t*linear) <= t*t*bound
    )

    # Robust comparison of the two stationary policies.

    error = (
        m.err(name, sum(base), D, EPS) +
        m.err(name, sum(new), D, EPS)
    )

    if linear-bound-error > 0:

        cert = "POSITIVE"

    elif linear+bound+error < 0:

        cert = "NEGATIVE"

    else:

        cert = "INCONCLUSIVE"

    if cert == "POSITIVE":

        assert exact > error

    if cert == "NEGATIVE":

        assert exact < -error

    # Separately certify finite-horizon performance.

    lo, hi = m.interval(name, ph, p, N)

    lo2, hi2 = m.interval(name, ph2, p, N)

    finite_lo = (
        lo2-hi-PRICE*gate_change-error
    )

    finite_hi = (
        hi2-lo-PRICE*gate_change+error
    )

    return {
        "slot": i,

        "layer": i//2,

        "qubit": i%2,

        "action":
            "ADD" if new[i] else "REMOVE",

        "immediate_accuracy_derivative":
            float(direct),

        "ancilla_memory_derivative":
            float(memory),

        "linear_utility_prediction":
            float(linear),

        "exact_stationary_utility_change":
            float(exact),

        "exact_stationary_change_lower":
            lower(exact),

        "nonlinear_remainder":
            float(remainder),

        "remainder_bound_upper_exact":
            upper(bound),

        "robust_stationary_sign":
            cert,

        "finite_1024_robust_gain_lower":
            lower(finite_lo),

        "finite_1024_robust_gain_upper":
            upper(finite_hi),

        "finite_1024_robust_sign":
            "POSITIVE"
            if finite_lo > 0
            else "NEGATIVE"
            if finite_hi < 0
            else "INCONCLUSIVE",

        "resolvent_identity_verified": True,

        "randomized_activation_check": True
    }


def run(name, p):

    before = model.cache_info().misses

    active = [
        i for i, z in enumerate(m.S[name])
        if z != m.I
    ]

    zero = (0,)*6

    full = tuple(
        int(i in active)
        for i in range(6)
    )

    base = model(name, p, zero)[6]

    # Individual influence when adding to the baseline.

    adds = [
        marginal(name, p, zero, i)
        for i in active
    ]

    # Individual influence when removing from full recovery.

    removes = [
        marginal(name, p, full, i)
        for i in active
    ]

    singles = {
        i: model(name, p, toggle(zero, i))[6]
        for i in active
    }

    pairs = []

    # Determine whether pairs are cooperative or antagonistic.

    for i, j in combinations(active, 2):

        both = toggle(toggle(zero, i), j)

        f = model(name, p, both)[6]

        interaction = (
            f-singles[i]-singles[j]+base
        )

        pairs.append({
            "slots": [i, j],

            "interaction": float(interaction),

            "interaction_sign": sign(interaction),

            "interaction_lower_exact":
                lower(interaction),

            "interaction_upper_exact":
                upper(interaction)
        })

    best = max(
        active,
        key=lambda i: (singles[i], -i)
    )

    one = toggle(zero, best)

    lo, hi = m.interval(
        name,
        model(name, p, one)[7],
        p,
        N
    )

    blo, bhi = m.interval(
        name, m.BASE, p, N
    )

    flo, fhi = m.interval(
        name,
        model(name, p, full)[7],
        p,
        N
    )

    error = (
        m.err(name, 1, D, EPS) +
        m.err(name, 0, D, EPS)
    )

    robust_lo = lo-bhi-PRICE-error

    out = {
        "gate_noise": str(p),

        "assigned_cost": str(PRICE),

        "active_slots": active,

        "stationary_baseline": float(base),

        "stationary_full":
            float(model(name, p, full)[6]),

        "best_single_slot": best,

        "stationary_best_single":
            float(singles[best]),

        "finite_1024_single_accuracy_lower":
            lower(lo),

        "finite_1024_single_accuracy_upper":
            upper(hi),

        "finite_1024_single_robust_utility_gain_lower":
            lower(robust_lo),

        "finite_1024_single_robust_gain_certified":
            robust_lo > 0,

        "finite_1024_full_accuracy_upper":
            upper(fhi),

        "positive_pair_interactions":
            sum(
                z["interaction_sign"] > 0
                for z in pairs
            ),

        "negative_pair_interactions":
            sum(
                z["interaction_sign"] < 0
                for z in pairs
            ),

        "robust_signs_certified":
            sum(
                z["robust_stationary_sign"] != "INCONCLUSIVE"
                for z in adds+removes
            ),

        "models_constructed":
            model.cache_info().misses-before,

        "exhaustive_library_size":
            2**len(active),

        "add_sensitivities": adds,

        "remove_sensitivities": removes,

        "pair_interactions": pairs
    }

    assert out["models_constructed"] <= (
        2+2*len(active)+len(pairs)
    )

    print(
        name,
        str(p),
        {
            k: out[k]
            for k in (
                "best_single_slot",
                "stationary_baseline",
                "stationary_full",
                "stationary_best_single",
                "finite_1024_single_robust_utility_gain_lower",
                "positive_pair_interactions",
                "negative_pair_interactions",
                "robust_signs_certified",
                "models_constructed",
                "exhaustive_library_size"
            )
        },
        flush=True
    )

    return out


if __name__ == "__main__":

    results = {}

    for name in ("moderate", "weak"):

        results[name] = [
            run(name, p)
            for p in map(
                Q,
                ("0", "1/100", "1/10", "1/4")
            )
        ]

    rows = [
        r
        for name in results
        for r in results[name]
    ]

    assert any(
        r["positive_pair_interactions"]
        for r in rows
    )

    assert any(
        r["negative_pair_interactions"]
        for r in rows
    )

    assert any(
        r["finite_1024_single_robust_gain_certified"]
        for r in rows
    )

    Path("verification.json").write_text(
        json.dumps({
            "checkpoint": "QN036",

            "status": "PASS",

            "exact_resolvent_identities": True,

            "continuous_optimizer_used": False,

            "exhaustive_subset_search": False,

            "stationary_objective": True,

            "finite_horizon_crosschecks": True,

            "global_policy_optimality_claim": False,

            "physical_validation_claim": False,

            "results": results

        }, indent=2)+"\n"
    )

    print(
        "PASS: QN036 — Exact geometric control sensitivity"
    )
