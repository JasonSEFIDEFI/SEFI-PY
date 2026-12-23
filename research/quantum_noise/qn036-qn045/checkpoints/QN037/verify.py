from fractions import Fraction as Q
from pathlib import Path
from itertools import product, combinations
import importlib.util
import json

ROOT = Path(__file__).resolve().parent.parent

spec = importlib.util.spec_from_file_location(
    "qn036", ROOT / "QN036" / "verify.py"
)

s = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s)

m = s.m

D = s.D
EPS = s.EPS


def floor(x):

    return str(m.floor(x))


def ceil(x):

    return str(m.ceil(x))


def masks(name):

    active = tuple(
        i for i, z in enumerate(m.S[name])
        if z != m.I
    )

    return active, (0,)*6


def phase(name, mask):

    return tuple(
        z if mask[i] else m.I
        for i, z in enumerate(m.S[name])
    )


def score(name, p, n, cost, mask):

    ph = phase(name, mask)

    lo, hi = m.interval(name, ph, p, n)

    g = sum(mask)

    err = m.err(name, g, D, EPS)

    return (
        max(Q(0), lo-err)-cost*g,
        min(Q(1), hi+err)-cost*g,
        lo-cost*g,
        hi-cost*g
    )


def greedy(name, p, n, cost):

    active, zero = masks(name)

    # Explicit non-exhaustive candidate budget.

    limit = min(
        2**len(active)-1,
        3*len(active)+1
    )

    visited = {}
    history = []

    def get(mask):

        if mask not in visited:

            if len(visited) >= limit:

                return None

            visited[mask] = score(
                name, p, n, cost, mask
            )

        return visited[mask]

    def rank(mask):

        return (
            -visited[mask][0],
            sum(mask),
            mask
        )

    # Include both baseline and existing trained recovery.

    get(zero)

    full = tuple(
        int(i in active)
        for i in range(6)
    )

    get(full)

    # Initial individual-control sensitivity ranking.

    singles = []

    for i in active:

        z = s.toggle(zero, i)

        get(z)

        singles.append((i, z))

    order = [
        i for i, z in sorted(
            singles,
            key=lambda t: rank(t[1])
        )
    ]

    current = min(visited, key=rank)

    history.append({
        "stage": "baseline_full_and_singletons",
        "mask": current
    })

    # Recompute contextual sensitivities around
    # the incumbent recovery policy.

    while len(visited) < limit:

        candidates = []

        for i in order:

            z = s.toggle(current, i)

            if get(z) is not None:

                candidates.append(z)

        best = min(
            [current]+candidates,
            key=rank
        )

        if visited[best][0] > visited[current][0]:

            current = best

            history.append({
                "stage": "one_flip",
                "mask": current
            })

            continue

        # Limited pair rescue:
        # account for possible cooperative interactions.

        fresh = 0
        pair = []

        for i, j in combinations(order, 2):

            z = s.toggle(
                s.toggle(current, i),
                j
            )

            if z in visited:

                continue

            if get(z) is None:

                break

            pair.append(z)

            fresh += 1

            if fresh == 3:

                break

        best = min(
            [current]+pair,
            key=rank
        )

        if visited[best][0] > visited[current][0]:

            current = best

            history.append({
                "stage": "pair_rescue",
                "mask": current
            })

            continue

        break

    best = min(visited, key=rank)

    # Select recovery only when its advantage is certified.

    selected = (
        best
        if (
            best != zero and
            visited[best][0] > visited[zero][1]
        )
        else zero
    )

    assert len(visited) <= limit < 2**len(active)

    assert (
        selected == zero or
        visited[selected][0] > visited[zero][1]
    )

    return selected, visited, history, limit


def reference(name, p, n, cost):

    # Exhaustive reference is constructed only after
    # the budget-limited search is frozen.

    active, zero = masks(name)

    ref = {}

    for bits in product((0, 1), repeat=len(active)):

        z = list(zero)

        for i, bit in zip(active, bits):

            z[i] = bit

        z = tuple(z)

        ref[z] = score(name, p, n, cost, z)

    robust_best = min(
        ref,
        key=lambda z: (
            -ref[z][0],
            sum(z),
            z
        )
    )

    reference_selected = (
        robust_best
        if (
            robust_best != zero and
            ref[robust_best][0] > ref[zero][1]
        )
        else zero
    )

    # Exact nominal optimum:
    # use interval screening and then verify
    # only candidates capable of attaining the maximum.

    best_lower = max(
        v[2] for v in ref.values()
    )

    contenders = [
        z for z, v in ref.items()
        if v[3] >= best_lower
    ]

    exacts = {}

    for z in contenders:

        f, _ = m.exact(
            name,
            phase(name, z),
            p,
            n
        )

        exacts[z] = f-cost*sum(z)

        assert (
            ref[z][2] <=
            exacts[z] <=
            ref[z][3]
        )

    optimum = max(exacts.values())

    assert all(
        ref[z][3] < optimum
        for z in ref
        if z not in exacts
    )

    return (
        ref,
        reference_selected,
        optimum,
        len(contenders)
    )


def run(name, p, n, cost):

    active, zero = masks(name)

    sel, visited, history, limit = greedy(
        name, p, n, cost
    )

    # Freeze all search decisions before generating
    # the independent exhaustive comparison.

    frozen = dict(visited)

    ref, rsel, optimum, num_finalists = reference(
        name, p, n, cost
    )

    assert frozen == visited

    assert all(
        ref[z] == v
        for z, v in frozen.items()
    )

    f, _ = m.exact(
        name,
        phase(name, sel),
        p,
        n
    )

    base, _ = m.exact(
        name, m.BASE, p, n
    )

    u = f-cost*sum(sel)

    assert ref[sel][2] <= u <= ref[sel][3]

    gap = optimum-u

    assert gap >= 0

    robust_gain = (
        ref[sel][0]-ref[zero][1]
        if sel != zero
        else Q(0)
    )

    assert robust_gain >= 0

    robust_regret = (
        max(v[1] for v in ref.values()) -
        ref[sel][0]
    )

    assert robust_regret >= 0

    lower_loss = (
        max(v[0] for v in ref.values()) -
        ref[sel][0]
    )

    assert lower_loss >= 0

    out = {
        "bits": n,

        "gate_error_probability": str(p),

        "cost_per_control": str(cost),

        "selected_mask": list(sel),

        "reference_selected_mask": list(rsel),

        "action":
            "RECOVER" if sel != zero else "SKIP",

        "selected_accuracy": float(f),

        "baseline_accuracy": float(base),

        "selected_controls": sum(sel),

        "available_controls": len(active),

        "selected_utility": float(u),

        "exact_nominal_optimum": float(optimum),

        "nominal_optimality_gap_upper_exact":
            ceil(gap),

        "nominal_optimality_gap":
            float(gap),

        "nominal_optimum_attained":
            gap == 0,

        "robust_improvement_lower_exact":
            floor(robust_gain),

        "exhaustive_robust_regret_upper_exact":
            ceil(robust_regret),

        "reference_lower_bound_loss_upper_exact":
            ceil(lower_loss),

        "same_decision_as_exhaustive_robust":
            sel == rsel,

        "search_models": len(visited),

        "search_budget": limit,

        "exhaustive_models": len(ref),

        "reference_exact_finalists":
            num_finalists,

        "model_count_reduction_fraction":
            1-len(visited)/len(ref),

        "search_history": history,

        "evaluated_masks": [
            list(z) for z in visited
        ]
    }

    print(
        name,
        p,
        n,
        cost,
        out["action"],
        "models",
        len(visited),
        "/",
        len(ref),
        "gap",
        float(gap),
        "reference_match",
        sel == rsel,
        "robust_gain",
        float(robust_gain),
        flush=True
    )

    return out


if __name__ == "__main__":

    results = {}

    for name in ("moderate", "weak"):

        rows = []

        for p in map(
            Q,
            ("0", "1/100", "1/10", "1/4")
        ):

            for n in (16, 1024):

                for cost in map(
                    Q,
                    ("0", "1/200")
                ):

                    rows.append(
                        run(name, p, n, cost)
                    )

        results[name] = rows

    rows = [
        r
        for z in results.values()
        for r in z
    ]

    assert len(rows) == 32

    assert all(
        r["search_models"] < r["exhaustive_models"]
        for r in rows
    )

    assert any(
        r["action"] == "RECOVER"
        for r in rows
    )

    assert any(
        r["action"] == "SKIP"
        for r in rows
    )

    summary = {
        "cases": len(rows),

        "recover_decisions":
            sum(
                r["action"] == "RECOVER"
                for r in rows
            ),

        "skip_decisions":
            sum(
                r["action"] == "SKIP"
                for r in rows
            ),

        "exact_nominal_optimum_cases":
            sum(
                r["nominal_optimum_attained"]
                for r in rows
            ),

        "matching_exhaustive_robust_decisions":
            sum(
                r["same_decision_as_exhaustive_robust"]
                for r in rows
            ),

        "maximum_nominal_gap":
            max(
                r["nominal_optimality_gap"]
                for r in rows
            ),

        "total_search_models":
            sum(
                r["search_models"]
                for r in rows
            ),

        "total_exhaustive_models":
            sum(
                r["exhaustive_models"]
                for r in rows
            )
    }

    Path("verification.json").write_text(
        json.dumps({
            "checkpoint": "QN037",

            "status": "PASS",

            "budget_limited_search": True,

            "reference_constructed_after_search": True,

            "global_optimality_claim": False,

            "physical_validation_claim": False,

            "summary": summary,

            "results": results

        }, indent=2)+"\n"
    )

    print(json.dumps(summary, indent=2))

    print(
        "PASS: QN037 — Budget-limited "
        "geometric recovery selection"
    )
