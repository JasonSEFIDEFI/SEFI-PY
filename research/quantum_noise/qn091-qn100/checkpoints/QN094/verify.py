from fractions import Fraction as F
from pathlib import Path
from math import factorial
import json

# Four predetermined decision opportunities.
# Each has error <= exp(-6) < 1/400.
# Consequently, total error < 1/100.

assert sum(F(6)**k/factorial(k)
           for k in range(16)) > 400


def bounds(n, margin, rho):
    s = 1-rho
    a = n*s*margin-rho

    if a <= 0:
        return F(0), F(0)

    hoeffding = 2*a*a/n

    delta = a/(n*s)

    freedman = n*s*delta*delta / (
        2*(1+delta/3)
    )

    return hoeffding, freedman


def exponent(n, margin, rho):
    return max(bounds(n, margin, rho))


def minimum_n(margin, rho, target):
    lo, hi = 0, 1

    while exponent(hi, margin, rho) < target:
        hi *= 2

    while hi-lo > 1:
        mid = (lo+hi)//2
        if exponent(mid, margin, rho) >= target:
            hi = mid
        else:
            lo = mid

    assert exponent(hi, margin, rho) >= target

    if hi > 1:
        assert exponent(hi-1, margin, rho) < target

    return hi


# Exact conditional variance controls.
#
# Y_t | Y_(t-1) is Bernoulli with
# q = rho*Y_(t-1) + (1-rho)*p.
#
# q*(1-q) <= 1-rho.

checks = 0

for i in range(21):
    for j in range(21):
        p = F(i,20)
        rho = F(j,20)

        for last in (0,1):
            q = rho*last+(1-rho)*p
            assert q*(1-q) <= 1-rho
            checks += 1

print("Exact variance checks:", checks)


def decision_cutoffs(n, bad, good, h, rho):
    boundary = int(n*h)

    # Largest count permitting early acceptance.
    lo, hi = -1, boundary+1
    while hi-lo > 1:
        k = (hi+lo)//2

        if exponent(n, bad-F(k,n), rho) >= 6:
            lo = k
        else:
            hi = k

    accept = lo

    # Smallest count permitting early rejection.
    lo, hi = boundary, n+1
    while hi-lo > 1:
        k = (hi+lo)//2

        if exponent(n, F(k,n)-good, rho) >= 6:
            hi = k
        else:
            lo = k

    reject = hi

    assert accept < reject

    return {
        "transitions": n,
        "accept_count_at_most": accept,
        "reject_count_at_least": reject
    }


previous = json.loads(
    Path("../QN092/verification.json").read_text()
)

assert previous["status"] == "PASS"

old = json.loads(
    Path("../QN093/verification.json").read_text()
)

assert old["status"] == "PASS"

report = {}

for name, case in previous["results"].items():

    models = case["pairs"]["2"]["duration_candidates"]
    report[name] = {}

    for rho in (F(0), F(1,2), F(9,10), F(99,100)):

        candidates = []

        for model in models:

            if model["sufficient_replicates"] is None:
                continue

            bad = F(model["bad_event_interval"][0])
            good = F(model["good_event_interval"][1])
            h = F(model["threshold_exact"])
            k = model["ticks"]

            margin = min(bad-h, h-good)

            if margin <= 0:
                continue

            n = minimum_n(margin, rho, 6)

            # n transitions require n+1 observations.
            cost = (n+1)*(2+3*k)

            candidates.append(
                (cost, n, k, bad, good, h, margin)
            )

        assert candidates

        cost, n, k, bad, good, h, margin = min(candidates)

        stages = sorted(set(
            max(1, (n+d-1)//d)
            for d in (8,4,2,1)
        ))

        schedule = [
            decision_cutoffs(t,bad,good,h,rho)
            for t in stages
        ]

        # Final stage must allow a decision
        # for every possible observed count.

        assert (
            schedule[-1]["accept_count_at_most"]+1
            == schedule[-1]["reject_count_at_least"]
        )

        a,b = bounds(n,margin,rho)

        ref = old["results"][name]["certified_budgets"][str(rho)]

        old_n = ref["certified_samples"]
        old_k = case["pairs"]["2"][
            "chosen_sufficient_equal_weight_probe"
        ]["ticks"]

        old_cost = (old_n+1)*(2+3*old_k)

        result = {
            "rho_upper": str(rho),
            "selected_ticks": k,
            "maximum_transitions": n,
            "maximum_observations": n+1,
            "maximum_modeled_work": cost,
            "QN093_modeled_work_corrected": old_cost,
            "old_over_new_cost": old_cost/cost,
            "bound": (
                "FREEDMAN" if b>a else "HOEFFDING"
            ),
            "error_upper": "1/100",
            "tested_duration_candidates": len(candidates),
            "decision_schedule": schedule
        }

        report[name][str(rho)] = result

        print(
            name,
            "rho", rho,
            "ticks", k,
            "observations", n+1,
            "old/new cost", round(old_cost/cost,4),
            "certificate", result["bound"]
        )

assert any(
    r["old_over_new_cost"] > 1
    for cases in report.values()
    for r in cases.values()
)

Path("verification.json").write_text(
    json.dumps({
        "checkpoint": "QN094",
        "status": "PASS",
        "exact_variance_checks": checks,
        "finite_library_cost_minimum": True,
        "adaptive_early_stopping": True,
        "maximum_decision_opportunities": 4,
        "known_persistence_bound_required": True,
        "global_optimum_claim": False,
        "physical_validation_claim": False,
        "results": report
    }, indent=2)+"\n"
)

print()
print("PASS: QN094 — Adaptive minimum-cost geometric calibration")
