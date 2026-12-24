from fractions import Fraction as F
from pathlib import Path
from math import factorial
import json

source = json.loads(
    Path("../QN092/verification.json").read_text()
)

assert source["status"] == "PASS"

RISK_CAP = F(1,100)

ERROR_LEVELS = [
    (F(1,100), 5),
    (F(1,1000), 7),
    (F(1,10000), 10)
]

for epsilon, exponent in ERROR_LEVELS:
    assert sum(
        F(exponent)**k/factorial(k)
        for k in range(25)
    ) > 1/epsilon


def bound(n, margin, rho):
    s = 1-rho
    a = n*s*margin-rho

    if a <= 0:
        return F(0)

    delta = a/(n*s)

    return max(
        2*a*a/n,
        n*s*delta**2/(2*(1+delta/3))
    )


def samples(margin, rho, target):
    lo, hi = 0, 1

    while bound(hi,margin,rho) < target:
        hi *= 2

    while hi-lo > 1:
        mid = (lo+hi)//2

        if bound(mid,margin,rho) >= target:
            hi = mid
        else:
            lo = mid

    assert bound(hi,margin,rho) >= target
    return hi


def library(case, rho):
    pair = case["pairs"]["2"]
    target = F(case["target"])

    good = {
        mode: F(bounds[0])
        for mode,bounds in pair["good_policy_bounds"].items()
        if F(bounds[0]) >= target
    }

    assert good
    assert all(
        F(bounds[1]) < target
        for bounds in pair["bad_policy_bounds"].values()
    )

    candidates = []

    for m in pair["duration_candidates"]:

        if m["sufficient_replicates"] is None:
            continue

        p = F(m["bad_event_interval"][0])
        q = F(m["good_event_interval"][1])
        h = F(m["threshold_exact"])

        margin = min(p-h,h-q)

        if margin <= 0:
            continue

        for eps,exponent in ERROR_LEVELS:

            n = samples(margin,rho,exponent)
            work = (n+1)*(2+3*m["ticks"])

            for mode,fidelity in good.items():
                candidates.append({
                    "mode": mode,
                    "fidelity_lower": fidelity,
                    "epsilon": eps,
                    "work": work,
                    "observations": n+1,
                    "ticks": m["ticks"]
                })

    assert candidates
    return good,candidates


def choose(good,candidates,jobs,price,prior):

    # Explicit illustrative utility parameters:
    # one unit penalty for deploying a subtarget policy;
    # 0.001 surcharge for a non-NONE recovery policy.

    def surcharge(mode):
        return F(0) if mode == "NONE" else F(1,1000)

    options = [(F(0),"SKIP",None)]

    # An uncalibrated randomized execution baseline.
    # Under the bad hypothesis it may execute with
    # probability no greater than RISK_CAP.

    for mode,f in good.items():

        c = surcharge(mode)

        utility = RISK_CAP*(
            prior*(f-c)-(1-prior)*(1+c)
        )

        options.append((
            utility,
            "RANDOMIZED_UNCALIBRATED",
            {"mode":mode,"execution_probability":RISK_CAP}
        ))

    # Calibrate once, then reuse the decision for jobs
    # under an unchanged noise model.

    for candidate in candidates:

        e = candidate["epsilon"]
        f = candidate["fidelity_lower"]
        c = surcharge(candidate["mode"])

        assert e <= RISK_CAP

        utility = (
            prior*(1-e)*(f-c)
            -(1-prior)*e*(1+c)
            -price*candidate["work"]/jobs
        )

        options.append((
            utility,
            "CALIBRATE_AND_RECOVER",
            candidate
        ))

    score,action,selected = max(
        options,
        key=lambda x:x[0]
    )

    assert score >= 0

    return {
        "action":action,
        "guaranteed_utility":float(score),
        "guaranteed_utility_exact":str(score),
        "selected":{
            k: str(v) if isinstance(v,F) else v
            for k,v in selected.items()
        } if selected else None
    }


report = {}
decisions = {}

for name,case in source["results"].items():

    report[name] = {}

    for rho in (F(0),F(1,2),F(99,100)):

        good,candidates = library(case,rho)
        rows = {}

        for prior in (F(1,4),F(3,4)):

            previous_score = F(0)

            for jobs in (1,100,10000,1000000):

                result = choose(
                    good,candidates,jobs,
                    F(1,1000000),prior
                )

                score = F(result["guaranteed_utility_exact"])

                # Amortizing a one-time calibration over
                # more jobs cannot reduce optimal utility.

                assert score >= previous_score
                previous_score = score

                key = f"prior={prior};jobs={jobs}"
                rows[key] = result

                action = result["action"]
                decisions[action] = decisions.get(action,0)+1

                print(
                    name,
                    "rho",rho,
                    "prior lower",prior,
                    "jobs",jobs,
                    action,
                    "utility",
                    round(result["guaranteed_utility"],8)
                )

        report[name][str(rho)] = rows

assert decisions.get("CALIBRATE_AND_RECOVER",0) > 0
assert decisions.get("SKIP",0) > 0

Path("verification.json").write_text(
    json.dumps({
        "checkpoint":"QN095",
        "status":"PASS",
        "decisions":decisions,
        "results":report,
        "exact_utility_optimization":True,
        "finite_candidate_library":True,
        "false_acceptance_cap":"1/100",
        "unchanged_noise_during_reuse_required":True,
        "illustrative_utility_weights":True,
        "physical_cost_validation_claim":False
    },indent=2)+"\n"
)

print()
print(decisions)
print("PASS: QN095 — Joint calibration and recovery selection")
