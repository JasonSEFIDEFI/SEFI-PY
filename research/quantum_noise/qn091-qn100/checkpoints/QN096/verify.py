from fractions import Fraction as F
from pathlib import Path
from math import factorial
import json

source = json.loads(
    Path("../QN092/verification.json").read_text()
)

assert source["status"] == "PASS"

CAP = F(1,100)
PRICE = F(1,1000000)
MAX_EPOCH = 1000000

LEVELS = [
    (F(1,100),5),
    (F(1,1000),7),
    (F(1,10000),10)
]

for eps,t in LEVELS:
    assert sum(F(t)**k/factorial(k)
               for k in range(25)) > 1/eps


def exponent(n,m,rho):
    s = 1-rho
    a = n*s*m-rho

    if a <= 0:
        return F(0)

    d = a/(n*s)

    return max(
        2*a*a/n,
        n*s*d*d/(2*(1+d/3))
    )


def samples(m,rho,t):
    lo,hi = 0,1

    while exponent(hi,m,rho) < t:
        hi *= 2

    while hi-lo > 1:
        mid = (lo+hi)//2
        if exponent(mid,m,rho) >= t:
            hi = mid
        else:
            lo = mid

    assert exponent(hi,m,rho) >= t
    return hi


# Minimize B*(L+1) + K/L over integer epochs.
# Consecutive differences are:
# B - K/(L*(L+1)).

def epoch_optimum(B,K,maximum):
    assert maximum >= 1

    lo,hi = 1,maximum

    while lo < hi:
        mid = (lo+hi)//2

        if B*mid*(mid+1) >= K:
            hi = mid
        else:
            lo = mid+1

    return lo


checks = 0

for B in (F(0),F(1,100),F(1,10),F(1)):
    for K in (F(1,10),F(1),F(10),F(100)):
        for maximum in (5,20,100):

            L = epoch_optimum(B,K,maximum)

            assert B*(L+1)+K/L == min(
                B*(j+1)+K/j
                for j in range(1,maximum+1)
            )

            checks += 1

print("Exact epoch optimality controls:",checks)


def candidates(case,rho):
    pair = case["pairs"]["2"]
    target = F(case["target"])

    good = {
        mode:F(v[0])
        for mode,v in pair["good_policy_bounds"].items()
        if F(v[0]) >= target
    }

    assert good
    library = []

    for probe in pair["duration_candidates"]:

        if probe["sufficient_replicates"] is None:
            continue

        p = F(probe["bad_event_interval"][0])
        q = F(probe["good_event_interval"][1])
        h = F(probe["threshold_exact"])

        margin = min(p-h,h-q)

        if margin <= 0:
            continue

        for eps,t in LEVELS:

            n = samples(margin,rho,t)
            work = (n+1)*(2+3*probe["ticks"])

            for mode,f in good.items():
                library.append(
                    (mode,f,eps,work,probe["ticks"])
                )

    return good,library


def choose(good,library,hazard,prior):

    best = (F(0),{"action":"SKIP"})

    # Uncalibrated randomized one-job baseline.
    for mode,f in good.items():

        c = F(0) if mode=="NONE" else F(1,1000)

        utility = CAP*(
            prior*((1-hazard)*(f-c)
                   -hazard*(1+c))
            -(1-prior)*(1+c)
        )

        if utility > best[0]:
            best = (utility,{
                "action":"RANDOMIZED_UNCALIBRATED",
                "mode":mode,
                "epoch":1
            })

    for mode,f,eps,work,ticks in library:

        cap = MAX_EPOCH

        if hazard:
            cap = min(cap,int((CAP-eps)/hazard))

        if cap < 1:
            continue

        c = F(0) if mode=="NONE" else F(1,1000)

        nominal = (
            prior*(1-eps)*(f-c)
            -(1-prior)*eps*(1+c)
        )

        B = prior*hazard*(f+1)/2
        K = PRICE*work

        L = epoch_optimum(B,K,cap)

        risk = eps+L*hazard

        assert risk <= CAP

        score = nominal-B*(L+1)-K/L

        if score > best[0]:
            best = (score,{
                "action":"CALIBRATE_PERIODICALLY",
                "mode":mode,
                "epoch":L,
                "ticks":ticks,
                "calibration_work":work,
                "calibration_error":str(eps),
                "epoch_unsafe_execution_risk_upper":str(risk),
                "work_per_job":float(F(work,L))
            })

    result = best[1].copy()
    result["utility_exact"] = str(best[0])
    result["utility"] = float(best[0])

    return result


report = {}
counts = {}

for name,case in source["results"].items():

    report[name] = {}

    for rho in (F(0),F(1,2),F(99,100)):

        good,library = candidates(case,rho)
        rows = {}

        for prior in (F(1,4),F(3,4)):

            previous = None

            for hazard in (
                F(0),
                F(1,1000000),
                F(1,10000),
                F(1,1000),
                F(1,100)
            ):

                r = choose(good,library,hazard,prior)
                score = F(r["utility_exact"])

                if previous is not None:
                    assert score <= previous

                previous = score

                rows[f"{prior};{hazard}"] = r

                action = r["action"]
                counts[action] = counts.get(action,0)+1

                print(
                    name,"rho",rho,
                    "prior",prior,
                    "hazard",hazard,
                    action,
                    "epoch",r.get("epoch",0),
                    "utility",round(r["utility"],6)
                )

        report[name][str(rho)] = rows

assert counts.get("CALIBRATE_PERIODICALLY",0) > 0
assert counts.get("SKIP",0) > 0

Path("verification.json").write_text(
    json.dumps({
        "checkpoint":"QN096",
        "status":"PASS",
        "exact_epoch_optimality_checks":checks,
        "decision_counts":counts,
        "results":report,
        "maximum_epoch":MAX_EPOCH,
        "conditional_drift_bound_required":True,
        "stable_noise_during_calibration_required":True,
        "risk_certificate_scope":"per epoch",
        "illustrative_utility_weights":True,
        "physical_validation_claim":False
    },indent=2)+"\n"
)

print(counts)
print("PASS: QN096 — Certified calibration lifetime under noise drift")
