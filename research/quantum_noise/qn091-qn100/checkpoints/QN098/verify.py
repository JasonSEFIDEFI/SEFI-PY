from fractions import Fraction as F
from pathlib import Path
from math import factorial
import ast
import json

path = Path("../QN096/verify.py")
tree = ast.parse(path.read_text())

names = {"exponent","samples","candidates"}

functions = [
    n for n in tree.body
    if isinstance(n,ast.FunctionDef)
    and n.name in names
]

assert {n.name for n in functions} == names

LEVELS = [
    (F(1,100),5),
    (F(1,1000),7),
    (F(1,10000),10),
    (F(1,100000),12),
    (F(1,1000000),14)
]

for eps,t in LEVELS:
    assert sum(F(t)**k/factorial(k)
               for k in range(40)) > 1/eps

exec(compile(
    ast.Module(body=functions,type_ignores=[]),
    str(path),"exec"
))

source = json.loads(
    Path("../QN092/verification.json").read_text()
)

assert source["status"] == "PASS"

CAP = F(1,100)
PRICE = F(1,1000000)


def total_risk(r,rounds):
    assert 0 <= r <= 1
    return 1-(1-r)**rounds


checks = 0

for r in (F(0),F(1,1000),F(1,100),F(1,10)):
    for rounds in range(1,65):

        risk = total_risk(r,rounds)

        assert risk <= min(F(1),rounds*r)
        assert risk >= r

        if rounds > 1:
            assert risk >= total_risk(r,rounds-1)

        checks += 1

print("Exact risk composition checks:",checks)


def choose(good,library,jobs,hjob,hcal,prior):

    best = F(0),{"action":"SKIP_ALL"}
    feasible = 0

    # One randomized execution decision for the
    # entire workload. Probability of any unsafe
    # execution cannot exceed its acceptance rate.

    for mode,f in good.items():

        c = F(0) if mode=="NONE" else F(1,1000)

        drift = min(F(1),hjob*(jobs+1)/2)

        score = CAP*(
            prior*((1-drift)*(f-c)-drift*(1+c))
            -(1-prior)*(1+c)
        )

        if score > best[0]:
            best = score,{
                "action":"RANDOMIZED_UNCALIBRATED",
                "mode":mode,
                "global_risk_upper":str(CAP)
            }

    for rounds in (1,2,4,8,16,32,64):

        if jobs%rounds:
            continue

        L = jobs//rounds

        for mode,f,eps,work,ticks in library:

            acquisition = min(F(1),hcal*work)
            risk = eps+acquisition+L*hjob

            if risk > CAP:
                continue

            aggregate = total_risk(risk,rounds)

            if aggregate > CAP:
                continue

            feasible += 1

            c = F(0) if mode=="NONE" else F(1,1000)

            nominal = (
                prior*(1-eps)*(f-c)
                -(1-prior)*eps*(1+c)
            )

            acquisition_loss = acquisition*(
                prior*(f+1)+(1-prior)*(1+c)
            )

            score = (
                nominal-acquisition_loss
                -prior*hjob*(f+1)*(L+1)/2
                -PRICE*work/L
            )

            if score > best[0]:
                best = score,{
                    "action":"CERTIFIED_WORKLOAD",
                    "mode":mode,
                    "rounds":rounds,
                    "epoch_jobs":L,
                    "ticks":ticks,
                    "total_calibration_work":rounds*work,
                    "epoch_risk_upper":str(risk),
                    "global_risk_upper":str(aggregate),
                    "global_risk_numeric":float(aggregate)
                }

    result = best[1].copy()
    result["utility"] = float(best[0])
    result["utility_exact"] = str(best[0])
    result["feasible_candidates"] = feasible

    return result


report = {}
counts = {}

for name,case in source["results"].items():

    report[name] = {}

    for rho in (F(0),F(99,100)):

        good,library = candidates(case,rho)
        rows = {}

        for jobs in (128,1024,8192):

            for prior in (F(1,4),F(3,4)):

                last = None

                for hjob in (
                    F(0),
                    F(1,1000000),
                    F(1,10000)
                ):

                    r = choose(
                        good,library,jobs,hjob,
                        F(1,10**12),prior
                    )

                    score = F(r["utility_exact"])

                    if last is not None:
                        assert score <= last

                    last = score

                    key = f"{jobs};{prior};{hjob}"
                    rows[key] = r

                    action = r["action"]
                    counts[action] = counts.get(action,0)+1

                    print(
                        name,"rho",rho,
                        "jobs",jobs,"prior",prior,
                        "drift",hjob,
                        action,
                        "rounds",r.get("rounds",0),
                        "utility",round(r["utility"],6)
                    )

        report[name][str(rho)] = rows

assert counts.get("CERTIFIED_WORKLOAD",0) > 0
assert counts.get("SKIP_ALL",0) > 0

Path("verification.json").write_text(
    json.dumps({
        "checkpoint":"QN098",
        "status":"PASS",
        "exact_risk_composition_checks":checks,
        "decision_counts":counts,
        "results":report,
        "global_unsafe_execution_risk_cap":"1/100",
        "conditional_epoch_bounds_required":True,
        "independent_epochs_required":False,
        "finite_equal_epoch_library":True,
        "physical_validation_claim":False
    },indent=2)+"\n"
)

print(counts)
print("PASS: QN098 — Whole-computation geometric reliability")
