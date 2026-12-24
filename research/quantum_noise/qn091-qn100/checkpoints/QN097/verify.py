from fractions import Fraction as F
from pathlib import Path
import ast
import json

# Reuse only the mathematical functions from QN096.
# Do not rerun or modify the previous checkpoint.

path = Path("../QN096/verify.py")
tree = ast.parse(path.read_text())

required = {
    "exponent","samples","epoch_optimum","candidates"
}

functions = [
    node for node in tree.body
    if isinstance(node,ast.FunctionDef)
    and node.name in required
]

assert {f.name for f in functions} == required

LEVELS = [
    (F(1,100),5),
    (F(1,1000),7),
    (F(1,10000),10)
]

exec(compile(
    ast.Module(body=functions,type_ignores=[]),
    str(path),"exec"
))

source = json.loads(
    Path("../QN092/verification.json").read_text()
)

previous = json.loads(
    Path("../QN096/verification.json").read_text()
)

assert source["status"] == previous["status"] == "PASS"

CAP = F(1,100)
PRICE = F(1,1000000)
MAX_EPOCH = 1000000


def select(good,library,hjob,hcal,prior):

    best = F(0),{"action":"SKIP"}
    feasible = 0

    for mode,f in good.items():

        c = F(0) if mode=="NONE" else F(1,1000)

        u = CAP*(
            prior*((1-hjob)*(f-c)-hjob*(1+c))
            -(1-prior)*(1+c)
        )

        if u > best[0]:
            best = u,{
                "action":"RANDOMIZED_UNCALIBRATED",
                "mode":mode,
                "epoch":1
            }

    for mode,f,eps,work,ticks in library:

        # Coupling/union bound on noise changes during
        # calibration acquisition.

        acquisition = min(F(1),work*hcal)

        remaining = CAP-eps-acquisition

        if remaining < 0:
            continue

        maximum = MAX_EPOCH

        if hjob:
            maximum = min(maximum,int(remaining/hjob))

        if maximum < 1:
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

        B = prior*hjob*(f+1)/2
        K = PRICE*work

        L = epoch_optimum(B,K,maximum)

        risk = eps+acquisition+L*hjob

        assert risk <= CAP

        score = (
            nominal-acquisition_loss
            -B*(L+1)-K/L
        )

        if score > best[0]:
            best = score,{
                "action":"CALIBRATE_PERIODICALLY",
                "mode":mode,
                "epoch":L,
                "ticks":ticks,
                "calibration_work":work,
                "calibration_error":str(eps),
                "acquisition_drift_upper":str(acquisition),
                "total_epoch_risk_upper":str(risk)
            }

    result = best[1].copy()
    result["utility_exact"] = str(best[0])
    result["utility"] = float(best[0])
    result["feasible_calibration_candidates"] = feasible

    return result


report = {}
counts = {}
zero_checks = 0

for name,case in source["results"].items():

    report[name] = {}

    for rho in (F(0),F(1,2),F(99,100)):

        good,library = candidates(case,rho)
        rows = {}

        for prior in (F(1,4),F(3,4)):

            for hjob in (F(1,1000000),F(1,10000)):

                last = None

                for hcal in (
                    F(0),
                    F(1,10**12),
                    F(1,10**10),
                    F(1,10**8)
                ):

                    result = select(
                        good,library,hjob,hcal,prior
                    )

                    score = F(result["utility_exact"])

                    if hcal == 0:

                        old = previous["results"][name][
                            str(rho)
                        ][f"{prior};{hjob}"]

                        assert score == F(old["utility_exact"])
                        zero_checks += 1

                    if last is not None:
                        assert score <= last

                    last = score

                    key = f"{prior};{hjob};{hcal}"
                    rows[key] = result

                    action = result["action"]
                    counts[action] = counts.get(action,0)+1

                    print(
                        name,"rho",rho,
                        "prior",prior,
                        "job drift",hjob,
                        "acquisition drift",hcal,
                        action,
                        "epoch",result.get("epoch",0),
                        "utility",round(result["utility"],6)
                    )

        report[name][str(rho)] = rows

assert zero_checks == 36
assert counts.get("CALIBRATE_PERIODICALLY",0) > 0
assert counts.get("SKIP",0) > 0

Path("verification.json").write_text(
    json.dumps({
        "checkpoint":"QN097",
        "status":"PASS",
        "QN096_exact_zero_acquisition_drift_checks":zero_checks,
        "decision_counts":counts,
        "results":report,
        "frozen_model_coupling_required":True,
        "conditional_change_probability_bounds_required":True,
        "risk_certificate_scope":"per epoch",
        "physical_validation_claim":False
    },indent=2)+"\n"
)

print("QN096 exact limiting-case matches:",zero_checks)
print(counts)
print("PASS: QN097 — Calibration under acquisition drift")
