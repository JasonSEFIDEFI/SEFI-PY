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

GRID = 10000
BUDGET = 100
BLOCK = 16
PRICE = F(1,1000000)


def charge(risk):
    x = GRID*risk
    return -(-x.numerator//x.denominator)


def frontier(units,options,budget):

    dp = [{} for _ in range(units+1)]
    dp[0][0] = (F(0),[])

    for i in range(units):

        for used,(score,path) in dp[i].items():

            for option in options:

                j = i+option["units"]
                b = used+option["charge"]

                if j > units or b > budget:
                    continue

                value = score+option["utility"]

                old = dp[j].get(b)

                if old is None or value > old[0]:
                    dp[j][b] = (
                        value,path+[option]
                    )

    return dp[units]


def segment(name,jobs,rho,prior,hjob,hcal):

    good,library = candidates(
        source["results"][name],rho
    )

    options = [{
        "action":"SKIP",
        "units":1,
        "charge":0,
        "risk":F(0),
        "utility":F(0)
    }]

    for L in (16,32,64,128,256,512):

        if L > jobs:
            continue

        best = {}

        def insert(action,mode,risk,score,work):

            b = charge(risk)

            if b > BUDGET or score <= 0:
                return

            option = {
                "action":action,
                "mode":mode,
                "units":L//BLOCK,
                "charge":b,
                "risk":risk,
                "utility":score*L,
                "calibration_work":work
            }

            if b not in best or (
                option["utility"] > best[b]["utility"]
            ):
                best[b] = option

        for mode,f in good.items():

            c = F(0) if mode=="NONE" else F(1,1000)

            drift = min(F(1),hjob*(L+1)/2)

            for eps,_ in LEVELS:

                score = eps*(
                    prior*((1-drift)*(f-c)
                           -drift*(1+c))
                    -(1-prior)*(1+c)
                )

                insert(
                    "RANDOMIZED_UNCALIBRATED",
                    mode,eps,score,0
                )

        for mode,f,eps,work,ticks in library:

            acquisition = min(F(1),work*hcal)
            risk = eps+acquisition+L*hjob

            if charge(risk) > BUDGET:
                continue

            c = F(0) if mode=="NONE" else F(1,1000)

            score = (
                prior*(1-eps)*(f-c)
                -(1-prior)*eps*(1+c)
                -acquisition*(
                    prior*(f+1)+(1-prior)*(1+c)
                )
                -prior*hjob*(f+1)*(L+1)/2
                -PRICE*work/L
            )

            insert("CALIBRATE",mode,risk,score,work)

        # Remove dominated candidates of equal length.
        highest = F(0)

        for b in sorted(best):
            if best[b]["utility"] > highest:
                options.append(best[b])
                highest = best[b]["utility"]

    return frontier(jobs//BLOCK,options,BUDGET)


def combine(frontiers):

    states = {0:(F(0),[])}

    for front in frontiers:

        nxt = {}

        for a,(u,path) in states.items():

            for b,(v,seq) in front.items():

                if a+b > BUDGET:
                    continue

                score = u+v
                old = nxt.get(a+b)

                if old is None or score > old[0]:
                    nxt[a+b] = score,path+[seq]

        states = nxt

    used,(score,schedule) = max(
        states.items(),
        key=lambda x:x[1][0]
    )

    return used,score,schedule


scenarios = {
    "mixed": [
        ("moderate_32",128,F(0),F(3,4)),
        ("weak_96",256,F(1,2),F(3,4)),
        ("readout_32_strict",128,F(0),F(1,4))
    ],
    "asymmetric": [
        ("moderate_32",512,F(0),F(3,4)),
        ("weak_96",128,F(99,100),F(1,4)),
        ("readout_32_strict",128,F(99,100),F(1,4))
    ],
    "persistent": [
        ("moderate_32",256,F(99,100),F(3,4)),
        ("weak_96",256,F(99,100),F(3,4)),
        ("readout_32_strict",256,F(99,100),F(3,4))
    ]
}

report = {}

for name,workload in scenarios.items():

    for hazard in (F(0),F(1,1000000),F(1,10000)):

        fronts = [
            segment(*s,hazard,F(1,10**12))
            for s in workload
        ]

        used,score,schedule = combine(fronts)

        # Comparable baseline: fixed equal risk quotas.
        equal = sum(
            max(v[0] for b,v in front.items()
                if b <= quota)
            for front,quota in zip(fronts,(33,33,34))
        )

        assert score >= equal

        risk_sum = F(0)
        survival = F(1)
        work = 0

        for spec,seq in zip(workload,schedule):

            assert sum(
                o["units"]*BLOCK for o in seq
            ) == spec[1]

            for o in seq:
                risk_sum += o["risk"]
                survival *= 1-o["risk"]
                work += o.get("calibration_work",0)

        assert 1-survival <= risk_sum
        assert risk_sum <= F(used,GRID)
        assert used <= BUDGET

        result = {
            "joint_utility":score,
            "equal_quota_utility":equal,
            "improvement":score-equal,
            "global_risk_upper":1-survival,
            "risk_units_used":used,
            "total_calibration_work":work,
            "schedule":schedule
        }

        report[f"{name};{hazard}"] = result

        print(
            name,"drift",hazard,
            "joint",round(float(score),6),
            "equal",round(float(equal),6),
            "gain",round(float(score-equal),6),
            "risk",round(float(1-survival),8)
        )

Path("verification.json").write_text(
    json.dumps({
        "checkpoint":"QN099",
        "status":"PASS",
        "results":report,
        "finite_library_dynamic_programming_optimum":True,
        "conservative_discrete_risk_budget":True,
        "physical_validation_claim":False
    },indent=2,default=str)+"\n"
)

print("PASS: QN099 — Optimal heterogeneous workload scheduling")
