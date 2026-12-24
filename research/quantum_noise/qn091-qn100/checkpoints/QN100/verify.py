from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from math import factorial
from collections import Counter
import json

data = {}
counts = Counter()

for i in range(91,100):

    name = f"QN{i:03d}"
    p = Path("..")/name/"verification.json"

    data[i] = json.loads(p.read_text())

    assert data[i]["checkpoint"] == name
    assert data[i]["status"] == "PASS"

    print(name,"source PASS")

P = data[92]["results"]

CAP = F(1,100)
PRICE = F(1,1000000)

LEVELS = {
    F(1,100):5,
    F(1,1000):7,
    F(1,10000):10,
    F(1,100000):12,
    F(1,1000000):14
}

for eps,t in LEVELS.items():
    assert sum(F(t)**k/factorial(k)
               for k in range(40)) > 1/eps


def pair(name):
    return P[name]["pairs"]["2"]


def good_fidelity(name,mode):
    f = F(pair(name)["good_policy_bounds"][mode][0])
    assert f >= F(P[name]["target"])
    return f


def probe(name,k):
    return next(
        p for p in pair(name)["duration_candidates"]
        if p["ticks"] == k
    )


def bound(n,m,rho):
    s = 1-rho
    a = n*s*m-rho

    if a <= 0:
        return F(0)

    return max(
        2*a*a/n,
        a*a/(2*(n*s+a/3))
    )


@lru_cache(None)
def work_of(name,rho,eps,k):

    p = probe(name,k)

    h = F(p["threshold_exact"])

    m = min(
        F(p["bad_event_interval"][0])-h,
        h-F(p["good_event_interval"][1])
    )

    assert m > 0

    lo,hi = 0,1
    target = LEVELS[eps]

    while bound(hi,m,rho) < target:
        hi *= 2

    while hi-lo > 1:
        mid = (hi+lo)//2

        if bound(mid,m,rho) >= target:
            hi = mid
        else:
            lo = mid

    return (hi+1)*(2+3*k)


def charge(r):
    x = 10000*r
    return -(-x.numerator//x.denominator)


def surcharge(mode):
    return F(0) if mode=="NONE" else F(1,1000)


def calibrated(name,mode,eps,work,L,prior,hjob,hcal):

    f = good_fidelity(name,mode)
    c = surcharge(mode)

    acquisition = min(F(1),work*hcal)
    risk = eps+acquisition+L*hjob

    assert risk <= CAP

    utility = (
        prior*(1-eps)*(f-c)
        -(1-prior)*eps*(1+c)
        -acquisition*(
            prior*(f+1)+(1-prior)*(1+c)
        )
        -prior*hjob*(f+1)*(L+1)/2
        -PRICE*work/L
    )

    return utility,risk


def randomized(name,mode,eps,L,prior,hjob):

    f = good_fidelity(name,mode)
    c = surcharge(mode)

    d = min(F(1),hjob*(L+1)/2)

    return eps*(
        prior*((1-d)*(f-c)-d*(1+c))
        -(1-prior)*(1+c)
    )


# QN091-QN092: check the exact geometric contrasts,
# opposed recovery decisions and saved probe budgets.

for name,case in P.items():

    C,B = F(case["C_exact"]),F(case["B_exact"])
    target = F(case["target"])

    for witness in case["pairs"].values():

        for side in ("bad","good"):

            pg,pi,pr = map(
                F,witness[
                    f"{side}_rates_gate_idle_readout"
                ]
            )

            assert 0 <= pg <= F(15,16)
            assert 0 <= pi <= F(3,4)
            assert 0 <= pr <= F(1,2)

            c = 1-F(4,3)*pi

            assert c == F(witness[f"{side}_c_exact"])
            assert C == c*c*(1-F(16,15)*pg)
            assert B == C*(1-2*pr)

        assert all(
            F(v[1]) < target
            for v in witness["bad_policy_bounds"].values()
        )

        assert any(
            F(v[0]) >= target
            for v in witness["good_policy_bounds"].values()
        )

        r = witness["chosen_sufficient_equal_weight_probe"]
        n,k = r["sufficient_replicates"],r["ticks"]
        h = F(r["threshold_exact"])

        assert r["equal_weight_work"] == n*(2+3*k)
        assert r["accept_if_nonzero_count_at_most"] == int(n*h)

        required = F(
            data[92]["chernoff_log_inverse_error_interval"][1]
        )

        assert F(r["certified_bad_accept_exponent_lower"]) >= required
        assert F(r["certified_good_reject_exponent_lower"]) >= required

        counts["QN092_witnesses"] += 1

print("QN092 geometric witness arithmetic PASS")


# QN093: check exact correlated calibration budgets.

for name,case in data[93]["results"].items():

    margin = F(case["separation_margin"])

    for row in case["certified_budgets"].values():

        rho = F(row["persistence_upper"])
        n = row["certified_samples"]
        a = n*(1-rho)*margin-rho

        assert a > 0
        assert 2*a*a/n >= 5

        assert F(row["exact_exponent_lower"]) == 2*a*a/n

        counts["QN093_budgets"] += 1

print("QN093 correlated budgets PASS")


# QN094: verify selected probe and stopping cutoffs.

for name,rows in data[94]["results"].items():

    for rho,row in rows.items():

        rho = F(rho)
        k = row["selected_ticks"]
        p = probe(name,k)

        bad = F(p["bad_event_interval"][0])
        good = F(p["good_event_interval"][1])
        h = F(p["threshold_exact"])

        schedule = row["decision_schedule"]

        assert 1 <= len(schedule) <= 4

        for stage in schedule:

            n = stage["transitions"]
            a = stage["accept_count_at_most"]
            b = stage["reject_count_at_least"]

            assert a < b

            if a >= 0:
                assert F(a,n) <= h
                assert bound(n,bad-F(a,n),rho) >= 6

            if b <= n:
                assert F(b,n) > h
                assert bound(n,F(b,n)-good,rho) >= 6

            counts["QN094_stopping_boundaries"] += 1

        assert schedule[-1]["accept_count_at_most"]+1 == (
            schedule[-1]["reject_count_at_least"]
        )

        assert row["maximum_modeled_work"] == (
            row["maximum_observations"]*(2+3*k)
        )

print("QN094 stopping certificates PASS")


# QN095: independently recompute saved utility values.

for name,rows in data[95]["results"].items():

    for rho,cases in rows.items():

        for key,r in cases.items():

            p,j = key.split(";")
            prior = F(p.split("=")[1])
            jobs = int(j.split("=")[1])

            a = r["action"]
            selected = r["selected"]

            if a=="SKIP":
                score = F(0)

            elif a=="RANDOMIZED_UNCALIBRATED":
                score = randomized(
                    name,selected["mode"],CAP,1,prior,F(0)
                )

            else:
                assert a=="CALIBRATE_AND_RECOVER"

                eps = F(selected["epsilon"])
                work = selected["work"]

                assert work == work_of(
                    name,F(rho),eps,selected["ticks"]
                )

                score,_ = calibrated(
                    name,selected["mode"],eps,work,
                    jobs,prior,F(0),F(0)
                )

            assert score == F(r["guaranteed_utility_exact"])
            counts["QN095_utilities"] += 1

print("QN095 utility certificates PASS")


# QN096-QN097: check periodic calibration,
# acquisition drift and exact utility accounting.

for number in (96,97):

    for name,rows in data[number]["results"].items():

        for rho,cases in rows.items():

            for key,r in cases.items():

                parts = key.split(";")
                prior,hjob = map(F,parts[:2])
                hcal = F(parts[2]) if number==97 else F(0)

                action = r["action"]

                if action=="SKIP":
                    score = F(0)

                elif action=="RANDOMIZED_UNCALIBRATED":
                    score = randomized(
                        name,r["mode"],CAP,1,prior,hjob
                    )

                else:
                    assert action=="CALIBRATE_PERIODICALLY"

                    eps = F(r["calibration_error"])
                    work = work_of(
                        name,F(rho),eps,r["ticks"]
                    )

                    score,risk = calibrated(
                        name,r["mode"],eps,work,
                        r["epoch"],prior,hjob,hcal
                    )

                    risk_key = (
                        "total_epoch_risk_upper"
                        if number==97 else
                        "epoch_unsafe_execution_risk_upper"
                    )

                    assert risk == F(r[risk_key])

                    if number==97:
                        assert work == r["calibration_work"]

                assert score == F(r["utility_exact"])
                counts[f"QN{number}_decisions"] += 1

    print(f"QN{number} periodic certificates PASS")


# QN098: replay whole-computation risk composition.

for name,rows in data[98]["results"].items():

    for rho,cases in rows.items():

        for key,r in cases.items():

            j,p,h = key.split(";")
            jobs,prior,hjob = int(j),F(p),F(h)
            hcal = F(1,10**12)

            if r["action"]=="SKIP_ALL":
                score = F(0)

            elif r["action"]=="RANDOMIZED_UNCALIBRATED":
                score = randomized(
                    name,r["mode"],CAP,jobs,prior,hjob
                )

            else:

                assert r["action"]=="CERTIFIED_WORKLOAD"

                R,L = r["rounds"],r["epoch_jobs"]

                assert R*L == jobs

                work = F(r["total_calibration_work"],R)
                assert work.denominator == 1
                work = int(work)

                risk = F(r["epoch_risk_upper"])

                eps = (
                    risk-min(F(1),work*hcal)-L*hjob
                )

                assert work == work_of(
                    name,F(rho),eps,r["ticks"]
                )

                score,replayed = calibrated(
                    name,r["mode"],eps,work,L,
                    prior,hjob,hcal
                )

                assert risk == replayed

                aggregate = 1-(1-risk)**R

                assert aggregate == F(r["global_risk_upper"])
                assert aggregate <= CAP

            assert score == F(r["utility_exact"])
            counts["QN098_workloads"] += 1

print("QN098 workload certificates PASS")


# QN099: independently account for selected schedules.

specs = {
    "mixed":[
        ("moderate_32",128,F(0),F(3,4)),
        ("weak_96",256,F(1,2),F(3,4)),
        ("readout_32_strict",128,F(0),F(1,4))
    ],
    "asymmetric":[
        ("moderate_32",512,F(0),F(3,4)),
        ("weak_96",128,F(99,100),F(1,4)),
        ("readout_32_strict",128,F(99,100),F(1,4))
    ],
    "persistent":[
        ("moderate_32",256,F(99,100),F(3,4)),
        ("weak_96",256,F(99,100),F(3,4)),
        ("readout_32_strict",256,F(99,100),F(3,4))
    ]
}

for key,r in data[99]["results"].items():

    scenario,h = key.split(";")
    hjob,hcal = F(h),F(1,10**12)

    total = F(0)
    survival = F(1)
    used = 0
    work_sum = 0

    for spec,seq in zip(specs[scenario],r["schedule"]):

        name,jobs,rho,prior = spec

        assert sum(o["units"]*16 for o in seq) == jobs

        for o in seq:

            L = o["units"]*16
            risk = F(o["risk"])
            work = o.get("calibration_work",0)

            assert charge(risk) == o["charge"]

            if o["action"]=="SKIP":
                score = F(0)
                assert risk == work == 0

            elif o["action"]=="RANDOMIZED_UNCALIBRATED":

                assert risk in LEVELS
                assert work == 0

                score = randomized(
                    name,o["mode"],risk,L,prior,hjob
                )

            else:

                assert o["action"]=="CALIBRATE"

                eps = risk-min(F(1),work*hcal)-L*hjob

                assert eps in LEVELS

                assert any(
                    work_of(name,rho,eps,p["ticks"]) == work
                    for p in pair(name)["duration_candidates"]
                    if p["sufficient_replicates"] is not None
                )

                score,replayed = calibrated(
                    name,o["mode"],eps,work,L,
                    prior,hjob,hcal
                )

                assert replayed == risk

            assert score*L == F(o["utility"])

            total += score*L
            used += o["charge"]
            survival *= 1-risk
            work_sum += work

            counts["QN099_schedule_epochs"] += 1

    assert total == F(r["joint_utility"])
    assert total >= F(r["equal_quota_utility"])

    assert used == r["risk_units_used"]
    assert used <= 100

    assert work_sum == r["total_calibration_work"]
    assert 1-survival == F(r["global_risk_upper"])
    assert 1-survival <= CAP

    counts["QN099_workloads"] += 1

print("QN099 heterogeneous schedule certificates PASS")

report = {
    "checkpoint":"QN100",
    "status":"PASS",
    "source_checkpoints":list(range(91,100)),
    "audit_counts":dict(counts),
    "exact_rational_certificate_replay":True,
    "independent_full_optimizer_replay":False,
    "independent_physical_validation":False,
    "QN091_source_status_checked":True,
    "QN092_KL_bounds_recomputed":False,
    "QN099_schedule_feasibility_replayed":True
}

Path("verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

print(json.dumps(report,indent=2))
print("PASS: QN100 — Integrated information and workload certificate audit")
