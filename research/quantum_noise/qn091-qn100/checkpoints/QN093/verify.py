from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
import json

# Exact stationary distribution of correlated binary counts.
def count_distribution(n, p, rho):
    dist = {(0, 0): 1-p, (1, 1): p}
    for _ in range(1, n):
        nxt = defaultdict(F)
        for (last, count), mass in dist.items():
            q = rho*last + (1-rho)*p
            nxt[0, count] += mass*(1-q)
            nxt[1, count+1] += mass*q
        dist = nxt
    out = defaultdict(F)
    for (_, count), mass in dist.items():
        out[count] += mass
    return out


def verify_moments(n, p, rho):
    dist = count_distribution(n, p, rho)

    assert sum(dist.values()) == 1

    mean = sum(k*v for k, v in dist.items())
    variance = sum((k-mean)**2*v
                   for k, v in dist.items())

    expected = p*(1-p)*(
        n + 2*sum((n-k)*rho**k
                  for k in range(1, n))
    )

    assert mean == n*p
    assert variance == expected

    assert dist[0] == (
        (1-p)*(1-(1-rho)*p)**(n-1)
    )

    return variance


# Martingale innovation:
#
# M_n = sum(Y_t - rho*Y_(t-1) - (1-rho)*p)
#
# Conditional Hoeffding bound:
#
# P(wrong decision) <= exp(-2*a^2/n)
#
# a = n*(1-rho_max)*margin - rho_max
#
# exp(-5) < 1/100.

assert sum(F(5)**k / __import__('math').factorial(k)
           for k in range(8)) > 100


def exponent(n, margin, rho):
    a = n*(1-rho)*margin - rho
    if a <= 0:
        return F(0)
    return 2*a*a/n


def required_samples(margin, rho):
    lo, hi = 0, 1

    while exponent(hi, margin, rho) < 5:
        hi *= 2

    while hi-lo > 1:
        mid = (hi+lo)//2
        if exponent(mid, margin, rho) >= 5:
            hi = mid
        else:
            lo = mid

    assert exponent(hi, margin, rho) >= 5
    if hi > 1:
        assert exponent(hi-1, margin, rho) < 5

    return hi


# Independent exact distribution controls.

checks = 0

for p in (F(1,20), F(1,4), F(1,2)):
    for rho in (F(0), F(1,2), F(9,10), F(999,1000)):
        for n in (4, 8, 12):
            verify_moments(n, p, rho)
            checks += 1

print("Exact correlated distribution checks:", checks)

# Import the separated geometric hypotheses from QN092.

source = Path("../QN092/verification.json")
previous = json.loads(source.read_text())

assert previous["checkpoint"] == "QN092"
assert previous["status"] == "PASS"

report = {}

for name, case in previous["results"].items():

    pair = case["pairs"]["2"]
    probe = pair["chosen_sufficient_equal_weight_probe"]

    bad_lower, bad_upper = map(
        F, probe["bad_event_interval"]
    )

    good_lower, good_upper = map(
        F, probe["good_event_interval"]
    )

    threshold = F(probe["threshold_exact"])
    iid_samples = probe["sufficient_replicates"]
    ticks = probe["ticks"]

    margin = min(
        bad_lower-threshold,
        threshold-good_upper
    )

    assert margin > 0

    results = {}

    for rho in (
        F(0),
        F(1,10),
        F(1,2),
        F(9,10),
        F(99,100)
    ):

        n = required_samples(margin, rho)

        result = {
            "persistence_upper": str(rho),
            "certified_samples": n,
            "iid_reference_samples": iid_samples,
            "sample_ratio": n/iid_samples,
            "modeled_work": n*(2+3*ticks),
            "error_per_hypothesis_upper": "1/100",
            "exact_exponent_lower": str(
                exponent(n, margin, rho)
            )
        }

        results[str(rho)] = result
        print(name, result)

    # Negative control: all-zero observations under
    # highly persistent bad-noise geometry.
    #
    # This event incorrectly accepts the good hypothesis.
    # Bernoulli inequality gives an exact lower bound.

    rho = F(999,1000)

    zero_lower = (1-bad_upper)*max(
        F(0),
        1-(iid_samples-1)*(1-rho)*bad_upper
    )

    negative = {
        "persistence": str(rho),
        "false_acceptance_lower": float(zero_lower),
        "iid_error_claim_invalid": zero_lower > F(1,100)
    }

    print(name, "correlation_control", negative)

    report[name] = {
        "separation_margin": str(margin),
        "certified_budgets": results,
        "negative_control": negative
    }

assert any(
    r["negative_control"]["iid_error_claim_invalid"]
    for r in report.values()
)

output = {
    "checkpoint": "QN093",
    "status": "PASS",
    "exact_arithmetic": True,
    "distribution_checks": checks,
    "conditional_markov_model": True,
    "known_persistence_upper_required": True,
    "arbitrary_initial_observation_allowed": True,
    "iid_false_confidence_witness_verified": True,
    "arbitrary_temporal_noise_claim": False,
    "physical_validation_claim": False,
    "results": report
}

Path("verification.json").write_text(
    json.dumps(output, indent=2) + "\n"
)

print()
print("PASS: QN093 — Correlation-aware geometric inference")
