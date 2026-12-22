from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from time import perf_counter
import shutil
import runpy
import io
import json

ROOT = Path(__file__).resolve().parent

# Load previous verification machinery in an isolated
# temporary copy, preserving committed reference data.
with TemporaryDirectory() as tmp:
    base = Path(tmp)/"checkpoints"

    for name in ("QN016","QN018"):
        destination = base/name
        destination.mkdir(parents=True)

        shutil.copy2(
            ROOT.parent/name/"verify.py",
            destination/"verify.py"
        )

    with redirect_stdout(io.StringIO()):
        previous = runpy.run_path(
            str(base/"QN018"/"verify.py")
        )

mul = previous["mul"]
conj = previous["conj"]
scale = previous["scale"]
csum = previous["csum"]
compressed_recovery = previous["compressed_recovery"]
full_certificate = previous["full_certificate"]
adaptive = previous["adaptive"]

representatives = previous["signatures"]
G = previous["G"]

ONE = (Q(1),Q(0))

def rotation(t):
    return (
        (1-t*t)/(1+t*t),
        2*t/(1+t*t)
    )

def square_interval(lo,hi):
    lower = Q(0) if lo <= 0 <= hi else min(lo*lo,hi*hi)
    upper = max(lo*lo,hi*hi)

    return lower,upper

def fidelity_interval(actual,p,labels):
    """
    Certified interval evaluation of the physical
    diagonal recovery without constructing a dense
    correlation matrix.

    Uses outward-rounded integer accumulation.
    """
    n = len(actual)
    S = 2**56

    weights = [Q(4,5),Q(1,10),Q(1,10)]

    lower = Q(0)
    upper = Q(0)

    for k,w in enumerate(weights):
        real_lo = real_hi = 0
        imag_lo = imag_hi = 0

        for i,v in enumerate(actual):
            z = mul(conj(v[k]),p[labels[i]])

            a = z[0]*S
            b = z[1]*S

            real_lo += a.numerator//a.denominator
            real_hi += -((-a.numerator)//a.denominator)

            imag_lo += b.numerator//b.denominator
            imag_hi += -((-b.numerator)//b.denominator)

        rlo,rhi = square_interval(
            Q(real_lo,S*n),
            Q(real_hi,S*n)
        )

        ilo,ihi = square_interval(
            Q(imag_lo,S*n),
            Q(imag_hi,S*n)
        )

        lower += w*(rlo+ilo)
        upper += w*(rhi+ihi)

    return lower,upper

def experiment(d,T):
    start = perf_counter()

    labels = [i % 6 for i in range(d)]

    counts = [
        labels.count(g) for g in range(6)
    ]

    F_approx,gap_approx,p,sweeps = compressed_recovery(
        G,counts
    )

    actual = []
    error_sum = Q(0)

    for i,g in enumerate(labels):
        t1 = T*Q(2*i-d+1,d-1)

        t2 = T*Q(
            2*((37*i) % d)-d+1,
            d-1
        )

        a,b = representatives[g]

        actual.append((
            ONE,
            mul(a,rotation(t1)),
            mul(b,rotation(t2))
        ))

        # |rotation(t)-1| <= 2*|t|.
        # The two disturbed components each
        # carry probability weight 1/10.
        error_sum += Q(1,5)*(abs(t1)+abs(t2))

    # All d physical signatures are distinct.
    assert len(set(actual)) == d

    # Certified normalized entrywise channel error.
    E = 2*(d-1)*error_sum/Q(d*d)

    exact_regret_bound = gap_approx+2*E

    F_lower,F_upper = fidelity_interval(
        actual,p,labels
    )

    global_upper = min(
        Q(1),F_approx+gap_approx+E
    )

    certified_regret = global_upper-F_lower

    assert F_lower <= F_upper
    assert F_lower <= global_upper

    assert F_upper-F_lower < Q(1,10**12)

    assert certified_regret <= (
        exact_regret_bound+F_upper-F_lower
    )

    dense_crosscheck = False

    if d <= 12:
        weights = [Q(4,5),Q(1,10),Q(1,10)]

        full_G = [
            [
                csum(
                    scale(mul(v[k],conj(u[k])),weights[k])
                    for k in range(3)
                )
                for u in actual
            ]
            for v in actual
        ]

        lifted = [p[g] for g in labels]

        F_exact,_ = full_certificate(full_G,lifted)

        assert F_lower <= F_exact <= F_upper

        full_result = adaptive(
            full_G,target=Q(1,10**12)
        )

        assert full_result["status"] == (
            "CERTIFIED_TOLERANCE_MET"
        )

        F_dense = Q(full_result["final_fidelity_exact"])

        assert F_dense <= global_upper

        dense_crosscheck = True

    record = {
        "logical_dimension": d,
        "actual_distinct_signatures": len(set(actual)),
        "compressed_geometric_classes": 6,
        "phase_parameter_radius": str(T),
        "normalized_channel_error_upper": float(E),
        "recovery_fidelity_lower": float(F_lower),
        "recovery_fidelity_upper": float(F_upper),
        "global_optimum_upper": float(global_upper),
        "certified_optimality_gap_upper":
            float(certified_regret),
        "compressed_sweeps": sweeps,
        "dense_crosscheck": dense_crosscheck
    }

    timing = {
        "dimension": d,
        "phase_parameter_radius": str(T),
        "elapsed_seconds": perf_counter()-start
    }

    return record,timing

results = []
timings = []

for d,T in [
    (12,Q(1,1000)),
    (1024,Q(1,1000)),
    (4096,Q(1,10000)),
    (4096,Q(1,1000)),
    (4096,Q(1,100))
]:
    record,timing = experiment(d,T)

    results.append(record)
    timings.append(timing)

    print(json.dumps(record,indent=2),flush=True)
    print(json.dumps(timing,indent=2),flush=True)

report = {
    "checkpoint": "QN019",
    "status": "PASS",
    "approximate_compression_certified": True,
    "outward_rounded_fidelity_evaluation": True,
    "results": results
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

(ROOT/"benchmark_results.json").write_text(
    json.dumps(timings,indent=2)+"\n"
)

print("\nPASS: QN019 — Robust approximate geometric compression")
