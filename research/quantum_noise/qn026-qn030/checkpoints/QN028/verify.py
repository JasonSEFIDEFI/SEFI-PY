from fractions import Fraction as Q
from itertools import product
from math import lcm, log10
from pathlib import Path
from time import perf_counter
import json
import numpy as np

ZERO = (Q(1),Q(0))
THETA = (Q(3,5),Q(4,5))

DAMP = (
    Q(39999,40001),
    Q(400,40001)
)

NO_DAMP = ZERO


def fidelity_pair(cs,ab,phase):
    c,s = cs
    a,b = ab
    u,v = phase

    assert c*c+s*s == a*a+b*b == u*u+v*v == 1
    assert a>0 and c>0

    return (
        (1+a*a+2*a*(c*u-s*v))/4,
        (1+a*a+2*a*(c*u+s*v))/4
    )


def transfer(n,q,f):

    # Stationary symmetric two-state Markov law.
    # Exact integer messages with a common denominator.

    assert n>=1 and 0<=q<=1

    d = lcm(*(x.denominator for x in f))
    a,b = [int(x*d) for x in f]

    h,k = q.numerator,q.denominator

    x,y = a,b

    for _ in range(n-1):
        x,y = (
            a*(h*x+(k-h)*y),
            b*((k-h)*x+h*y)
        )

    return Q(
        x+y,
        2*d**n*k**(n-1)
    )


def exhaustive(n,q,f):
    total = Q(0)

    for path in product((0,1),repeat=n):
        weight = Q(1,2)*f[path[0]]

        for i in range(1,n):
            weight *= (
                q if path[i]==path[i-1] else 1-q
            )*f[path[i]]

        total += weight

    return total


def direct_quantum_check(n,q,cs,ab,phase):

    # Independent dense Kraus check using an
    # entangling GHZ-preparation target.

    d = 2**n

    H = np.array([[1,1],[1,-1]])/np.sqrt(2)

    U = np.kron(H,np.eye(2**(n-1)))

    for i in range(n-1):
        cx = np.zeros((d,d))

        for j in range(d):
            k = j

            if (j>>(n-1-i))&1:
                k = j^(1<<(n-2-i))

            cx[k,j] = 1

        U = cx@U

    assert abs(U[0,0])>0.7
    assert abs(U[-1,0])>0.7

    a,b = map(float,ab)
    c,s = map(float,cs)
    u,v = map(float,phase)

    R = np.diag([1,u+1j*v])

    K = [
        np.diag([1,a]),
        np.array([[0,b],[0,0]])
    ]

    f = 0.0

    for path in product((0,1),repeat=n):

        prob = Q(1,2)

        for i in range(1,n):
            prob *= (
                q if path[i]==path[i-1] else 1-q
            )

        for errors in product((0,1),repeat=n):

            V = np.ones((1,1),complex)

            for h,k in zip(path,errors):

                Z = np.diag([
                    1,c+1j*s*(1-2*h)
                ])

                V = np.kron(V,R@K[k]@Z)

            f += float(prob)*abs(
                np.trace(U.conj().T@V@U)/d
            )**2

    return f


def low(x):
    den = 1<<60

    return Q(
        (x*den).numerator//(x*den).denominator,
        den
    )


def high(x):
    return -low(-x)


def logq(x):
    if x == 0:
        return None

    return (
        log10(x.numerator)
        - log10(x.denominator)
    )


def run(name,n,q,qlo,cs,ab,require_gain):

    t = perf_counter()

    c,s = cs
    a,b = ab

    assert Q(1,2)<=q<=1
    assert Q(1,2)<=qlo<=q

    base = fidelity_pair(cs,ab,ZERO)

    f0 = base[0]

    assert base[1] == f0

    # Exact marginal optimum over all single-qubit
    # CPTP recoveries.

    fmax = (1+a)**2/4
    fother = 2*f0-fmax

    assert 0<=fother<=fmax

    baseline = f0**n

    # Only five rational phase candidates.
    # No continuous numerical optimizer.

    phases = [
        ZERO,
        (c,-s),
        (c,s),
        (Q(12,13),Q(-5,13)),
        (Q(12,13),Q(5,13))
    ]

    candidates = [
        transfer(
            n,q,fidelity_pair(cs,ab,p)
        )
        for p in phases
    ]

    i = max(
        range(len(phases)),
        key=lambda i:candidates[i]
    )

    selected = phases[i]
    result = candidates[i]

    assert result>=baseline
    assert candidates[0]==baseline

    # Holder upper bound covering arbitrary
    # product CPTP recoveries, including
    # site-dependent recovery operations.

    upper = (
        fmax**n+fother**n
    )/2

    if q == Q(1,2):
        upper = baseline

    assert result<=upper<=1

    # Robustness against uncertainty in spatial
    # persistence. Conditional channels are fixed.

    if i == 0:
        robust_lower = baseline

    else:
        pair = fidelity_pair(cs,ab,selected)

        robust_lower = (
            Q(1,2)
            *qlo**(n-1)
            *(pair[0]**n+pair[1]**n)
        )

        assert robust_lower<=result

    gain = result-baseline
    robust_gain = robust_lower-baseline

    if require_gain:
        assert gain>0
        assert robust_gain>0

    if q == Q(1,2):
        assert gain==0
        assert result==upper

    cross = n<=4

    if cross:
        for phase,exact in zip(phases,candidates):

            pair = fidelity_pair(cs,ab,phase)

            assert exact==exhaustive(n,q,pair)

            assert abs(
                direct_quantum_check(
                    n,q,cs,ab,phase
                )-float(exact)
            )<1e-12

    rel_gap = (upper-result)/upper

    if name == "persistent_4096":
        assert rel_gap < Q(1,200)

    out = {
        "qubits": n,

        "hilbert_dimension_power_of_two": n,

        "dense_PTM_entries_power_of_two": 4*n,

        "transfer_message_entries": 2,

        "transfer_matrix_entries": 4,

        "phase_candidates": len(phases),

        "markov_persistence": str(q),

        "persistence_lower_bound": str(qlo),

        "amplitude_damping_probability":
            str(b*b),

        "marginal_CPTP_optimum":
            str(f0),

        "selected_phase": [
            str(z) for z in selected
        ],

        "local_baseline":
            float(baseline),

        "local_baseline_log10":
            logq(baseline),

        "correlation_aware_fidelity":
            float(result),

        "correlation_aware_fidelity_log10":
            logq(result),

        "fidelity_lower_exact":
            str(low(result)),

        "improvement_lower_exact":
            str(low(gain)),

        "product_CPTP_optimum_upper":
            float(upper),

        "product_CPTP_optimum_upper_exact":
            str(high(upper)),

        "relative_optimality_gap_upper":
            float(rel_gap),

        "relative_optimality_gap_upper_exact":
            str(high(rel_gap)),

        "robust_gain_lower":
            float(robust_gain),

        "robust_gain_lower_exact":
            str(low(robust_gain)),

        "robust_gain_certified":
            robust_gain>0,

        "dense_Kraus_and_exact_enumeration_crosscheck":
            cross
    }

    print(name,out,flush=True)

    return out,perf_counter()-t


if __name__ == "__main__":

    q = Q(999999,1000000)
    qlo = Q(99999,100000)

    cases = [
        (
            "dense_3",
            3,q,qlo,THETA,DAMP,True
        ),
        (
            "persistent_16",
            16,q,qlo,THETA,DAMP,True
        ),
        (
            "persistent_64",
            64,q,qlo,THETA,DAMP,True
        ),
        (
            "persistent_1024",
            1024,q,qlo,THETA,DAMP,True
        ),
        (
            "persistent_4096",
            4096,q,qlo,THETA,DAMP,True
        ),
        (
            "moderate_persistence_64",
            64,Q(9,10),Q(89,100),
            THETA,DAMP,True
        ),
        (
            "common_mode_4096",
            4096,Q(1),qlo,THETA,DAMP,True
        ),
        (
            "independent_control",
            64,Q(1,2),Q(1,2),
            THETA,DAMP,False
        ),
        (
            "no_noise_control",
            64,q,qlo,ZERO,NO_DAMP,False
        )
    ]

    results = {}
    timings = {}

    for name,*args in cases:
        results[name],timings[name] = run(
            name,*args
        )

    assert (
        results["no_noise_control"]
        ["correlation_aware_fidelity"] == 1
    )

    report = {
        "checkpoint": "QN028",
        "status": "PASS",
        "exact_arithmetic": True,
        "global_product_CPTP_bound": True,
        "unrestricted_joint_CPTP_optimality_certified":
            False,
        "cases": results
    }

    Path("verification.json").write_text(
        json.dumps(report,indent=2)+"\n"
    )

    Path("benchmark_results.json").write_text(
        json.dumps(timings,indent=2)+"\n"
    )

    print(json.dumps(timings,indent=2))

    print(
        "PASS: QN028 — Scalable correlation-aware certified recovery"
    )
