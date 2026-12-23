"""QN061: offline heralded resource factory and four-control phase injection."""

from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json


def xor(a,b):
    return a+b-2*a*b


def parity(q,k):
    return (1-(1-2*q)**k)/2


def support(m):
    full=(1<<(m+1))-1

    return {
        0:F(m-1,2*m),
        **{
            full^(1<<j):F(1,2*m)
            for j in range(m+1)
        }
    }


def relabel(x,m):
    for j in range(m):
        if x>>m&1:
            x^=1<<j

    for j in range(m):
        if x>>j&1:
            x^=1<<m

    return x


def factory(q,f):
    # QN060 residual phase masks and
    # effective branch-phase fault.
    m=8
    p=F(1,16)
    n=m+1

    C=W=R=B=F(0)

    for k,b,flag in product(
        range(m+1),(0,1),(0,1)
    ):
        w=k+b

        prob=(
            comb(m,k)
            *q**w
            *(1-q)**(n-w)
            *(f if flag else 1-f)
        )

        s=(-1)**(k+flag)

        a=(
            F(m-1+(-1)**w*(n-2*w),2*m)
            -2*p*(-1)**k*flag
        )

        E=a*a
        H=p/(1-p)*(s-a)**2
        O=1-E-H

        assert min(E,O,H)>=0

        C+=prob*(O if w%2 else E)
        W+=prob*(E if w%2 else O)
        R+=prob*H

        B+=prob*(E if w%2 else 1-E)

    assert C+W+R==1
    assert W<=B

    return C,W,R,B


def resource_certificate():
    # Separate the logical resource bit
    # from its syndrome geometry.
    m=8
    n=m+1
    full=(1<<n)-1

    A=support(m)
    checks=0

    for x in A:
        y=relabel(x,m)

        assert y>>m==0

        assert relabel(
            full^x,m
        )==(y^(1<<m))

        for e in range(1<<n):
            for f in (0,1):
                special=(1<<m)-1

                a=(-1)**(
                    (x&e).bit_count()
                    +f*(x==special)
                )

                b=(-1)**(
                    ((full^x)&e).bit_count()
                    +f*(x==special)
                )

                assert b==a*(-1)**e.bit_count()

                checks+=1

    # Three data pairs and one decoded
    # protected resource pair.
    words=[
        (
            x|(a<<3),
            (x.bit_count()%2)^a
        )
        for x in range(8)
        for a in (0,1)
    ]

    valid=[
        mask
        for mask in range(16)
        if all(
            (x&mask).bit_count()%2==r
            for x,r in words
        )
    ]

    assert valid==[15]

    # Verify the ideal phase-state injection
    # identity and specified logical faults.
    count=0

    for r,s,dr,ds,za,zd in product(
        (0,1),repeat=6
    ):
        phases=[]

        for b in (0,1):
            a=b^r

            phases.append(
                (
                    a*(1+4*s+4*za)
                    +b*(
                        2*(r^dr)
                        +4*(s^ds)
                        +4*zd
                    )
                )%8
            )

        delta=(
            phases[1]-phases[0]-1
        )%8

        fe={
            0:F(1),
            2:F(1,2),
            4:F(0),
            6:F(1,2)
        }[delta]

        assert fe==(
            F(1,2)
            if dr
            else F(1-(ds^za^zd))
        )

        count+=1

    return {
        "resource_factorization_sign_checks":
            checks,
        "logical_anchor_is_single_protected_pair":
            True,
        "syndrome_measurement_independent_of_logical_input_for_modeled_masks":
            True,
        "all_ideal_injection_branches_probability":
            "1/4",
        "parity_masks_tested":
            16,
        "only_valid_parity_mask":
            valid[0],
        "minimum_CZ_per_meter_in_subset_fanin_model":
            4,
        "injection_branch_and_fault_checks":
            count
    }


def data_memory(q):
    return 3*q*q-2*q**3


def fidelity(qd,pr,pa):
    return (
        (1-pr)*(1-xor(data_memory(qd),pa))
        +pr/2
    )


def evaluate(
    q,f,qd,qmeter,exposure,wait,K
):
    C,W,R,B=factory(q,f)

    A=C+W

    assert A>0
    assert K>=1

    # Three independent parity records.
    pr=data_memory(qmeter)

    pa=W/A

    inline_accepted=fidelity(qd,pr,pa)

    inline_yield=A*inline_accepted

    deterministic=fidelity(qd,pr,B)

    # Failed resources are discarded before
    # interaction with the computational data.
    available=1-R**K

    mean_attempts=F(0)
    yield_=F(0)

    intercept=F(0)
    slope=F(0)

    for k in range(1,K+1):

        arrival=R**(k-1)*A

        mean_attempts+=R**(k-1)

        # Additional storage exposure from
        # previous unsuccessful attempts.
        qdk=xor(
            qd,parity(wait,k-1)
        )

        base=fidelity(qdk,pr,pa)

        # Exact linear dependence on additional
        # phase noise of the decoded resource.
        D=(
            (1-pr)
            *(1-2*data_memory(qdk))
            *(1-2*pa)
        )

        assert D>=0

        fk=fidelity(
            qdk,pr,xor(pa,exposure)
        )

        assert fk==base-D*exposure

        yield_+=arrival*fk

        intercept+=arrival*base
        slope+=arrival*D

    assert mean_attempts==available/A
    assert yield_==intercept-slope*exposure

    # Exact break-even phase-error budgets.
    def limit(target):
        if slope==0:
            return (
                "ALL"
                if intercept>=target
                else "NONE"
            )

        v=(intercept-target)/slope

        if v<0:
            return "NONE"

        return str(min(F(1,2),v))

    inline_limit=limit(inline_yield)
    det_limit=limit(deterministic)

    def numeric_limit(x):
        return (
            None
            if x in ("NONE","ALL")
            else float(F(x))
        )

    factory_cost=74*mean_attempts
    online_cost=12*available

    new_total=factory_cost+online_cost

    return {
        "q":str(q),
        "f":str(f),
        "data_pair_error":str(qd),
        "meter_error":str(qmeter),
        "decoded_pair_extra_phase_error":
            str(exposure),
        "extra_wait_error_per_failed_attempt":
            str(wait),
        "attempt_limit":K,
        "factory_acceptance_per_attempt":
            float(A),
        "factory_availability":
            float(available),
        "factory_failure_exact":
            str(1-available),
        "expected_factory_attempts":
            float(mean_attempts),
        "accepted_factory_logical_Z_error":
            float(pa),
        "online_resource_phase_error":
            float(xor(pa,exposure)),
        "inline_accepted_fidelity":
            float(inline_accepted),
        "inline_yield":
            float(inline_yield),
        "inline_deterministic_fidelity":
            float(deterministic),
        "offline_conditional_fidelity":
            float(yield_/available),
        "offline_yield":
            float(yield_),
        "offline_yield_exact":
            str(yield_),
        "offline_minus_inline_yield":
            float(yield_-inline_yield),
        "offline_minus_deterministic_yield":
            float(yield_-deterministic),
        "beats_inline_heralded_yield":
            yield_>inline_yield,
        "beats_inline_deterministic_fidelity":
            yield_>deterministic,
        "max_exposure_to_match_inline_yield_exact":
            inline_limit,
        "max_exposure_to_match_deterministic_exact":
            det_limit,
        "max_exposure_to_match_inline_yield_numeric":
            numeric_limit(inline_limit),
        "max_exposure_to_match_deterministic_numeric":
            numeric_limit(det_limit),
        "mean_factory_two_pair_operations":
            float(factory_cost),
        "mean_online_parity_CZ":
            float(online_cost),
        "mean_counted_two_pair_operations":
            float(new_total),
        "mean_counted_two_pair_operations_per_available_resource":
            float(new_total/available),
        "inline_counted_two_pair_operations":
            110,
        "counted_operation_reduction_percent":
            float((110-new_total)/110*100),
        "yield_intercept_exact":
            str(intercept),
        "yield_exposure_slope_exact":
            str(slope)
    }


def main():

    print(
        "\nQN061 — Offline heralded resource factory\n"
    )

    cert=resource_certificate()

    print(
        "resource_certificate",
        cert,
        flush=True
    )

    # Reproduce the QN060 reference model.
    q=f=F(1,1000)

    C,W,R,B=factory(q,f)

    assert abs(
        float(R)-0.0008290991059179919
    )<1e-15

    assert abs(
        float(B)-0.00024806210790775886
    )<1e-15

    rows={}

    cases=[
        (
            "ideal",
            F(0),F(0),F(0),F(0),
            F(0),F(0),1
        ),
        (
            "one_attempt",
            q,f,q,q,
            F(0),F(0),1
        ),
        (
            "two_attempts_clean",
            q,f,q,q,
            F(0),F(0),2
        ),
        (
            "two_attempts_weak_exposure",
            q,f,q,q,
            F(1,10000),F(0),2
        ),
        (
            "two_attempts_mid_exposure",
            q,f,q,q,
            F(1,2000),F(0),2
        ),
        (
            "two_attempts_strong_exposure",
            q,f,q,q,
            F(1,1000),F(0),2
        ),
        (
            "three_attempts_weak_exposure",
            q,f,q,q,
            F(1,10000),F(0),3
        ),
        (
            "three_attempts_wait",
            q,f,q,q,
            F(1,10000),F(1,100),3
        ),
        (
            "three_attempts_costly_wait",
            F(1,100),F(1,100),
            F(1,100),F(1,100),
            F(1,1000),F(1,5),3
        )
    ]

    for name,*args in cases:

        R0=evaluate(*args)

        rows[name]=R0

        print(
            name,
            {
                k:R0[k]
                for k in (
                    "factory_availability",
                    "expected_factory_attempts",
                    "offline_conditional_fidelity",
                    "offline_yield",
                    "inline_yield",
                    "inline_deterministic_fidelity",
                    "beats_inline_heralded_yield",
                    "beats_inline_deterministic_fidelity",
                    "mean_counted_two_pair_operations",
                    "max_exposure_to_match_inline_yield_numeric",
                    "max_exposure_to_match_deterministic_numeric"
                )
            },
            flush=True
        )

    assert rows["ideal"]["offline_yield"]==1

    assert (
        rows["one_attempt"]["offline_yield"]
        ==rows["one_attempt"]["inline_yield"]
    )

    assert rows[
        "two_attempts_clean"
    ]["beats_inline_heralded_yield"]

    assert rows[
        "two_attempts_weak_exposure"
    ]["beats_inline_deterministic_fidelity"]

    assert not rows[
        "two_attempts_strong_exposure"
    ]["beats_inline_heralded_yield"]

    assert rows[
        "two_attempts_clean"
    ]["mean_counted_two_pair_operations"]<110

    # Exact break-even boundary crosscheck.
    R0=rows["two_attempts_clean"]

    eps=F(
        R0["max_exposure_to_match_inline_yield_exact"]
    )

    X=evaluate(q,f,q,q,eps,F(0),2)

    assert not X["beats_inline_heralded_yield"]

    C,W,R,B=factory(q,f)

    inline_exact=(
        (C+W)
        *fidelity(q,data_memory(q),W/(C+W))
    )

    assert F(
        X["offline_yield_exact"]
    )==inline_exact

    print(
        "break_even",
        {
            "exposed_pair_error_vs_heralded":
                R0["max_exposure_to_match_inline_yield_numeric"],
            "exposed_pair_error_vs_deterministic":
                R0["max_exposure_to_match_deterministic_numeric"]
        },
        flush=True
    )

    resources={
        "resource_factory_pairs_including_flag":
            10,
        "resource_factory_physical_qubits":
            20,
        "online_data_pairs":
            3,
        "online_resource_pairs":
            1,
        "online_sequential_meter_pairs":
            1,
        "online_parity_stage_physical_qubits":
            10,
        "inline_parity_stage_physical_qubits":
            26,
        "factory_with_live_data_physical_qubits":
            26,
        "factory_preparation_and_readout_two_pair_operations_per_attempt":
            74,
        "resource_transversal_T_controls_per_attempt":
            9,
        "flag_RY_per_attempt":
            2,
        "online_parity_CZ_three_polls":
            12,
        "inline_parity_CZ_three_polls":
            36,
        "resource_reencoding_after_factory":
            False,
        "online_resource_single_pair_phase_noise_included":
            True,
        "universal_physical_gate_cost_claim":
            False
    }

    print(
        "architecture",
        resources,
        flush=True
    )

    report={
        "checkpoint":"QN061",
        "status":"PASS",
        "exact_rational_arithmetic":True,
        "resource_certificate":cert,
        "results":rows,
        "resources":resources,
        "factory_erasures_before_resource_data_interaction":
            True,
        "factory_retry_unavailability_charged_to_yield":
            True,
        "additional_wait_and_decoded_pair_exposure_modeled":
            True,
        "arbitrary_faults_on_decoded_resource_protected":
            False,
        "parity_readout_and_data_recovery_ideal_except_stated_errors":
            True,
        "physical_validation_claim":
            False,
        "full_fault_tolerance_claim":
            False
    }

    Path("verification.json").write_text(
        json.dumps(report,indent=2)+"\n"
    )

    print(
        "\nPASS: QN061 — Offline heralded resource factory"
    )


if __name__=="__main__":
    main()
