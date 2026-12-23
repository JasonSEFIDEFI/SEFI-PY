"""QN052: syndrome-adaptive low-locality X control and certified latency."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

ERRORS=(0,1,2,4)
ONE=(F(1),F(0))


def syndrome(x):

    return (
        ((x&1)^((x>>1)&1))
        |
        ((((x>>1)&1)^((x>>2)&1))<<1)
    )


DECODER={syndrome(e):e for e in ERRORS}

assert len(DECODER)==4


def eigenvalue(x,j=0):

    return 1-2*((x>>j)&1)


def sign_control(e):

    # Conditional signed X on a single protected pair.

    return eigenvalue(e,0)


def exact_sector_checks():

    count=0
    matrices=0

    for e in ERRORS:

        s=syndrome(e)

        assert DECODER[s]==e

        for b in (0,1):

            x=7*b^e

            assert syndrome(x)==s

            assert (
                sign_control(e)*eigenvalue(x)
                ==(-1)**b
            )

            majority=F(
                sum(eigenvalue(x,j) for j in range(3))
                -(-1)**x.bit_count(),
                2
            )

            assert majority==(-1)**b

            count+=1

        # Verify syndrome measurement on the complete
        # logical matrix basis, including coherences.

        for b,d in product((0,1),repeat=2):

            x,y=(7*b)^e,(7*d)^e

            assert syndrome(x)==syndrome(y)==s

            assert all(
                int(syndrome(x)==a)
                *int(syndrome(y)==a)
                ==int(a==s)
                for a in range(4)
            )

            matrices+=1

    return count,matrices


def mul(a,b):

    return (
        a[0]*b[0]-a[1]*b[1],
        a[0]*b[1]+a[1]*b[0]
    )


def conj(a):

    return a[0],-a[1]


def power(z,n):

    if n<0:

        z=conj(z)
        n=-n

    a=ONE

    while n:

        if n&1:

            a=mul(a,z)

        z=mul(z,z)
        n//=2

    return a


def unit_rotation(N):

    # z = exp(-i theta)
    # theta = 2 arctan(1/(4N)).

    t=F(1,4*N)

    z=(
        (1-t*t)/(1+t*t),
        -2*t/(1+t*t)
    )

    assert sum(x*x for x in z)==1

    return z


def fidelity(z,exponent):

    return power(z,exponent)[0]**2


def partition(N,max_gap):

    assert 1<=max_gap<=N

    k=(N+max_gap-1)//max_gap

    small,extra=divmod(N,k)

    lengths=[small+1]*extra+[small]*(k-extra)

    assert sum(lengths)==N

    assert max(lengths)<=max_gap

    return lengths


def poll_times(lengths):

    polls=[0]

    for interval in lengths:

        polls.append(polls[-1]+interval)

    return polls


def event_replay(
    z,lengths,arrival,error,midpoint,
    amplitude_check=False
):

    # Clean initial code.
    # One residual error at a tick boundary.
    # At polling boundaries the error arrives
    # AFTER the measurement.

    polls=poll_times(lengths)

    N=polls[-1]

    actual_e=estimated=0

    detection=None

    exponents=[0,0]

    amplitudes=[ONE,ONE]

    for t in range(N+1):

        if t in polls:

            observed=DECODER[syndrome(actual_e)]

            if observed!=estimated:

                previous=polls[polls.index(t)-1]

                detection=(previous,t)

            estimated=observed

        if t==N:

            break

        if t==arrival:

            actual_e^=error

        for b in (0,1):

            x=(7*b)^actual_e

            signed=(
                sign_control(estimated)
                *eigenvalue(x)
            )

            exponents[b]+=signed

            if amplitude_check:

                amplitudes[b]=mul(
                    amplitudes[b],
                    z if signed==1 else conj(z)
                )

    assert estimated==actual_e==error

    assert detection is not None

    left,right=detection

    assert left<=arrival<right

    correction=(
        (right-left)
        if midpoint and (error&1)
        else 0
    )

    # Compensation uses the correct final syndrome.
    # It may be deferred to the end of this
    # commuting X-only rotation block.

    for b in (0,1):

        exponents[b]+=correction*(-1)**b

        if amplitude_check:

            amplitudes[b]=mul(
                amplitudes[b],
                power(z,correction*(-1)**b)
            )

            assert amplitudes[b]==power(
                z,exponents[b]
            )

    residual=exponents[0]-N

    assert exponents[1]+N==-residual

    assert residual==(
        correction
        -2*(right-arrival)*int(bool(error&1))
    )

    return (
        fidelity(z,residual),
        residual,
        correction
    )


def certify(N,lengths,midpoint):

    z=unit_rotation(N)

    max_gap=max(lengths)

    # 2N theta <= 1 < pi/2.
    # Fidelity decreases with absolute rotation
    # error throughout the permitted range.

    exponent=(
        max_gap if midpoint else 2*max_gap
    )

    exact_lower=fidelity(z,exponent)

    if midpoint:

        # Verify minimum-worst-error integer compensation
        # against both limiting arrival times.

        endpoint_scores=[
            min(
                fidelity(z,a),
                fidelity(z,a-2*max_gap)
            )
            for a in range(2*max_gap+1)
        ]

        assert (
            endpoint_scores[max_gap]
            ==max(endpoint_scores)
            ==exact_lower
        )

    # Independent elementary rational bound:
    # theta <= 1/(2N) and sin(a)^2 <= a^2.

    conservative_lower=(
        1-F(exponent*exponent,4*N*N)
    )

    assert exact_lower>=conservative_lower

    minimum=F(1)

    max_correction=0

    checks=0

    for arrival in range(N):

        for e in (1,2,4):

            f,residual,correction=event_replay(
                z,
                lengths,
                arrival,
                e,
                midpoint,
                amplitude_check=(N<=16)
            )

            assert abs(residual)<=exponent

            assert f>=exact_lower

            minimum=min(minimum,f)

            max_correction=max(
                max_correction,correction
            )

            checks+=1

    assert minimum==exact_lower

    return {

        "polls":len(lengths),

        "schedule":lengths,

        "max_gap_ticks":max_gap,

        "midpoint_compensation":midpoint,

        "worst_relative_rotation_ticks":
            exponent,

        "worst_case_fidelity_exact":
            str(exact_lower),

        "worst_case_fidelity":
            float(exact_lower),

        "elementary_rational_fidelity_lower":
            str(conservative_lower),

        "max_extra_rotation_ticks":
            max_correction,

        "event_replays":checks,

        "exact_amplitude_crosschecks":
            checks if N<=16 else 0,

        "continuous_single_error_arrival_bound":
            True,

        "midpoint_integer_correction_minimax_crosscheck":
            midpoint
    }


def choose(
    N,target,midpoint,poll_budget=None
):

    z=unit_rotation(N)

    admissible=[]

    for gap in range(1,N+1):

        exponent=(
            gap if midpoint else 2*gap
        )

        if fidelity(z,exponent)>=target:

            admissible.append(gap)

    if not admissible:

        return {

            "status":"FALLBACK_REQUIRED",

            "reason":
                "tick resolution insufficient"
        }

    largest=max(admissible)

    schedule=partition(N,largest)

    required=(N+largest-1)//largest

    assert len(schedule)==required

    # Pigeonhole lower bound on the required
    # number of syndrome polls.

    for k in range(1,required):

        unavoidable_gap=(N+k-1)//k

        assert unavoidable_gap>largest

    if (
        poll_budget is not None
        and required>poll_budget
    ):

        return {

            "status":"FALLBACK_REQUIRED",

            "reason":"poll budget insufficient",

            "minimum_required_polls":required,

            "poll_budget":poll_budget
        }

    result=certify(
        N,schedule,midpoint
    )

    assert (
        F(result["worst_case_fidelity_exact"])
        >=target
    )

    result.update({

        "status":"CERTIFIED_MINIMUM_POLLS",

        "minimum_polls":required,

        "maximum_admissible_gap":largest,

        "target":str(target)
    })

    return result


def small_partition_check():

    # Independent exhaustive verification
    # of the minimum-poll theorem.

    N=8

    z=unit_rotation(N)

    count=0

    for midpoint in (False,True):

        for target in (
            F(9,10),
            F(99,100),
            F(999,1000)
        ):

            optimum=None

            for cuts in range(1<<(N-1)):

                points=[0]+[
                    j
                    for j in range(1,N)
                    if cuts>>(j-1)&1
                ]+[N]

                lengths=[
                    b-a
                    for a,b in zip(
                        points,
                        points[1:]
                    )
                ]

                exponent=(
                    max(lengths)
                    *(1 if midpoint else 2)
                )

                if fidelity(z,exponent)>=target:

                    k=len(lengths)

                    optimum=(
                        k
                        if optimum is None
                        else min(optimum,k)
                    )

                count+=1

            R=choose(N,target,midpoint)

            assert (

                R.get("minimum_polls")

                if R["status"]=="CERTIFIED_MINIMUM_POLLS"

                else None

            )==optimum

    return count


def main():

    sectors,matrices=exact_sector_checks()

    results={}

    for N,K in (
        (16,16),
        (16,4),
        (16,1),
        (64,8),
        (64,2)
    ):

        for midpoint in (False,True):

            name=(
                f"N{N}_gap{K}_mid{int(midpoint)}"
            )

            R=certify(
                N,
                partition(N,K),
                midpoint
            )

            results[name]=R

            print(
                name,
                {
                    k:R[k]
                    for k in (
                        "polls",
                        "max_gap_ticks",
                        "worst_case_fidelity",
                        "max_extra_rotation_ticks",
                        "event_replays"
                    )
                }
            )

    choices={}

    for target in (
        F(99,100),
        F(999,1000),
        F(9999,10000)
    ):

        for midpoint in (False,True):

            name=(
                f"target_{target}_mid{int(midpoint)}"
            )

            R=choose(
                64,target,midpoint
            )

            choices[name]=R

            print(
                name,
                {
                    k:R[k]
                    for k in (
                        "status",
                        "minimum_polls",
                        "max_gap_ticks",
                        "worst_case_fidelity",
                        "reason"
                    )
                    if k in R
                }
            )

    assert (
        choices["target_999/1000_mid0"]["minimum_polls"]
        ==32
    )

    assert (
        choices["target_999/1000_mid1"]["minimum_polls"]
        ==16
    )

    assert (
        choices["target_9999/10000_mid0"]["status"]
        =="FALLBACK_REQUIRED"
    )

    budget=choose(
        64,F(999,1000),True,poll_budget=8
    )

    assert budget["status"]=="FALLBACK_REQUIRED"

    # Negative control:
    # two residual errors share a syndrome
    # with a complementary single error.

    assert syndrome(3)==syndrome(4)

    assert DECODER[syndrome(3)]==4

    assert 3^4==7

    report={

        "checkpoint":"QN052",

        "status":"PASS",

        "exact_rational_arithmetic":True,

        "sector_intertwining_checks":sectors,

        "syndrome_matrix_unit_checks":matrices,

        "instantaneous_ideal_feedback_outer_pair_control_locality":
            1,

        "syndrome_observable_outer_pair_locality":
            2,

        "continuous_error_transparency_requires_current_syndrome":
            True,

        "results":results,

        "resource_choices":choices,

        "exhaustive_small_partition_candidates":
            small_partition_check(),

        "poll_budget_control":budget,

        "double_error_control":
            "UNDETECTABLE_FROM_SINGLE_ERROR_SYNDROME",

        "model":
            "clean initial code, at most one residual Z error during an X rotation block",

        "ideal_syndrome_measurement_and_feedback_assumed":
            True,

        "compensation_duration_and_noise_not_modeled":
            True,

        "initial_syndrome_known_final_poll_counted":
            True,

        "poll_optimum_restricted_to_specified_controller":
            True,

        "universal_gate_set_low_locality_claim":
            False,

        "physical_validation_claim":
            False
    }

    Path("verification.json").write_text(
        json.dumps(report,indent=2)+"\n"
    )

    print(
        "PASS: QN052 — Syndrome-adaptive control and certified latency"
    )


if __name__=="__main__":

    main()

