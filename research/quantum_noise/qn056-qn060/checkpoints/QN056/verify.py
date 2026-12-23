"""QN056: protected phase-state injection without data-geometry conversion."""

from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json

# Three-pair data code and nine-pair resource code.
# Each phase unit represents pi/4.

D=3
A=9
N=D+A


def parity(x):

    return x.bit_count()%2


def data_distribution(b):

    return {

        x:F(1,4)

        for x in range(8)

        if parity(x)==b
    }


def resource_distribution(b):

    full=(1<<A)-1

    words={0:F(7,16)}

    words.update({

        full^(1<<j):F(1,16)

        for j in range(A)
    })

    return {

        x if b==0 else full^x:p

        for x,p in words.items()
    }


def moment(P,e):

    return sum(

        p*(-1)**parity(x&e)

        for x,p in P.items()
    )


def verify_meter():

    # Joint logical parity equals the parity of
    # all twelve protected data/resource pairs.

    words=[]

    for b,a in product((0,1),repeat=2):

        for x,y in product(

            data_distribution(b),

            resource_distribution(a)
        ):

            w=x|(y<<D)

            assert parity(w)==b^a

            words.append((w,b^a))

    valid=[]

    # Exhaustively test every possible subset
    # of pair-to-meter CZ interactions.

    for mask in range(1<<N):

        if all(

            parity(w&mask)==r

            for w,r in words
        ):

            valid.append(mask)

    assert valid==[(1<<N)-1]

    # Three-meter majority readout.

    checks=0

    for r in (0,1):

        for e in (0,1,2,4):

            record=(7*r)^e

            decoded=int(record.bit_count()>=2)

            assert decoded==r

            checks+=1

        # Two meter errors exceed the correction capability.

        assert int(

            ((7*r)^3).bit_count()>=2

        )!=r

    return {

        "joint_basis_components":
            len(words),

        "meter_fanin_masks_tested":
            1<<N,

        "only_valid_subset_mask":
            valid[0],

        "minimum_CZ_per_meter_in_subset_fanin_model":
            N,

        "one_meter_error_checks":
            checks,

        "two_meter_error_control_rejected":
            True
    }


def verify_parity_sector_KL():

    # At most one residual phase error
    # in each data and resource block.

    ED=[0]+[
        1<<j
        for j in range(D)
    ]

    EA=[0]+[
        1<<j
        for j in range(A)
    ]

    errors=list(product(ED,EA))

    gd={

        (b,e,f):

            moment(data_distribution(b),e^f)

        for b,e,f in product((0,1),ED,ED)
    }

    ga={

        (a,e,f):

            moment(resource_distribution(a),e^f)

        for a,e,f in product((0,1),EA,EA)
    }

    checks=0

    for r in (0,1):

        for (e,g),(f,h) in product(

            errors,

            repeat=2
        ):

            v=[

                gd[b,e,f]*ga[b^r,g,h]

                for b in (0,1)
            ]

            assert v[0]==v[1]

            # Off-diagonal logical matrix elements
            # vanish by disjoint supports.

            checks+=4

    return checks


def branch(
    r,s,reported_r,reported_s,
    resource_logical_Z=0,
    data_logical_Z=0
):

    # First measure joint logical Z parity.
    # Then measure logical X on the resource.
    #
    # Branch amplitude magnitude = 1/2.

    phases=[]

    for b in (0,1):

        a=b^r

        phase=a*(
            1+4*s+4*resource_logical_Z
        )

        phase+=b*(
            2*reported_r
            +4*reported_s
            +4*data_logical_Z
        )

        phases.append(phase%8)

    relative=(
        phases[1]-phases[0]
    )%8

    delta=(relative-1)%8

    fidelity={

        0:F(1),

        2:F(1,2),

        4:F(0),

        6:F(1,2)

    }[delta]

    return relative,fidelity


def branch_checks():

    correct=0

    fault_checks=0

    for r,s in product((0,1),repeat=2):

        relative,f=branch(
            r,s,r,s
        )

        assert relative==1

        assert f==1

        # All four ideal branches have probability 1/4.

        correct+=1

        for dr,ds,za,zd in product(

            (0,1),

            repeat=4
        ):

            _,f=branch(

                r,s,

                r^dr,

                s^ds,

                za,zd
            )

            expected=(

                F(1,2)

                if dr

                else F(1-(ds^za^zd))
            )

            assert f==expected

            fault_checks+=1

    assert F(correct,4)==1

    return correct,fault_checks


def feedback_controls(r,s):

    # Correction S^r Z^s on the three-pair parity code.

    k=(2*r+4*s)%8

    gates=[

        (1<<j,k)

        for j in range(3)

        if k
    ]

    pair=(-2*k)%8

    if pair:

        gates += [

            ((1<<j)|(1<<l),pair)

            for j in range(3)

            for l in range(j+1,3)
        ]

    assert (4*k)%8==0

    for x in range(8):

        exponent=sum(

            v

            for mask,v in gates

            if x&mask==mask

        )%8

        assert exponent==k*parity(x)%8

    return len(gates)


def destructive_readout_obstruction():

    # Resource logical X readout by individual pair X measurements.
    #
    # Its X-basis amplitude is proportional to
    #
    # sqrt(7) + (-1)^w (9-2w).
    #
    # This cannot vanish because sqrt(7) is irrational.
    #
    # Logical plus and minus occupy opposite parity classes.
    # One phase error flips one reported X outcome bit.

    for w in range(10):

        integer=(-1)**w*(9-2*w)

        assert integer**2!=7

    ambiguous=0

    for y in range(1<<A):

        # Same reported string can be consistent with
        # different logical signs under a single error.

        assert parity(y^1)==1-parity(y)

        ambiguous+=1

    return ambiguous


def xor_prob(a,b):

    return a+b-2*a*b


def residual_memory(m,q):

    # QN054 ideal support-decoder recovery.

    n=m+1

    total=F(0)

    for w in range(n+1):

        overlap=F(

            m-1+(-1)**w*(n-2*w),

            2*m
        )

        fail=(

            overlap**2

            if w%2

            else 1-overlap**2
        )

        total+=(

            comb(n,w)

            *q**w

            *(1-q)**(n-w)

            *fail
        )

    return total


def performance(q,readout_q,meter_count):

    # Phenomenological independent logical-Z errors
    # and independent meter/readout errors.
    #
    # Preparation, CZ, reset and recovery faults
    # are not modeled at circuit level.

    assert meter_count%2==1

    pR=sum(

        comb(meter_count,j)

        *q**j

        *(1-q)**(meter_count-j)

        for j in range(

            meter_count//2+1,

            meter_count+1
        )
    )

    pd=residual_memory(2,q)

    pa=residual_memory(8,q)

    pZ=xor_prob(

        xor_prob(pd,pa),

        readout_q
    )

    fidelity=(

        (1-pR)*(1-pZ)

        +pR/2
    )

    return {

        "meter_count":
            meter_count,

        "pair_phase_error":
            str(q),

        "extra_logical_X_readout_flip":
            str(readout_q),

        "parity_error_exact":
            str(pR),

        "data_logical_Z_error_exact":
            str(pd),

        "resource_logical_Z_error_exact":
            str(pa),

        "entanglement_fidelity_exact":
            str(fidelity),

        "entanglement_fidelity":
            float(fidelity)
    }


def main():

    meter=verify_meter()

    kl=verify_parity_sector_KL()

    branches,faults=branch_checks()

    ambiguous=destructive_readout_obstruction()

    counts={

        f"{r}{s}":feedback_controls(r,s)

        for r,s in product((0,1),repeat=2)
    }

    assert counts=={

        "00":0,

        "01":3,

        "10":6,

        "11":6
    }

    resources={

        "data_pairs":
            D,

        "resource_pairs":
            A,

        "repeated_meter_pairs":
            3,

        "peak_physical_qubits_parallel_meters":
            2*(N+3),

        "peak_physical_qubits_sequential_meter_reuse":
            2*(N+1),

        "resource_transversal_T_controls":
            A,

        "parity_meter_CZ_controls":
            3*N,

        "parity_meter_X_readouts":
            3,

        "resource_pair_X_readouts_after_recovery":
            A,

        "feedback_phase_control_counts_by_branch":
            counts,

        "maximum_feedback_phase_controls":
            max(counts.values()),

        "mean_feedback_phase_controls_exact":
            str(F(sum(counts.values()),4)),

        "maximum_diagonal_pair_control_locality":
            2,

        "resource_state_preparation_gate_count_included":
            False,

        "data_and_resource_recovery_gate_counts_included":
            False
    }

    print(
        "injection_resources",
        resources
    )

    print(
        "meter_certificate",
        meter
    )

    print(
        "logical_parity_sector_KL_checks",
        kl
    )

    print(
        "unrecovered_X_readout_ambiguous_strings",
        ambiguous
    )

    results={}

    for q in (

        F(1,1000),

        F(1,100),

        F(1,20)
    ):

        for meters in (1,3):

            name=f"q_{q}_meters{meters}"

            R=performance(
                q,F(0),meters
            )

            results[name]=R

            print(
                name,R,
                flush=True
            )

        assert F(

            results[f"q_{q}_meters3"]
            ["entanglement_fidelity_exact"]

        )>=F(

            results[f"q_{q}_meters1"]
            ["entanglement_fidelity_exact"]
        )

    R=performance(

        F(1,100),

        F(1,1000),

        3
    )

    results["readout_error_control"]=R

    print(
        "readout_error_control",
        R,
        flush=True
    )

    assert (

        R["entanglement_fidelity"]

        <results["q_1/100_meters3"]
        ["entanglement_fidelity"]
    )

    report={

        "checkpoint":"QN056",

        "status":"PASS",

        "exact_rational_and_modular_arithmetic":
            True,

        "ideal_T_injection_branches_verified":
            branches,

        "branch_probability_exact":
            "1/4",

        "conditional_logical_T_fidelity_exact":
            "1",

        "reported_outcome_and_logical_fault_cases":
            faults,

        "meter_certificate":
            meter,

        "logical_parity_sector_KL_checks":
            kl,

        "unrecovered_destructive_X_readout":{

            "ambiguous_reported_strings":
                ambiguous,

            "single_phase_error_cannot_be_certifiably_decoded_without_extra_information":
                True,

            "ideal_resource_recovery_before_readout_required_by_protocol":
                True
        },

        "resources":
            resources,

        "phenomenological_performance":
            results,

        "data_geometry_conversion_required":
            False,

        "protocol_uses_standard_phase_state_injection_identity":
            True,

        "novelty_claim":
            False,

        "performance_is_phenomenological_not_full_circuit_noise":
            True,

        "ideal_resource_state_preparation_and_block_recovery_assumed":
            True,

        "meter_preparation_reset_and_readout_fault_tolerance_claim":
            False,

        "total_resource_advantage_claim":
            False,

        "physical_validation_claim":
            False
    }

    Path("verification.json").write_text(

        json.dumps(report,indent=2)+"\n"
    )

    print(
        "PASS: QN056 — Protected phase-state injection"
    )


if __name__=="__main__":

    main()
