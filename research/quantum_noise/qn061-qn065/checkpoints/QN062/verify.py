"""QN062: interleaved phase-protected resource conversion."""

from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json

M=8
ANCHOR=M
AUX=(M+1,M+2)

N=M+3
DIM=1<<N
SMASK=(1<<M)-1


def gates(interleaved):
    fan=[
        (ANCHOR,j)
        for j in range(M)
    ]

    acc=[
        (j,ANCHOR)
        for j in range(M)
    ]

    enc=[
        (a,ANCHOR)
        for a in AUX
    ]

    return (
        fan+enc+acc
        if interleaved
        else fan+acc+enc
    )


def basis(x,L):
    for c,t in L:
        if x>>c&1:
            x^=1<<t

    return x


def push_Z(z,L):
    # Exact Clifford propagation of Z faults.
    for c,t in L:
        if z>>t&1:
            z^=1<<c

    return z


def overlap(s,flag=0):
    w=s.bit_count()

    return (
        F(
            2*M-1-2*w+(-1)**w,
            2*M
        )
        -flag*F(
            2*(-1)**w,
            2*M
        )
    )


def accepted(z,flag=0):
    return overlap(
        z&SMASK,flag
    )**2


def geometry(L):
    full=(1<<(M+1))-1

    A={
        0:F(M-1,2*M),
        **{
            full^(1<<j):F(1,2*M)
            for j in range(M+1)
        }
    }

    checks=0

    for x,p in A.items():

        syndrome=basis(x,L)&SMASK

        for b,u,v in product(
            (0,1),repeat=3
        ):
            w=(
                (x if b==0 else full^x)
                |(u<<AUX[0])
                |(v<<AUX[1])
            )

            y=basis(w,L)

            assert y&SMASK==syndrome

            assert (
                (y>>M).bit_count()%2
            )==b

            assert y>>AUX[0]&1==u
            assert y>>AUX[1]&1==v

            checks+=1

    # Full reversible basis mapping.
    assert len({
        basis(x,L)
        for x in range(DIM)
    })==DIM

    # Independent phase-propagation replay.
    for z in (
        1,
        1<<ANCHOR,
        1<<AUX[0],
        1<<AUX[1],
        DIM-1
    ):
        p=push_Z(z,L)

        for x in range(DIM):

            assert (
                (z&x).bit_count()%2
                ==
                (p&basis(x,L)).bit_count()%2
            )

    return checks


def fault_audit(L):
    bad=[]

    protected=0
    flagged=0
    cases=0

    def test(k,mask,kind):

        nonlocal protected,flagged,cases

        out=push_Z(mask,L[k:])

        P=accepted(out)

        weight=(out>>M).bit_count()

        cases+=1

        if weight>=2:

            if P:
                bad.append({
                    "boundary":k,
                    "mask":mask,
                    "kind":kind,
                    "output_mask":out,
                    "acceptance_exact":str(P)
                })

            else:
                flagged+=1

        else:
            protected+=1

    # Single-pair Z at every gate boundary.
    for k in range(len(L)+1):

        for j in range(N):

            test(
                k,
                1<<j,
                "single_pair_Z"
            )

    # Z on either participating pair,
    # or simultaneous ZZ from one CNOT fault.
    for k,(c,t) in enumerate(L,1):

        for z in (
            1<<c,
            1<<t,
            (1<<c)|(1<<t)
        ):
            test(
                k,
                z,
                "single_CNOT_phase_fault"
            )

    return {
        "cases":cases,
        "protected_by_majority":
            protected,
        "harmful_but_exactly_rejected":
            flagged,
        "harmful_accepted_count":
            len(bad),
        "first_witness":
            bad[0] if bad else None
    }


def convolve(P,choices):
    Q=[F(0)]*DIM

    for x,p in enumerate(P):

        if p:

            for mask,w in choices:

                Q[x^mask]+=p*w

    return Q


def locations(L):
    # Conditional output-mask distributions
    # for individual elementary phase faults.

    result=[
        [
            (
                push_Z(1<<j,L),
                F(1)
            )
        ]
        for j in range(N)
    ]

    for k,(c,t) in enumerate(L,1):

        result.append([
            (
                push_Z(z,L[k:]),
                F(1,3)
            )
            for z in (
                1<<c,
                1<<t,
                (1<<c)|(1<<t)
            )
        ])

    return result


def factory(q,g,f,L):

    P=[F(0)]*DIM
    P[0]=F(1)

    for i,choices in enumerate(
        locations(L)
    ):
        p=q if i<N else g

        P=convolve(
            P,
            [(0,1-p)]
            +[
                (z,p*w)
                for z,w in choices
            ]
        )

    assert sum(P)==1

    A=[F(0)]*8

    for z,p in enumerate(P):

        if p:

            a=(
                (1-f)*accepted(z,0)
                +f*accepted(z,1)
            )

            A[z>>M]+=p*a

    assert 0<sum(A)<=1

    return A


def majority(p):
    return 3*p*p-2*p**3


def xor(a,b):
    return a+b-2*a*b


def performance(
    q,g,f,r,qd,qmeter,K,L
):
    A=factory(q,g,f,L)

    a=sum(A)
    reject=1-a

    # Independent residual phase errors
    # after the verified resource is accepted.
    W=F(0)

    for x,v in enumerate(A):

        for z in range(8):

            w=z.bit_count()

            if (x^z).bit_count()>=2:

                W+=(
                    v
                    *r**w
                    *(1-r)**(3-w)
                )

    logical=W/a

    available=1-reject**K

    expected=available/a

    pr=majority(qmeter)
    pd=majority(qd)

    Fcond=(
        (1-pr)*(1-xor(pd,logical))
        +pr/2
    )

    yield_=available*Fcond

    return {
        "q":str(q),
        "transfer_CNOT_fault":str(g),
        "flag_fault":str(f),
        "online_pair_exposure":str(r),
        "attempt_limit":K,
        "per_attempt_acceptance":
            float(a),
        "per_attempt_acceptance_exact":
            str(a),
        "expected_factory_attempts":
            float(expected),
        "availability":
            float(available),
        "accepted_resource_error":
            float(logical),
        "injection_conditional_fidelity":
            float(Fcond),
        "injection_yield":
            float(yield_),
        "injection_failure_exact":
            str(1-yield_),
        "mean_counted_two_pair_operations":
            float(
                76*expected+18*available
            )
    }


def first_order_certificate(L):

    bad=F(0)
    rejected=F(0)

    for choices in locations(L):

        for z,w in choices:

            a=accepted(z)

            rejected+=w*(1-a)

            if (z>>M).bit_count()>=2:

                bad+=w*a

    rejected+=1-accepted(0,1)

    slots=2*(N+len(L)+1)+9

    return {
        "accepted_wrong_first_order_coefficient_exact":
            str(bad),
        "factory_rejection_first_order_coefficient_exact":
            str(rejected),
        "scheduled_fault_slots_upper":
            slots,
        "quadratic_failure_union_bound_coefficient_if_all_rates_le_p":
            comb(slots,2) if bad==0 else None,
        "bound_scope":
            "independent modeled initial Z, transfer CNOT phase events, effective flag flip, online resource/data Z and parity-record flips; ideal other operations"
    }


def quadratic_certificate(L,r1):

    # Exact second-order accepted wrong
    # resource coefficient.

    events=[
        [
            (z,0,w)
            for z,w in choices
        ]
        for choices in locations(L)
    ]

    # Effective flag phase fault.
    events.append([
        (0,1,F(1))
    ])

    # Three online resource phase-fault sites.
    events.extend([
        [
            (1<<j,0,F(1))
        ]
        for j in range(M,M+3)
    ])

    W2=F(0)

    for i,E in enumerate(events):

        for G in events[i+1:]:

            for z,f,p in E:

                for y,h,q in G:

                    if (
                        ((z^y)>>M).bit_count()>=2
                    ):
                        W2+=(
                            p*q*accepted(z^y,f^h)
                        )

    # Contribution from two rejected attempts,
    # accepted wrong resource, double data errors,
    # and double parity-record errors.
    c2=r1*r1+W2+F(9,2)

    return {
        "resource_wrong_second_order_exact":
            str(W2),
        "unavailable_factory_second_order_exact":
            str(r1*r1),
        "total_injection_failure_second_order_exact":
            str(c2),
        "total_injection_failure_second_order_numeric":
            float(c2)
    }


def main():

    print(
        "\nQN062 — Interleaved "
        "phase-protected resource conversion\n"
    )

    new=gates(True)
    old=gates(False)

    c1=geometry(new)
    c2=geometry(old)

    assert c1==c2==80

    a=fault_audit(new)
    b=fault_audit(old)

    assert a["harmful_accepted_count"]==0

    assert b["harmful_accepted_count"]>0

    print(
        "interleaved_audit",
        a,
        flush=True
    )

    print(
        "serial_audit",
        b,
        flush=True
    )

    c=first_order_certificate(new)
    d=first_order_certificate(old)

    assert F(
        c["accepted_wrong_first_order_coefficient_exact"]
    )==0

    assert F(
        d["accepted_wrong_first_order_coefficient_exact"]
    )>0

    print(
        "interleaved_first_order",
        c,
        flush=True
    )

    print(
        "serial_first_order",
        d,
        flush=True
    )

    Q=quadratic_certificate(
        new,
        F(
            c["factory_rejection_first_order_coefficient_exact"]
        )
    )

    c2=F(
        Q["total_injection_failure_second_order_exact"]
    )

    print(
        "quadratic_certificate",
        Q,
        flush=True
    )

    # Exact subset-fanin parity meter:
    # three data pairs and three resource pairs.
    words=[
        (
            x|(y<<3),
            (x.bit_count()+y.bit_count())%2
        )
        for x,y in product(
            range(8),repeat=2
        )
    ]

    masks=[
        z for z in range(64)
        if all(
            (x&z).bit_count()%2==r
            for x,r in words
        )
    ]

    assert masks==[63]

    R={}

    for p in map(
        F,
        (
            "0",
            "1/10000",
            "1/1000",
            "1/100",
            "1/20"
        )
    ):
        X=performance(
            p,p,p,p,p,p,2,new
        )

        Y=performance(
            p,p,p,p,p,p,2,old
        )

        if p:

            fail=F(
                X["injection_failure_exact"]
            )

            # At most 69 independent scheduled
            # elementary phase-fault locations.
            assert fail<=comb(69,2)*p*p

            # Exact probability contribution
            # from two faults.
            exact_two=(
                c2*p*p*(1-p)**67
            )

            # Probability of three or more faults.
            more=(
                1
                -(1-p)**69
                -69*p*(1-p)**68
                -comb(69,2)*p*p*(1-p)**67
            )

            assert exact_two<=fail<=(
                exact_two+more
            )

            X["quadratic_ratio_numeric"]=float(
                fail/(p*p)
            )

        R[str(p)]={
            "interleaved":X,
            "serial":Y
        }

        print(
            "p",p,
            {
                "interleaved_yield":
                    X["injection_yield"],
                "serial_yield":
                    Y["injection_yield"],
                "interleaved_acceptance":
                    X["per_attempt_acceptance"],
                "interleaved_resource_error":
                    X["accepted_resource_error"],
                "serial_resource_error":
                    Y["accepted_resource_error"],
                "interleaved_counted_operations":
                    X["mean_counted_two_pair_operations"]
            },
            flush=True
        )

    assert R[
        "0"
    ]["interleaved"]["injection_yield"]==1

    assert (
        R["1/1000"]["interleaved"]["injection_yield"]
        >
        R["1/1000"]["serial"]["injection_yield"]
    )

    resources={
        "transfer_CNOT_count":18,
        "previous_relabel_CNOT_count":16,
        "additional_resource_conversion_CNOT":2,
        "offline_factory_counted_two_pair_operations":76,
        "online_parity_CZ_three_polls":18,
        "online_subset_fanin_masks_tested":64,
        "online_only_valid_subset_mask":masks[0],
        "online_resource_pairs":3,
        "online_data_pairs":3,
        "online_sequential_meter_pairs":1,
        "online_parity_stage_physical_qubits":14,
        "factory_pairs_including_flag_and_aux":12,
        "factory_physical_qubits":24,
        "strict_clean_syndrome_projection":True
    }

    print("resources",resources)

    report={
        "checkpoint":"QN062",
        "status":"PASS",
        "geometry_basis_checks_each":
            c1,
        "interleaved_single_phase_fault_audit":
            a,
        "serial_negative_control":
            b,
        "interleaved_first_order":
            c,
        "serial_first_order":
            d,
        "quadratic_certificate":
            Q,
        "benchmarks":
            R,
        "resources":
            resources,
        "first_order_suppression_for_specified_phase_fault_model":
            True,
        "coherent_syndrome_projection_ideal_except_effective_flag_fault":
            True,
        "data_recovery_and_meter_fault_model_as_QN061":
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
        "\nPASS: QN062 — "
        "Interleaved phase-protected resource conversion"
    )


if __name__=="__main__":

    main()
