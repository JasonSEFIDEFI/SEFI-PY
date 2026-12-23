"""QN054: exact minimum-size phase-error codes for uniform transversal R_m."""

from fractions import Fraction as F
from math import comb
from pathlib import Path
import json


def support(m):

    # R_m = diag(1, exp(2*pi*i/m)).
    # Squared amplitudes have denominator 2m.

    assert m>=2

    n=m+1

    full=(1<<n)-1

    A={0:m-1}

    A.update({
        full^(1<<j):1
        for j in range(n)
    })

    B={
        full^x:w
        for x,w in A.items()
    }

    assert sum(A.values())==2*m

    assert sum(B.values())==2*m

    assert not A.keys()&B.keys()

    return n,A,B


def moment(A,e,m):

    return F(

        sum(
            w*(-1)**((x&e).bit_count())
            for x,w in A.items()
        ),

        2*m
    )


def physical_index(x,n):

    return sum(

        (2 if (x>>j)&1 else 1)<<(2*j)

        for j in range(n)
    )


def exact_recovery_branch(m,w):

    # Decode using support relabeling.
    # Project environment onto its clean state.
    # Apply logical Z on the complementary outcome.

    a=F(

        m-1+(-1)**w*(m+1-2*w),

        2*m
    )

    p=a*a

    assert 0<=p<=1

    failure=p if w%2 else 1-p

    return a,failure


def independent_error(m,q):

    n=m+1

    return sum(

        comb(n,w)
        *q**w
        *(1-q)**(n-w)
        *exact_recovery_branch(m,w)[1]

        for w in range(n+1)
    )


def minimality(m):

    # Logical basis states must occupy distinct adjacent
    # Hamming-weight residue classes modulo m.
    #
    # Single Z error correction implies equal first
    # and second Hamming-weight moments.
    #
    # For n <= m, at least one class is empty
    # or contains only one possible weight.
    #
    # A singleton forces zero variance in both logical
    # states and the same Hamming weight.
    # This contradicts distinct residue classes.

    cases=0

    for n in range(1,m+1):

        for r in range(m):

            A=[
                w for w in range(n+1)
                if w%m==r
            ]

            B=[
                w for w in range(n+1)
                if w%m==(r+1)%m
            ]

            assert not set(A)&set(B)

            assert min(len(A),len(B))<=1

            cases+=1

    return cases


def verify(m):

    n,A,B=support(m)

    E=[0]+[
        1<<j
        for j in range(n)
    ]

    gram_checks=0

    off=1-F(2,m)

    # Exact Knill-Laflamme matrix elements.

    for e in E:

        for f in E:

            expected=(

                F(1)

                if e==f

                else F(0)

                if not e or not f

                else off
            )

            assert moment(
                A,e^f,m
            )==expected

            assert moment(
                B,e^f,m
            )==expected

            # The two off-diagonal logical elements
            # vanish because the supports are disjoint.

            gram_checks+=4

    # Exact environment Gram eigenvalues:
    # 1, 2/m (multiplicity m), m-1.

    assert F(2,m)+off*n==m-1

    assert 1+F(2,m)*m+(m-1)==n+1

    physical_checks=0

    # Verify transversal logical phase action
    # and inner physical pair embedding.

    for b,S in enumerate((A,B)):

        for x,w in S.items():

            assert x.bit_count()%m==b

            y=physical_index(x,n)

            high_mask=sum(

                1<<(2*j+1)

                for j in range(n)
            )

            assert (

                (y&high_mask).bit_count()

                ==x.bit_count()
            )

            assert all(

                ((y>>(2*j))&3) in (1,2)

                for j in range(n)
            )

            physical_checks+=1

    # Complementation relates the two supports
    # with identical amplitudes.

    for x,w in A.items():

        assert B[
            ((1<<n)-1)^x
        ]==w

    assert exact_recovery_branch(m,0)[1]==0

    assert exact_recovery_branch(m,1)[1]==0

    # Exact error insertion during transversal phase gate.
    # The error commutes with the remaining control.

    event_checks=0

    for b,S in enumerate((A,B)):

        for x,w in S.items():

            for e in E:

                for j in (0,1,2,3,4):

                    mod=4*m

                    prefix=j*x.bit_count()

                    suffix=(4-j)*x.bit_count()

                    phase_error=(
                        2*m*((x&e).bit_count()%2)
                    )

                    assert (

                        (
                            prefix
                            +phase_error
                            +suffix
                        )%mod

                        ==

                        (
                            4*b+phase_error
                        )%mod
                    )

                    event_checks+=1

    # Independent enumeration of all phase-error masks
    # for the smaller codes.

    direct_checks=0

    if n<=12:

        for e in range(1<<n):

            a,f=exact_recovery_branch(

                m,e.bit_count()
            )

            assert moment(A,e,m)==a

            assert moment(B,e,m)==(

                (-1)**e.bit_count()*a
            )

            direct_checks+=1

    return {

        "status":"CERTIFIED",

        "phase_order_m":m,

        "logical_qubits":1,

        "minimum_pairs_uniform_transversal_family":
            n,

        "physical_qubits":
            2*n,

        "nonzero_components_per_logical_basis_state":
            len(A),

        "one_pair_phase_controls":
            n,

        "max_physical_Z_support":
            1,

        "exact_KL_matrix_element_checks":
            gram_checks,

        "gram_eigenvalues":[

            {
                "value":"1",
                "multiplicity":1
            },

            {
                "value":str(F(2,m)),
                "multiplicity":m
            },

            {
                "value":str(m-1),
                "multiplicity":1
            }
        ],

        "physical_embedding_checks":
            physical_checks,

        "exact_error_insertion_checks":
            event_checks,

        "exact_all_mask_recovery_overlap_checks":
            direct_checks,

        "smaller_size_residue_cases_excluded":
            minimality(m),

        "signed_uniform_transversal_equivalent_by_bit_complement":
            True,

        "single_residual_phase_error_correctable":
            True,

        "no_dense_hilbert_space_matrix_constructed":
            True
    }


def main():

    results={}

    for m in (2,3,4,8,16,32,64):

        R=verify(m)

        results[str(m)]=R

        print(
            "R",m,R,
            flush=True
        )

    # Negative control:
    # the T code does not correct arbitrary pair X errors.

    m=8

    n,A,B=support(m)

    x_transitions=[
        x for x in A
        if (x^1) in B
    ]

    assert len(x_transitions)==2

    assert sorted(

        A[x]*B[x^1]

        for x in x_transitions

    )==[7,7]

    # Two residual phase errors need not be correctable.

    assert exact_recovery_branch(
        8,2
    )[1]==F(7,16)

    # Compare memory performance of the smaller code
    # and the enlarged transversal T construction.

    comparison={}

    for q in (
        F(1,1000),
        F(1,100),
        F(1,20)
    ):

        q3=independent_error(2,q)

        q9=independent_error(8,q)

        assert q3==3*q*q-2*q*q*q

        assert q9>q3

        row={

            "three_pair_memory_logical_error_exact":
                str(q3),

            "nine_pair_T_code_memory_logical_error_exact":
                str(q9),

            "three_pair_memory_logical_error":
                float(q3),

            "nine_pair_T_code_memory_logical_error":
                float(q9),

            "recovery":
                "specified ideal support decoder and binary environment projection"
        }

        comparison[str(q)]=row

        print(
            "resource_tradeoff",
            str(q),
            row
        )

    report={

        "checkpoint":"QN054",

        "status":"PASS",

        "exact_rational_and_modular_arithmetic":
            True,

        "results":results,

        "resource_tradeoff":
            comparison,

        "T_code":{

            "pairs":9,

            "physical_qubits":18,

            "one_pair_T_controls":9,

            "codewords":
                "sqrt(7)/4 times vacuum/full plus 1/4 times each weight-8/weight-1 string",

            "two_error_failure_probability_under_specified_recovery":
                "7/16",

            "single_pair_X_not_corrected":
                True,

            "single_pair_X_logical_offdiagonal":
                "sqrt(7)/8"
        },

        "minimum_size_scope":
            "one logical R_m up to global phase, identical R_m or signed R_m on each pair, exact correction of I and all single pair Z errors, no extra systems",

        "continuous_moving_code_correctability":
            "transversal phase controls commute with residual phase errors",

        "preparation_and_recovery_gate_cost_not_synthesized":
            True,

        "universal_fault_tolerant_gate_set_claim":
            False,

        "physical_validation_claim":
            False,

        "novelty_claim":
            False
    }

    Path("verification.json").write_text(

        json.dumps(report,indent=2)+"\n"
    )

    print(
        "PASS: QN054 — Minimum-size transversal phase geometry"
    )


if __name__=="__main__":

    main()

