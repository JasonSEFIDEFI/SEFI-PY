"""QN053: moving phase-protected geometry and exact diagonal gate locality."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

MOD=8
PATH_MOD=32

ERRORS=(0,1,2,4)


def parity(x):

    return x.bit_count()%2


def logical_label(x,blocks):

    return sum(
        parity((x>>(3*j))&7)<<j
        for j in range(blocks)
    )


def errors(blocks):

    return [
        sum(
            e<<(3*j)
            for j,e in enumerate(es)
        )
        for es in product(ERRORS,repeat=blocks)
    ]


def target(name,x):

    a=parity(x&7)

    if name=="Z":

        return 4*a

    if name=="S":

        return 2*a

    if name=="T":

        return a

    if name=="CZ":

        return 4*a*parity((x>>3)&7)

    raise ValueError(name)


def submasks(mask):

    s=mask

    while True:

        yield s

        if s==0:

            break

        s=(s-1)&mask


def mobius(values,n):

    # Unique Boolean monomial coefficients modulo 8.

    return {

        mask:sum(
            (-1)**((mask^s).bit_count())*values[s]
            for s in submasks(mask)
        )%MOD

        for mask in range(1<<n)
    }


def evaluate(schedule,x):

    return sum(
        k
        for mask,k in schedule
        if x&mask==mask
    )%MOD


def synthesize(name,blocks):

    n=3*blocks

    expected=[
        target(name,x)%MOD
        for x in range(1<<n)
    ]

    coeff=mobius(expected,n)

    schedule=[
        (mask,k)
        for mask,k in coeff.items()
        if k
    ]

    assert all(
        evaluate(schedule,x)==expected[x]
        for x in range(1<<n)
    )

    return schedule,coeff


def physical_index(x,n):

    # One occupied physical member per protected pair.

    return sum(
        (2 if (x>>j)&1 else 1)<<(2*j)
        for j in range(n)
    )


def physical_control_crosscheck(schedule,n):

    checks=0

    for mask,k in schedule:

        physical_mask=sum(
            1<<(2*j+1)
            for j in range(n)
            if (mask>>j)&1
        )

        for x in range(1<<n):

            y=physical_index(x,n)

            assert all(
                ((y>>(2*j))&3) in (1,2)
                for j in range(n)
            )

            assert (
                (y&physical_mask==physical_mask)
                ==
                (x&mask==mask)
            )

            # Common phase is scalar on every pair.

            for j in range(n):

                assert (
                    ((y>>(2*j))&3).bit_count()%2
                )==1

            checks+=1

    return checks


def kl_at_path(phases,blocks):

    # Explicit Gram matrix of all correctable
    # error images of all logical basis states.
    #
    # Common normalization omitted until inner product.
    # Moving-code phases cancel exactly.

    n=3*blocks

    E=errors(blocks)

    vectors={}

    for b in range(1<<blocks):

        for e in E:

            vectors[b,e]={

                x:(
                    phases[x]+16*parity(x&e)
                )%PATH_MOD

                for x in range(1<<n)

                if logical_label(x,blocks)==b
            }

    keys=list(vectors)

    checks=0

    for b,e in keys:

        A=vectors[b,e]

        assert len(A)==1<<(n-blocks)

        for d,f in keys:

            B=vectors[d,f]

            v=0

            for x in A.keys()&B.keys():

                delta=(B[x]-A[x])%PATH_MOD

                assert delta in (0,16)

                v+=1 if delta==0 else -1

            assert (
                F(v,len(A))
                ==int(b==d and e==f)
            )

            checks+=1

    return checks


def returns_to_fixed_code(phases,blocks):

    for b in range(1<<blocks):

        vals={

            value

            for x,value in enumerate(phases)

            if logical_label(x,blocks)==b
        }

        if len(vals)!=1:

            return False

    return True


def verify_gate(name,blocks):

    n=3*blocks

    schedule,coeff=synthesize(
        name,blocks
    )

    phases=[0]*(1<<n)

    snapshots=[list(phases)]

    fixed_escape=False

    # Exact quarter-pulse, half-pulse,
    # three-quarter-pulse and endpoint snapshots.

    for mask,k in schedule:

        previous=list(phases)

        # Signed phase representative.

        k=k if k<=4 else k-8

        for j in (1,2,3,4):

            sample=[

                (p+j*k*int(x&mask==mask))%PATH_MOD

                for x,p in enumerate(previous)
            ]

            snapshots.append(sample)

            fixed_escape |= not returns_to_fixed_code(
                sample,blocks
            )

        phases=sample

    assert phases==[

        4*target(name,x)%PATH_MOD

        for x in range(1<<n)
    ]

    assert returns_to_fixed_code(
        phases,blocks
    )

    assert fixed_escape

    gram_checks=sum(
        kl_at_path(p,blocks)
        for p in snapshots
    )

    # Explicit error-insertion replay.
    # Errors commute with all remaining
    # diagonal controls.

    event_checks=0

    for prefix in snapshots:

        for e in errors(blocks):

            for x,p in enumerate(prefix):

                remaining=(
                    phases[x]-p
                )%PATH_MOD

                inserted=(

                    p
                    +16*parity(x&e)
                    +remaining

                )%PATH_MOD

                expected=(

                    4*target(name,x)
                    +16*parity(x&e)

                )%PATH_MOD

                assert inserted==expected

                event_checks+=1

    locality=max(
        mask.bit_count()
        for mask,k in schedule
    )

    result={

        "status":"CERTIFIED",

        "logical_qubits":blocks,

        "physical_qubits":2*n,

        "monomial_phase_controls":
            len(schedule),

        "maximum_pair_locality":
            locality,

        "maximum_physical_Z_support":
            locality,

        "minimum_diagonal_monomial_locality":
            max(
                mask.bit_count()
                for mask,k in coeff.items()
                if k
            ),

        "phase_schedule":[

            {
                "pair_mask":mask,

                "phase_pi_over_4":
                    k if k<=4 else k-8
            }

            for mask,k in schedule
        ],

        "exact_path_snapshots":
            len(snapshots),

        "exact_error_image_gram_checks":
            gram_checks,

        "exact_error_insertion_component_checks":
            event_checks,

        "physical_embedding_checks":
            physical_control_crosscheck(schedule,n),

        "inner_pair_code_preserved":
            True,

        "moving_outer_code_correctable_continuously":
            True,

        "fixed_outer_code_left_during_path":
            True,

        "fixed_outer_code_restored_at_endpoint":
            True,

        "intermediate_syndrome_measurement_required":
            False
    }

    return result


def main():

    results={}

    for name,blocks in (

        ("Z",1),

        ("S",1),

        ("T",1),

        ("CZ",2)
    ):

        R=verify_gate(
            name,blocks
        )

        results[name]=R

        print(

            name,

            {
                k:v
                for k,v in R.items()
                if k!="phase_schedule"
            },

            flush=True
        )

    assert (
        results["Z"]["maximum_pair_locality"]
        ==1
    )

    assert (
        results["S"]["maximum_pair_locality"]
        ==2
    )

    assert (
        results["T"]["maximum_pair_locality"]
        ==3
    )

    assert (
        results["CZ"]["maximum_pair_locality"]
        ==2
    )

    assert (
        results["CZ"]["monomial_phase_controls"]
        ==9
    )

    # Exact obstruction:
    # Every <=2-local diagonal phase function
    # has zero third mixed difference modulo 2*pi.
    #
    # The T target has a nonzero third difference.

    values=[
        target("T",x)
        for x in range(8)
    ]

    t_difference=sum(

        (-1)**(3-x.bit_count())*values[x]

        for x in range(8)
    )

    assert t_difference==4

    assert t_difference%8!=0

    # Negative control:
    # Remove the three-body phase term.

    T,_=synthesize("T",1)

    truncated=[

        (m,k)

        for m,k in T

        if m.bit_count()<=2
    ]

    diff=[

        (
            evaluate(truncated,x)
            -target("T",x)
        )%8

        for x in range(8)
    ]

    assert diff==[0,0,0,0,0,0,0,4]

    phases=[
        4*evaluate(truncated,x)
        for x in range(8)
    ]

    assert not returns_to_fixed_code(
        phases,1
    )

    # Logical |1> is the uniform odd-parity state.

    odd=[
        x for x in range(8)
        if parity(x)
    ]

    overlap=F(

        sum(
            1 if diff[x]==0 else -1
            for x in odd
        ),

        len(odd)
    )

    fidelity=overlap*overlap

    assert fidelity==F(1,4)

    # Logical S has a nonzero second mixed difference.
    # A purely one-pair diagonal implementation
    # is therefore insufficient.

    s_values=[
        target("S",x)
        for x in range(4)
    ]

    s_difference=(

        s_values[3]
        -s_values[2]
        -s_values[1]
        +s_values[0]
    )

    assert s_difference==-4

    report={

        "checkpoint":"QN053",

        "status":"PASS",

        "exact_phase_arithmetic":True,

        "results":results,

        "T_two_local_diagonal_obstruction":{

            "third_mixed_difference_in_pi_over_4_units":
                t_difference,

            "nonzero_modulo_2pi":
                True,

            "arbitrary_real_diagonal_angles_covered":
                True,

            "truncated_gate_returns_to_fixed_code":
                False,

            "truncated_gate_logical_one_fidelity_exact":
                str(fidelity),

            "truncated_gate_logical_one_leakage_exact":
                str(1-fidelity)
        },

        "S_one_local_diagonal_obstruction":
            True,

        "noise_model":
            "at most one residual phase flip per outer block between endpoint recoveries",

        "continuous_correctability_argument":
            "all diagonal controls commute with phase errors and transport the code isometrically",

        "continuous_correctability_distinct_from_fixed_code_membership":
            True,

        "monomial_locality_only":
            True,

        "intermediate_syndrome_extraction_not_synthesized":
            True,

        "arbitrary_noise_or_fault_tolerance_claim":
            False,

        "physical_validation_claim":
            False
    }

    print(

        "T_two_local_diagonal_obstruction",

        report["T_two_local_diagonal_obstruction"]
    )

    Path("verification.json").write_text(

        json.dumps(report,indent=2)+"\n"
    )

    print(
        "PASS: QN053 — Moving protected geometry and diagonal locality"
    )


if __name__=="__main__":

    main()

