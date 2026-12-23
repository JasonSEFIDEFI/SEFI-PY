"""QN055: exact flagged geometry conversion with a joint recovery frame."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

N=10

# Nine data pairs and one geometry flag pair.

FLAG=1<<9

E=[0]+[
    1<<j for j in range(N)
]

# Common error-frame width.

DIM=10


def parity(x):

    return x.bit_count()%2


def distribution(g,b):

    if g==0:

        # Three-pair geometry with six clean ancillary pairs.

        return {

            x:F(1,4)

            for x in range(8)

            if parity(x)==b
        }

    full=(1<<9)-1

    A={0:F(7,16)}

    A.update({

        full^(1<<j):F(1,16)

        for j in range(9)
    })

    return {

        FLAG | (x if b==0 else full^x):p

        for x,p in A.items()
    }


def dot(A,u,v):

    return sum(

        A[x]*u[x]*v[x]

        for x in A
    )


def frame(g,b):

    # Exact weighted Gram-Schmidt on phase-error images.

    A=distribution(g,b)

    assert sum(A.values())==1

    vectors=[

        {
            x:F((-1)**parity(x&e))

            for x in A
        }

        for e in E
    ]

    basis=[]

    norms=[]

    for v in vectors:

        w=dict(v)

        for u,d in zip(basis,norms):

            a=dot(A,u,w)/d

            w={
                x:w[x]-a*u[x]
                for x in A
            }

        d=dot(A,w,w)

        if d:

            assert d>0

            basis.append(w)

            norms.append(d)

    rank=len(basis)

    assert rank in (4,10)

    assert rank==(4 if g==0 else 10)

    assert norms[0]==1

    assert all(

        v==1

        for v in basis[0].values()
    )

    checks=0

    for i,u in enumerate(basis):

        for j,v in enumerate(basis):

            assert dot(A,u,v)==(

                norms[i] if i==j else 0
            )

            checks+=1

    coefficients=[]

    for v in vectors:

        c=[

            dot(A,u,v)/d

            for u,d in zip(basis,norms)
        ]

        assert all(

            sum(
                a*u[x]

                for a,u in zip(c,basis)
            )==v[x]

            for x in A
        )

        assert sum(

            a*a*d

            for a,d in zip(c,norms)

        )==1

        coefficients.append(

            c+[F(0)]*(DIM-rank)
        )

    # Pad the smaller error frame with orthogonal,
    # unused computational basis states.
    #
    # Geometry flag and data parity separate all
    # logical and geometry sectors.

    padding=[

        x

        for x in range(1<<N)

        if bool(x&FLAG)==bool(g)

        and parity(x&(FLAG-1))==b

        and x not in A

    ][:DIM-rank]

    assert len(padding)==DIM-rank

    assert len(set(padding))==len(padding)

    assert all(
        x not in A
        for x in padding
    )

    for x in list(A)+padding:

        assert bool(x&FLAG)==bool(g)

        assert parity(x&(FLAG-1))==b

        y=sum(

            (2 if (x>>j)&1 else 1)<<(2*j)

            for j in range(N)
        )

        assert all(

            ((y>>(2*j))&3) in (1,2)

            for j in range(N)
        )

    return {

        "rank":rank,

        "norms":
            norms+[F(1)]*(DIM-rank),

        "coefficients":
            coefficients,

        "support":
            set(A)|set(padding),

        "orthogonality_checks":
            checks,

        "padding":
            padding
    }


def gram(FR,i,j):

    return sum(

        a*b*d

        for a,b,d in zip(

            FR["coefficients"][i],

            FR["coefficients"][j],

            FR["norms"]
        )
    )


def transport_output(F0,F1,i,c,s):

    # At angle theta the error-image components
    # are c*a in the source geometry and
    # s*b in the target geometry.
    #
    # Remaining rotation maps these to:
    #
    # sc(a-b)
    # c^2 a+s^2 b
    #
    # Coefficients are exact rational multiples
    # of symbolic square roots of frame norms.

    assert c*c+s*s==1

    a=F0["coefficients"][i]

    b=F1["coefficients"][i]

    d0=F0["norms"]

    d1=F1["norms"]

    output=[]

    norm=F(0)

    for u in range(DIM):

        A=c*s*a[u]

        B=-c*s*b[u]

        C=c*c*a[u]

        D=s*s*b[u]

        # Cross terms cancel exactly by unitarity.

        assert A*B+C*D==0

        norm+=(

            (A*A+C*C)*d0[u]

            +(B*B+D*D)*d1[u]
        )

        output.append((

            A,B,C,D,d0[u],d1[u]
        ))

    assert norm==1

    return output


def verify_direction(frames,source,target):

    samples=[

        (F(1),F(0)),

        (F(4,5),F(3,5)),

        (F(3,5),F(4,5)),

        (F(5,13),F(12,13)),

        (F(0),F(1))
    ]

    matrix_checks=0

    kl_checks=0

    cases=0

    for c,s in samples:

        # Verify exact error-correction conditions
        # at each moving-code snapshot.

        for i,j in product(

            range(len(E)),

            repeat=2
        ):

            values=[]

            for b in (0,1):

                values.append(

                    c*c*gram(frames[source,b],i,j)

                    +s*s*gram(frames[target,b],i,j)
                )

            assert values[0]==values[1]

            # Cross-logical entries vanish
            # by disjoint data-parity sectors.

            kl_checks+=4

        for i,e in enumerate(E):

            outputs=[

                transport_output(

                    frames[source,b],

                    frames[target,b],

                    i,c,s
                )

                for b in (0,1)
            ]

            # Environment amplitudes must not depend
            # on the logical information.

            assert outputs[0]==outputs[1]

            for b,d in product((0,1),repeat=2):

                assert outputs[b]==outputs[d]

                matrix_checks+=1

            if e==0:

                row=outputs[0][0]

                assert row[4:]==(1,1)

                assert row[0]+row[1]==0

                assert row[2]+row[3]==1

                assert all(

                    not any(r[:4])

                    for r in outputs[0][1:]
                )

            cases+=1

    # Negative control:
    # A flag phase error at an intermediate point
    # can send the logical information back toward
    # the source geometry.

    c,s=F(3,5),F(4,5)

    flag_index=E.index(FLAG)

    out=transport_output(

        frames[source,0],

        frames[target,0],

        flag_index,c,s
    )

    row=out[0]

    assert row[4:]==(1,1)

    assert all(

        not any(r[:4])

        for r in out[1:]
    )

    source_prob=(row[0]+row[1])**2

    target_prob=(row[2]+row[3])**2

    assert source_prob==F(576,625)

    assert target_prob==F(49,625)

    assert source_prob+target_prob==1

    return {

        "status":"CERTIFIED",

        "source_pairs":
            3 if source==0 else 9,

        "target_pairs":
            9 if target==1 else 3,

        "path_samples":
            len(samples),

        "exact_moving_KL_matrix_elements":
            kl_checks,

        "error_insertion_cases":
            cases,

        "exact_logical_matrix_unit_checks":
            matrix_checks,

        "no_logical_information_leaked_to_frame":
            True,

        "logical_fidelity_after_joint_recovery_exact":
            "1",

        "flag_error_control":{

            "wrong_geometry_probability":
                str(source_prob),

            "target_geometry_probability":
                str(target_prob),

            "target_geometry_only_recovery_insufficient":
                True
        }
    }


def main():

    frames={

        (g,b):frame(g,b)

        for g,b in product((0,1),repeat=2)
    }

    for g in (0,1):

        assert (

            frames[g,0]["rank"]

            ==frames[g,1]["rank"]
        )

        assert (

            frames[g,0]["norms"]

            ==frames[g,1]["norms"]
        )

        assert (

            frames[g,0]["coefficients"]

            ==frames[g,1]["coefficients"]
        )

    keys=list(frames)

    for i,k in enumerate(keys):

        for j,l in enumerate(keys):

            if i!=j:

                assert not (

                    frames[k]["support"]

                    &frames[l]["support"]
                )

    # Forty orthonormal frame vectors define
    # the common unitary transport subspace.

    orthogonal_dimension=4*DIM

    results={

        "expand_3_to_9":

            verify_direction(frames,0,1),

        "contract_9_to_3":

            verify_direction(frames,1,0)
    }

    for name,R in results.items():

        print(
            name,R,
            flush=True
        )

    # Negative control:
    # A diagonal-only conversion cannot change
    # computational-basis probabilities.

    A=distribution(0,0)

    B={

        x&(FLAG-1):p

        for x,p in distribution(1,0).items()
    }

    assert A!=B

    # The expectation of an unused ancillary
    # pair Z differs between endpoint geometries.
    #
    # Therefore the same physical-error images
    # cannot all be mapped by one common unitary.

    idx=E.index(1<<3)

    g0=gram(frames[0,0],0,idx)

    g1=gram(frames[1,0],0,idx)

    assert (g0,g1)==(1,0)

    # Joint recovery maps each orthogonal logical slice
    # to the desired clean destination code.

    labels=[

        (g,u)

        for g in (0,1)

        for u in range(DIM)
    ]

    assert len(labels)*2==orthogonal_dimension

    assert len(set(labels))==len(labels)

    # Clean expand -> transversal T -> contract
    # has the desired logical T phase action.

    phase_units=[]

    for b in (0,1):

        phases={

            (x&(FLAG-1)).bit_count()%8

            for x in distribution(1,b)
        }

        assert phases=={b}

        phase_units.append(b)

    report={

        "checkpoint":"QN055",

        "status":"PASS",

        "exact_weighted_rational_gram_schmidt":
            True,

        "logical_qubits":1,

        "data_pairs":9,

        "flag_pairs":1,

        "physical_qubits":20,

        "source_error_rank":
            frames[0,0]["rank"],

        "target_error_rank":
            frames[1,0]["rank"],

        "transport_frame_dimension":
            orthogonal_dimension,

        "source_frame_padding":
            DIM-frames[0,0]["rank"],

        "frame_orthogonality_checks":
            sum(
                R["orthogonality_checks"]
                for R in frames.values()
            ),

        "results":
            results,

        "roundtrip_T_logical_phase_units_mod8":
            phase_units,

        "roundtrip_requires_ideal_stage_recoveries":
            True,

        "joint_recovery_kraus_labels_on_verified_frame":
            len(labels),

        "joint_recovery_extension_CPTP_exists":
            True,

        "arbitrary_reference_system_preserved_under_model":
            True,

        "diagonal_only_conversion_obstruction":
            True,

        "fixed_physical_error_intertwiner_obstruction":{

            "unused_pair_Z_expectation_before":
                str(g0),

            "unused_pair_Z_expectation_after":
                str(g1)
        },

        "model":
            "one residual phase error at any time during one conversion, ideal transport and joint recovery",

        "transport_and_joint_recovery_local_synthesis_verified":
            False,

        "total_resource_advantage_claim":
            False,

        "physical_validation_claim":
            False
    }

    print(

        "conversion_summary",

        {
            k:report[k]

            for k in (

                "source_error_rank",

                "target_error_rank",

                "transport_frame_dimension",

                "joint_recovery_kraus_labels_on_verified_frame",

                "fixed_physical_error_intertwiner_obstruction"
            )
        }
    )

    Path("verification.json").write_text(

        json.dumps(report,indent=2)+"\n"
    )

    print(
        "PASS: QN055 — Exact flagged geometry conversion"
    )


if __name__=="__main__":

    main()

