"""QN051: exact error-transparent hybrid logical Hamiltonians."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

HALF=F(1,2)
QUARTER=F(1,4)

# Rotated outer basis:
# logical |+> = 000
# logical |-> = 111
#
# A residual phase error flips one bit in this basis.
#
# Operator term convention:
# (x,z,c) means c X^x Z^z.

I=[(0,0,F(1))]

M=[
    (0,1,HALF),
    (0,2,HALF),
    (0,4,HALF),
    (0,7,-HALF)
]

B=[(7,0,F(1))]

NAIVE=[(0,1,F(1))]

CZ_GEN=[
    (0,0,QUARTER),
    (7,0,-QUARTER),
    (56,0,-QUARTER),
    (63,0,QUARTER)
]

ZZ=[(63,0,F(1))]

T_GEN=[
    (0,0,HALF),
    (7,0,-HALF)
]

ERRORS=(0,1,2,4)


def action(H,x):

    out={}

    for flip,phase,c in H:

        y=x^flip

        out[y]=(
            out.get(y,F(0))
            +c*(-1)**((x&phase).bit_count())
        )

    return {
        y:v for y,v in out.items() if v
    }


def compose_on_basis(A,B,x):

    out={}

    for y,v in action(B,x).items():

        for z,w in action(A,y).items():

            out[z]=out.get(z,F(0))+v*w

    return {
        y:v for y,v in out.items() if v
    }


def embed_logical(b,n):

    return sum(
        7<<(3*j)
        for j in range(n)
        if (b>>j)&1
    )


def sector_errors(n):

    for flags in product(ERRORS,repeat=n):

        yield sum(
            e<<(3*j)
            for j,e in enumerate(flags)
        )


def target_action(name,b):

    if name=="X":

        return {
            b:F((-1)**(b&1))
        }

    if name=="Z":

        return {
            b^1:F(1)
        }

    if name=="T_PROJECTOR":

        return {
            b:HALF,
            b^1:-HALF
        }

    if name=="ZZ":

        return {
            b^3:F(1)
        }

    if name=="CZ_PROJECTOR":

        return {
            b:QUARTER,
            b^1:-QUARTER,
            b^2:-QUARTER,
            b^3:QUARTER
        }

    raise ValueError(name)


def intertwining(H,name,n):

    checks=0

    for e in sector_errors(n):

        for b in range(1<<n):

            x=embed_logical(b,n)^e

            expected={
                embed_logical(k,n)^e:c
                for k,c in target_action(name,b).items()
            }

            assert action(H,x)==expected

            checks+=1

    assert checks==1<<(3*n)

    return checks


def physical_index(y,n):

    return sum(
        (2 if (y>>j)&1 else 1)<<(2*j)
        for j in range(n)
    )


def pair_embedding(x,n):

    # Shared normalization 2^(-n/2) omitted on both sides.

    return {
        physical_index(y,n):
            F((-1)**((x&y).bit_count()))
        for y in range(1<<n)
    }


def physical_action(H,state,n):

    # Rotated outer Z = physical pair exchange.
    # J = (XX+YY)/2.
    #
    # Rotated outer X = Z on selected member of the pair.

    out={}

    for x,a in state.items():

        for flips,exchanges,c in H:

            y=x
            scale=a*c

            for j in range(n):

                if (exchanges>>j)&1:

                    pair=(y>>(2*j))&3

                    if pair not in (1,2):

                        scale=F(0)
                        break

                    y^=3<<(2*j)

                if (flips>>j)&1:

                    scale*=(-1)**((y>>(2*j+1))&1)

            out[y]=out.get(y,F(0))+scale

    return {
        y:v for y,v in out.items() if v
    }


def physical_crosscheck(H,n):

    for x in range(1<<n):

        actual=physical_action(
            H,pair_embedding(x,n),n
        )

        expected={}

        for y,c in action(H,x).items():

            for v,w in pair_embedding(y,n).items():

                expected[v]=(
                    expected.get(v,F(0))+c*w
                )

        expected={
            y:v for y,v in expected.items() if v
        }

        assert actual==expected

        for y in actual:

            assert all(
                ((y>>(2*j))&3) in (1,2)
                for j in range(n)
            )

    return 1<<n


def locality(H):

    return max(
        (x|z).bit_count()
        for x,z,c in H
        if c
    )


def diagonal_fourier(H,n):

    # The diagonal of a k-local operator
    # has Walsh degree at most k.

    diag=[
        action(H,x).get(x,F(0))
        for x in range(1<<n)
    ]

    return {
        mask:sum(
            diag[x]*(-1)**((x&mask).bit_count())
            for x in range(1<<n)
        )/(1<<n)
        for mask in range(1<<n)
    }


def cadd(a,b):

    return a[0]+b[0],a[1]+b[1]


def rotate(H,state,c,s):

    # Exact Gaussian-rational amplitudes.
    # U = c I - i s H for H squared = I.

    assert c*c+s*s==1

    out={}

    for x,(a,b) in state.items():

        out[x]=cadd(
            out.get(x,(F(0),F(0))),
            (c*a,c*b)
        )

        for y,w in action(H,x).items():

            out[y]=cadd(
                out.get(y,(F(0),F(0))),
                (s*w*b,-s*w*a)
            )

    return {
        x:v for x,v in out.items()
        if v!=(0,0)
    }


def flip_error(state,e):

    return {
        x^e:v for x,v in state.items()
    }


def interrupted(H,n):

    # Insert a correctable error between two exact rotations.

    checks=0

    for b in range(1<<n):

        state={
            embed_logical(b,n):(F(1),F(0))
        }

        first=rotate(
            H,state,F(3,5),F(4,5)
        )

        ideal=rotate(
            H,first,F(5,13),F(12,13)
        )

        for e in sector_errors(n):

            actual=rotate(
                H,
                flip_error(first,e),
                F(5,13),
                F(12,13)
            )

            assert actual==flip_error(ideal,e)

            checks+=1

    return checks


def main():

    # Verify physical exchange on every pair basis state.

    for x in range(4):

        xx=F(1)
        yy=F(-(-1)**x.bit_count())

        coefficient=(xx+yy)/2

        assert coefficient==int(x in (1,2))

    results={}

    cases=[
        ("transparent_X",M,"X",1),
        ("transparent_Z",B,"Z",1),
        ("transparent_T_generator",T_GEN,"T_PROJECTOR",1),
        ("transparent_ZZ",ZZ,"ZZ",2),
        ("transparent_CZ_generator",CZ_GEN,"CZ_PROJECTOR",2)
    ]

    for name,H,logical,n in cases:

        checks=intertwining(H,logical,n)

        physical=physical_crosscheck(H,3*n)

        projector=name.endswith("generator")

        for x in range(1<<(3*n)):

            assert compose_on_basis(H,H,x)==(
                action(H,x)
                if projector
                else {x:F(1)}
            )

        R={
            "status":"CERTIFIED",
            "logical_qubits":n,
            "physical_qubits":6*n,
            "exact_sector_intertwining_checks":checks,
            "exact_physical_embedding_checks":physical,
            "outer_pair_locality":locality(H),
            "projector_generator":projector,
            "continuous_path_intertwining":True,
            "zero_pair_code_leakage":True
        }

        if not projector:

            R["exact_interrupted_rotation_checks"]=(
                interrupted(H,n)
            )

        else:

            R["exact_projector_identity"]=True

        results[name]=R

        print(name,R)

    # Exact locality obstruction for transparent X.

    walsh=diagonal_fourier(M,3)

    assert walsh[7]==-HALF

    # Direct logical Z and T must connect 000 and 111.

    assert action(B,0)[7]==1

    assert action(T_GEN,0)[7]==-HALF

    # Direct logical ZZ and CZ connect all six outer bits.

    assert action(ZZ,0)[63]==1

    assert action(CZ_GEN,0)[63]==QUARTER

    # The inexpensive X generator is correct on clean code,
    # but incorrect in one otherwise correctable error sector.

    for b in (0,1):

        x=embed_logical(b,1)

        assert action(NAIVE,x)==action(M,x)

        assert action(NAIVE,x^1)!=action(M,x^1)

    # Logical computational |0> is an equal superposition
    # of rotated-basis |+> and |->.
    # Shared 1/sqrt(2) normalization omitted.

    state={
        0:(F(1),F(0)),
        7:(F(1),F(0))
    }

    c,s=F(3,5),F(4,5)

    reference=rotate(NAIVE,state,c,s)

    actual=flip_error(
        rotate(
            NAIVE,
            flip_error(state,1),
            c,s
        ),
        1
    )

    # Exact overlap after correcting the residual error.

    re=im=F(0)

    for x,(a,b) in reference.items():

        d,e=actual.get(x,(F(0),F(0)))

        re+=a*d+b*e

        im+=a*e-b*d

    fidelity=(re*re+im*im)/4

    assert fidelity==F(49,625)

    corrected=flip_error(
        rotate(
            M,
            flip_error(state,1),
            c,s
        ),
        1
    )

    assert corrected==reference

    # For a projector P:
    # exp(i theta P) = I + (exp(i theta)-1) P.
    #
    # T: theta = pi/4.
    # CZ: theta = pi.
    #
    # Complete generator intertwining certifies
    # their continuous logical paths.

    report={
        "checkpoint":"QN051",

        "status":"PASS",

        "exact_rational_arithmetic":True,

        "results":results,

        "locality_obstructions":{

            "transparent_X_minimum_outer_pair_locality":3,

            "X_degree_three_Walsh_coefficient":
                str(walsh[7]),

            "direct_Z_minimum_outer_pair_locality":3,

            "direct_T_projector_minimum_outer_pair_locality":3,

            "direct_ZZ_minimum_outer_pair_locality":6,

            "direct_CZ_projector_minimum_outer_pair_locality":6,

            "CZ_six_bit_transition_amplitude":
                str(QUARTER)
        },

        "naive_X_control":{

            "clean_code_correct":True,

            "correctable_error_sector_transparency":False,

            "corrected_state_fidelity_exact":
                str(fidelity),

            "transparent_X_corrected_fidelity_exact":"1"
        },

        "T_and_CZ_endpoint_by_projector_identity":True,

        "error_model":
            "at most one residual Z error per outer block between recoveries",

        "direct_generator_locality_only":True,

        "physical_control_synthesis_claim":False,

        "physical_validation_claim":False,

        "unrestricted_fault_tolerance_claim":False
    }

    print(
        "locality_obstructions",
        report["locality_obstructions"]
    )

    print(
        "naive_X_control",
        report["naive_X_control"]
    )

    Path("verification.json").write_text(
        json.dumps(report,indent=2)+"\n"
    )

    print(
        "PASS: QN051 — Exact error-transparent hybrid logical gates"
    )


if __name__=="__main__":

    main()

