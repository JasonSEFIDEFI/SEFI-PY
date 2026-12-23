"""QN050: hybrid geometric protection and residual phase-error recovery."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

ONE = F(1)
ZERO = F(0)


def xor_prob(a, b):
    return a+b-2*a*b


def parity_prob(q, n):
    return (1-(1-2*q)**n)/2


def distortion(p, alpha, r):
    # Pair marginals p; joint phase-flip probability p*alpha.
    # Common pair flips are scalar on the protected code.
    assert 0 <= p <= F(1,2)
    assert 0 <= alpha <= 1
    assert 0 <= r <= F(1,2)

    return xor_prob(2*p*(1-alpha), r)


def distribution(q, c):
    # Independent pair residuals followed by a shared triple flip.
    assert 0 <= q <= F(1,2)
    assert 0 <= c <= F(1,2)

    base = [
        q**e.bit_count()*(1-q)**(3-e.bit_count())
        for e in range(8)
    ]

    D = [
        (1-c)*base[e]+c*base[e^7]
        for e in range(8)
    ]

    assert sum(D)==1
    assert min(D)>=0

    return D


def physical_distribution(p, alpha, r, c):
    # Independent enumeration of six physical phase-error bits.

    pair = [
        (0,1-2*p+p*alpha),
        (1,p*(1-alpha)),
        (2,p*(1-alpha)),
        (3,p*alpha)
    ]

    D = [ZERO]*8

    for a,b,d in product(pair, repeat=3):

        E = a[0] | (b[0]<<2) | (d[0]<<4)
        weight = a[1]*b[1]*d[1]

        for local in range(8):

            h=local.bit_count()
            w=weight*r**h*(1-r)**(3-h)

            for shared in (0,1):

                physical=E

                for j in range(3):
                    if ((local>>j)&1)^shared:
                        physical ^= 1<<(2*j)

                logical=sum(
                    (
                        ((physical>>(2*j))&3)
                        .bit_count()%2
                    )<<j
                    for j in range(3)
                )

                D[logical]+=w*(c if shared else 1-c)

    assert sum(D)==1
    return D


def convolution(A,B):

    return [
        sum(A[e]*B[e^x] for e in range(8))
        for x in range(8)
    ]


def syndrome(e):

    return (
        ((e&1)^((e>>1)&1)) |
        ((((e>>1)&1)^((e>>2)&1))<<1)
    )


def decoder(D):
    # Optimal syndrome-conditioned Pauli correction.

    strategy={}

    for s in range(4):

        pair=[
            e for e in range(8)
            if syndrome(e)==s
        ]

        assert len(pair)==2
        assert pair[0]^pair[1]==7

        strategy[s]=max(pair,key=lambda e:D[e])

    q=sum(
        D[e] for e in range(8)
        if e!=strategy[syndrome(e)]
    )

    assert q == sum(
        min(D[e],D[e^7])
        for e in range(4)
    )

    return q,strategy


def majority(D):

    return sum(
        D[e] for e in range(8)
        if e.bit_count()>=2
    )


def operator_crosscheck(D, strategy):
    # Verify all four logical matrix units.
    # In the rotated logical basis, V|b> = |bbb>.

    q,_=decoder(D)

    for b,d in product((0,1),repeat=2):

        output={}

        for e,w in enumerate(D):

            x=(7*b)^e
            y=(7*d)^e

            assert syndrome(x)==syndrome(y)
            assert syndrome(x)==syndrome(e)

            correction=strategy[syndrome(x)]

            x^=correction
            y^=correction

            assert x in (0,7)
            assert y in (0,7)

            key=(x//7,y//7)

            output[key]=output.get(key,ZERO)+w

        expected={
            (b,d):1-q,
            (1-b,1-d):q
        }

        assert output==expected

    return 4


def optimal_partitions(block, horizon):
    # Exact dynamic programming over all integer recovery schedules.

    dp={(0,0):(ONE,())}

    for n in range(1,horizon+1):

        for k in range(1,n+1):

            options=[]

            for length in range(1,n+1):

                prev=dp.get((n-length,k-1))

                if prev is not None:

                    options.append((
                        prev[0]*(1-2*block[length]),
                        prev[1]+(length,)
                    ))

            dp[n,k]=max(
                options,
                key=lambda v:v[0]
            )

    # Independent exhaustive composition crosscheck.

    n=min(horizon,8)
    brute={}

    for cuts in range(1<<(n-1)):

        lengths=[]
        last=0

        for j in range(1,n):

            if (cuts>>(j-1))&1:

                lengths.append(j-last)
                last=j

        lengths.append(n-last)

        a=ONE

        for length in lengths:

            a*=1-2*block[length]

        k=len(lengths)

        brute[k]=max(
            brute.get(k,ZERO),a
        )

    assert all(
        dp[n,k][0]==a
        for k,a in brute.items()
    )

    return dp


def memory_cases(
    p,alpha,r,c,eta,horizon,target,weight,
    max_rounds=None
):

    assert 0<=eta<=F(1,2)

    q=distortion(p,alpha,r)
    D=distribution(q,c)

    assert D==physical_distribution(p,alpha,r,c)

    candidates=[]

    def record(
        mode,interval,rounds,err,qubits,
        schedule=None
    ):

        fidelity=1-err
        cost=qubits*horizon+weight*rounds

        candidates.append({
            "mode":mode,
            "interval":interval,
            "rounds":rounds,
            "schedule":schedule,
            "physical_qubits":qubits,
            "error_exact":str(err),
            "fidelity_exact":str(fidelity),
            "fidelity":float(fidelity),
            "cost_exact":str(cost),
            "cost":float(cost),
            "meets_target":fidelity>=target
        })

    # Raw qubit: same selected physical member.
    # No encoded overhead r.

    record(
        "RAW",None,0,
        parity_prob(xor_prob(p,c),horizon),
        1
    )

    record(
        "PAIR",None,0,
        parity_prob(xor_prob(q,c),horizon),
        2
    )

    # Verify repeated noise by independent convolution.

    history=[[ONE]+[ZERO]*7]
    block={}
    checks=0

    for n in range(1,horizon+1):

        history.append(
            convolution(history[-1],D)
        )

        P=distribution(
            parity_prob(q,n),
            parity_prob(c,n)
        )

        assert P==history[n]

        err,strategy=decoder(P)

        checks+=operator_crosscheck(
            P,strategy
        )

        assert err<=majority(P)

        if c==0:

            z=parity_prob(q,n)

            assert err==3*z*z-2*z*z*z

        # Independent logical phase disturbance
        # introduced by the recovery operation.

        block[n]=xor_prob(err,eta)

    dp=optimal_partitions(block,horizon)

    for rounds in range(1,horizon+1):

        if (
            max_rounds is not None and
            rounds>max_rounds
        ):
            continue

        attenuation,schedule=dp[horizon,rounds]

        assert sum(schedule)==horizon
        assert len(schedule)==rounds

        interval=(
            schedule[0]
            if len(set(schedule))==1
            else None
        )

        record(
            "HYBRID",
            interval,
            rounds,
            (1-attenuation)/2,
            6,
            list(schedule)
        )

    # Exact resource selection.

    feasible=[
        R for R in candidates
        if R["meets_target"]
    ]

    if feasible:

        chosen=min(
            feasible,
            key=lambda R:(
                F(R["cost_exact"]),
                -F(R["fidelity_exact"]),
                R["rounds"]
            )
        )

        status="CERTIFIED_LIBRARY_SELECTION"

        assert all(
            F(chosen["cost_exact"])<=F(R["cost_exact"])
            for R in feasible
        )

    else:

        chosen=min(
            candidates,
            key=lambda R:(
                -F(R["fidelity_exact"]),
                F(R["cost_exact"])
            )
        )

        status="FALLBACK_REQUIRED_TARGET_UNMET"

        assert not chosen["meets_target"]

    return {
        "status":status,

        "parameters":{
            k:str(v)
            for k,v in dict(
                p=p,
                alpha=alpha,
                r=r,
                c=c,
                eta=eta,
                horizon=horizon,
                target=target,
                recovery_cost_weight=weight
            ).items()
        },

        "max_recovery_rounds":max_rounds,

        "pair_residual_before_cross_pair_flip":
            str(q),

        "pair_marginal_residual":
            str(xor_prob(q,c)),

        "exact_physical_distribution_crosscheck":True,

        "exact_repeated_distribution_crosschecks":
            horizon,

        "exact_dynamic_programming_partition_optimum":
            True,

        "exhaustive_small_partition_crosscheck":True,

        "logical_operator_basis_checks":checks,

        "selected":chosen,

        "raw":candidates[0],

        "pair":candidates[1],

        "candidates":candidates
    }


def main():

    data={

        "perfect_shared":(
            F(1,10),ONE,ZERO,ZERO,ZERO,
            32,F(99,100),F(4),None
        ),

        "weak_raw":(
            F(1,100000),ZERO,ZERO,ZERO,ZERO,
            32,F(99,100),F(4),None
        ),

        "small_residual":(
            F(1,10),F(999,1000),ZERO,ZERO,ZERO,
            32,F(99,100),F(4),None
        ),

        "hybrid_needed":(
            F(1,10),F(19,20),ZERO,ZERO,ZERO,
            32,F(99,100),F(4),None
        ),

        "recovery_noise":(
            F(1,10),F(97,100),ZERO,ZERO,F(1,10000),
            32,F(99,100),F(4),None
        ),

        "high_recovery_cost":(
            F(1,10),F(97,100),ZERO,ZERO,F(1,10000),
            32,F(99,100),F(40),None
        ),

        "correlated_floor":(
            F(1,10),ONE,ZERO,F(1,50),ZERO,
            32,F(99,100),F(4),None
        ),

        "round_budget":(
            F(1,10),F(19,20),ZERO,ZERO,ZERO,
            32,F(99,100),F(4),2
        )
    }

    results={}

    for name,args in data.items():

        R=memory_cases(*args)

        results[name]=R
        S=R["selected"]

        print(
            name,
            {
                "status":R["status"],
                "mode":S["mode"],
                "interval":S["interval"],
                "rounds":S["rounds"],
                "schedule":S["schedule"],
                "fidelity":S["fidelity"],
                "cost":S["cost"],
                "raw_fidelity":R["raw"]["fidelity"],
                "pair_fidelity":R["pair"]["fidelity"]
            },
            flush=True
        )

    assert (
        results["perfect_shared"]["selected"]["mode"]
        =="PAIR"
    )

    assert (
        results["weak_raw"]["selected"]["mode"]
        =="RAW"
    )

    assert (
        results["small_residual"]["selected"]["mode"]
        =="PAIR"
    )

    assert (
        results["hybrid_needed"]["selected"]["mode"]
        =="HYBRID"
    )

    assert (
        results["hybrid_needed"]["selected"]["meets_target"]
    )

    assert (
        results["correlated_floor"]["status"]
        =="FALLBACK_REQUIRED_TARGET_UNMET"
    )

    assert (
        results["round_budget"]["status"]
        =="FALLBACK_REQUIRED_TARGET_UNMET"
    )

    # Equal marginal error probabilities.
    # Different joint error geometry.

    q=F(1,50)

    independent=distribution(q,ZERO)
    correlated=distribution(ZERO,q)

    for j in range(3):

        assert sum(
            independent[e]
            for e in range(8)
            if (e>>j)&1
        )==q

        assert sum(
            correlated[e]
            for e in range(8)
            if (e>>j)&1
        )==q

    qi,Si=decoder(independent)
    qc,Sc=decoder(correlated)

    assert qi==3*q*q-2*q*q*q
    assert qc==q

    assert syndrome(0)==syndrome(7)

    operator_crosscheck(independent,Si)
    operator_crosscheck(correlated,Sc)

    witness={
        "marginal_error":str(q),

        "independent_logical_error":str(qi),

        "correlated_logical_error":str(qc),

        "suppression_factor_independent":
            str(q/qi),

        "triple_flip_undetectable":True,

        "equal_marginals_different_recoverability":
            True
    }

    print("equal_marginal_control",witness)

    report={
        "checkpoint":"QN050",

        "status":"PASS",

        "exact_rational_arithmetic":True,

        "results":results,

        "equal_marginal_control":witness,

        "memory_only":True,

        "ideal_syndrome_extraction_assumed":True,

        "recovery_noise_modeled_as_logical_phase_flip":
            True,

        "cost_model_not_hardware_timing":True,

        "all_integer_memory_partitions_optimized_under_model":
            True,

        "unrestricted_quantum_recovery_optimum_claim":
            False,

        "protected_non_clifford_fault_tolerance_claim":
            False,

        "physical_validation_claim":False
    }

    Path("verification.json").write_text(
        json.dumps(report,indent=2)+"\n"
    )

    print(
        "PASS: QN050 — Hybrid geometric residual-error recovery"
    )


if __name__=="__main__":
    main()

