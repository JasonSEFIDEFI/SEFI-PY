"""QN057: exact adaptive parity polling with cumulative storage noise."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json

ZERO=F(0)
ONE=F(1)
FANIN=12  # QN056 subset-fanin logical parity meter


def xor_prob(a,b):
    return a+b-2*a*b


def parity_prob(q,k):
    return (1-(1-2*q)**k)/2


def residual_memory(m,q):
    # The ideal support decoder from QN054.
    n=m+1
    R=ZERO
    for w in range(n+1):
        a=F(m-1+(-1)**w*(n-2*w),2*m)
        fail=a*a if w%2 else 1-a*a
        R+=comb(n,w)*q**w*(1-q)**(n-w)*fail
    return R


def stop_rule(records,h):
    # First outcome to obtain h votes; worst case 2h-1 polls.
    counts=[0,0]
    for k,bit in enumerate(records,1):
        counts[bit]+=1
        if counts[bit]==h:
            return k,bit
    raise ValueError("insufficient records")


def stop_distribution(q,c,h):
    # q = independent per-record flip rate.
    # c = probability of common inversion of all records.
    # Correct logical parity may be taken as zero by symmetry.
    assert 0<=q<=F(1,2) and 0<=c<=F(1,2)
    D={}
    for k in range(h,2*h):
        correct=comb(k-1,h-1)*(1-q)**h*q**(k-h)
        wrong=comb(k-1,h-1)*q**h*(1-q)**(k-h)
        D[k,0]=(1-c)*correct+c*wrong
        D[k,1]=(1-c)*wrong+c*correct
    assert sum(D.values())==1
    return D


def exhaustive(q,c,h):
    # Independent enumeration of all records, including unused suffixes.
    n=2*h-1
    D={(k,r):ZERO for k in range(h,n+1) for r in (0,1)}
    cases=0
    for r in (0,1):
        for bits in product((0,1),repeat=n):
            k,out=stop_rule(bits,h)
            assert out==int(sum(bits)>=h)
            wrong=out^r
            w=sum(b^r for b in bits)
            p=(1-c)*q**w*(1-q)**(n-w)+c*q**(n-w)*(1-q)**w
            D[k,wrong]+=p/2
            # If at most h-1 record disturbances occur, no wrong decision.
            if w<=h-1:
                assert out==r
            # Before stopping, both logical parity hypotheses remain
            # admissible under the h-1 adversarial-error allowance.
            for j in range(k):
                prefix=bits[:j]
                ones=sum(prefix)
                zeros=j-ones
                assert ones<=h-1 and zeros<=h-1
            cases+=1
    assert sum(D.values())==1
    assert D==stop_distribution(q,c,h)
    return cases


def z_failure(q_base,q_idle,k,readout):
    # Initial independent pair noise plus one idle exposure per poll.
    accumulated=xor_prob(q_base,parity_prob(q_idle,k))
    pd=residual_memory(2,accumulated)
    pa=residual_memory(8,accumulated)
    return xor_prob(xor_prob(pd,pa),readout)


def evaluate(q,c,q_base,q_idle,readout,h,adaptive=True):
    D=stop_distribution(q,c,h)
    n=2*h-1
    wrong=sum(v for (k,r),v in D.items() if r)
    expected_polls=ZERO
    fidelity=ZERO
    for (k,r),v in D.items():
        duration=k if adaptive else n
        expected_polls+=v*duration
        # A wrong logical parity triggers a relative +/-S:
        # its entanglement fidelity is 1/2, with or without Z.
        # A correct parity leaves only the logical Z failure.
        f=F(1,2) if r else 1-z_failure(
            q_base,q_idle,duration,readout)
        fidelity+=v*f
    majority=sum(comb(n,j)*q**j*(1-q)**(n-j)
                 for j in range(h,n+1))
    assert wrong==xor_prob(majority,c)
    assert h<=expected_polls<=n
    return {
        "h":h,"adversarial_record_errors_correctable":h-1,
        "adaptive":adaptive,"maximum_polls":n,
        "mean_polls_exact":str(expected_polls),
        "mean_polls":float(expected_polls),
        "mean_parity_CZ_exact":str(FANIN*expected_polls),
        "mean_parity_CZ":float(FANIN*expected_polls),
        "maximum_parity_CZ":FANIN*n,
        "parity_error_exact":str(wrong),
        "parity_error":float(wrong),
        "fidelity_exact":str(fidelity),
        "entanglement_fidelity":float(fidelity),
        "sequential_meter_peak_physical_qubits":26,
        "modeled_poll_qubit_slots_exact":str(26*expected_polls)
    }


def select(q,c,q_base,q_idle,readout,target,max_h):
    candidates=[]
    for h in range(1,max_h+1):
        for adaptive in (False,True):
            candidates.append(
                evaluate(q,c,q_base,q_idle,readout,h,adaptive))
    feasible=[R for R in candidates if F(R["fidelity_exact"])>=target]
    if not feasible:
        chosen=max(candidates,key=lambda R:F(R["fidelity_exact"]))
        return {
            "status":"FALLBACK_REQUIRED_TARGET_UNMET",
            "target":str(target),"best_in_library":chosen,
            "candidates":candidates
        }
    chosen=min(feasible,key=lambda R:(
        F(R["mean_parity_CZ_exact"]),-F(R["fidelity_exact"])))
    assert all(F(chosen["mean_parity_CZ_exact"])<=F(R["mean_parity_CZ_exact"])
               for R in feasible)
    return {
        "status":"CERTIFIED_FINITE_LIBRARY_MINIMUM",
        "target":str(target),"selected":chosen,
        "candidates":candidates
    }


def main():
    checks=0
    for h in range(1,6):
        for q,c in ((F(1,100),ZERO),(F(1,10),F(1,50))):
            checks+=exhaustive(q,c,h)
    # Explicit h=2 result: E[polls] = 2 + 2q(1-q).
    q=F(1,100)
    D=stop_distribution(q,ZERO,2)
    mean=sum(k*v for (k,r),v in D.items())
    assert mean==2+2*q*(1-q)
    assert mean==F(10099,5000)

    scenarios={
        "weak_idle":(F(1,100),ZERO,F(1,1000),F(1,10000),ZERO),
        "moderate_idle":(F(1,20),ZERO,F(1,1000),F(1,1000),ZERO),
        "costly_idle":(F(1,20),ZERO,F(1,1000),F(1,100),ZERO),
        "common_meter_flip":(F(1,100),F(1,100),F(1,1000),F(1,10000),ZERO),
        "readout_floor":(F(1,100),ZERO,F(1,1000),F(1,10000),F(1,100))
    }
    results={}
    for name,args in scenarios.items():
        rows=[]
        for h in range(1,6):
            fixed=evaluate(*args,h,False)
            adaptive=evaluate(*args,h,True)
            assert fixed["parity_error_exact"]==adaptive["parity_error_exact"]
            assert F(adaptive["mean_polls_exact"])<=F(fixed["mean_polls_exact"])
            assert F(adaptive["fidelity_exact"])>=F(fixed["fidelity_exact"])
            rows.append({"fixed":fixed,"adaptive":adaptive})
            print(name,"h",h,{
                "max_polls":adaptive["maximum_polls"],
                "mean_adaptive_polls":adaptive["mean_polls"],
                "mean_adaptive_CZ":adaptive["mean_parity_CZ"],
                "parity_error":adaptive["parity_error"],
                "fixed_fidelity":fixed["entanglement_fidelity"],
                "adaptive_fidelity":adaptive["entanglement_fidelity"]
            })
        results[name]=rows

    # Common correlated meter flip remains even for arbitrarily large h.
    for R in results["common_meter_flip"]:
        assert F(R["adaptive"]["parity_error_exact"])>=F(1,100)

    # Library decisions: minimum expected parity CZ among tested schemes.
    selections={}
    targets={
        "weak_idle":F(999,1000),
        "moderate_idle":F(99,100),
        "costly_idle":F(99,100),
        "common_meter_flip":F(999,1000),
        "readout_floor":F(999,1000)
    }
    for name,args in scenarios.items():
        S=select(*args,targets[name],max_h=5)
        selections[name]=S
        R=S.get("selected",S.get("best_in_library"))
        print("selection",name,S["status"],{
            "h":R["h"],"adaptive":R["adaptive"],
            "mean_CZ":R["mean_parity_CZ"],
            "fidelity":R["entanglement_fidelity"]
        })

    assert selections["weak_idle"]["status"]=="CERTIFIED_FINITE_LIBRARY_MINIMUM"
    assert selections["weak_idle"]["selected"]["h"]==2
    assert selections["weak_idle"]["selected"]["adaptive"]
    assert selections["common_meter_flip"]["status"]=="FALLBACK_REQUIRED_TARGET_UNMET"
    assert selections["readout_floor"]["status"]=="FALLBACK_REQUIRED_TARGET_UNMET"

    report={
        "checkpoint":"QN057","status":"PASS",
        "exact_rational_arithmetic":True,
        "exhaustive_record_tree_checks":checks,
        "adaptive_decision_equivalent_to_fixed_majority":True,
        "minimum_stopping_time_to_correct_h_minus_1_record_errors":True,
        "minimum_stopping_time_scope":"deterministic decisions using only the binary record prefix, fixed h-1 adversarial error allowance",
        "h2_mean_polls_q_1_100_exact":str(mean),
        "h2_mean_CZ_q_1_100_exact":str(FANIN*mean),
        "scenario_parameters":{name:dict(zip(
            ("independent_meter_flip","common_meter_flip","initial_pair_error",
             "pair_error_per_poll","extra_logical_readout_flip"),
            map(str,args))) for name,args in scenarios.items()},
        "results":results,"resource_selections":selections,
        "model":"independent residual storage noise accumulated per poll, independent record flips plus optional common inversion, specified ideal block recovery",
        "cost_objective":"expected parity meter CZ count only",
        "preparation_recovery_and_control_time_costs_not_synthesized":True,
        "unrestricted_policy_optimality_claim":False,
        "full_circuit_fault_tolerance_claim":False,
        "physical_validation_claim":False
    }
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN057 — Adaptive parity polling and resource selection")

if __name__=="__main__":
    main()
