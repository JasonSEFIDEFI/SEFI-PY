"""QN058: destructive X readout versus coherent syndrome measurement."""
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt
from pathlib import Path
import json

Z=(F(0),F(0))
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def scale(x,k): return (x[0]*k,x[1]*k)
def sub(x,y): return add(x,scale(y,-1))
def sign(x,s):
    a,b=x
    if a==0: return (b>0)-(b<0)
    if b==0 or (a>0)==(b>0): return (a>0)-(a<0)
    delta=a*a-s*b*b
    return ((delta>0)-(delta<0))*((a>0)-(a<0))
def absq(x,s): return scale(x,sign(x,s))
def sqrt_bounds(x,bits=100):
    assert x>=0
    k=1<<bits
    a=isqrt((x.numerator*k*k)//x.denominator)
    lo=F(a,k)
    hi=lo if lo*lo==x else F(a+1,k)
    assert lo*lo<=x<=hi*hi
    return lo,hi
def bounds(x,s):
    lo,hi=sqrt_bounds(F(s))
    a,b=x
    return (a+b*lo,a+b*hi) if b>=0 else (a+b*hi,a+b*lo)
def approx(x,s):
    lo,hi=bounds(x,s)
    return float((lo+hi)/2)

def clean_prob(m,w):
    # P(y | logical X sign equal to physical X parity).
    n=m+1
    k=(-1)**w*(n-2*w)
    den=m*(1<<n)
    if m==2: return (F((1+k)**2,den),F(0))
    return (F(m-1+k*k,den),F(2*k,den))

def readout_direct(m,q,dense=False):
    n=m+1
    s=m-1
    P=[clean_prob(m,w) for w in range(n+1)]
    assert all(sign(x,s)>=0 for x in P)
    for b in (0,1):
        p=Z
        for w in range(b,n+1,2): p=add(p,scale(P[w],comb(n,w)))
        assert p==(F(1),F(0))
    M=[]
    flips=[]
    for w in range(n+1):
        same=opp=Z
        for i in range(w+1):
            for j in range(n-w+1):
                k=i+j
                term=scale(P[w-i+j],comb(w,i)*comb(n-w,j)*q**k*(1-q)**(n-k))
                if k%2: opp=add(opp,term)
                else: same=add(same,term)
        M.append((same,opp))
        if sign(sub(same,opp),s)<0: flips.append(w)
    error=Z
    for w,(a,b) in enumerate(M):
        error=add(error,scale(a if sign(sub(a,b),s)<=0 else b,F(comb(n,w),2)))
    parity_error=(1-(1-2*q)**n)/2
    assert sign(sub((parity_error,F(0)),error),s)>=0
    # Independent full bit-string convolution under per-bit BSC noise.
    if dense:
        for b in (0,1):
            V=[P[y.bit_count()] if y.bit_count()%2==b else Z for y in range(1<<n)]
            for i in range(n):
                old=V
                V=[add(scale(old[y],1-q),scale(old[y^(1<<i)],q)) for y in range(1<<n)]
            for y,a in enumerate(V):
                w=y.bit_count()
                assert a==M[w][b^(w%2)]
    return error,parity_error,flips

def parity_optimal_interval(m,qmax):
    # Divide the signed same-vs-opposite likelihood by (1-q)^n.
    # Drop all positive higher-degree terms and bound each negative
    # term at qmax/(1-qmax), certifying the whole interval.
    n=m+1; s=m-1
    ratio=qmax/(1-qmax)
    lower=[]
    for w in range(n+1):
        L=clean_prob(m,w)
        for i in range(w+1):
            for j in range(n-w+1):
                k=i+j
                if k%2:
                    L=sub(L,scale(clean_prob(m,w-i+j),
                        comb(w,i)*comb(n-w,j)*ratio**k))
        lower.append(L)
    return all(sign(a,s)>0 for a in lower)

def support(m):
    n=m+1; full=(1<<n)-1
    return {0:F(m-1,2*m),**{full^(1<<j):F(1,2*m) for j in range(n)}}

def relabel(x,m):
    # CNOT anchor -> each other bit, then each other bit -> anchor.
    for j in range(m):
        if (x>>m)&1: x^=1<<j
    for j in range(m):
        if (x>>j)&1: x^=1<<m
    return x

def relabel_certificate(m):
    n=m+1; full=(1<<n)-1
    A=support(m)
    checks=0
    for x,p in A.items():
        y=relabel(x,m)
        z=relabel(full^x,m)
        assert y>>m==0 and z>>m==1 and y==(z^(1<<m))
        for e in range(1<<n):
            # Relative logical phase of every residual Z mask.
            assert ((x&e).bit_count()^((full^x)&e).bit_count())%2==e.bit_count()%2
            checks+=1
    ys={relabel(x,m) for x in A}
    assert ys=={0,(1<<m)-1}|{1<<j for j in range(m)}
    assert len({relabel(x,m) for x in range(1<<n)})==1<<n
    return checks

def ideal_projection_error(m,q):
    n=m+1
    p=F(0)
    for w in range(n+1):
        a=F(m-1+(-1)**w*(n-2*w),2*m)
        p+=comb(n,w)*q**w*(1-q)**(n-w)*(a*a if w%2 else 1-a*a)
    return p

def optimal_joint(m,q,check=False):
    # D = rho_even - rho_odd on the syndrome support, prior included.
    # D_xy=sqrt(p_x p_y)*t^(n-|x xor y|), t=1-2q.
    n=m+1; t=1-2*q
    a=F(m-1,2*m)*t**n
    b2=F((m-1)*n,4*m*m)*t*t
    d=F(1,2*m)*(t**n+m*t**(n-2))
    lam=F(1,2*m)*(t**n-t**(n-2))
    assert lam<=0 and a*d-b2<=0
    rad=(a-d)**2+4*b2
    L,U=sqrt_bounds(rad)
    # Trace norm = the 2x2 eigenvalue separation + m |lambda|.
    tnlo=L-m*lam
    tnhi=U-m*lam
    low=max(F(0),(1-tnhi)/2)
    high=min(F(1,2),(1-tnlo)/2)
    assert low<=high
    # Independent enumeration of the factored entries of D.
    cnt=0
    if check:
        A=support(m)
        for x,y in product(A,repeat=2):
            v=F(0)
            for e in range(1<<n):
                w=e.bit_count()
                v+=(-1)**(w+((x^y)&e).bit_count())*q**w*(1-q)**(n-w)
            assert v==t**(n-(x^y).bit_count())
            cnt+=1
    # Project onto positive spectral subspace (1D for 0<q<1/2).
    # Its state has positive amplitudes alpha on zero, beta on each
    # of the n other support words. Alpha^2=(1+(a-d)/sqrt(rad))/2.
    return low,high,cnt,rad

def prep_certificate(m):
    # Build |v>=(sqrt(m-1)|0^m>+sum |e_j>+|1^m>)/sqrt(2m).
    # A flag carries the remaining non-vacuum squared amplitude.
    # Rotate flag; m two-qubit Givens rotations distribute amplitudes
    # to one-hot target states, leaving |1_flag,0^m>.
    vacuum=F(m-1,2*m); beta2=F(1,2*m)
    remaining=1-vacuum
    rotations=[]
    for j in range(m):
        transfer=beta2/remaining
        assert 0<transfer<1
        rotations.append(str(transfer))
        remaining-=beta2
    assert remaining==beta2
    # Fanout flag -> m bits, then flip flag iff all m bits are one.
    # Thus the flag is clean on every prepared component.
    branches={(0,0):vacuum,(1,0):remaining}
    branches.update({(0,1<<j):beta2 for j in range(m)})
    prepared={}
    for (flag,x),p in branches.items():
        if flag: x^=(1<<m)-1
        flag^=int(x==(1<<m)-1)
        assert flag==0 and x not in prepared
        prepared[x]=p
    expected={0:vacuum,(1<<m)-1:beta2}
    expected.update({1<<j:beta2 for j in range(m)})
    assert prepared==expected and sum(prepared.values())==1
    checks=0
    # Check standard clean-ancilla AND ladder for multi-control X.
    for x in range(1<<m):
        bits=[(x>>j)&1 for j in range(m)]
        if m==2: f=bits[0]&bits[1]
        else:
            work=[bits[0]&bits[1]]
            for j in range(2,m-1): work.append(work[-1]&bits[j])
            f=work[-1]&bits[-1]
            for j in range(len(work)-1,-1,-1):
                work[j]^=(bits[0]&bits[1]) if j==0 else (work[j-1]&bits[j+1])
            assert not any(work)
        assert f==int(x==(1<<m)-1)
        for flag in (0,1):
            assert (flag^f)^f==flag
            checks+=1
    return {
        "flag_RY":1,"two_pair_Givens":m,"fanout_pair_CNOT":m,
        "multi_control_X":1,"Toffoli_if_clean_AND_ladder":2*m-3,
        "clean_flag_pairs":1,"clean_work_pairs":m-2,
        "transfer_probabilities":rotations,"AND_ladder_truth_checks":checks,
        "support_amplitudes_certified_from_positive_rotations":True,
        "same_template_for_rotated_positive_eigenvector":True
    }

def xor(a,b): return a+b-2*a*b

def main():
    assert parity_optimal_interval(8,F(1,10000))
    results={}
    # Exact clean X readout of m=2 is a classical repetition word.
    assert [clean_prob(2,w) for w in range(4)]==[(F(1),F(0)),Z,Z,(F(1),F(0))]
    for m in (2,8):
        rel=relabel_certificate(m)
        prep=prep_certificate(m)
        print("relabel_and_prep",m,rel,prep)
        for q in map(F,("0","1/10000","1/1000","1/100","1/20","1/10","1/2")):
            direct,raw,flips=readout_direct(m,q,dense=True)
            lo,hi,checks,rad=optimal_joint(m,q,check=q==F(1,100))
            old=ideal_projection_error(m,q)
            dl,du=bounds(direct,m-1)
            assert lo<=old and lo<=du
            if m==2:
                expected=3*q*q-2*q**3
                assert direct==(expected,F(0)) and old==expected
                assert lo<=expected<=hi
            if m==8 and q==F(1,10000):
                assert direct==(raw,F(0)) and not flips
            if m==8 and q==F(1,1000):
                assert flips==[3,6]
                assert dl>100*old and hi<old
            # Feed each resource-readout model into QN056's ideal
            # data recovery + three independent parity meters.
            pd=ideal_projection_error(2,q)
            pr=3*q*q-2*q**3
            def fidelity(e): return (1-pr)*(1-xor(pd,e))+pr/2
            R={
                "pair_error":str(q),"direct_parity_error":float(raw),
                "optimal_classical_readout_error":approx(direct,m-1),
                "classical_error_in_Q_sqrt_m_minus_1":list(map(str,direct)),
                "ML_flip_weights":flips,
                "ideal_clean_projection_error":float(old),
                "optimal_joint_error_lower":float(lo),
                "optimal_joint_error_upper":float(hi),
                "optimal_joint_error_interval_exact":[str(lo),str(hi)],
                "joint_spectral_radicand_exact":str(rad),
                "independent_syndrome_matrix_entry_checks":checks
            }
            if m==8:
                R.update({
                    "injection_fidelity_direct_ML_lower":float(fidelity(du)),
                    "injection_fidelity_clean_projection":float(fidelity(old)),
                    "injection_fidelity_optimal_joint_lower":float(fidelity(hi))
                })
            results[f"m{m}_q{q}"]=R
            print(m,q,{k:R[k] for k in (
                "direct_parity_error","optimal_classical_readout_error",
                "ML_flip_weights","ideal_clean_projection_error",
                "optimal_joint_error_upper","injection_fidelity_direct_ML_lower",
                "injection_fidelity_optimal_joint_lower") if k in R})
    resources={
        "resource_pairs":9,"support_relabel_CNOT_each_direction":16,
        "resource_preparation":prep_certificate(8),
        "destructive_clean_projection_inverse_preparation":prep_certificate(8),
        "resource_prep_and_readout_total_pair_CNOT_excluding_Givens_and_Toffoli":48,
        "resource_prep_and_readout_total_pair_Givens":16,
        "resource_prep_and_readout_total_pair_Toffoli":26,
        "resource_prep_and_readout_total_flag_RY":2,
        "extra_clean_pairs_for_AND_ladder_and_flag":7,
        "physical_gate_compilation_and_noisy_circuit_cost_included":False,
        "data_recovery_cost_included":False,
        "logical_plus_preparation_pair_initialization_and_readout_costs_included":False,
        "rotated_optimal_readout_angles_differ_from_clean_projection_angles":True
    }
    report={
        "checkpoint":"QN058","status":"PASS",
        "code_family":"QN054 and QN056 m=2 and m=8",
        "exact_quadratic_field_arithmetic_and_rational_spectral_intervals":True,
        "three_pair_clean_X_readout_is_repetition_word":True,
        "three_pair_direct_majority_matches_joint_optimum_tested":True,
        "nine_pair_classical_parity_optimal_for_q_in_0_to_1_10000":True,
        "zero_error_adversarial_direct_readout_claim":False,
        "full_record_classical_ML_optimal_for_stated_prior_and_BSC":True,
        "joint_measurement_optimal_for_stated_syndrome_ensemble":True,
        "results":results,"resource_accounting":resources,
        "resource_counts_at_encoded_pair_gate_library_level":True,
        "physical_validation_claim":False,
        "full_fault_tolerance_claim":False
    }
    print("resources",resources)
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN058 — Geometric readout and coherent syndrome cost")

if __name__=="__main__": main()
