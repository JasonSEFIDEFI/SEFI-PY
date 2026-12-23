"""QN070: exact residual-error transport and periodic recovery scheduling.

Repeated positive-T injections on one nine-pair QN068 logical block.
State at each ideal injection boundary:
  X^x Z^z W S^(-sum m) T^n |psi>.
m is the ideal measured group parity. The reported parity m' uses
group-majority decoding of the actual resource Z readouts.
Only diagonal logical frames are used (the commuting QN069 case).

Model: independent stochastic pair-X and pair-Z events on data/resource
before each injection, independent classical readout flips, plus an
optional correlated Z on one member of every group. Ideal recovery
between selected injections acts by the repetition-code syndrome
correction, preserving undetected logical errors. An optional modeled
logical Z event follows each intermediate recovery. Final decoder is
ideal and identical across policies. Recovery is NOT a compiled circuit.

Exact reduced evolution: 64 data-X weight states, a second 64-entry
first Fourier moment of frame discrepancy, and 8 phase-parity states.
No full Hilbert-space matrix, sampling, or floating-point certificate.
"""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json
import sys
# Large exact rational witnesses generated entirely by this program.
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(30000)

G=tuple((1<<j)|(1<<(j+3))|(1<<(j+6)) for j in range(3))
N=9
def parity(x):return x.bit_count()%2
def rep(x):return x|(x<<3)|(x<<6)
def maj(x):return sum(((x&g).bit_count()>=2)<<j for j,g in enumerate(G))
def zg(x):return sum(parity(x&g)<<j for j,g in enumerate(G))
def wts(x):return tuple((x&g).bit_count() for g in G)
def ix(w):return 16*w[0]+4*w[1]+w[2]
W=tuple(product(range(4),repeat=3))
GOOD=tuple(i for i,w in enumerate(W) if sum(k>=2 for k in w)%2==0)
RESET=tuple(ix(tuple(3 if k>=2 else 0 for k in w)) for w in W)
def xo(a,b):return a+b-2*a*b
def odd3(q):return (1-(1-2*q)**3)/2
def masses(n,q):
    a,b=q.numerator,q.denominator
    return tuple(a**k*(b-a)**(n-k) for k in range(n+1)),b**n
def maskmass(n,q):
    v,d=masses(n,q)
    return [v[x.bit_count()] for x in range(1<<n)],d

# Weight transition by independently flipping bits in a three-bit group.
def group_transition(q):
    a,b=q.numerator,q.denominator
    M=[[0]*4 for _ in range(4)]
    for k in range(4):
        for lost in range(k+1):
            for gained in range(4-k):
                t=lost+gained
                M[k][k-lost+gained]+=comb(k,lost)*comb(3-k,gained)*a**t*(b-a)**(3-t)
        assert sum(M[k])==b**3
    return M,b**3

# Apply the tensor product of identical 4x4 transitions, one axis
# at a time (integer numerators; common denominator tracked separately).
def transform(v,M):
    for step in (16,4,1):
        out=[0]*64
        for i,x in enumerate(v):
            if not x:continue
            k=(i//step)%4
            j=i-k*step
            for h,m in enumerate(M[k]):
                if m:out[j+h*step]+=x*m
        v=out
    return v

def reset_x(v):
    out=[0]*64
    for i,x in enumerate(v):out[RESET[i]]+=x
    assert sum(out)==sum(v)
    return out

def convolve8(v,b):
    out=[0]*8
    for i,a in enumerate(v):
        for j,t in enumerate(b):out[i^j]+=a*t
    return out

def phase_noise(q,c):
    # independent effective parity flips in each outer group,
    # then correlated phase error on all 3 groups, independently.
    b,d=maskmass(3,q)
    a,e=c.numerator,c.denominator
    t=[(e-a)*b[i]+a*b[i^7] for i in range(8)]
    assert sum(t)==d*e
    return t,d*e

def reset_z(v,e):
    p=[0]*8
    for i,x in enumerate(v):p[7 if i.bit_count()>=2 else 0]+=x
    a,b=e.numerator,e.denominator
    return [(b-a)*p[i]+a*p[i^7] for i in range(8)],b

def model(px,rx,ro,pz,rz,common,reset_error):
    return tuple(map(F,(px,rx,ro,pz,rz,common,reset_error)))

def setup(rates):
    px,rx,ro,pz,rz,common,reset_error=rates
    M,dx=group_transition(px)
    R,dr=group_transition(xo(rx,ro))
    s=[dr-2*sum(row[2:]) for row in R]
    even=[]
    for w in W:
        num=dr**3+s[w[0]]*s[w[1]]*s[w[2]]
        assert num%2==0
        even.append(num//2)
    dm=dr**3
    assert all(0<=p<=dm for p in even)
    ph,dz=phase_noise(odd3(xo(pz,rz)),common)
    return M,dx**3,even,dm,ph,dz,reset_error

def reduction(n,resets,params):
    """Return exact final X-good probability, real record moment on
    X-good sector, phase logical sign expectation, and fidelity.
    If one recorded parity differs from ideal, Delta increments ±1
    with equal probability; the first Fourier moment is multiplied
    by zero. Otherwise the multiplier is one. Conditional probabilities
    of later events are independent of ideal outcomes in this model.
    """
    M,dx,even,dm,ph,dz,re=params
    P=[1]+[0]*63; V=P.copy(); Z=[1]+[0]*7
    pd=vd=zd=1
    assert set(resets)<=set(range(1,n))
    for k in range(1,n+1):
        P=transform(P,M);pd*=dx
        V=transform(V,M);V=[a*b for a,b in zip(V,even)];vd*=dx*dm
        Z=convolve8(Z,ph);zd*=dz
        if k in resets:
            P=reset_x(P);V=reset_x(V)
            Z,d=reset_z(Z,re);zd*=d
        assert sum(P)==pd and sum(Z)==zd
        assert 0<=sum(V)<=vd
    A=F(sum(P[i] for i in GOOD),pd)
    B=F(sum(V[i] for i in GOOD),vd)
    phase=F(sum((-1 if i.bit_count()>=2 else 1)*v for i,v in enumerate(Z)),zd)
    score=(A+B*phase)/2
    assert 0<=B<=A<=1 and -1<=phase<=1 and 0<=score<=1
    return A,B,phase,score

def direct_record_checks():
    # Independent raw 9-bit codeword enumeration:
    # majority(rep(c) xor e) = c xor majority(e). Thus record flip
    # probability never depends on ideal c, even when errors persist.
    count=0
    for x,c in product(range(512),range(8)):
        assert maj(rep(c)^x)==(c^maj(x));count+=1
    return count

def full_reference(n,resets,rates):
    """Small exact oracle: full 512 x masks, explicit 4 values of
    Delta, and independently enumerated 9-bit phase masks.
    No use of compressed weights or first-moment propagation.
    """
    px,rx,ro,pz,rz,common,re=rates
    flips,dx=maskmass(9,px)
    rm,dr=maskmass(9,xo(rx,ro))
    odd=[sum(v for r,v in enumerate(rm) if parity(maj(x^r))) for x in range(512)]
    dist=[[0]*4 for _ in range(512)];dist[0][0]=1
    # Independent phase distribution from exact explicit masks.
    zm,dp=maskmass(9,xo(pz,rz))
    ph=[0]*8
    ca,cb=common.numerator,common.denominator
    for mask,p in enumerate(zm):
        ph[zg(mask)]+=(cb-ca)*p
        ph[zg(mask)^7]+=ca*p
    denom=1; zd=1; Z=[1]+[0]*7
    for k in range(1,n+1):
        p=[[0]*4 for _ in range(512)]
        for x,row in enumerate(dist):
            if not any(row):continue
            for delta,a in enumerate(row):
                if not a:continue
                for t,b in enumerate(flips):
                    if b:p[x^t][delta]+=a*b
        out=[[0]*4 for _ in range(512)]
        for y,row in enumerate(p):
            target=rep(maj(y)) if k in resets else y
            a,b=dr-odd[y],odd[y]
            for d,v in enumerate(row):
                out[target][d]+=v*2*a
                out[target][(d+1)%4]+=v*b
                out[target][(d-1)%4]+=v*b
        dist=out;denom*=dx*2*dr
        Z=convolve8(Z,ph);zd*=dp*cb
        if k in resets:
            # Independent final phase residual based on complement
            # syndrome: correction is the unique weight<=1 mask
            # in {z,z xor 111}.
            outz=[0]*8; a,b=re.numerator,re.denominator
            for z,v in enumerate(Z):
                correction=z if z.bit_count()<=1 else z^7
                outz[z^correction]+=v*(b-a)
                outz[z^correction^7]+=v*a
            Z=outz;zd*=b
    assert sum(map(sum,dist))==denom and sum(Z)==zd
    good=[row for x,row in enumerate(dist) if parity(maj(x))==0]
    A=F(sum(map(sum,good)),denom); B=F(sum(r[0]-r[2] for r in good),denom)
    phase=F(sum(v*(1 if z.bit_count()<=1 else -1) for z,v in enumerate(Z)),zd)
    # Direct fidelity via logical Pauli masks and all four record
    # discrepancies, not the reduced formula used in reduction().
    cost=(F(1),F(1,2),F(0),F(1,2))
    fe=sum(F(v,denom)*F(q,zd)*cost[(d+2*(z.bit_count()>=2))%4]
           for row in good for d,v in enumerate(row) for z,q in enumerate(Z))
    return A,B,phase,fe

def deterministic_history(n,events,resets):
    # Trace named physical Pauli masks and enumerate all ideal
    # parity records. The QN068 ideal branch is S^-m T up to phase.
    outcomes=[]
    for ms in product((0,1),repeat=n):
        x=z=delta=0
        for k,m in enumerate(ms,1):
            e=events.get(k, {})
            x^=e.get("data_X",0)
            z^=e.get("data_Z",0)^e.get("resource_Z",0)
            # Actual resource output X includes propagated data X.
            mask=x^e.get("resource_X",0)^e.get("readout",0)
            mp=parity(maj(rep(m)^mask))
            delta=(delta+mp-m)%4
            if k in resets:
                x=rep(maj(x))
                zz=zg(z)
                z=7 if zz.bit_count()>=2 else 0
        if parity(maj(x)):
            f=F(0)
        else:
            f=(F(1),F(1,2),F(0),F(1,2))[(delta+2*(zg(z).bit_count()>=2))%4]
        outcomes.append(f)
    return sum(outcomes)/len(outcomes)

def controls():
    count=0
    for k,j,kind in product(range(1,5),range(9),
                             ("data_X","data_Z","resource_X","resource_Z","readout")):
        for reset in (set(),{1,2,3}):
            assert deterministic_history(4,{k:{kind:1<<j}},reset)==1
            count+=1
    e1={1:{"data_X":1},2:{"data_X":8}}
    e2={1:{"resource_Z":1},2:{"resource_Z":2}}
    e3={1:{"data_X":1},2:{"resource_X":8}}
    a=deterministic_history(2,e1,set());b=deterministic_history(2,e1,{1})
    c=deterministic_history(2,e2,set());d=deterministic_history(2,e2,{1})
    e=deterministic_history(2,e3,set());f=deterministic_history(2,e3,{1})
    assert (a,b,c,d,e,f)==(0,1,0,1,F(1,2),1)
    # Correlated logical phase fault remains after a reset.
    assert deterministic_history(2,{1:{"data_Z":7}},{1})==0
    return {"single_fault_histories_verified":count,
            "two_accumulating_data_X":{"no_reset":str(a),"with_reset":str(b)},
            "two_accumulating_resource_Z":{"no_reset":str(c),"with_reset":str(d)},
            "data_X_then_resource_X_record_fault":{"no_reset":str(e),"with_reset":str(f)},
            "logical_triple_Z_not_removed_by_recovery":True}

def fmt(t):
    A,B,ph,f=t
    return {"X_good_exact":str(A),"record_moment_on_X_good_exact":str(B),
            "logical_phase_sign_exact":str(ph),"fidelity_exact":str(f),
            "fidelity":float(f),"X_good":float(A),"record_moment":float(B),
            "logical_phase_sign":float(ph)}

def benchmark(name,n,rates,target):
    p=setup(rates);rows=[];exact=[]
    # Every fixed periodic cadence, including no intermediate reset.
    for gap in range(1,n+1):
        reset=list(range(gap,n,gap))
        t=reduction(n,set(reset),p)
        A,B,ph,fe=t
        lo=F((fe*10**18)//1,10**18)
        hi=min(F(1),lo+F(1,10**18)) if lo!=fe else lo
        assert lo<=fe<=hi
        row={"interval":gap,"intermediate_resets":len(reset),
             "reset_after_injections":reset,
             "fidelity":float(fe),"fidelity_lower_exact":str(lo),
             "fidelity_upper_exact":str(hi),"target_met_exact":fe>=target}
        rows.append(row);exact.append(t)
    ok=[i for i,t in enumerate(exact) if t[3]>=target]
    si=min(ok,key=lambda i:(rows[i]["intermediate_resets"],-exact[i][3],rows[i]["interval"])) if ok else None
    bi=max(range(n),key=lambda i:(exact[i][3],-rows[i]["intermediate_resets"]))
    selected={**rows[si],**fmt(exact[si])} if si is not None else None
    best={**rows[bi],**fmt(exact[bi])}
    if selected:
        assert all(exact[i][3]<target or rows[i]["intermediate_resets"]>=selected["intermediate_resets"] for i in range(n))
    status="CERTIFIED_MINIMUM_RESETS_IN_PERIODIC_LIBRARY" if selected else "FALLBACK_REQUIRED_TARGET_UNMET"
    brief={"status":status,"injections":n,"target":str(target),
           "no_reset_fidelity":rows[-1]["fidelity"],"every_round_fidelity":rows[0]["fidelity"],
           "best_interval":best["interval"],"best_fidelity":best["fidelity"],
           "selected_interval":selected["interval"] if selected else None,
           "selected_resets":selected["intermediate_resets"] if selected else None,
           "selected_fidelity":selected["fidelity"] if selected else None}
    print(name,brief,flush=True)
    return {**brief,"rates":list(map(str,rates)),"all_periodic_candidates":rows,
            "selection":selected,"best":best,
            "no_reset_exact":fmt(exact[-1]),"every_round_exact":fmt(exact[0])}

def main():
    proof={"exact_raw_record_word_checks":direct_record_checks()}
    ref_cases=[
        (1,set(),model("1/11","1/9","1/7","1/13","1/17","1/19","0")),
        (2,set(),model("1/11","1/9","1/7","1/13","1/17","1/19","0")),
        (2,{1},model("1/11","1/9","1/7","1/13","1/17","1/19","1/23")),
        (2,{1},model("1/3","1/2","0","0","0","0","0"))]
    for n,resets,rates in ref_cases:
        assert reduction(n,resets,setup(rates))==full_reference(n,resets,rates)
        print("independent_full_mask_replay",n,sorted(resets),"PASS",flush=True)
    proof["independent_full_mask_and_record_replays"]=len(ref_cases)
    c=controls();print("controls",c,flush=True)
    weak=model(*(["1/10000"]*5),"0","0")
    mid=model(*(["1/1000"]*5),"0","0")
    specs={
        "ideal":(16,model(*(["0"]*7)),F(1)),
        "weak_independent":(32,weak,F("9999/10000")),
        "moderate_independent":(32,mid,F("99/100")),
        "moderate_tight_target":(32,mid,F("999/1000")),
        "reset_error_tradeoff":(32,model(*(["1/1000"]*5),"0","1/1000"),F("97/100")),
        "correlated_phase_floor":(32,model(*(["1/1000"]*5),"1/100","0"),F("99/100")),
        "readout_floor":(32,model("0","0","1/20","0","0","0","0"),F("99/100")),
        "long_phase_only":(128,model("0","0","0","1/1000","1/1000","0","0"),F("99/100")),
    }
    results={name:benchmark(name,*args) for name,args in specs.items()}
    assert results["ideal"]["selected_resets"]==0
    assert results["moderate_independent"]["selected_resets"]>0
    assert results["correlated_phase_floor"]["selection"] is None
    assert results["readout_floor"]["selection"] is None
    report={"checkpoint":"QN070","status":"PASS","proof":proof,"controls":c,
            "compressed_integer_state_entries":136,
            "uncompressed_joint_mask_group_parity_record_states":512*8*4,
            "exact_arithmetic":True,"results":results,
            "frame_scope":"commuting T-only QN069 subarchitecture",
            "independent_X_Z_events_assumed":True,
            "one_resource_consumed_per_injection":True,
            "intermediate_recovery_is_ideal_syndrome_correction":True,
            "specified_optional_logical_Z_reset_event":True,
            "common_ideal_final_decoder_not_counted_in_intermediate_resets":True,
            "minimizes_reset_count_only_in_fixed_periodic_schedule_library":True,
            "arbitrary_schedule_optimum_claim":False,
            "noisy_recovery_circuit_or_general_frame_claim":False,
            "physical_validation_claim":False}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN070 — Exact residual-error transport and recovery cadence")
if __name__=="__main__":main()
