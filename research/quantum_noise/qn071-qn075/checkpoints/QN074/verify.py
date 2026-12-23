"""QN074 -- All-order protected injection closure.

QN068 parallel positive-T injection, QN073 virtual commuting phase frame.
The 45 independent pair-level locations are all included, at every
fault order. Factor into 9 disjoint data/resource lanes, then into the
3 repetition triples of the retained 9-pair code. No physical syndrome
recovery is scheduled between the injections. Final decoder is ideal.

Three-way XOR of majority readout discrepancies decides whether the
phase increment is zero or a fair +/-1 (units pi/2), independently of
the retained Pauli history. Its first Fourier moment vanishes on the
first nonzero discrepancy. Only a nonnegative surviving subdistribution
and the unconditional Pauli distribution are needed for fidelity.

Integer tensor contractions use directed floors, not floating-point
certification. The full four-phase exact tensor recurrence independently
cross-checks the compressed moment calculation for 1 and 2 injections.
This is a model certificate, not a hardware or fault-tolerance claim.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import lcm
from pathlib import Path
import argparse
import json
import numpy as np

# Each group state i = 2*x+z, x is its three-bit data X mask;
# z is the parity of its three data Z bits. No stabilizer quotient
# across groups is necessary (16**3 states).
B=1<<26
S=B*B
N=16
SIZE=N**3
MAJ=tuple(int(x.bit_count()>=2) for x in range(8))
PAR=tuple(x.bit_count()&1 for x in range(8))

def xor_convolve(a,b):
    c=defaultdict(F)
    for x,p in a.items():
        for y,q in b.items():
            c[x^y]+=p*q
    return dict(c)

def pauli_options(rate,n):
    # Label low n bits X, next n bits Z.
    return [(0,1-rate)]+[(q,rate/((1<<(2*n))-1)) for q in range(1,1<<(2*n))]

def lane_locations(pg,pi):
    # Encoded effect bits: data X (1), data Z (2), resource
    # measurement mask X (4). Initial faults propagated through CNOT.
    def projected(opts,fn):
        ans=defaultdict(F)
        for q,p in opts: ans[fn(q)]+=p
        return dict(ans)
    data=pauli_options(pi,1)
    res=pauli_options(pi,1)
    cnot=pauli_options(pg,2)
    return [
        projected(data,lambda q: (q&1)|((q&2))|((q&1)<<2)),
        projected(res,lambda q: (q&2)|((q&1)<<2)),
        projected(cnot,lambda q: (q&1)|((q&4)>>1)|((q&2)<<1)),
        {0:1-pg,4:pg},
        projected(data,lambda q:q)
    ]

def lane_distribution(pg,pi):
    out={0:F(1)}
    for loc in lane_locations(pg,pi):out=xor_convolve(out,loc)
    assert len(out)==8 and sum(out.values())==1
    assert all(v>=0 for v in out.values())
    return out

def independent_lane(pg,pi):
    # Independent literal replay: start two Pauli registers, insert the
    # input errors, propagate by Clifford conjugation, insert the CNOT
    # error, flip the measured bit, then insert the data idle error.
    out=defaultdict(F);checks=0
    for (a,pa),(b,pb),(c,pc),(r,pr),(u,pu) in product(
            pauli_options(pi,1),pauli_options(pi,1),
            pauli_options(pg,2),[(0,1-pg),(1,pg)],pauli_options(pi,1)):
        x=(a&1)|((b&1)<<1)
        z=((a>>1)&1)|(((b>>1)&1)<<1)
        if x&1:x^=2
        if z&2:z^=1
        x^=c&3;z^=c>>2
        read=((x>>1)&1)^r
        x=(x&1)^(u&1)
        z=(z&1)^((u>>1)&1)
        out[x|(z<<1)|(read<<2)]+=pa*pb*pc*pr*pu
        checks+=1
    return dict(out),checks

def local_matrices(pg,pi):
    lane=lane_distribution(pg,pi)
    other,n=independent_lane(pg,pi)
    assert lane==other
    mat=[[[F(0) for _ in range(N)] for _ in range(N)] for _ in range(2)]
    for a,b,c in product(range(8),repeat=3):
        eff=(a,b,c)
        dx=sum((e&1)<<j for j,e in enumerate(eff))
        dz=sum((e>>1)&1 for e in eff)&1
        rx=sum(((e>>2)&1)<<j for j,e in enumerate(eff))
        p=lane[a]*lane[b]*lane[c]
        for i in range(N):
            x,z=divmod(i,2)
            j=2*(x^dx)+(z^dz)
            m=MAJ[x^rx]
            mat[m][i][j]+=p
    for i in range(N):
        assert sum(mat[m][i][j] for m,j in product(range(2),range(N)))==1
    D=lcm(*(x.denominator for a in mat for row in a for x in row))
    exact=np.array([[[int(x*D) for x in row] for row in a] for a in mat],dtype=object)
    fixed=np.array([[[x.numerator*S//x.denominator for x in row] for row in a] for a in mat],dtype=np.int64)
    deficit=int(np.max(S-fixed.sum(axis=(0,2))))
    assert 0<=deficit<2*N
    return lane,exact,D,fixed,deficit,n

def record_certificate():
    # On a constant triple w in {000,111}, majority(w xor t)
    # differs from majority(w) by MAJ(t), for every t.
    k=0
    for x,r,w in product(range(8),range(8),(0,1)):
        assert MAJ[(7*w)^x^r]==w^MAJ[x^r]
        k+=1
    # Thus the XOR of the three discrepancies equals the full
    # decoded record discrepancy for all physical bit masks.
    # Verify the phase moment for every mismatch history through 6 steps.
    moments=0
    for h in range(7):
        for hist in product((0,1),repeat=h):
            p=[F(1),F(0),F(0),F(0)]
            for m in hist:
                if m:p=[(p[(j-1)%4]+p[(j+1)%4])/2 for j in range(4)]
            assert p[0]-p[2]==int(not any(hist))
            assert p[1]-p[3]==0
            moments+=1
    return {"triple_record_identities":k,"all_phase_histories_through_6":moments}

def floor_contract(v,m,axis):
    """Exact floor((v @ m)/S) along axis, using int64 limbs.
    v,m entries <=S. Every dot product digit sum fits signed int64:
    N*B**2=2**56; mixed sum <2**57. No float is used.
    Return result and an upper bound (in S^-1 units) on mass
    lost by the directed floor; each nonzero remainder costs <1.
    """
    v=np.moveaxis(v,axis,-1)
    shape=v.shape
    v=v.reshape(-1,N)
    vl=v%(B);vh=v//B
    ml=m%(B);mh=m//B
    c0=vl@ml
    c1=vh@ml+vl@mh+c0//B
    c2=vh@mh+c1//B
    nonzero=int(np.count_nonzero((c0%B)|(c1%B)))
    assert np.all(c2>=0) and np.all(c2<=S)
    return np.moveaxis(c2.reshape(shape),-1,axis),nonzero

def propagate_even(v,m,deficit):
    # Accumulate the parity bit while successively applying the
    # independent triple transitions. Discard odd parity *only*
    # after all 3 triples. Nonnegative contractions ensure lower
    # masses, and substochastic evolution does not magnify L1 errors.
    e=v;o=np.zeros_like(v);loss=0
    for axis in range(3):
        a,ra=floor_contract(e,m[0],axis)
        b,rb=floor_contract(e,m[1],axis)
        c,rc=floor_contract(o,m[0],axis)
        d,rd=floor_contract(o,m[1],axis)
        loss+=deficit+ra+rb+rc+rd
        e,o=a+d,b+c
        assert int(e.sum())+int(o.sum())<=S
    return e,loss

def local_step(v,m):
    a,l=floor_contract(v,m[0]+m[1],0)
    assert int(a.sum())<=S
    return a

# Logical X is XOR of the local X majorities.
# Logical Z is the majority of the group Z parities.
XGOOD=np.zeros((N,N,N),dtype=bool)
SIGN=np.zeros((N,N,N),dtype=np.int64)
for a,b,c in product(range(N),repeat=3):
    xx=MAJ[a//2]^MAJ[b//2]^MAJ[c//2]
    zz=int((a%2+b%2+c%2)>=2)
    XGOOD[a,b,c]=(xx==0)
    SIGN[a,b,c]=(0 if xx else (-1 if zz else 1))

def moment_bounds(u,v,v_error,n):
    # The unconditional distribution is u tensor u tensor u.
    # Evaluate logical X-good mass via parity formula, exactly on
    # retained lower masses. All missing mass is adversarial.
    p=sum(int(u[i]) for i in range(N) if not MAJ[i//2])
    q=sum(int(u[i]) for i in range(N) if MAJ[i//2])
    good=F(p**3+3*p*q*q,S**3)
    unres=1-F((p+q)**3,S**3)
    micro=int((SIGN*v).sum())
    err=F(v_error,S)
    lo=max(F(0),(good+F(micro,S)-err)/2)
    hi=min(F(1),(good+unres+F(micro,S)+err)/2)
    assert 0<=lo<=hi<=1
    return {"injections":n,"fidelity_lower_exact":str(lo),
            "fidelity_upper_exact":str(hi),"fidelity_lower":float(lo),
            "fidelity_upper":float(hi),"width":float(hi-lo),
            "unconditional_rounding_mass_upper_exact":str(unres),
            "survival_rounding_error_upper_exact":str(err),
            "no_record_discrepancy_mass_lower":int(v.sum())/S,
            "logical_X_good_mass_lower":float(good),
            "counted_pair_CNOTs":9*n,"intermediate_recoveries":0}

def exact_contract(a,m,axis):
    # Independent big-int, no directed truncation.
    a=np.moveaxis(a,axis,-1)
    return np.moveaxis(a@m,-1,axis)

def exact_parity_transition(a,m):
    e=a;o=np.zeros_like(a)
    for axis in range(3):
        e,o=(exact_contract(e,m[0],axis)+exact_contract(o,m[1],axis),
             exact_contract(e,m[1],axis)+exact_contract(o,m[0],axis))
    return e,o

def exact_phase_reference(exact,D):
    # Explicit four-state phase register, not the first moment.
    states=[np.zeros((N,N,N),dtype=object) for _ in range(4)]
    states[0][0,0,0]=1
    den=1;results={}
    for n in (1,2):
        out=[np.zeros_like(states[0]) for _ in range(4)]
        for d,a in enumerate(states):
            if not np.any(a):continue
            even,odd=exact_parity_transition(a,exact)
            out[d]+=2*even
            out[(d-1)%4]+=odd
            out[(d+1)%4]+=odd
        den*=2*D**3
        states=out
        assert sum(int(a.sum()) for a in states)==den
        # Entanglement fidelity: zero for a logical X; otherwise
        # |Tr(Z^z S^d)/2|^2=(2,1,0,1)[(d+2z)%4]/2.
        v=0
        for d,a in enumerate(states):
            for i,j,k in product(range(N),repeat=3):
                if not XGOOD[i,j,k]:continue
                z=int(i%2+j%2+k%2>=2)
                v+=int(a[i,j,k])*(2,1,0,1)[(d+2*z)%4]
        results[n]=F(v,2*den)
    return results

def limb_controls():
    # Test the exact limb formula against Python big ints, including
    # endpoint values and densely populated vectors.
    rng=np.random.default_rng(1074)
    checks=0
    for a,b in ((np.full((N,N),S,dtype=np.int64),np.full((N,N),S,dtype=np.int64)),):
        # Dense maximal values would violate subprobability output;
        # test the integer upper bound separately, and use legal rows below.
        assert N*S**2 < 1<<110
    for k in range(12):
        m=rng.integers(0,S//N,size=(N,N),dtype=np.int64)
        v=rng.integers(0,S//N,size=(N,N),dtype=np.int64)
        if k==0:
            m=np.eye(N,dtype=np.int64)*S
            v=np.eye(N,dtype=np.int64)*S
        got,r=floor_contract(v,m,1)
        ref=v.astype(object)@m.astype(object)
        assert np.array_equal(got,ref//S)
        assert r==np.count_nonzero(ref%S)
        checks+=N*N
    return checks

def certify_case(name,pg,pi,targets,max_n):
    lane,exact,D,m,deficit,replays=local_matrices(pg,pi)
    ref=exact_phase_reference(exact,D)
    v=np.zeros((N,N,N),dtype=np.int64);v[0,0,0]=S
    u=np.zeros(N,dtype=np.int64);u[0]=S
    err=0;out={};first={str(t):None for t in targets}
    prefix={str(t):0 for t in targets}
    horizons={1,2,4,8,12,16,24,32,48,64,96,128,192,256,384,512,768,1024,max_n}
    for n in range(1,max_n+1):
        u=local_step(u,m)
        v,loss=propagate_even(v,m,deficit);err+=loss
        r=moment_bounds(u,v,err,n)
        lo=F(r["fidelity_lower_exact"]);hi=F(r["fidelity_upper_exact"])
        if n in ref:
            assert lo<=ref[n]<=hi
            r["independent_exact_four_phase_fidelity"]=str(ref[n])
        if name=="ideal":
            assert lo==hi==1
        for t in targets:
            key=str(t)
            if first[key] is None and lo>=t:prefix[key]=n
            elif first[key] is None:
                first[key]={"injections":n,
                            "status":"CERTIFIED_BELOW_TARGET" if hi<t else "AMBIGUOUS",
                            "fidelity_lower":float(lo),"fidelity_upper":float(hi)}
        if n in horizons:
            out[str(n)]=r
            print(name,n,{k:r[k] for k in ("fidelity_lower","fidelity_upper","width","counted_pair_CNOTs")},flush=True)
    return {"gate_rate":str(pg),"idle_rate":str(pi),"horizon":max_n,
            "independent_lane_location_replays":replays,
            "lane_probabilities_exact":{str(k):str(p) for k,p in lane.items()},
            "local_exact_denominator":str(D),
            "max_local_fixed_point_row_deficit":deficit,
            "independent_exact_four_phase_crosschecks":len(ref),
            "certified_initial_no_recovery_prefix":prefix,
            "first_target_crossing":first,"snapshots":out}

def previous_check(p,results):
    old=json.loads(Path(p).read_text())
    assert old["checkpoint"]=="QN073" and old["status"]=="PASS"
    comparisons={}
    for name in ("weak","moderate"):
        r=results[name]["snapshots"]["12"]
        prior=old["results"][name]
        assert prior["gate_rate"]==results[name]["gate_rate"]
        assert prior["idle_rate"]==results[name]["idle_rate"]
        rows=prior["tested_fixed_schedules"]
        baseline=next(x for x in rows if x["policy"]=="NONE" and x["injections"]==12)
        lo=F(r["fidelity_lower_exact"]);hi=F(r["fidelity_upper_exact"])
        oldlo=F(baseline["fidelity_lower_exact"]);oldhi=F(baseline["fidelity_upper_exact"])
        assert oldlo<=lo<=hi<=oldhi
        recovery=[x for x in rows if x["policy"]!="NONE"]
        target=F(prior["target"])
        # A certified cost separation, independent of any uncertainty
        # about the fidelity of those recovery schedules.
        assert lo>=target
        assert all(F(x["pair_CNOT_expectation_lower_exact"])>r["counted_pair_CNOTs"] for x in recovery)
        comparisons[name]={"all_order_interval_inside_QN073_interval":True,
                           "old_width":float(oldhi-oldlo),"new_width":float(hi-lo),
                           "old_recovery_schedules_cost_lower_strictly_above_no_recovery":len(recovery),
                           "target":str(target),"no_recovery_meets_target":True}
        print("QN073 comparison",name,comparisons[name],flush=True)
    return comparisons

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--qn073",default="../QN073/verification.json")
    args=ap.parse_args()
    checks=record_certificate()
    limb=limb_controls()
    print("geometry",checks,"exact_limb_crosschecks",limb,flush=True)
    cases=(
        ("ideal",F(0),F(0),(F(1),),4),
        ("weak",F(1,10000),F(1,1000000),(F(999,1000),F(99,100)),512),
        ("moderate",F(1,1000),F(1,100000),(F(999,1000),F(99,100)),256),
        ("strong",F(1,100),F(1,1000),(F(99,100),F(9,10)),64),
        ("max_noise_control",F(15,16),F(3,4),(F(9,10),),2))
    results={}
    for name,pg,pi,t,n in cases:
        results[name]=certify_case(name,pg,pi,t,n)
        print("prefix",name,results[name]["certified_initial_no_recovery_prefix"],
              "first_crossing",results[name]["first_target_crossing"],flush=True)
    # Fully random Pauli inputs erase information: independent
    # exact four-phase reference must yield entanglement fidelity 1/4.
    for n in ("1","2"):
        assert results["max_noise_control"]["snapshots"][n]["independent_exact_four_phase_fidelity"]=="1/4"
    comparisons=previous_check(args.qn073,results) if Path(args.qn073).is_file() else None
    report={"checkpoint":"QN074","status":"PASS","geometry":checks,
            "exact_integer_limb_crosschecks":limb,"scale":S,
            "injection_fault_locations":45,"all_fault_orders_in_injection":True,
            "independent_location_noise":True,"phase_moment_state_count":SIZE,
            "explicit_four_phase_state_count":4*SIZE,
            "QN073_reference_comparison":comparisons,"results":results,
            "intermediate_recovery_not_analyzed_at_all_orders":True,
            "fresh_ideal_resource":True,"commuting_positive_T_only":True,
            "ideal_final_decoder_not_costed":True,
            "factory_and_physical_gate_compilation_not_costed":True,
            "target_crossings_are_prefix_tests_not_monotonicity_theorems":True,
            "physical_validation_claim":False,
            "fault_tolerance_threshold_claim":False}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN074 — All-order protected injection closure",flush=True)

if __name__=="__main__":main()
