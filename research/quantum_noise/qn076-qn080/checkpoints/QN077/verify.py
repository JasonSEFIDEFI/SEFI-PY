"""QN077 -- Temporal geometric inference from computational readouts.

Extends QN076 (SHA256 371ddb26e0ca4dd61db0631483511088d80fe0bce74f26cc39aae99ee43165c5).
Two consecutive destructive resource readouts supply relative syndrome
observations. A classical Bayesian decision may update a known X frame
after the second injection, never inserting another quantum operation.
The first readout is used for phase decoding as before, not corrected
retrospectively. All modeled independent Pauli/readout fault orders are
included. Exact integer transition matrices carry the joint TWO-time
phase-discrepancy label, so parity cancellation is tested separately
at each injection. Directed tensor contraction certificates bound
entanglement fidelity with an ideal final decoder. The fixed model
prior is the unconditional local state law, not an observed logical bit.
No claim of global optimality, general circuit closure or hardware
fault tolerance. Readout rate pr=pg recovers the QN076 noise model;
pr different from pg is a deliberately separate sensitivity test.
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

def lane_locations(pg,pi,pr=None):
    if pr is None:pr=pg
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
        {0:1-pr,4:pr},
        projected(data,lambda q:q)
    ]

def lane_distribution(pg,pi,pr=None):
    out={0:F(1)}
    for loc in lane_locations(pg,pi,pr):out=xor_convolve(out,loc)
    assert len(out)==8 and sum(out.values())==1
    assert all(v>=0 for v in out.values())
    return out

def independent_lane(pg,pi,pr=None):
    if pr is None:pr=pg
    # Independent literal replay: start two Pauli registers, insert the
    # input errors, propagate by Clifford conjugation, insert the CNOT
    # error, flip the measured bit, then insert the data idle error.
    out=defaultdict(F);checks=0
    for (a,pa),(b,pb),(c,pc),(r,pr),(u,pu) in product(
            pauli_options(pi,1),pauli_options(pi,1),
            pauli_options(pg,2),[(0,1-pr),(1,pr)],pauli_options(pi,1)):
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


# ---- Readout-driven virtual frame --------------------------------------
# The nearest repetition word is 000 or 111. Its residual is the
# unique minimum-weight representative of the two-bit relative syndrome.
def residual(t):
    return t^(7*MAJ[t])

def idle_matrix(pi,ticks):
    # Optional synchronized processing delay after a scheduled frame
    # update, even for a zero syndrome. No measurement or feedback gate.
    d={0:F(1)}
    for _ in range(ticks):
        for q in range(3):
            x=2<<q
            d=xor_convolve(d,{0:1-pi,x:pi/3,1:pi/3,x^1:pi/3})
    m=[[d.get(i^j,F(0)) for j in range(N)] for i in range(N)]
    assert all(sum(r)==1 for r in m)
    D=lcm(*(p.denominator for row in m for p in row))
    exact=np.array([[int(p*D) for p in row] for row in m],dtype=object)
    fixed=np.array([[p.numerator*S//p.denominator for p in row] for row in m],dtype=np.int64)
    deficit=int(np.max(S-fixed.sum(axis=1)))
    assert 0<=deficit<N
    return {"exact":exact,"D":D,"fixed":fixed,"deficit":deficit,"ticks":ticks}

def directed_idle(u,v,err,L):
    if not L["ticks"]:return u,v,err
    u,_=floor_contract(u,L["fixed"],0)
    for axis in range(3):
        v,l=floor_contract(v,L["fixed"],axis)
        err+=L["deficit"]+l
    return u,v,err


MASKS=(0,1,2,4)
IDX={s:i for i,s in enumerate(MASKS)}
PERMS={s:np.array([j^(2*s) for j in range(N)]) for s in MASKS}
# Probability law for reading s, discrepancy m, and outgoing residual.
def observed_matrices(pg,pi,pr):
    lane=lane_distribution(pg,pi,pr)
    direct,checks=independent_lane(pg,pi,pr)
    assert lane==direct
    ld=lcm(*(p.denominator for p in lane.values()))
    w=[int(lane[i]*ld) for i in range(8)]
    D=ld**3
    E=np.zeros((4,2,N,N),dtype=object)
    for a,b,c in product(range(8),repeat=3):
        t=(a,b,c);p=w[a]*w[b]*w[c]
        dx=sum((e&1)<<j for j,e in enumerate(t))
        dz=sum((e>>1)&1 for e in t)&1
        rx=sum(((e>>2)&1)<<j for j,e in enumerate(t))
        for i in range(N):
            x,z=divmod(i,2)
            r=x^rx
            E[IDX[residual(r)],MAJ[r],i,2*(x^dx)+(z^dz)]+=p
    assert np.all(E.sum(axis=(0,1,3))==D)
    # Complement symmetry holds for every starting state and observation.
    for s,m,i,j in product(range(4),range(2),range(N),range(N)):
        assert E[s,m,i,j]==E[s,m^1,i^14,j^14]
    return E,D,checks

def matrix(exact,D):
    n=exact.shape[0]
    assert np.all(exact.sum(axis=(0,2))==D)
    fixed=np.array(exact*S//D,dtype=np.int64)
    deficit=int(max(S-fixed.sum(axis=(0,2))))
    assert 0<=deficit<n*N
    return exact,D,fixed,deficit

def single(E,D,update):
    a=np.zeros((2,N,N),dtype=object)
    for s in range(4):
        a+=E[s][:,:,PERMS[MASKS[s] if update else 0]]
    return matrix(a,D)

def pair_paths(E):
    # Index label m1 + 2*m2: the two discrepancies must NOT be
    # replaced by their XOR across time.
    P=np.zeros((4,4,4,N,N),dtype=object)
    for a,b,m1,m2 in product(range(4),range(4),range(2),range(2)):
        P[a,b,m1+2*m2]=E[a,m1]@E[b,m2]
    return P

def pair_matrix(P,D,policy):
    a=np.zeros((4,N,N),dtype=object)
    for i,j in product(range(4),repeat=2):
        a+=P[i,j][:,:,PERMS[policy[4*i+j]]]
    return matrix(a,D**2)

def xor_step(v,R,exact=False):
    # XOR of all three local labels, independently at each time.
    m=R[0] if exact else R[2]
    n=m.shape[0]; states=[v]+[np.zeros_like(v) for _ in range(n-1)]
    loss=0
    for axis in range(3):
        out=[np.zeros_like(v) for _ in range(n)]
        if not exact:loss+=R[3]
        for i,a in enumerate(states):
            if not np.any(a):continue
            for j in range(n):
                if exact:b=exact_contract(a,m[j],axis)
                else:
                    b,l=floor_contract(a,m[j],axis)
                    loss+=l
                out[i^j]+=b
        states=out
        if not exact:assert sum(int(a.sum()) for a in states)<=S
    return states,loss

def advance(u,v,err,R):
    u,_=floor_contract(u,R[2].sum(axis=0),0)
    states,l=xor_step(v,R)
    return u,states[0],err+l

def exact_joint_fidelity(R):
    # Independent full four-phase endpoint evaluation. Each bad
    # injection contributes +1 or -1, with independent uniform sign.
    v=np.zeros((N,N,N),dtype=object);v[0,0,0]=1
    states,_=xor_step(v,R,exact=True)
    den=R[1]**3
    assert sum(int(a.sum()) for a in states)==den
    total=0
    for m,a in enumerate(states):
        h=m.bit_count()
        phase=[F(1),F(0),F(0),F(0)]
        for _ in range(h):phase=[(phase[(j-1)%4]+phase[(j+1)%4])/2 for j in range(4)]
        for i,j,k in product(range(N),repeat=3):
            if XGOOD[i,j,k]:
                z=int(i%2+j%2+k%2>=2)
                total+=int(a[i,j,k])*sum(phase[d]*F((2,1,0,1)[(d+2*z)%4],2) for d in range(4))
    return total/den

def posterior_tables(P,u):
    # Exact integer likelihoods with prior proportional to u.
    W=np.empty((4,4,N),dtype=object)
    for a,b in product(range(4),repeat=2):
        W[a,b]=u.astype(object)@P[a,b].sum(axis=0)
    return W

def decision(W,mode,cost=None):
    # Minimum-weight X representatives. A single-observation decoder
    # does not have access to a (the first record).
    if mode=='NONE':return (0,)*16
    if mode=='LAST':return tuple(MASKS[b] for a,b in product(range(4),repeat=2))
    if mode=='AGREE':return tuple(MASKS[b] if a==b else 0 for a,b in product(range(4),repeat=2))
    ans=[]
    for a,b in product(range(4),repeat=2):
        row=W[:,b].sum(axis=0) if mode.startswith('SINGLE') else W[a,b]
        if cost is None:
            score=[sum(int(row[j]) for j in range(N) if residual(j//2)==v) for v in MASKS]
        else:
            # Minimize expected next-readout local discrepancy,
            # rather than assuming minimum syndrome implies optimality.
            score=[-sum(int(row[j])*int(cost[j^(2*v)]) for j in range(N)) for v in MASKS]
        ans.append(MASKS[max(range(4),key=lambda k:(score[k],-k))])
    return tuple(ans)

def clean_score(W,policy):
    return sum(int(W[a,b,j]) for a,b,j in product(range(4),range(4),range(N))
               if residual(j//2)==policy[4*a+b])

def trace_check(policy):
    # Physical masks are never corrected in this independently
    # generated arbitrary trajectory. Virtual changes update only f.
    rng=np.random.default_rng(77076);count=0
    for trial in range(32):
        physical=effective=frame=0
        for _ in range(16):
            obs=[]
            for k in range(2):
                dx,rx=map(int,rng.integers(0,8,size=2))
                w=int(rng.integers(0,2))
                raw=(7*w)^physical^rx
                adj=raw^frame
                assert residual(adj)==residual(effective^rx)
                assert MAJ[adj]==w^MAJ[effective^rx]
                obs.append(IDX[residual(adj)])
                physical^=dx;effective^=dx
                count+=1
            v=policy[4*obs[0]+obs[1]]
            frame^=v;effective^=v
            assert physical^frame==effective
    return count

def complement_control(E,D):
    # The entire relative-observation history remains invariant under
    # complement of the initial hidden X word (when the policy uses
    # only relative observations). The local record mismatch flips.
    obs=E.sum(axis=1)
    for a,i,j in product(range(4),range(N),range(N)):
        assert obs[a,i,j]==obs[a,i^14,j^14]
    # Two-time observations also have identical likelihoods for
    # complemented initial states, regardless of time separation.
    for a,b,i in product(range(4),range(4),range(N)):
        M=obs[a]@obs[b]
        assert sum(M[i])==sum(M[i^14])
    return {"complement_history_likelihood_checks":4*4*N,
            "relative_history_cannot_identify_initial_full_triple_complement":True}

def run_case(name,pg,pi,pr,horizons,target):
    E,D,checks=observed_matrices(pg,pi,pr)
    P=pair_paths(E)
    assert np.all(P.sum(axis=(0,1,2,4))==D**2)
    A=single(E,D,False);U=single(E,D,True)
    clean=np.zeros(N,dtype=np.int64);clean[0]=S
    W=posterior_tables(P,clean)
    c=E[:,1].sum(axis=(0,2))
    policies={p:decision(W,p,c if 'HAZARD' in p else None)
              for p in ('NONE','LAST','AGREE','SINGLE_MAP','TWO_MAP','SINGLE_HAZARD','TWO_HAZARD')}
    # Value-of-information proof for the stated local objective:
    # sum of posterior maxima cannot decrease on refining a record.
    a=clean_score(W,policies['SINGLE_MAP'])
    b=clean_score(W,policies['TWO_MAP'])
    assert b>=a
    gain=F(b-a,S*D**2)
    # Same statement verified for arbitrary rational priors (integer
    # weights), not only clean starts.
    rng=np.random.default_rng(77)
    tests=0
    for _ in range(12):
        pri=rng.integers(1,100,size=N,dtype=np.int64)
        w=posterior_tables(P,pri)
        assert clean_score(w,decision(w,'TWO_MAP'))>=clean_score(w,decision(w,'SINGLE_MAP'))
        tests+=1
    cache={}
    def R(policy):
        if policy not in cache:cache[policy]=pair_matrix(P,D,policy)
        return cache[policy]
    # Algebraic matrix equality for LAST and NONE against two
    # independent sequential transitions from the QN076 construction.
    for name2,M in (('LAST',U),('NONE',A)):
        Q=R(policies[name2])[0]
        for m1,m2 in product(range(2),repeat=2):
            assert np.array_equal(Q[m1+2*m2],A[0][m1]@M[0][m2])
    # Independent exact full phase register check of every fixed rule.
    ref={}
    for name2,pol in policies.items():
        rr=R(pol)
        u,v,err=advance(clean,np.eye(1,N**3,0,dtype=np.int64).reshape((N,N,N))*S,0,rr)
        interval=moment_bounds(u,v,err,2)
        ex=exact_joint_fidelity(rr)
        assert F(interval['fidelity_lower_exact'])<=ex<=F(interval['fidelity_upper_exact'])
        ref[name2]=str(ex)
    print(name,'local_information_gain',float(gain),'two_record_MAP_table',policies['TWO_MAP'],flush=True)
    L=idle_matrix(pi,1)
    rows={}
    # Both fixed gap-2 controller and model-tracked posterior rules
    # at the same update cadence, plus every-injection QN076.
    # All block policies use the exact same physical slots.
    modes=('NONE','EVERY','LAST','AGREE','SINGLE_MAP','TWO_MAP','SINGLE_HAZARD','TWO_HAZARD')
    for mode in modes:
        for latency in ((0,1) if mode in ('LAST','AGREE','TWO_MAP','TWO_HAZARD') else (0,)):
            u=clean.copy();v=np.zeros((N,N,N),dtype=np.int64);v[0,0,0]=S
            err=0;changes=0;last=None
            localgains=[];history={}
            for n in range(2,max(horizons)+1,2):
                if mode=='EVERY':
                    u,v,err=advance(u,v,err,U)
                    u,v,err=advance(u,v,err,U)
                else:
                    if mode in ('NONE','LAST','AGREE'):pol=policies[mode]
                    else:
                        w=posterior_tables(P,u)
                        pol=decision(w,mode,c if 'HAZARD' in mode else None)
                        if mode=='TWO_MAP':
                            g=clean_score(w,pol)-clean_score(w,decision(w,'SINGLE_MAP'))
                            assert g>=0
                            localgains.append(F(g,int(u.sum())*D**2))
                    if pol!=last:changes+=1;last=pol
                    u,v,err=advance(u,v,err,R(pol))
                if latency:
                    u,v,err=directed_idle(u,v,err,L)
                if n in horizons:
                    r=moment_bounds(u,v,err,n)
                    r.update({"policy":mode,"extra_pair_CNOTs":0,
                              "extra_quantum_measurements":0,"extra_physical_feedback_X_gates":0,
                              "added_idle_ticks":latency*n//2,"policy_table_changes":changes,
                              "maximum_local_information_gain_for_retained_prior":float(max(localgains,default=F(0)))})
                    history[str(n)]=r
                    print(name,mode,'idle',latency,'n',n,round(r['fidelity_lower'],12),flush=True)
            rows[f'{mode}_idle{latency}']=history
    summaries={}
    for n in horizons:
        cc={k:r[str(n)] for k,r in rows.items() if k.endswith('idle0')}
        prior=[cc[k] for k in ('NONE_idle0','EVERY_idle0','LAST_idle0')]
        best_prior=max(F(r['fidelity_upper_exact']) for r in prior)
        best_key=max(cc,key=lambda k:F(cc[k]['fidelity_lower_exact']))
        best=cc[best_key]
        # Compare two-record Bayesian rules to their respective
        # one-record Bayesian controls, as well as the QN076 baseline.
        diffs={}
        for two,one in (('TWO_MAP','SINGLE_MAP'),('TWO_HAZARD','SINGLE_HAZARD')):
            lo=F(cc[two+'_idle0']['fidelity_lower_exact'])-F(cc[one+'_idle0']['fidelity_upper_exact'])
            hi=F(cc[two+'_idle0']['fidelity_upper_exact'])-F(cc[one+'_idle0']['fidelity_lower_exact'])
            diffs[two]={"gain_lower_exact":str(lo),"gain_upper_exact":str(hi),
                         "gain_lower":float(lo),"gain_upper":float(hi),"positive_gain_certified":lo>0}
        summaries[str(n)]={"best_tested_policy":best_key,"best_fidelity_lower":best['fidelity_lower'],
            "best_QN076_control_upper":float(best_prior),
            "best_gain_over_QN076_controls_lower_exact":str(F(best['fidelity_lower_exact'])-best_prior),
            "target":str(target),"target_met":F(best['fidelity_lower_exact'])>=target,
            "equal_cadence_temporal_vs_single":diffs}
        print(name,'SUMMARY',n,summaries[str(n)],flush=True)
    return {"gate_rate":str(pg),"idle_rate":str(pi),"readout_rate":str(pr),
            "QN076_noise_model":pg==pr,"lane_independent_replays":checks,
            "two_time_exact_reference":ref,"local_clean_information_gain_exact":str(gain),
            "local_clean_information_gain":float(gain),"arbitrary_prior_refinement_checks":tests,
            "initial_policy_tables":policies,"physical_virtual_trace_checks":trace_check(policies['TWO_MAP']),
            "complement_control":complement_control(E,D),"distinct_pair_policy_matrices":len(cache),
            "results":rows,"summary":summaries}

def two_time_negative_control():
    # Two bad global phase discrepancies must destroy the first
    # moment even when their XOR across time is zero.
    p=[F(1),F(0),F(0),F(0)]
    for _ in range(2):
        p=[(p[(j-1)%4]+p[(j+1)%4])/2 for j in range(4)]
    assert p==[F(1,2),F(0),F(1,2),F(0)]
    assert p[0]-p[2]==0
    # Compare a literal four-label three-group sum with the XOR
    # convolution used by the global transfer, on nontrivial laws.
    laws=[[F(1,10),F(2,10),F(3,10),F(4,10)],
          [F(1,4)]*4,[F(4,10),F(3,10),F(2,10),F(1,10)]]
    direct=[F(0)]*4
    for a,b,c in product(range(4),repeat=3):
        direct[a^b^c]+=laws[0][a]*laws[1][b]*laws[2][c]
    x={0:F(1)}
    for law in laws:x=xor_convolve(x,dict(enumerate(law)))
    assert direct==[x[i] for i in range(4)]
    return {"two_odd_time_discrepancies_first_moment_exact":"0",
            "incorrect_time_XOR_would_predict":"1",
            "literal_three_group_label_paths":64}

def main():
    report={"checkpoint":"QN077","status":"PASS","exact_integer_transition_and_directed_bounds":True,
            "all_modeled_fault_orders_included":True,"record_geometry":record_certificate(),
            "limb_integer_controls":limb_controls(),"two_time_parity_control":two_time_negative_control(),"cases":{},
            "additional_quantum_operations_for_temporal_inference":0,
            "physical_validation_claim":False,"global_optimality_claim":False,
            "general_noncommuting_gate_claim":False}
    cases=[
      ('weak',F(1,10000),F(1,1000000),F(1,10000),(32,96),F(999,1000)),
      ('moderate',F(1,1000),F(1,100000),F(1,1000),(16,32,64),F(99,100)),
      ('readout_dominated',F(1,10000),F(1,1000000),F(1,100),(16,32),F(99,100)),
      ('noiseless',F(0),F(0),F(0),(4,),F(1)),
    ]
    for name,pg,pi,pr,h,t in cases:
        report['cases'][name]=run_case(name,pg,pi,pr,h,t)
    for runs in report['cases']['noiseless']['results'].values():
        assert all(F(r['fidelity_lower_exact'])==1 for r in runs.values())
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN077 — Temporal geometric inference',flush=True)
if __name__=='__main__':main()
