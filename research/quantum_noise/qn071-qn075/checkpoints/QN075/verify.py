"""QN075 -- All-order targeted residual recovery and cadence.

Reuses QN074's exact factorized injection transfer (source SHA256
ef2f8c7fd78e1c1f23910e2fb3eaac47efd196c137c8f3e1583af9270cb36c30).
New recovery is a deliberately narrower architecture: three independent
parallel triple-ZZ syndrome engines. Each has a meter; only X syndrome
is corrected; residual Z parity is retained. Every branch of the
specified recovery, including noisy feedback and padded idle slots,
has an exact rational transition matrix. No per-gadget fault truncation.
Virtual phase-frame discrepancy survival moment remains QN074's.

Resource preparation and final decoding are ideal. Independent pair-level
noise, commuting positive-T sequence, fixed synchronized clock.
Only the new targeted recovery is analyzed at all orders, not the QN072
cat/full-syndrome controller. No hardware or FT-threshold claim.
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


# ---- New targeted recovery geometry ------------------------------------
# Linear state for one ZZ meter: data X bits 0..2, data Z parity bit 3,
# meter X/Z bits 4/5, readout toggle bit 6. Data Z parity suffices:
# Z on the meter propagates to the control's Z and flips that parity.
# Each Pauli error inserted after a location adds an XOR mask.
def dx(q):return 1<<q if q<3 else 16
def dz(q):return 8 if q<3 else 32

def site_options(q,p):
    return [(0,1-p),(dx(q),p/3),(dz(q),p/3),(dx(q)^dz(q),p/3)]

def gate_options(a,b,p):
    out=[(0,1-p)]
    u=[0,dx(a),dz(a),dx(a)^dz(a)]
    v=[0,dx(b),dz(b),dx(b)^dz(b)]
    for i,j in product(range(4),repeat=2):
        if i or j:out.append((u[i]^v[j],p/15))
    return out

def cn_transform(k,a):
    if k&(1<<a):k^=16
    if k&32:k^=8
    return k

def zz_slots(a,b,pg,pi):
    # Parallel groups: in a local four-pair group, a meter is prepared,
    # coupled to its two data controls, then measured. Every clock tick
    # has one gate/readout and idles on all remaining *active* data.
    # A return entry (None, branches) denotes a noisy location;
    # (control, None) denotes an ideal CNOT before its noisy location.
    slots=[(None,site_options(3,pg))]
    slots += [(None,site_options(q,pi)) for q in range(3)]
    for c in (a,b):
        slots += [(c,None),(None,gate_options(c,3,pg))]
        slots += [(None,site_options(q,pi)) for q in range(3) if q!=c]
    slots += [(None,[(0,1-pg),(64,pg)])]
    slots += [(None,site_options(q,pi)) for q in range(3)]
    assert sum(opts is not None for _,opts in slots)==14
    return slots

def add_options(a,options):
    out=defaultdict(F)
    for k,w in a.items():
        if not w:continue
        for e,p in options:
            if p:out[k^e]+=w*p
    return dict(out)

def projected(k):
    # Public state numbering inherited from QN074.
    return 2*(k&7)+((k>>3)&1),((k>>4)^(k>>6))&1

def zz_direct(a,b,pg,pi,initial):
    x,z=divmod(initial,2)
    P={x|(z<<3):F(1)}
    for c,opts in zz_slots(a,b,pg,pi):
        if opts is None:P={cn_transform(k,c):w for k,w in P.items()}
        else:P=add_options(P,opts)
    out=defaultdict(F)
    for k,w in P.items():out[projected(k)]+=w
    return dict(out)

def zz_factor(a,b,pg,pi):
    # Independent construction: propagate each individual location's
    # Pauli branch through its ideal suffix, then XOR-convolve the
    # resulting distributions. Linearity accounts for every subset of
    # simultaneous faults, not just the listed one-location effects.
    slots=zz_slots(a,b,pg,pi)
    P={0:F(1)}
    count=0
    for t,(c,opts) in enumerate(slots):
        if opts is None:continue
        o=defaultdict(F)
        for k,w in opts:
            for cc,ll in slots[t+1:]:
                if ll is None:k=cn_transform(k,cc)
            i,s=projected(k)
            o[i|(s<<4)]+=w;count+=1
        P=xor_convolve(P,o)
    M=np.full((2,N,N),F(0),dtype=object)
    for i in range(N):
        x=i//2
        s=((x>>a)^(x>>b))&1
        for k,w in P.items():
            M[s^(k>>4),i,i^(k&15)]+=w
        direct=zz_direct(a,b,pg,pi,i)
        for j,r in product(range(N),range(2)):
            assert M[r,i,j]==direct.get((j,r),0)
        assert sum(M[:,i,:].flat)==1
    return M,count

def int_matrix(m):
    D=lcm(*(F(x).denominator for x in m.flat))
    return np.array([int(F(x)*D) for x in m.flat],dtype=object).reshape(m.shape),D

def data_layer(pg,pi,active=None):
    # One aligned data-only layer. If active is specified, its ideal
    # X is applied and a Pauli follows at pg; spectators idle at pi.
    out={0:F(1)}
    for q in range(3):
        out=xor_convolve(out,dict(site_options(q,pg if q==active else pi)))
    M=np.full((N,N),F(0),dtype=object)
    for i in range(N):
        y=i if active is None else i^(2<<active)
        for k,w in out.items():
            r,_=projected(k)
            M[i,y^r]+=w
    assert all(sum(row)==1 for row in M)
    return int_matrix(M)

def matmul(A,B):
    a,d=A;b,e=B
    return a@b,d*e

def matpow(A,n):
    x=(np.eye(N,dtype=object),1)
    # Convert the eye's floating values to actual Python integers.
    x=(x[0].astype(np.int64).astype(object),1)
    while n:
        if n&1:x=matmul(x,A)
        A=matmul(A,A);n>>=1
    return x

# Syndrome order r=2*s01+s02; correction site when data X weight <=1.
SITE={0:None,1:2,2:1,3:0}

def build_group(pg,pi):
    a,checks1=zz_factor(0,1,pg,pi)
    b,checks2=zz_factor(0,2,pg,pi)
    a,da=int_matrix(a);b,db=int_matrix(b)
    R={2*s+t:(a[s]@b[t],da*db) for s,t in product(range(2),repeat=2)}
    assert np.all(sum((m for m,d in R.values()),np.zeros((N,N),dtype=object)).sum(axis=1)==da*db)
    idle=data_layer(pg,pi)
    pad=matpow(idle,8)  # one two-ZZ round = 8 clock ticks
    fb={s:data_layer(pg,pi,q) for s,q in SITE.items()}
    return R,idle,pad,fb,{"independent_exact_ZZ_transition_checks":2*2*N*N,
                        "single_location_suffix_branches":checks1+checks2}

def branches(R,pad,policy):
    # Branch-conditioned matrices, query count, correction label.
    # Each path lasts exactly policy-dependent # rounds: stopped
    # groups are padded with independent data idle slots.
    for r,A in R.items():
        if policy=="ONE":
            yield A,1,r
        elif policy=="AGREE2":
            for s,Bb in R.items():
                yield matmul(A,Bb),2,s if s==r else 0
        elif policy=="MAJ3":
            for s,Bb in R.items():
                for t,C in R.items():
                    yield matmul(matmul(A,Bb),C),3,(r&s)|(r&t)|(s&t)
        elif policy=="ZERO_FAST3":
            if r==0:
                yield matmul(A,matpow(pad,2)),1,0
                continue
            for s,Bb in R.items():
                AB=matmul(A,Bb)
                if s==0 or s==r:
                    yield matmul(AB,pad),2,s
                    continue
                for t,C in R.items():
                    # No correction on unresolved disagreement. It
                    # is not discarded, and its residual is retained.
                    yield matmul(AB,C),3,t if t==s else 0
        else:raise ValueError(policy)

def group_recovery(group,policy):
    R,idle,pad,fb,audit=group
    terms=[]
    for M,n,r in branches(R,pad,policy):
        mat,den=matmul(matmul(idle,M),fb[r])
        terms.append((mat,den,n,r))
    D=lcm(*(d for _,d,_,_ in terms))
    out=np.zeros((N,N),dtype=object)
    cz=np.zeros(N,dtype=object)
    fx=np.zeros(N,dtype=object)
    for m,d,n,r in terms:
        v=m*(D//d)
        out+=v
        rows=v.sum(axis=1)
        cz+=4*n*rows
        fx+=int(r!=0)*rows
    assert np.all(out>=0) and np.all(out.sum(axis=1)==D)
    assert np.all(cz>=4*D) and np.all(cz<=({"ONE":4,"AGREE2":8,"MAJ3":12,"ZERO_FAST3":12}[policy])*D)
    assert np.all(fx>=0) and np.all(fx<=D)
    # The all-order matrices are exact; fixed-point conversion only
    # creates a certified rounding deficit, not fault-order truncation.
    m=np.array([[int(w)*S//D for w in row] for row in out],dtype=np.int64)
    deficit=int(np.max(S-m.sum(axis=1)))
    assert 0<=deficit<N
    C=tuple(F(int(w),D) for w in cz)
    X=tuple(F(int(w),D) for w in fx)
    return {"exact":out,"den":D,"fixed":m,"deficit":deficit,
            "cost":C,"feedback":X,"paths":len(terms),
            "ticks":2+8*{"ONE":1,"AGREE2":2,"MAJ3":3,"ZERO_FAST3":3}[policy]}

def apply_recovery(u,v,err,R):
    # Each independently controlled group acts on its own triple;
    # clock padding means independence holds even with variable queries.
    m=R["fixed"]
    u,l=floor_contract(u,m,0)
    for axis in range(3):
        v,l=floor_contract(v,m,axis)
        err+=R["deficit"]+l
    assert int(v.sum())<=S and int(u.sum())<=S
    return u,v,err

def local_cost(u,R):
    # Inputs are lower subprobabilities; do not normalize.
    mass=F(int(u.sum()),S)
    a=3*sum(F(int(w),S)*c for w,c in zip(u,R["cost"]))
    b=a+3*(1-mass)*max(R["cost"])
    assert a<=b
    x=3*sum(F(int(w),S)*c for w,c in zip(u,R["feedback"]))
    y=x+3*(1-mass)*max(R["feedback"])
    return a,b,x,y

def run_schedule(m,deficit,n,gap,R=None):
    u=np.zeros(N,dtype=np.int64);u[0]=S
    v=np.zeros((N,N,N),dtype=np.int64);v[0,0,0]=S
    err=0;c0=c1=F(9*n);f0=f1=F(0)
    rounds=0;ticks=0
    for k in range(1,n+1):
        u=local_step(u,m)
        v,e=propagate_even(v,m,deficit);err+=e
        if R is not None and k<n and k%gap==0:
            a,b,x,y=local_cost(u,R)
            c0+=a;c1+=b;f0+=x;f1+=y
            u,v,err=apply_recovery(u,v,err,R)
            rounds+=1;ticks+=R["ticks"]
    result=moment_bounds(u,v,err,n)
    del result["counted_pair_CNOTs"]
    result.update({"interval":gap,"intermediate_recoveries":rounds,
                   "pair_CNOT_lower_exact":str(c0),"pair_CNOT_upper_exact":str(c1),
                   "pair_CNOT_lower":float(c0),"pair_CNOT_upper":float(c1),
                   "feedback_X_lower_exact":str(f0),"feedback_X_upper_exact":str(f1),
                   "parallel_recovery_clock_ticks":ticks})
    return result

def exact_two_injection_reference(M,D,R):
    # Full phase register with exact big-integer recovery in the middle.
    # No first-moment compression or fixed point here.
    states=[np.zeros((N,N,N),dtype=object) for _ in range(4)]
    states[0][0,0,0]=1;den=1
    for n in (1,2):
        out=[np.zeros_like(states[0]) for _ in range(4)]
        for d,a in enumerate(states):
            if not np.any(a):continue
            e,o=exact_parity_transition(a,M)
            out[d]+=2*e;out[(d-1)%4]+=o;out[(d+1)%4]+=o
        den*=2*D**3;states=out
        if n==1:
            for d,a in enumerate(states):
                for axis in range(3):a=exact_contract(a,R["exact"],axis)
                states[d]=a
            den*=R["den"]**3
        assert sum(int(a.sum()) for a in states)==den
    val=0
    for d,a in enumerate(states):
        for i,j,k in product(range(N),repeat=3):
            if XGOOD[i,j,k]:
                z=int(i%2+j%2+k%2>=2)
                val+=int(a[i,j,k])*(2,1,0,1)[(d+2*z)%4]
    return F(val,2*den)

def ideal_controls():
    group=build_group(F(0),F(0));rs={}
    for p in ("ONE","AGREE2","MAJ3","ZERO_FAST3"):
        R=group_recovery(group,p)
        for i in range(N):
            x,z=divmod(i,2)
            # An X correction always maps to the majority codeword.
            # Any Z parity remains: no implicit full decoder.
            j=2*(7*MAJ[x])+z
            assert R["exact"][i,j]==R["den"]
            assert sum(R["exact"][i])==R["den"]
        rs[p]={"status":"PASS","all_16_input_classes":True,
               "zero_noise_Z_parity_preserved":True,
               "clean_input_group_CNOTs":str(R["cost"][0])}
    print("ideal_targeted_recovery",rs,flush=True)
    return rs

from functools import lru_cache

@lru_cache(None)
def prepare_case(pg,pi):
    lane,M,D,m,deficit,lc=local_matrices(pg,pi)
    group=build_group(pg,pi)
    policies=("ONE","AGREE2","ZERO_FAST3")
    Rs={p:group_recovery(group,p) for p in policies}
    audit={}
    for p,R in Rs.items():
        # Cross-check full phase register for one recovery and two
        # injections. This includes all recovery noise locations.
        exact=exact_two_injection_reference(M,D,R)
        r=run_schedule(m,deficit,2,1,R)
        assert F(r["fidelity_lower_exact"])<=exact<=F(r["fidelity_upper_exact"])
        audit[p]={"branch_paths":R["paths"],"exact_row_normalization":True,
                  "clock_ticks_per_recovery":R["ticks"],
                  "integer_matrix_denominator_bits":R["den"].bit_length(),
                  "exact_four_phase_crosscheck":str(exact),
                  "all_fault_orders":True}
    return m,deficit,lc,group,Rs,audit

def scan(name,pg,pi,n,target,gaps,previous=None):
    m,deficit,lc,group,Rs,audit=prepare_case(pg,pi)
    print(name,"block_audit",group[-1],flush=True)
    base=run_schedule(m,deficit,n,n)
    base["policy"]="NONE";rows=[base]
    if previous is not None and str(n) in previous.get("snapshots",{}):
        old=previous["snapshots"][str(n)]
        assert F(old["fidelity_lower_exact"])==F(base["fidelity_lower_exact"])
        assert F(old["fidelity_upper_exact"])==F(base["fidelity_upper_exact"])
        base["QN074_exact_interval_replay"]=True
    print(name,"NONE",n,{k:base[k] for k in ("fidelity_lower","fidelity_upper","pair_CNOT_upper")},flush=True)
    for p,R in Rs.items():
        for gap in gaps:
            r=run_schedule(m,deficit,n,gap,R);r["policy"]=p
            # Certify an actual gain, not merely a higher lower bound.
            gl=F(r["fidelity_lower_exact"])-F(base["fidelity_upper_exact"])
            gu=F(r["fidelity_upper_exact"])-F(base["fidelity_lower_exact"])
            r.update({"gain_lower_exact":str(gl),"gain_upper_exact":str(gu),
                      "gain_lower":float(gl),"gain_upper":float(gu),
                      "advantage_certified":gl>0})
            rows.append(r)
            print(name,p,gap,{k:r[k] for k in ("fidelity_lower","fidelity_upper","gain_lower","pair_CNOT_upper","parallel_recovery_clock_ticks")},flush=True)
    feasible=[r for r in rows if F(r["fidelity_lower_exact"])>=target]
    sel=min(feasible,key=lambda r:F(r["pair_CNOT_upper_exact"])) if feasible else None
    # Strongest finite-library statement: selected upper cost must be
    # strictly below all other not-certified-infeasible lower costs.
    unique=False
    if sel:
        others=[r for r in rows if r is not sel and F(r["fidelity_upper_exact"])>=target]
        unique=all(F(sel["pair_CNOT_upper_exact"])<F(r["pair_CNOT_lower_exact"]) for r in others)
    if not sel:
        status="ALL_TESTED_INFEASIBLE" if all(F(r["fidelity_upper_exact"])<target for r in rows) else "FALLBACK_TARGET_NOT_CERTIFIED"
    else:status="CERTIFIED_LIBRARY_COST_MINIMUM" if unique else "CERTIFIED_FEASIBLE_LOWEST_UPPER_COST"
    best=max(rows,key=lambda r:F(r["fidelity_lower_exact"]))
    summary={"target":str(target),"injections":n,"status":status,
             "selection":None if sel is None else {k:sel[k] for k in ("policy","interval","fidelity_lower","pair_CNOT_upper")},
             "best_fidelity_schedule":{k:best[k] for k in ("policy","interval","fidelity_lower","pair_CNOT_upper")},
             "no_recovery_certified_below_target":F(base["fidelity_upper_exact"])<target,
             "strict_advantage_cases":sum(bool(r.get("advantage_certified")) for r in rows)}
    print("selection",name,summary,flush=True)
    return {"gate_rate":str(pg),"idle_rate":str(pi),"audit":audit,
            "block_audit":group[-1],"independent_lane_checks":lc,
            "results":rows,"summary":summary}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--qn074",default="../QN074/verification.json")
    args=ap.parse_args()
    prior=None
    if Path(args.qn074).is_file():
        old=json.loads(Path(args.qn074).read_text())
        assert old["checkpoint"]=="QN074" and old["status"]=="PASS"
        prior=old["results"]
    print("geometry",record_certificate(),"limb_checks",limb_controls(),flush=True)
    ideal=ideal_controls()
    cases=(("weak",F(1,10000),F(1,1000000),96,F(999,1000),(4,12,16,24,28,32,36,40,48)),
           ("moderate_boundary",F(1,1000),F(1,100000),29,F(99,100),(7,10,12,14,15,16,20)),
           ("moderate",F(1,1000),F(1,100000),32,F(99,100),(2,4,8,16)),
           ("moderate_long",F(1,1000),F(1,100000),64,F(99,100),(4,8,16,32)),
           ("strong",F(1,100),F(1,1000),12,F(99,100),(1,2,3,6)))
    results={}
    for name,pg,pi,n,target,gaps in cases:
        prev=prior.get("moderate" if name in ("moderate_long","moderate_boundary") else name) if prior else None
        results[name]=scan(name,pg,pi,n,target,gaps,prev)
    report={"checkpoint":"QN075","status":"PASS",
            "ideal_controls":ideal,"all_order_targeted_recovery":True,
            "all_order_injection":True,"full_QN072_cat_recovery_all_order_claim":False,
            "data_pairs":9,"parallel_meter_pairs":3,
            "noisy_locations_per_local_ZZ_query":14,
            "two_ZZ_queries_per_local_round":True,
            "targeted_recovery_peak_physical_qubits":24,
            "injection_peak_physical_qubits_excluding_factory":36,
            "residual_Z_tracked_not_corrected_during_computation":True,
            "synchronized_adaptive_idle_padding_included":True,
            "conditional_feedback_faults_included":True,
            "ideal_final_decoder_not_costed":True,
            "fresh_ideal_magic_resource":True,"physical_validation_claim":False,
            "commuting_T_only":True,"no_global_schedule_optimum_claim":True,
            "results":results}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN075 — All-order targeted residual recovery and cadence",flush=True)
if __name__=="__main__":main()
