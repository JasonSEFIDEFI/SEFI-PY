"""QN079 -- Noise-adaptive geometric recovery selection.
Source: QN078 SHA256 92cbb8bc1d828ff54595199bddd319589142e1944c5635f9d201718f2cab795b.

A fixed finite library of classical recovery-memory controllers is
selected using exact bounds over a supplied noise box. For each
categorical fault location with rate p in [l,h], use the normalized
dominating law q=h/(1+h-l). Every path likelihood is at most
the reference likelihood multiplied by the product of 1+h-l.
Thus any nonnegative path loss (entanglement infidelity, expected
classical updates) has an exact upper bound even if rates vary by
location or injection anywhere within the box. All conditional
nonidentity Pauli choices remain uniform as in QN078. The reference
uses homogeneous q and retains all modeled fault orders. We also
compute a separate coupling bound, choose the stronger certificate,
and use q itself as a legal witness to exclude infeasible candidates.

Only the stated finite controller library and cost ordering are
covered. Calibration intervals are inputs, not estimates inferred
from records. No hardware or general fault-tolerance claim.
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
    64*B**2=2**58; mixed sum <=2**59. No float is used.
    Return result and an upper bound (in S^-1 units) on mass
    lost by the directed floor; each nonzero remainder costs <1.
    """
    if not np.any(v):return np.zeros_like(v),0
    v=np.moveaxis(v,axis,-1)
    shape=v.shape
    n=m.shape[0]
    assert m.shape==(n,n) and n<=64
    v=v.reshape(-1,n)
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


def mems(depth):
    return [(0,0)]+[(s,k) for k in range(1,depth) for s in MASKS[1:]]

def key(state):
    i,s,k=state;x,z=divmod(i,2)
    return (z,x.bit_count(),k,int(bool(x&s)))

def orbit_space(memory):
    states=[(i,s,k) for i in range(N) for s,k in memory]
    keys=sorted({key(st) for st in states})
    lookup={a:b for b,a in enumerate(keys)}
    ids=np.array([lookup[key(st)] for st in states])
    groups=[np.flatnonzero(ids==a).tolist() for a in range(len(keys))]
    return states,keys,ids,groups,{st:i for i,st in enumerate(states)}

def policy(mode,stage=0,table=None):
    def decide(s,k,r):
        if mode=='NONE':return 0,0,0
        if mode=='RUN1':return r,0,0
        if mode=='BLOCK2':
            if stage==0:return 0,r,int(bool(r))
            return (r if r==s else 0),0,0
        if mode=='PREDICT':
            a=table[(s,r)]
            return (a,0,0) if a else (0,r,int(bool(r)))
        if mode=='BRIDGE2':
            # Allow at most one intervening zero between confirmations.
            if r and r==s:return r,0,0
            if r:return 0,r,1
            if s and k==1:return 0,s,2
            return 0,0,0
        if mode=='STICKY2':
            if r and r==s:return r,0,0
            if r:return 0,r,1
            return 0,s,k
        depth=int(mode[-1])
        if not r:return 0,0,0
        if r!=s:return 0,r,1
        if k+1==depth:return r,0,0
        return 0,r,k+1
    return decide

def build_full(E,space,controller):
    states,keys,ids,groups,find=space
    dim=len(states)
    M=np.zeros((2,dim,dim),dtype=object);counts=np.zeros(dim,dtype=object)
    for row,(i,s,k) in enumerate(states):
        for r in MASKS:
            action,ns,nk=controller(s,k,r)
            assert action in MASKS and (ns==0)==(nk==0)
            for m,j in product(range(2),range(N)):
                p=E[IDX[r],m,i,j]
                col=find[(j^(2*action),ns,nk)]
                M[m,row,col]+=p
                if action:counts[row]+=p
    return M,counts

def lump(M,counts,space,D):
    states,keys,ids,groups,find=space
    n=len(keys);L=np.zeros((M.shape[0],n,n),dtype=object)
    C=np.zeros(n,dtype=object);checks=0
    for a,g in enumerate(groups):
        # Direct aggregation by target orbit, compared for EVERY source
        # representative: exact strong lumpability, separately per flag.
        for q,row in enumerate(g):
            agg=np.zeros((M.shape[0],n),dtype=object)
            for col,b in enumerate(ids):agg[:,b]+=M[:,row,col]
            if q==0:L[:,a,:]=agg;C[a]=counts[row]
            else:assert np.array_equal(L[:,a,:],agg) and C[a]==counts[row]
            checks+=M.shape[0]*n+1
    assert np.all(L.sum(axis=(0,2))==D)
    m=np.array(L*S//D,dtype=np.int64)
    deficit=int(max(S-m.sum(axis=(0,2))))
    assert 0<=deficit<M.shape[0]*n
    return {"exact":L,"D":D,"fixed":m,"deficit":deficit,
            "full":M,"count":C,"checks":checks}

def compile_policy(E,D,space,controller,latency=0,pi=F(0)):
    M,counts=build_full(E,space,controller)
    assert np.all(M.sum(axis=(0,2))==D)
    assert all(0<=r<=D for r in counts)
    R=lump(M,counts,space,D)
    if latency:
        states,keys,ids,groups,find=space
        A=idle_matrix(pi,latency)
        # Idle noise occurs after each controller decision. Memory is
        # unchanged, but hidden X and Z may change. Same tick for all
        # groups, independent noise at each pair.
        L=np.zeros((1,len(states),len(states)),dtype=object)
        for row,(i,s,k) in enumerate(states):
            for j in range(N):L[0,row,find[(j,s,k)]]=A['exact'][i,j]
        idle=lump(L,np.zeros(len(states),dtype=object),space,A['D'])
        # Accounting: counts have denominator D before the added idle.
        R['idle']=idle
    return R

def initial(space):
    states,keys,ids,groups,find=space
    n=len(keys);a=int(ids[find[(0,0,0)]])
    u=np.zeros(n,dtype=np.int64);u[a]=S
    v=np.zeros((n,n,n),dtype=np.int64);v[a,a,a]=S
    z=np.array([k[0] for k in keys],dtype=np.int64)
    x=np.array([int(k[1]>=2) for k in keys],dtype=np.int64)
    good=(x[:,None,None]^x[None,:,None]^x[None,None,:])==0
    sign=good*(1-2*((z[:,None,None]+z[None,:,None]+z[None,None,:])>=2))
    return u,v,x,sign

def bounds(u,v,x,sign,err,n,cu,cl):
    p=sum(int(u[i]) for i in range(len(u)) if not x[i])
    q=sum(int(u[i]) for i in range(len(u)) if x[i])
    good=F(p**3+3*p*q*q,S**3)
    lost=1-F((p+q)**3,S**3)
    mom=F(int((v*sign).sum()),S);e=F(err,S)
    lo=max(F(0),(good+mom-e)/2);hi=min(F(1),(good+lost+mom+e)/2)
    assert 0<=lo<=hi<=1
    return {"injections":n,"fidelity_lower_exact":str(lo),"fidelity_upper_exact":str(hi),
            "fidelity_lower":float(lo),"fidelity_upper":float(hi),"interval_width":float(hi-lo),
            "frame_updates_lower_exact":str(cl),"frame_updates_upper_exact":str(cu),
            "mean_frame_updates_upper":float(cu),"counted_pair_CNOTs":9*n,
            "additional_pair_CNOTs":0,"extra_quantum_measurements":0,
            "extra_physical_feedback_X_gates":0}

def advance(u,v,err,R,cl,cu):
    # Counts on the exact local state law. Directed lower u plus
    # missing mass times worst possible 1 correction per group.
    count=F(3*sum(int(u[i])*int(R['count'][i]) for i in range(len(u))),S*R['D'])
    cl+=count;cu+=count+3*(1-F(int(u.sum()),S))*F(int(max(R['count'])),R['D'])
    u,_=floor_contract(u,R['fixed'].sum(axis=0),0)
    v,l=propagate_even(v,R['fixed'],R['deficit']);err+=l
    if 'idle' in R:
        I=R['idle'];u,_=floor_contract(u,I['fixed'][0],0)
        for axis in range(3):
            v,l=floor_contract(v,I['fixed'][0],axis);err+=l+I['deficit']
    return u,v,err,cl,cu

def exact_reference(sequence,space):
    # Independent full augmented microscopic local path law, with
    # entire discrepancy history retained. Then convolve three
    # local histories explicitly. No quotient or tensor certificate.
    states,keys,ids,groups,find=space
    check={(0,0,0):1}
    local={0:np.eye(1,len(states),find[(0,0,0)],dtype=object).ravel()}
    den=1
    for t,R in enumerate(sequence):
        nxt={}
        for h,a in local.items():
            for m in range(2):
                v=a@R['full'][m]
                if 'idle' in R:v=v@R['idle']['full'][0]
                nxt[h|(m<<t)]=v
        local=nxt;den*=R['D']*(R['idle']['D'] if 'idle' in R else 1)
    L=defaultdict(int)
    for h,a in local.items():
        for i,(st,s,k) in enumerate(states):
            x,z=divmod(st,2);L[h,MAJ[x],z]+=int(a[i])
    assert sum(L.values())==den
    combined={(0,0,0):1}
    for _ in range(3):
        out=defaultdict(int)
        for (h,x,z),a in combined.items():
            for (hh,xx,zz),b in L.items():out[h^hh,x^xx,z+zz]+=a*b
        combined=out
    assert sum(combined.values())==den**3
    total=0
    for (h,x,z),a in combined.items():
        if x==0:total+=a*(1 if h else 2*int(z<2))
    return F(total,2*den**3)

def direct_block_crosscheck(E,D,space,seq):
    # Verify BLOCK2 microscopic reduction equals the QN077 exact
    # two-observation agreement matrix from all empty-memory states.
    states,keys,ids,groups,find=space
    checks=0
    for m1,m2 in product(range(2),repeat=2):
        c=seq[0]['full'][m1]@seq[1]['full'][m2]
        ref=np.zeros((N,N),dtype=object)
        for a,b in product(MASKS,repeat=2):
            A=E[IDX[a],m1]@E[IDX[b],m2]
            action=b if a==b else 0
            for j in range(N):ref[:,j^(2*action)]+=A[:,j]
        for i,j in product(range(N),repeat=2):
            assert c[find[(i,0,0)],find[(j,0,0)]]==ref[i,j];checks+=1
        for i in range(N):
            assert sum(c[find[(i,0,0)],find[(j,0,0)]] for j in range(N))==sum(ref[i])
    return checks

def frame_trace(mode,space,tables):
    # Literal independent physical Pauli-mask replay: never physically
    # update the frame. Relabel the raw readouts by its tracked value.
    rng=np.random.default_rng(78077);checks=0
    for _ in range(16):
        physical=eff=frame=0;s=k=0
        for t in range(32):
            dx,rx=map(int,rng.integers(0,8,size=2));w=int(rng.integers(0,2))
            raw=7*w^physical^rx;adj=raw^frame
            assert residual(adj)==residual(eff^rx)
            assert MAJ[adj]==w^MAJ[eff^rx]
            pol=policy(mode,t%2,tables[t%len(tables)] if mode=='PREDICT' else None)
            a,s,k=pol(s,k,residual(adj))
            physical^=dx;eff^=dx^a;frame^=a
            assert physical^frame==eff;checks+=1
    return checks

def simulate(E,D,pi,mode,nmax,horizons,latency=0):
    depth=1 if mode in ('RUN1','NONE') else int(mode[-1]) if mode.startswith('RUN') else 3 if mode=='BRIDGE2' else 2
    space=orbit_space(mems(depth))
    states,keys,ids,groups,find=space
    u,v,x,sign=initial(space);err=0;cu=cl=F(0);seq=[];cache={};tables=[];pred_gains=[]
    results={};exact_checks={};nmax=max(nmax,3)
    for t in range(nmax):
        if mode=='BLOCK2':label=t%2;table=None
        else:label=0;table=None
        if label not in cache:
            cache[label]=compile_policy(E,D,space,policy(mode,t%2,table),latency,pi)
        R=cache[label]
        u,v,err,cl,cu=advance(u,v,err,R,cl,cu)
        n=t+1
        row=bounds(u,v,x,sign,err,n,cu,cl)
        if n<=3:seq.append(R)
        if n in (1,2,3):
            ex=exact_reference(seq,space)
            assert F(row['fidelity_lower_exact'])<=ex<=F(row['fidelity_upper_exact'])
            exact_checks[str(n)]=str(ex)
        if n in horizons:
            row['synchronized_added_idle_ticks']=latency*n
            results[str(n)]=row
            print(mode,'idle',latency,'n',n,'states',len(states),'->',len(keys),
                  'F>=',round(row['fidelity_lower'],12),'updates<=',round(row['mean_frame_updates_upper'],5),flush=True)
    block_checks=direct_block_crosscheck(E,D,space,seq) if mode=='BLOCK2' and not latency else 0
    return {"mode":mode,"idle_ticks_per_injection":latency,
            "microscopic_local_states":len(states),"orbit_states":len(keys),
            "full_three_group_state_count":len(states)**3,
            "compressed_three_group_state_count":len(keys)**3,
            "orbit_reduction_factor":len(states)**3/len(keys)**3,
            "exact_lumpability_row_element_checks":sum(R['checks']+(R['idle']['checks'] if latency else 0) for R in cache.values()),
            "exact_full_history_crosschecks":exact_checks,"QN077_BLOCK2_matrix_checks":block_checks,
            "physical_virtual_trace_checks":frame_trace(mode,space,tables),
            "distinct_controller_tables":len(cache),"maximum_predicted_local_hazard_improvement":float(max(pred_gains,default=F(0))),
            "initial_predictive_table":{str(k):v for k,v in tables[0].items()} if tables else None,
            "results":results}


# Parameters are gate failure, pair input/idle failure, and readout
# flip probability, respectively. Conditional nonidentity labels
# have the QN078 uniform distributions.
MODES=('NONE','RUN1','BLOCK2','RUN2','RUN3','RUN4')
BITS={'NONE':0,'RUN1':0,'BLOCK2':2,'RUN2':2,'RUN3':3,'RUN4':4}
ROUND=1<<60

def up(x):
    return F(-((-x.numerator*ROUND)//x.denominator),ROUND)

def envelope(box,n,latency=0):
    assert all(0<=a<=b<=1 for a,b in box)
    counts=(9*n,(27+9*latency)*n,9*n)
    q=tuple(b/(1+b-a) for a,b in box)
    assert all(a<=x<=b for (a,b),x in zip(box,q))
    widths=[b-a for a,b in box]
    C=F(1);overlap=F(1)
    for (a,b),x,w,k in zip(box,q,widths,counts):
        C*=(1+w)**k
        # Uniform nonidentity law means TV between categorical faults
        # with rates p and q is exactly |p-q|. Product coupling also
        # holds if each location's rate is chosen independently.
        overlap*=(1-max(x-a,b-x))**k
    return q,up(C),up(1-overlap),counts

def per_location_proof():
    # Direct checks of exact envelope, all outcomes, several boundary
    # and interior rates. Analytically: p<=h and 1-p<=1-l.
    c=0
    boxes=[(F(0),F(0)),(F(0),F(1)),(F(1),F(1)),(F(1,100),F(3,100)),
           (F(1,1000),F(1001,1000000)),(F(0),F(1,100))]
    for (lo,hi),m in product(boxes,(1,3,15)):
        q=hi/(1+hi-lo);C=1+hi-lo
        assert lo<=q<=hi
        for t in range(5):
            p=lo+(hi-lo)*F(t,4)
            law=[1-p]+[p/m]*m
            ref=[1-q]+[q/m]*m
            assert sum(law)==sum(ref)==1
            for a,b in zip(law,ref):
                assert a<=C*b;c+=1
            assert sum(abs(a-b) for a,b in zip(law,ref))/2==abs(p-q)
    return c

def robust_candidate(r,mode,n,C,delta):
    lo=F(r['fidelity_lower_exact']);hi=F(r['fidelity_upper_exact'])
    nominal_failure=1-lo
    likelihood=max(F(0),1-C*nominal_failure)
    coupling=max(F(0),lo-delta)
    low=max(likelihood,coupling)
    assert low<=lo<=hi
    # Only a local classical X-frame XOR is counted. Global cost is
    # the number of nonzero updates, at most three per injection.
    cc=F(r['frame_updates_upper_exact'])
    cl=F(r['frame_updates_lower_exact'])
    maximum=0 if mode=='NONE' else 3*(n//2) if mode=='BLOCK2' else 3*n
    costhi=min(F(maximum),C*cc,cc+maximum*delta)
    assert cl<=costhi
    return {"mode":mode,"temporal_memory_bits_per_group":BITS[mode],
        "total_temporal_memory_bits":3*BITS[mode],
        "reference_fidelity_lower":float(lo),"reference_fidelity_upper":float(hi),
        "reference_fidelity_lower_exact":str(lo),"reference_fidelity_upper_exact":str(hi),
        "robust_fidelity_lower_exact":str(low),"robust_fidelity_lower":float(low),
        "likelihood_fidelity_lower":float(likelihood),"likelihood_fidelity_lower_exact":str(likelihood),
        "coupling_fidelity_lower":float(coupling),"coupling_fidelity_lower_exact":str(coupling),
        "envelope_beats_coupling":likelihood>coupling,
        # q is itself a member of the box; this upper bound limits
        # the worst-case fidelity, NOT all channels in the box.
        "worst_case_fidelity_upper_witness_exact":str(hi),
        "worst_case_fidelity_upper_witness":float(hi),
        "worst_case_expected_updates_lower_exact":str(cl),
        "worst_case_expected_updates_upper_exact":str(costhi),
        "worst_case_expected_updates_upper":float(costhi),
        "extra_quantum_operations":0,"counted_pair_CNOTs":9*n}

def select(rows,target):
    feasible=[r for r in rows if F(r['robust_fidelity_lower_exact'])>=target]
    infeasible=[r for r in rows if F(r['worst_case_fidelity_upper_witness_exact'])<target]
    bad={r['mode'] for r in infeasible}
    undecided=[r['mode'] for r in rows if r not in feasible and r not in infeasible]
    if not feasible:
        return {"status":'FALLBACK_REQUIRED_LIBRARY_INFEASIBLE' if len(infeasible)==len(rows) else 'INCONCLUSIVE_ROBUST_TARGET',
                "target":str(target),"selected":None,"infeasible_by_witness":sorted(bad),"uncertified":undecided}
    a=min(feasible,key=lambda r:(r['temporal_memory_bits_per_group'],F(r['worst_case_expected_updates_upper_exact']),r['mode']))
    bits=a['temporal_memory_bits_per_group']
    minmem=all(r['mode'] in bad for r in rows if r['temporal_memory_bits_per_group']<bits)
    # To claim a lexicographic robust cost minimum, all potentially
    # feasible equal-memory competitors must have a worst-case cost
    # lower bound at least as large as our worst-case upper bound.
    cu=F(a['worst_case_expected_updates_upper_exact'])
    mincost=minmem and all(r['mode']==a['mode'] or r['mode'] in bad or
        r['temporal_memory_bits_per_group']!=bits or F(r['worst_case_expected_updates_lower_exact'])>=cu for r in rows)
    return {"status":'CERTIFIED_LIBRARY_COST_MINIMUM' if mincost else 'CERTIFIED_MINIMUM_MEMORY' if minmem else 'CERTIFIED_FEASIBLE_MINIMUM_UNPROVEN',
            "target":str(target),"selected":a['mode'],"memory_bits_per_group":bits,
            "robust_fidelity_lower":a['robust_fidelity_lower'],
            "robust_fidelity_lower_exact":a['robust_fidelity_lower_exact'],
            "worst_case_expected_updates_upper":a['worst_case_expected_updates_upper'],
            "minimum_memory_certified":minmem,"lexicographic_robust_cost_minimum_certified":mincost,
            "infeasible_by_witness":sorted(bad),"uncertified":undecided}

def evaluate_box(name,box,horizons,latency=0):
    # horizon entries (n, targets), so multiple requested tolerances
    # do not repeat exact transfer simulation.
    ns=tuple(sorted({n for n,ts in horizons}))
    q,_,_,_=envelope(box,ns[-1],latency)
    pg,pi,pr=q
    E,D,checks=observed_matrices(pg,pi,pr)
    print('\nBOX',name,[[str(v) for v in r] for r in box],flush=True)
    raw={}
    for mode in MODES:
        raw[mode]=simulate(E,D,pi,mode,max(ns),ns,latency)
    results={}
    for n,targets in horizons:
        _,C,delta,counts=envelope(box,n,latency)
        rr=[robust_candidate(raw[m]['results'][str(n)],m,n,C,delta) for m in MODES]
        decisions=[]
        for target in targets:
            d=select(rr,target);decisions.append(d)
            print('SELECT',name,'n',n,'target',str(target),d,flush=True)
        results[str(n)]={"dominating_likelihood_factor_upper_exact":str(C),
           "dominating_likelihood_factor_upper":float(C),"coupling_distance_upper_exact":str(delta),
           "coupling_distance_upper":float(delta),"location_counts_gate_pair_readout":list(counts),
           "policies":rr,"decisions":decisions}
    return {"noise_box_gate_pair_readout":[[str(v) for v in r] for r in box],
            "reference_noise_rates":[str(x) for x in q],
            "latency_ticks_per_injection":latency,"independent_lane_fault_replays":checks,
            "exact_reference_transfers":raw,"horizons":results}

def exact_three(sequences,space):
    # Independent literal microscopic local history calculation for
    # potentially heterogeneous groups and times; no orbit lumping.
    states,keys,ids,groups,find=space
    combined={(0,0,0):F(1)}
    total_updates=F(0)
    for seq in sequences:
        vec=np.eye(1,len(states),find[(0,0,0)],dtype=object).ravel()
        local={0:vec};den=1
        for t,R in enumerate(seq):
            a=sum(local.values())
            cnt=sum(int(a[i])*int(R['count'][int(ids[i])]) for i in range(len(a)))
            total_updates+=F(cnt,den*R['D'])
            nxt={}
            for h,v in local.items():
                for m in range(2):
                    w=v@R['full'][m]
                    if 'idle' in R:w=w@R['idle']['full'][0]
                    nxt[h|(m<<t)]=w
            local=nxt;den*=R['D']*(R['idle']['D'] if 'idle' in R else 1)
        L=defaultdict(F)
        for h,out in local.items():
            for i,(st,s,k) in enumerate(states):
                x,z=divmod(st,2);L[h,MAJ[x],z]+=F(int(out[i]),den)
        assert sum(L.values())==1
        nxt=defaultdict(F)
        for (h,x,z),a in combined.items():
            for (hh,xx,zz),b in L.items():nxt[h^hh,x^xx,z+zz]+=a*b
        combined=nxt
    assert sum(combined.values())==1
    f=sum(a*(F(1,2) if h else int(z<2)) for (h,x,z),a in combined.items() if x==0)
    return f,total_updates

def heterogeneous_controls():
    # Vary each group's rate independently at each of two times,
    # including separately varied readout, pair-error and CNOT rates.
    # Relatively large widths make this an explicit stress control.
    box=((F(1,100),F(1,25)),(F(0),F(1,100)),(F(1,100),F(1,20)))
    q,C,delta,_=envelope(box,2)
    space=orbit_space(mems(2))
    E,D,_=observed_matrices(*q)
    ref=[compile_policy(E,D,space,policy('RUN2'))]*2
    fq,cq=exact_three([ref]*3,space)
    assert fq==exact_reference(ref,space)
    out=[]
    for case in range(4):
        seq=[]
        for group in range(3):
            one=[]
            for t in range(2):
                rates=tuple(b if (case+group+t+j)%3 else a for j,(a,b) in enumerate(box))
                A,B,_=observed_matrices(*rates)
                one.append(compile_policy(A,B,space,policy('RUN2')))
            seq.append(one)
        f,c=exact_three(seq,space)
        assert 1-f<=C*(1-fq)
        assert f>=fq-delta
        assert c<=C*cq
        out.append({"case":case,"heterogeneous_fidelity_exact":str(f),
                    "heterogeneous_fidelity":float(f),"heterogeneous_expected_updates":float(c),
                    "likelihood_fidelity_certificate_exact":str(max(F(0),1-C*(1-fq))),
                    "coupling_fidelity_certificate_exact":str(max(F(0),fq-delta)),
                    "update_bound_verified":True})
    return {"exact_reference_fidelity":float(fq),"exact_reference_updates":float(cq),"checks":out}

def main():
    print('QN079 -- Noise-adaptive geometric recovery selection',flush=True)
    weak=((F(99,1000000),F(101,1000000)),(F(9,10000000),F(11,10000000)),(F(99,1000000),F(101,1000000)))
    moderate=((F(99,100000),F(101,100000)),(F(9,1000000),F(11,1000000)),(F(99,100000),F(101,100000)))
    readout=((F(999,10000000),F(1001,10000000)),(F(99,100000000),F(101,100000000)),
             (F(9999,1000000),F(10001,1000000)))
    broad=((F(1,2000),F(3,2000)),(F(0),F(1,50000)),(F(1,2000),F(3,2000)))
    zero=((F(0),F(0)),)*3
    cases=[
      ('weak',weak,[(32,(F(999,1000),)),(96,(F(999,1000),F(99923,100000),))],0),
      ('moderate',moderate,[(32,(F(99,100),F(9915,10000),F(9917,10000))), (64,(F(99,100),))],0),
      ('readout_dominated',readout,[(16,(F(99,100),)),(32,(F(98525,100000),F(99,100)))],0),
      ('broad_uncertainty',broad,[(32,(F(99,100),F(98,100)))],0),
      ('moderate_latency',moderate,[(32,(F(9913,10000),))],1),
      ('noiseless',zero,[(4,(F(1),))],0)]
    report={"checkpoint":"QN079","status":"PASS","per_location_exact_checks":per_location_proof(),
        "all_modeled_fault_orders_included":True,"time_and_location_varying_rate_box_covered":True,
        "uniform_conditional_nonidentity_fault_law_required":True,"fixed_policy_library":list(MODES),
        "cost_ordering":"temporal memory bits per group, then worst-case expected nonzero classical frame updates",
        "calibration_boxes_supplied_not_estimated":True,"physical_validation_claim":False,
        "unrestricted_optimality_claim":False,"cases":{}}
    report['heterogeneous_controls']=heterogeneous_controls()
    for args in cases:report['cases'][args[0]]=evaluate_box(*args)
    control=report['cases']['noiseless']['horizons']['4']
    assert F(control['dominating_likelihood_factor_upper_exact'])==1
    assert F(control['coupling_distance_upper_exact'])==0
    assert control['decisions'][0]['selected']=='NONE'
    assert control['decisions'][0]['lexicographic_robust_cost_minimum_certified']
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN079 — Noise-adaptive geometric recovery selection',flush=True)

if __name__=='__main__':main()
