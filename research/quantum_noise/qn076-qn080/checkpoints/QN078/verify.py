"""QN078 -- Streaming geometric memory and predictive recovery.
Source: QN077 SHA256 931aaca237e5d490697298c037d24ff8314a3e9ae27d636cd9ea584ee235eca7.

All independent pair-level injection faults retained to every order.
A finite-state classical memory processes the existing relative
syndromes at every injection, before a possible virtual X-frame update.
No physical feedback or extra quantum measurements. Exact orbit
lumping under three-lane permutations retains each phase-discrepancy
label, logical X majority, Z parity, and update count. Every full-state
row is checked. Three independent quotient groups are composed with
the same nonnegative phase moment survival certificate as QN077.

Fixed confirmation policies and one exact prior-weighted predictive
policy are tested. The predictor minimizes one-step local phase hazard
among a restricted set of X-frame actions, not global fidelity.
No hardware, general circuit, or unrestricted fault tolerance claim.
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
    cl+=count;cu+=count+3*(1-F(int(u.sum()),S))
    u,_=floor_contract(u,R['fixed'].sum(axis=0),0)
    v,l=propagate_even(v,R['fixed'],R['deficit']);err+=l
    if 'idle' in R:
        I=R['idle'];u,_=floor_contract(u,I['fixed'][0],0)
        for axis in range(3):
            v,l=floor_contract(v,I['fixed'][0],axis);err+=l+I['deficit']
    return u,v,err,cl,cu

def predict(E,space,u):
    # Orbit invariance gives equal probability of every microscopic
    # state in an orbit, including the classical memory labels.
    # The integer represented-prior is propagated offline. Its
    # truncation affects policy choice, not fidelity certification.
    states,keys,ids,groups,find=space
    L=lcm(*(len(g) for g in groups))
    prior=[int(u[ids[i]])*(L//len(groups[ids[i]])) for i in range(len(states))]
    hazard=E[:,1].sum(axis=(0,2)) # exact next-step local discrepancy numerator
    # Explicit observations: current pending syndrome s and new r.
    W={}
    for s,r in product(MASKS,repeat=2):
        a=np.zeros(N,dtype=object)
        for i in range(N):
            a+=prior[find[(i,s,int(bool(s)))]]*E[IDX[r],:,i,:].sum(axis=0)
        W[s,r]=a
    table={};score_gain=0;baseline=0
    # No physical lane ordering in the tie-break: prefer no update,
    # then current observation, then previous observation.
    for s,r in product(MASKS,repeat=2):
        candidates=tuple(dict.fromkeys((0,r,s)))
        scores={v:sum(int(W[s,r][j])*int(hazard[j^(2*v)]) for j in range(N)) for v in candidates}
        a=min(candidates,key=lambda v:scores[v])
        table[s,r]=a
        agree=r if s==r else 0
        assert scores[a]<=scores[agree]
        baseline+=scores[agree];score_gain+=scores[agree]-scores[a]
    assert score_gain>=0
    return table,F(score_gain,L*int(u.sum())*int(E.sum(axis=(0,1,3))[0])**2)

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
        if mode=='PREDICT':
            table,g=predict(E,space,u);pred_gains.append(g);tables.append(table)
            label=tuple(table.items())
        elif mode=='BLOCK2':label=t%2;table=None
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

def run_case(name,pg,pi,pr,horizons,target):
    E,D,checks=observed_matrices(pg,pi,pr)
    print('\nCASE',name,flush=True)
    rows={}
    modes=('NONE','RUN1','BLOCK2','RUN2','RUN3','RUN4','BRIDGE2','STICKY2','PREDICT')
    for mode in modes:
        for latency in ((0,1) if mode in ('RUN2','PREDICT') else (0,)):
            rows[f'{mode}_idle{latency}']=simulate(E,D,pi,mode,max(horizons),horizons,latency)
    summaries={}
    for n in horizons:
        cc={k:r['results'][str(n)] for k,r in rows.items() if k.endswith('idle0')}
        base=max(F(cc[k]['fidelity_upper_exact']) for k in ('NONE_idle0','RUN1_idle0','BLOCK2_idle0'))
        best_key=max(cc,key=lambda k:F(cc[k]['fidelity_lower_exact']))
        best=cc[best_key]
        eligible=[(k,r) for k,r in cc.items() if F(r['fidelity_lower_exact'])>=target]
        lowcost=min(eligible,key=lambda kr:(F(kr[1]['frame_updates_upper_exact']),kr[0])) if eligible else None
        g=F(best['fidelity_lower_exact'])-base
        summaries[str(n)]={"best_tested_policy":best_key,"best_fidelity_lower":best['fidelity_lower'],
            "best_matched_prior_control_upper":float(base),"certified_gain_lower_exact":str(g),
            "certified_gain_lower":float(g),"strict_improvement_certified":g>0,"target":str(target),
            "least_expected_classical_updates_upper_feasible_policy":lowcost[0] if lowcost else None,
            "least_expected_classical_updates_upper":lowcost[1]['mean_frame_updates_upper'] if lowcost else None}
        print('SUMMARY',name,n,summaries[str(n)],flush=True)
    return {"gate_rate":str(pg),"idle_rate":str(pi),"readout_rate":str(pr),
            "independent_lane_replays":checks,"results":rows,"summary":summaries}

def main():
    print('QN078 -- Streaming geometric memory and predictive recovery',flush=True)
    report={"checkpoint":"QN078","status":"PASS","record_certificate":record_certificate(),
        "all_modeled_fault_orders_retained":True,"exact_lumpability_verified":True,
        "physical_validation_claim":False,"global_predictive_optimum_claim":False,
        "additional_quantum_operations":0,"cases":{}}
    cases=[
      ('weak',F(1,10000),F(1,1000000),F(1,10000),(32,96),F(999,1000)),
      ('moderate',F(1,1000),F(1,100000),F(1,1000),(16,32,64),F(99,100)),
      ('readout_dominated',F(1,10000),F(1,1000000),F(1,100),(16,32),F(99,100)),
      ('noiseless',F(0),F(0),F(0),(4,),F(1))]
    for args in cases:report['cases'][args[0]]=run_case(*args)
    for r in report['cases']['noiseless']['results'].values():
        assert all(F(a['fidelity_lower_exact'])==1 for a in r['results'].values())
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN078 — Streaming geometric memory and predictive recovery',flush=True)

if __name__=='__main__':main()
