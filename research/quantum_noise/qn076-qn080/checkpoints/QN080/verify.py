"""QN080 -- Independent audit of computational-readout recovery.

Read sibling QN076--QN079 source files and saved JSON. Pin source
hashes. Independently enumerate primitive Pauli faults, microscopic
memory trajectories and complete phase histories. Recompute selected
long-horizon certificates via permutation-orbit aggregation and
direct Python big-integer contractions (no limbs, no original
verifier imports). Independently check every saved fidelity interval,
controller selection and QN079 likelihood/coupling certificate.

Short fixed-policy replays cover the saved references. The adaptive
predictive controller's first recorded table is checked for one
step; its later tables, optimizer decisions and unsaved long
trajectories are not independently reconstructed. Optional QN075
comparison fields are not an independent QN075 audit. This is not
physical validation, novelty certification or general fault tolerance.
"""
from fractions import Fraction as F
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import product,permutations
from pathlib import Path
from hashlib import sha256
from math import lcm,isclose
from ast import literal_eval
import json
import numpy as np

HASHES={
 'QN076':'371ddb26e0ca4dd61db0631483511088d80fe0bce74f26cc39aae99ee43165c5',
 'QN077':'931aaca237e5d490697298c037d24ff8314a3e9ae27d636cd9ea584ee235eca7',
 'QN078':'92cbb8bc1d828ff54595199bddd319589142e1944c5635f9d201718f2cab795b',
 'QN079':'72eaf18f0cf72e6bad68b207e6d315a1683bd9f10abd23f78b7613ce9059b766'}
MASKS=(0,1,2,4)
BITS={'NONE':0,'RUN1':0,'BLOCK2':2,'RUN2':2,'RUN3':3,'RUN4':4}
S=1<<60

def maj(x):return int(x.bit_count()>1)
def syn(x):return x^(7 if maj(x) else 0)
def numeq(a,b):
    assert isclose(float(a),float(b),rel_tol=1e-13,abs_tol=2e-15),(a,b)

def integer_law(probs):
    d=lcm(*(x.denominator for x in probs))
    return [int(x*d) for x in probs],d

def categorical(p,size):
    return integer_law([1-p]+[p/(size-1)]*(size-1))

@lru_cache(None)
def group_law(rates):
    pg,pi,pr=rates
    a,A=categorical(pi,4);c,C=categorical(pg,16);b,B=categorical(pr,2)
    # Raw Pauli labels are x+2*z for one pair, xD+2*xR+4*zD+8*zR
    # after CNOT. Direct bit-register propagation, no projected
    # location convolution from the earlier scripts.
    lane=defaultdict(int)
    for i,j,k,f,u in product(range(4),range(4),range(16),range(2),range(4)):
        xD=i&1;zD=i>>1;xR=j&1;zR=j>>1
        xR^=xD;zD^=zR
        xD^=k&1;xR^=(k>>1)&1;zD^=(k>>2)&1
        out=(xD^(u&1),zD^(u>>1),xR^f)
        lane[out]+=a[i]*a[j]*c[k]*b[f]*a[u]
    den=A**3*C*B
    assert sum(lane.values())==den
    law=defaultdict(int)
    for (v,p),(w,q),(t,r) in product(lane.items(),repeat=3):
        dx=v[0]+2*w[0]+4*t[0];dz=v[1]^w[1]^t[1];rx=v[2]+2*w[2]+4*t[2]
        law[dx,dz,rx]+=p*q*r
    assert sum(law.values())==den**3
    return tuple((k,v) for k,v in sorted(law.items()) if v),den**3

@lru_cache(None)
def idle_law(pi,ticks):
    a,A=categorical(pi,4);out={(0,0):1}
    for _ in range(ticks):
        for bit in range(3):
            new=defaultdict(int)
            for (x,z),p in out.items():
                for i,q in enumerate(a):
                    if q:new[x^((i&1)<<bit),z^(i>>1)]+=p*q
            out=new
    assert sum(out.values())==A**(3*ticks)
    return tuple(out.items()),A**(3*ticks)

def act(mode,s,k,r,t,table=None):
    if mode=='NONE':return 0,0,0
    if mode.startswith('GAP'):
        g=int(mode[3:]);return (r if g and (t+1)%g==0 else 0),0,0
    if mode=='TABLE':
        if t==0:return 0,r,0
        assert t==1
        return table[4*MASKS.index(s)+MASKS.index(r)],0,0
    if mode=='PREDICT':
        # Only first saved decision table, not a new optimizer replay.
        a=table[4*MASKS.index(s)+MASKS.index(r)]
        return (a,0,0) if a else (0,r,int(bool(r)))
    if mode=='BLOCK2':
        if not t%2:return 0,r,int(bool(r))
        return (r if r==s else 0),0,0
    if mode=='RUN1':return r,0,0
    if mode=='STICKY2':
        if r and r==s:return r,0,0
        return (0,r,1) if r else (0,s,k)
    if mode=='BRIDGE2':
        if r and r==s:return r,0,0
        if r:return 0,r,1
        return (0,s,2) if s and k==1 else (0,0,0)
    g=int(mode[-1])
    if not r:return 0,0,0
    if r!=s:return 0,r,1
    return (r,0,0) if k+1==g else (0,r,k+1)

def tick_count(mode,t,lat):
    if mode.startswith('GAP'):
        g=int(mode[3:]);return lat if g and (t+1)%g==0 else 0
    return lat

def microscopic(rates_seq,mode,n,lat=0,table=None):
    # Complete hidden X mask, parity Z, controller memory, and all
    # local phase-discrepancy flags. Each edge is a primitive
    # enumerated group fault effect, not a previous transfer matrix.
    v={(0,0,0,0,0):1};den=1;updates=F(0)
    for t in range(n):
        rates=rates_seq[t];law,D=group_law(rates)
        w=defaultdict(int);cnt=0
        for (x,z,s,k,h),p in v.items():
            for (dx,dz,rx),q in law:
                r=syn(x^rx);m=maj(x^rx)
                a,ns,nk=act(mode,s,k,r,t,table)
                w[x^dx^a,z^dz,ns,nk,h|(m<<t)]+=p*q
                if a:cnt+=p*q
        den*=D;updates+=F(cnt,den)
        ticks=tick_count(mode,t,lat)
        if ticks:
            law2,D2=idle_law(rates[1],ticks);v=defaultdict(int)
            for (x,z,s,k,h),p in w.items():
                for (dx,dz),q in law2:v[x^dx,z^dz,s,k,h]+=p*q
            den*=D2
        else:v=w
        assert sum(v.values())==den
    out=defaultdict(int)
    for (x,z,s,k,h),p in v.items():out[h,maj(x),z]+=p
    return out,den,updates

@lru_cache(None)
def phase_law(h):
    a=[F(1),F(0),F(0),F(0)]
    for _ in range(h):a=[(a[(d-1)%4]+a[(d+1)%4])/2 for d in range(4)]
    return a

def combine(local):
    a={(0,0,0):1};D=1;cost=F(0)
    for b,d,cu in local:
        out=defaultdict(int)
        for (h,x,z),p in a.items():
            for (k,y,w),q in b.items():out[h^k,x^y,z+w]+=p*q
        a=out;D*=d;cost+=cu
    assert sum(a.values())==D
    total=F(0)
    for (h,x,z),p in a.items():
        if x:continue
        phase=phase_law(h.bit_count())
        for d,m in enumerate(phase):
            total+=p*m*F((2,1,0,1)[(d+2*int(z>=2))%4],2)
    return total/D,cost

@lru_cache(None)
def short(rates,mode,n,lat=0,table=None):
    a=microscopic((rates,)*n,mode,n,lat,table)
    return combine([a]*3)

def interval(row):
    a=F(row['fidelity_lower_exact']);b=F(row['fidelity_upper_exact'])
    assert 0<=a<=b<=1
    numeq(a,row['fidelity_lower']);numeq(b,row['fidelity_upper'])
    assert row['counted_pair_CNOTs']==9*row['injections']
    for k in ('extra_quantum_measurements','extra_physical_feedback_X_gates','extra_pair_CNOTs','additional_pair_CNOTs'):
        if k in row:assert row[k]==0
    return a,b

def check_overlap(r,s):
    a,b=interval(r);c,d=interval(s)
    assert max(a,c)<=min(b,d),(float(a),float(b),float(c),float(d))

def contains(row,f):
    a,b=interval(row);assert a<=f<=b,(float(a),float(f),float(b))

def audit76(r):
    exacts=0;rows=0;selections=0
    for name,c in r['results'].items():
        rates=(F(c['gate_rate']),F(c['idle_rate']),F(c['gate_rate']))
        for label,stored in c['exact_four_phase_references'].items():
            g,lat=map(int,label.replace('gap','').replace('_ticks',' ').split())
            f,_=short(rates,'GAP'+str(g),2,lat)
            assert f==F(stored),(name,label)
            exacts+=1
        rr=c['results'];base=rr[0];a,b=interval(base);assert base['update_interval']==0
        for row in rr:
            lo,hi=interval(row);rows+=1
            if 'gain_lower_exact' in row:
                assert F(row['gain_lower_exact'])==lo-b and F(row['gain_upper_exact'])==hi-a
                assert row['advantage_certified']==(lo>b)
        zero=[x for x in rr if x['idle_ticks_per_scheduled_update']==0]
        t=F(c['summary']['target'])
        choices=[x for x in zero if interval(x)[0]>=t]
        key=lambda x:(x['scheduled_virtual_update_rounds'],F(x['nonzero_triple_frame_updates_upper_exact']))
        chosen=min(choices,key=key) if choices else None
        best=max(zero,key=lambda x:interval(x)[0]);s=c['summary']
        assert s['no_recovery_certified_below_target']==(b<t)
        assert (s['selected'] is None)==(chosen is None)
        assert s['best_zero_latency']['update_interval']==best['update_interval']
        if chosen:
            assert s['selected']['update_interval']==chosen['update_interval']
            numeq(s['selected']['fidelity_lower'],chosen['fidelity_lower'])
        selections+=1
    p=0
    for name,rr in r['prefixes'].items():
        for mode,ts in rr.items():
            for t,row in ts.items():
                assert row['certified_prefix']>=0
                if row['first_crossing']:
                    x=row['first_crossing'];assert x['injections']==row['certified_prefix']+1
                    assert x['fidelity_lower']<float(F(t))
                    assert (x['status']=='CERTIFIED_BELOW_TARGET')==(x['fidelity_upper']<float(F(t)))
                p+=1
    return {'saved_intervals':rows,'independent_exact_short_replays':exacts,
            'selections':selections,'prefix_boundary_arithmetic_checks':p}

def clean_information(rates,tables):
    law,D=group_law(rates)
    # Direct double fault-effect path posterior for clean input.
    W=defaultdict(int)
    for (x,z,rr),p in law:
        a=MASKS.index(syn(rr))
        for (dx,dz,rx),q in law:
            b=MASKS.index(syn(x^rx));j=x^dx
            W[a,b,j]+=p*q
    def score(table):
        return sum(v for (a,b,j),v in W.items() if syn(j)==table[4*a+b])
    # Exact maxima, no dependency on saved nominal decisions.
    two=sum(max(sum(W[a,b,j] for j in range(8) if syn(j)==v) for v in MASKS)
            for a,b in product(range(4),repeat=2))
    one=sum(max(sum(W[a,b,j] for a in range(4) for j in range(8) if syn(j)==v) for v in MASKS)
            for b in range(4))
    assert score(tables['TWO_MAP'])==two and score(tables['SINGLE_MAP'])==one
    return F(two-one,D**2)

def audit77(r):
    ex=rows=summary=0
    for name,c in r['cases'].items():
        rates=tuple(F(c[k]) for k in ('gate_rate','idle_rate','readout_rate'))
        tables=c['initial_policy_tables']
        for mode,p in c['two_time_exact_reference'].items():
            f,_=short(rates,'TABLE',2,0,tuple(tables[mode]))
            assert f==F(p),(name,mode);ex+=1
        assert clean_information(rates,tables)==F(c['local_clean_information_gain_exact'])
        for mode,rr in c['results'].items():
            for row in rr.values():interval(row);rows+=1
        for n,s in c['summary'].items():
            cc={k:v[n] for k,v in c['results'].items() if k.endswith('idle0')}
            best=max(cc,key=lambda k:interval(cc[k])[0]);assert best==s['best_tested_policy']
            base=max(interval(cc[k])[1] for k in ('NONE_idle0','EVERY_idle0','LAST_idle0'))
            lo=interval(cc[best])[0]
            assert F(s['best_gain_over_QN076_controls_lower_exact'])==lo-base
            assert s['target_met']==(lo>=F(s['target']))
            for mode,one in [('TWO_MAP','SINGLE_MAP'),('TWO_HAZARD','SINGLE_HAZARD')]:
                a,b=interval(cc[mode+'_idle0']);d,e=interval(cc[one+'_idle0'])
                z=s['equal_cadence_temporal_vs_single'][mode]
                assert F(z['gain_lower_exact'])==a-e and F(z['gain_upper_exact'])==b-d
                assert z['positive_gain_certified']==(a>e)
            summary+=1
    return {'saved_intervals':rows,'independent_exact_short_replays':ex,
            'exact_local_refinement_checks':len(r['cases']),'summary_checks':summary}

def audit_controller(c,rates):
    mode=c['mode'];lat=c['idle_ticks_per_injection'];refs=c['exact_full_history_crosschecks']
    ex=0
    if mode=='PREDICT':
        tabledict={literal_eval(k):v for k,v in c['initial_predictive_table'].items()}
        table=tuple(tabledict[s,r] for s,r in product(MASKS,repeat=2))
        f,_=short(rates,mode,1,lat,table)
        assert f==F(refs['1']);ex=1
    else:
        for n,ref in refs.items():
            f,_=short(rates,mode,int(n),lat)
            assert f==F(ref),(mode,n,lat,rates)
            ex+=1
    a=c['microscopic_local_states'];b=c['orbit_states']
    assert a**3==c['full_three_group_state_count'] and b**3==c['compressed_three_group_state_count']
    assert b<=a
    # Number of microscopics & orbits for one weight-zero memory
    # class and k labeled nonzero-memory age classes: 16+48k, 8+12k.
    assert (a-16)%48==0 and b==8+12*((a-16)//48)
    for r in c['results'].values():
        interval(r)
        x=F(r['frame_updates_lower_exact']);y=F(r['frame_updates_upper_exact'])
        assert 0<=x<=y<=3*r['injections']
        numeq(y,r['mean_frame_updates_upper'])
    return ex,len(c['results'])

def audit78(r):
    ex=rows=summary=pred=0
    for name,c in r['cases'].items():
        rates=tuple(F(c[k]) for k in ('gate_rate','idle_rate','readout_rate'))
        for z in c['results'].values():
            a,b=audit_controller(z,rates);ex+=a;rows+=b
            pred+=int(z['mode']=='PREDICT')
        for n,s in c['summary'].items():
            cc={k:v['results'][n] for k,v in c['results'].items() if k.endswith('idle0')}
            best=max(cc,key=lambda k:interval(cc[k])[0])
            assert best==s['best_tested_policy']
            hi=max(interval(cc[k])[1] for k in ('NONE_idle0','RUN1_idle0','BLOCK2_idle0'))
            lo=interval(cc[best])[0]
            assert F(s['certified_gain_lower_exact'])==lo-hi
            assert s['strict_improvement_certified']==(lo>hi)
            goal=F(s['target'])
            feasible=[(k,a) for k,a in cc.items() if interval(a)[0]>=goal]
            bestcost=min(feasible,key=lambda kr:(F(kr[1]['frame_updates_upper_exact']),kr[0])) if feasible else None
            assert s['least_expected_classical_updates_upper_feasible_policy']==(bestcost[0] if bestcost else None)
            summary+=1
    return {'saved_intervals':rows,'independent_exact_short_replays':ex,
            'predictive_initial_table_only_replays':pred,'summary_checks':summary}

def ceil_dyadic(a):
    x,r=divmod(a.numerator*S,a.denominator)
    return F(x+int(bool(r)),S)

def envelope(box,ns,lat):
    q=tuple(h/(1+h-l) for l,h in box)
    counts=(9*ns,(27+9*lat)*ns,9*ns)
    C=F(1);same=F(1)
    for (l,h),v,k in zip(box,q,counts):
        assert l<=v<=h
        C*=(1+h-l)**k;same*=(1-max(v-l,h-v))**k
    return q,ceil_dyadic(C),ceil_dyadic(1-same),counts

def audit_decision(rows,d):
    t=F(d['target'])
    good=[r for r in rows if F(r['robust_fidelity_lower_exact'])>=t]
    bad={r['mode'] for r in rows if F(r['worst_case_fidelity_upper_witness_exact'])<t}
    unknown=[r['mode'] for r in rows if r not in good and r['mode'] not in bad]
    assert d['infeasible_by_witness']==sorted(bad) and d['uncertified']==unknown
    if not good:
        assert d['selected'] is None
        assert d['status']==('FALLBACK_REQUIRED_LIBRARY_INFEASIBLE' if len(bad)==len(rows) else 'INCONCLUSIVE_ROBUST_TARGET')
        return
    a=min(good,key=lambda r:(BITS[r['mode']],F(r['worst_case_expected_updates_upper_exact']),r['mode']))
    mode=a['mode'];bits=BITS[mode];cost=F(a['worst_case_expected_updates_upper_exact'])
    assert d['selected']==mode and d['memory_bits_per_group']==bits
    assert F(d['robust_fidelity_lower_exact'])==F(a['robust_fidelity_lower_exact'])
    memory=all(BITS[r['mode']]>=bits or r['mode'] in bad for r in rows)
    optimum=memory and all(r['mode']==mode or r['mode'] in bad or BITS[r['mode']]!=bits or
                            F(r['worst_case_expected_updates_lower_exact'])>=cost for r in rows)
    assert d['minimum_memory_certified']==memory and d['lexicographic_robust_cost_minimum_certified']==optimum
    assert d['status']==('CERTIFIED_LIBRARY_COST_MINIMUM' if optimum else 'CERTIFIED_MINIMUM_MEMORY' if memory else 'CERTIFIED_FEASIBLE_MINIMUM_UNPROVEN')

def audit79(r):
    ex=rows=certs=decisions=0;status=Counter()
    for name,c in r['cases'].items():
        box=tuple(tuple(F(x) for x in v) for v in c['noise_box_gate_pair_readout'])
        lat=c['latency_ticks_per_injection']
        q,_,_,_=envelope(box,1,lat)
        assert tuple(F(v) for v in c['reference_noise_rates'])==q
        assert set(c['exact_reference_transfers'])==set(BITS)
        for row in c['exact_reference_transfers'].values():
            a,b=audit_controller(row,q);ex+=a;rows+=b
        for n,h in c['horizons'].items():
            nn=int(n);_,C,delta,counts=envelope(box,nn,lat)
            assert F(h['dominating_likelihood_factor_upper_exact'])==C
            assert F(h['coupling_distance_upper_exact'])==delta and tuple(h['location_counts_gate_pair_readout'])==counts
            assert {v['mode'] for v in h['policies']}==set(BITS)
            for v in h['policies']:
                mode=v['mode'];ref=c['exact_reference_transfers'][mode]['results'][n]
                lo,hi=interval(ref);cu=F(ref['frame_updates_upper_exact']);cl=F(ref['frame_updates_lower_exact'])
                env=max(F(0),1-C*(1-lo));couple=max(F(0),lo-delta)
                assert F(v['reference_fidelity_lower_exact'])==lo and F(v['reference_fidelity_upper_exact'])==hi
                assert F(v['likelihood_fidelity_lower_exact'])==env and F(v['coupling_fidelity_lower_exact'])==couple
                assert F(v['robust_fidelity_lower_exact'])==max(env,couple)
                assert v['envelope_beats_coupling']==(env>couple)
                assert F(v['worst_case_fidelity_upper_witness_exact'])==hi
                assert v['temporal_memory_bits_per_group']==BITS[mode] and v['total_temporal_memory_bits']==3*BITS[mode]
                ceiling=0 if mode=='NONE' else 3*(nn//2) if mode=='BLOCK2' else 3*nn
                assert F(v['worst_case_expected_updates_lower_exact'])==cl
                assert F(v['worst_case_expected_updates_upper_exact'])==min(F(ceiling),C*cu,cu+ceiling*delta)
                assert v['extra_quantum_operations']==0 and v['counted_pair_CNOTs']==9*nn
                certs+=1
            for d in h['decisions']:
                audit_decision(h['policies'],d);decisions+=1;status[d['status']]+=1
    # Independent time-and-group heterogeneous stress control.
    box=((F(1,100),F(1,25)),(F(0),F(1,100)),(F(1,100),F(1,20)))
    q,C,delta,_=envelope(box,2,0)
    fq,cq=short(q,'RUN2',2)
    control=r['heterogeneous_controls'];numeq(fq,control['exact_reference_fidelity']);numeq(cq,control['exact_reference_updates'])
    for item in control['checks']:
        c=item['case'];local=[]
        for g in range(3):
            rates=tuple(tuple(h if (c+g+t+j)%3 else l for j,(l,h) in enumerate(box)) for t in range(2))
            local.append(microscopic(rates,'RUN2',2))
        f,cost=combine(local)
        assert f==F(item['heterogeneous_fidelity_exact'])
        numeq(cost,item['heterogeneous_expected_updates'])
        assert f>=max(1-C*(1-fq),fq-delta) and cost<=C*cq
    return {'saved_intervals':rows,'independent_exact_short_replays':ex,
            'robust_candidate_certificates':certs,'robust_decisions':decisions,
            'decision_status_counts':dict(sorted(status.items())),
            'independent_heterogeneous_replays':len(control['checks'])}

# ----- Independent long-horizon directed integer transfer ---------
PERMS=list(permutations(range(3)))
def perm(x,p):
    return sum(((x>>i)&1)<<p[i] for i in range(3))

def canonical(st):
    x,z,s,k=st
    return min((perm(x,p),z,perm(s,p),k) for p in PERMS)

def state_set(mode):
    memory=[(0,0)] if mode in ('NONE','RUN1') or mode.startswith('GAP') else [(0,0)]+[(s,1) for s in MASKS[1:]]
    return [(x,z,s,k) for x,z,(s,k) in product(range(8),range(2),memory)]

@lru_cache(None)
def long_matrix(rates,mode,stage):
    states=state_set(mode)
    reps=sorted(set(map(canonical,states)));ids={a:i for i,a in enumerate(reps)}
    law,D=group_law(rates);n=len(reps)
    M=np.zeros((2,n,n),dtype=object);seen=set()
    for st in states:
        x,z,s,k=st;i=ids[canonical(st)]
        row=np.zeros((2,n),dtype=object)
        for (dx,dz,rx),p in law:
            m=maj(x^rx);r=syn(x^rx)
            a,ss,kk=act(mode,s,k,r,stage)
            b=ids[canonical((x^dx^a,z^dz,ss,kk))]
            row[m,b]+=p
        assert int(row.sum())==D
        if i in seen:assert np.array_equal(M[:,i,:],row)
        else:M[:,i,:]=row;seen.add(i)
    # Independent direct big-int scaling; different 2^60 grid,
    # no 2^26-limb method and no earlier verifier source imports.
    fixed=M*S//D
    deficit=max(S-int(fixed[:,i,:].sum()) for i in range(n))
    return reps,fixed,deficit

def contraction(v,m,axis):
    a=np.moveaxis(v,axis,-1)
    # Exact Python integers in numpy object arrays.
    v=(a@m)//S
    return np.moveaxis(v,-1,axis)

def long_run(rates,mode,n):
    # We independently sum the four allowed three-group even patterns
    # for each injection, not the prior even/odd recursion.
    reps,M,d=long_matrix(rates,mode,0);d0=len(reps)
    start=reps.index((0,0,0,0))
    u=np.zeros(d0,dtype=object);u[start]=S
    v=np.zeros((d0,)*3,dtype=object);v[start,start,start]=S
    loss=0
    for t in range(n):
        stage=t%2 if mode=='BLOCK2' else 0
        rr,m,d=long_matrix(rates,mode,stage);assert rr==reps
        u=u@(m[0]+m[1])//S
        # Shared contractions of the first 1/2 axes, followed by
        # only the even parity third-axis choices.
        out=np.zeros_like(v)
        for a in range(2):
            v1=contraction(v,m[a],0)
            for b in range(2):
                v2=contraction(v1,m[b],1)
                out+=contraction(v2,m[a^b],2)
        v=out
        assert int(v.sum())<=S and int(u.sum())<=S
        # Ten nonnegative substochastic contractions, each with
        # at most d/S row error plus one grid unit per cell.
        loss+=10*(d+d0**3)
    p=sum(int(u[i]) for i,r in enumerate(reps) if not maj(r[0]))
    q=sum(int(u[i]) for i,r in enumerate(reps) if maj(r[0]))
    good=F(p**3+3*p*q*q,S**3);missing=1-F((p+q)**3,S**3)
    moment=0
    for i,j,k in product(range(d0),repeat=3):
        a,b,c=reps[i],reps[j],reps[k]
        if maj(a[0])^maj(b[0])^maj(c[0]):continue
        moment+=int(v[i,j,k])*(-1 if a[1]+b[1]+c[1]>=2 else 1)
    lower=max(F(0),(good+F(moment-loss,S))/2)
    upper=min(F(1),(good+missing+F(moment+loss,S))/2)
    assert lower<=upper
    return lower,upper,d0

def long_checks(r76,r77,r78,r79):
    n=32;rates=(F(1,1000),F(1,100000),F(1,1000))
    a76=next(r for r in r76['results']['moderate']['results'] if r['update_interval']==1 and r['idle_ticks_per_scheduled_update']==0)
    c77=r77['cases']['moderate']['results']
    c78=r78['cases']['moderate']['results']
    c79=r79['cases']['moderate']
    q=tuple(F(x) for x in c79['reference_noise_rates'])
    r79ref=c79['exact_reference_transfers']['RUN2']['results']['32']
    cases=[('QN076_every_and_QN077_every',rates,'RUN1',[a76,c77['EVERY_idle0']['32']]),
           ('QN077_agreement_and_QN078_block',rates,'BLOCK2',[c77['AGREE_idle0']['32'],c78['BLOCK2_idle0']['results']['32']]),
           ('QN078_streaming_two',rates,'RUN2',[c78['RUN2_idle0']['results']['32']]),
           ('QN079_envelope_two',q,'RUN2',[r79ref])]
    out={}
    for name,q,mode,rows in cases:
        lo,hi,d=long_run(q,mode,n)
        for row in rows:
            a,b=interval(row)
            assert max(a,lo)<=min(b,hi),(name,float(a),float(b),float(lo),float(hi))
        out[name]={'injections':n,'orbit_states':d,'independent_lower_exact':str(lo),
            'independent_upper_exact':str(hi),'independent_lower':float(lo),
            'independent_upper':float(hi),'interval_width':float(hi-lo),
            'saved_certificates_overlapped':len(rows)}
        print('LONG',name,'F',float(lo),float(hi),'width',float(hi-lo),flush=True)
    # Re-use separately bounded reference fidelity to validate the
    # robust selected target, independently of the saved lower bound.
    h=c79['horizons']['32'];C=F(h['dominating_likelihood_factor_upper_exact'])
    lo=F(out['QN079_envelope_two']['independent_lower_exact'])
    robust=1-C*(1-lo)
    assert robust>=F(1983,2000)
    out['QN079_envelope_two']['independent_robust_fidelity_lower_exact']=str(robust)
    return out

def main():
    data={}
    for name,digest in HASHES.items():
        folder=Path(__file__).resolve().parent.parent/name
        assert sha256((folder/'verify.py').read_bytes()).hexdigest()==digest,(name,'source hash mismatch')
        data[name]=json.loads((folder/'verification.json').read_text())
        assert data[name]['checkpoint']==name and data[name]['status']=='PASS'
        assert data[name]['physical_validation_claim'] is False
    results={}
    for name,fn in [('QN076',audit76),('QN077',audit77),('QN078',audit78),('QN079',audit79)]:
        results[name]=fn(data[name]);print(name,'AUDIT PASS',results[name],flush=True)
    # Matched baseline and agreement overlap across checkpoints.
    overlap=0
    for name in ('weak','moderate','readout_dominated','noiseless'):
        a=data['QN077']['cases'][name]['results'];b=data['QN078']['cases'][name]['results']
        for old,new in [('NONE_idle0','NONE_idle0'),('EVERY_idle0','RUN1_idle0'),('AGREE_idle0','BLOCK2_idle0')]:
            for n,r in a[old].items():
                check_overlap(r,b[new]['results'][n]);overlap+=1
    # Negative control: an inverted confidence interval cannot pass.
    corrupt=dict(data['QN078']['cases']['weak']['results']['RUN2_idle0']['results']['32'])
    corrupt['fidelity_lower_exact']='2'
    try:interval(corrupt)
    except AssertionError:rejected=True
    else:rejected=False
    assert rejected
    long=long_checks(*(data[k] for k in HASHES))
    report={'checkpoint':'QN080','status':'PASS','source_sha256':HASHES,
        'independent_audits':results,'total_saved_intervals':sum(v['saved_intervals'] for v in results.values()),
        'total_independent_short_replays':sum(v['independent_exact_short_replays'] for v in results.values()),
        'cross_checkpoint_interval_overlaps':overlap,'independent_long_horizon_replays':long,
        'corrupt_interval_rejected':True,'earlier_verifiers_imported':False,
        'unsaved_predictive_policy_history_replayed':False,'all_long_trajectories_independently_replayed':False,
        'QN075_optional_comparison_independently_audited':False,'physical_validation_claim':False,
        'global_recovery_optimality_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='independent_long_horizon_replays'},indent=2))
    print('PASS: QN080 — Independent computational-readout recovery audit',flush=True)

if __name__=='__main__':main()
