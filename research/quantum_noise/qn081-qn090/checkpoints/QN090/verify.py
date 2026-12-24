#!/usr/bin/env python3
"""Independent QN081-QN089 fixed-certificate audit (no verifier imports).

QN081-084: check archived QN085 source and audit evidence, not repeat
its complete independent analysis. QN086: reconstruct transfer kernels
with base-2^11 multi-limb directed arithmetic. QN087: threshold,
sufficient budget, and selection checks. QN088-089: independently
reconstruct confidence boxes and mixture envelopes from all saved
counts; re-certify terminal feasible/infeasible decisions using a
separate transfer implementation. Synthetic data, not hardware.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from math import isqrt
import json
from copy import deepcopy
import numpy as np

HASHES={
'QN081':'55a2b1616ca12e68d2c82b86497b4fb2763ccd0529ff00f306248b017f2030b9',
'QN082':'463e59caa83731c06ec2aa657f1bc06ac11bac955332f5b6cf6a822db979f556',
'QN083':'90a030836a3fcee9b3abeb3479fa5c2d6b376aeb7690960643a70886d9e8e005',
'QN084':'792920bb5320da0f76f9eecd4db7e549692e6a203afaefde678fe44614df05a6',
'QN085':'2c40d6d33e2ef346798a9d12991b7c84ca8c9914ac4707550060233e80ff91a4',
'QN086':'6178a7b9de647676fb3bb19d7a630716c325d486598d4fcf124cb5f92c1f1807',
'QN087':'eefe055aac11134c1cb42c829431be41a6a8d198217bd7731f7b9106c9e98100',
'QN088':'288b86982e0ee93a39e33d4c104c5f5c320cadd1ffa66c1585c1cd29f4b41caf',
'QN089':'bcc671e1272f355753c96fed059e8d88bf5e83af9b41f3145f831fd4ff820580'}
Z=F(0);O=F(1);D=1<<88;S=1<<44;BASE=1<<11
KEYS=('A_interval','U_interval','V_interval')
MODES=('NONE','RUN1','BLOCK2','RUN2','RUN3')
MEM={'NONE':0,'RUN1':0,'BLOCK2':2,'RUN2':2,'RUN3':3,'RUN4':4}
def box(x):return tuple(map(F,x))
def contains(a,b):return a[0]<=b[0]<=b[1]<=a[1]
def overlaps(a,b):return max(a[0],b[0])<=min(a[1],b[1])
def meet(a,b):
    v=max(a[0],b[0]),min(a[1],b[1]);assert v[0]<=v[1];return v
def unit(a):return meet(a,(Z,O))
def div(a,b):
    assert b[0]>0
    return a[0]/b[1],a[1]/b[0]
def floor(x,T):return x.numerator*T//x.denominator
def ceil(x,T):return -floor(-x,T)
def sqrt_iv(a):
    assert 0<=a[0]<=a[1]
    lo=F(isqrt(floor(a[0],D*D)),D);hi=F(isqrt(floor(a[1],D*D)),D)
    return lo,hi if hi*hi==a[1] else hi+F(1,D)
def power(x,n):
    # independent directed grid repeated squaring (including n=0)
    a,b=D,D;u,v=floor(x,D),ceil(x,D)
    assert 0<=u<=v<=D and n>=0
    while n:
        if n&1:a=a*u//D;b=(b*v+D-1)//D
        n//=2;u=u*u//D;v=(v*v+D-1)//D
    return F(a,D),F(b,D)
def inv_monotone(iv,fn):
    a,b=0,D
    while b-a>1:
        m=(a+b)//2
        if fn(F(m,D))[1]<=iv[0]:a=m
        else:b=m
    lo=a
    a,b=0,D
    while b-a>1:
        m=(a+b)//2
        if fn(F(m,D))[0]>=iv[1]:b=m
        else:a=m
    return F(lo,D),F(b,D)
def root(iv,n):
    v=inv_monotone(unit(iv),lambda x:power(x,n))
    return (O if iv[0]==1 else v[0],Z if iv[1]==0 else v[1])
def taylor(L):
    term=total=O
    for i in range(1,33):term*=L/i;total+=term
    return total
def bern(h,n,L):
    # Use the exact Bernstein quadratic feasible region, independently
    # invert by bisection about the observed mean, no analytic formula.
    assert 0<=h<=1 and n>0
    def bad(p):return n*(h-p)**2>2*L*(p+abs(h-p)/3)
    l,r=Z,h
    if not bad(Z):a=Z
    else:
        for _ in range(88):
            m=(l+r)/2
            if bad(m):l=m
            else:r=m
        a=l
    l,r=h,O
    if not bad(O):b=O
    else:
        for _ in range(88):
            m=(l+r)/2
            if bad(m):r=m
            else:l=m
        b=r
    return a,b
def moment(k,n,L):
    a,b=bern(F(k,n),n,L);return unit((1-4*b/3,1-4*a/3))
def phase_event(x,c,k):
    a,b=power(c,2*k);return F(3,4)*(1-x*b),F(3,4)*(1-x*a)
def rounded_check(count,n,iv):
    assert 0<=count<=n
    a,b=iv
    assert a-F(1,2*n)<=F(count,n)<=b+F(1,2*n)
def factors(r):
    g,i,m=map(F,r);c=1-4*i/3;C=c*c*(1-16*g/15);B=C*(1-2*m)
    assert 0<=B<=C<=c*c<=1
    return C,B,c

def audit_old(j):
    old=j['QN085'];assert old['source_sha256']=={k:HASHES[k] for k in ('QN081','QN082','QN083','QN084')}
    assert old['previous_verifier_imports'] is False
    assert old['all_certified_QN084_budgets_independently_checked'] is True
    # Recheck the key obstruction directly from the original reports.
    a,b=(j['QN081']['cases'][k] for k in ('base','indistinguishable_partner'))
    assert factors(a['rates_gate_idle_readout'])[:2]==factors(b['rates_gate_idle_readout'])[:2]
    assert F(a['data_Z_increment_probability_exact'])!=F(b['data_Z_increment_probability_exact'])
    for d in j['QN081']['same_records_different_one_injection_logical_fidelity'].values():
        assert F(d['base_exact'])-F(d['partner_exact'])==F(d['signed_difference_exact'])!=0
    assert j['QN082']['minimum_extra_synchronous_ticks_for_uniform_identifiability_in_positive_contrast_idle_only_family']==1
    return {'prior_independent_audit':'QN085','prior_audit_results':old['independent_audits'],
            'equal_record_hidden_phase_witness_rechecked':True,
            'full_QN081_QN084_independent_reaudit_claim':False}

# Separate transfer reconstruction. A microstate is (X mask,last
# syndrome,run length). The orbit is determined by Hamming weight,
# confirmation length, and overlap with the one-hot remembered mask.
def maj(x):return int(x.bit_count()>1)
def syn(x):return x^(7 if maj(x) else 0)
def state_key(x,s,k):return x.bit_count(),k,(x&s).bit_count()
def advance(mode,t,s,k,r):
    if mode=='NONE':return 0,0,0
    if mode=='RUN1':return r,0,0
    if mode=='BLOCK2':
        return (0,r,int(r!=0)) if t%2==0 else (r if s==r else 0,0,0)
    if r==0:return 0,0,0
    if r==s and k+1==int(mode[-1]):return r,0,0
    return 0,r,k+1 if r==s else 1
@lru_cache(None)
def local_tables(C,B,mode,t):
    # Uniform background and two phase-aligned components.
    p={};q={}
    for dx,rx in product(range(2),repeat=2):
        w=(C+B*(1-2*rx))/2 if dx==0 else Z
        p[dx,rx]=(1-C)/4+w;q[dx,rx]=w
    assert sum(p.values())==1
    group=[]
    for lanes in product(p,repeat=3):
        dx=sum(u[0]<<k for k,u in enumerate(lanes));rx=sum(u[1]<<k for k,u in enumerate(lanes))
        w=O;v=O
        for u in lanes:w*=p[u];v*=q[u]
        group.append((dx,rx,w,v))
    d=1 if mode in ('NONE','RUN1') else 2 if mode=='BLOCK2' else int(mode[-1])
    memory=[(0,0)]+[(s,k) for s in (1,2,4) for k in range(1,d)]
    micros=[(x,s,k) for x in range(8) for s,k in memory]
    keys=sorted(set(state_key(*v) for v in micros));ix={u:i for i,u in enumerate(keys)}
    size=len(keys);assert size<=32
    ordinary={};signed={}
    for x,s,k in micros:
        i=ix[state_key(x,s,k)];a=[[Z]*size for _ in range(2)];b=[[Z]*size for _ in range(2)]
        for dx,rx,pv,qv in group:
            r=x^rx;act,ns,nk=advance(mode,t,s,k,syn(r));j=ix[state_key(x^dx^act,ns,nk)]
            m=maj(r);a[m][j]+=pv;b[m][j]+=qv
        if i in ordinary:assert ordinary[i]==a and signed[i]==b
        else:ordinary[i]=a;signed[i]=b
    def arrays(w):
        return np.array([[[floor(w[i][m][j],S) for j in range(size)] for i in range(size)] for m in (0,1)],dtype=np.int64)
    return keys,arrays(ordinary),arrays(signed)
def contract(v,M,axis):
    # Integer dot product using 4 base-2048 limbs of v and full
    # 44-bit M. Each unshifted dot <=32*(BASE-1)*S <2^60.
    # Propagate carries low-to-high; include exact leading unit limb.
    w=np.moveaxis(v,axis,-1);shape=w.shape;w=w.reshape(-1,shape[-1])
    carry=np.zeros_like(w);z=w.copy()
    for _ in range(4):
        carry=(carry+(z%BASE)@M)//BASE;z//=BASE
    out=carry+z@M
    assert np.all(out>=0) and int(out.sum())<=S
    return np.moveaxis(out.reshape(shape),-1,axis)
def parity_transfer(v,ms):
    a=v;b=np.zeros_like(v)
    for i,m in enumerate(ms):
        a,b=contract(a,m[0],i)+contract(b,m[1],i),contract(a,m[1],i)+contract(b,m[0],i)
    return a
@lru_cache(None)
def coeff_run(C,B,mode,ns):
    keys,P,Q=local_tables(C,B,mode,0);d=len(keys);start=keys.index((0,0,0))
    good=np.array([int(x>=2) for x,k,s in keys])
    even=(good[:,None,None]^good[None,:,None]^good[None,None,:])==0
    u=np.zeros(d,dtype=np.int64);u[start]=S
    v=np.zeros((d,d,d),dtype=np.int64);v[start,start,start]=S;w=v.copy()
    out={}
    for t in range(max(ns)):
        _,P,Q=local_tables(C,B,mode,t%2 if mode=='BLOCK2' else 0)
        u=contract(u,P[0]+P[1],0);v=parity_transfer(v,(Q,P,P));w=parity_transfer(w,(Q,Q,Q))
        n=t+1
        if n not in ns:continue
        p=F(int(u[good==0].sum()),S);q=F(int(u[good==1].sum()),S)
        A=(p**3+3*p*q*q)/2
        err=F(3*n*(2*d+4*d**3),S)
        l1=F(int(v[even].sum()),S);l3=F(int(w[even].sum()),S)
        out[n]=((A,min(F(1,2),A+(1-(p+q)**3)/2)),
                (3*l1/4,min(F(3,4),3*(l1+err)/4)),
                (l3/4,min(F(1,4),(l3+err)/4)))
    return out
def score(co,c,n):
    A,U,V=co;t=c**(3*n)
    return max(Z,A[0]+U[0]*t-V[1]*t**3),min(O,A[1]+U[1]*t-V[0]*t**3)
def safe_poly(co,c,n):
    a,b=score(co,c,n)
    return min(a,score(co,O,n)[0]),b
def audit86(j):
    checks=0;endpoints=0
    for name,d in j['results'].items():
        C,B,c=factors(d['nominal_rates_for_comparison_only'])
        assert (C,B)==(F(d['observable_C']),F(d['observable_B']))
        for mode,rr in d['results'].items():
            ns=tuple(map(int,rr));vs=coeff_run(C,B,mode,ns)
            for n in ns:
                old=rr[str(n)];co=vs[n]
                for k,iv in zip(KEYS,co):assert overlaps(iv,box(old[k]));checks+=1
                for k,ci in [('worst_class_fidelity_interval',sqrt_iv((C,C))),
                             ('best_class_fidelity_interval',(O,O)),('nominal_fidelity_interval',(c,c))]:
                    a=score(co,ci[0],n)[0];b=score(co,ci[1],n)[1]
                    assert overlaps((a,b),box(old[k]));endpoints+=1
        print('QN086 independent transfer',name,flush=True)
    return {'coefficient_interval_overlap_checks':checks,'endpoint_interval_overlap_checks':endpoints,'independent_directed_grid':S}

def audit87(j,source):
    L=F(j['Bernstein_L']);assert 2/taylor(L)<=1-F(j['confidence_lower_per_decision'])
    thresholds=plans=select=0
    for name,d in j['results'].items():
        C=F(d['observable_C']);B=F(d['observable_B']);n=d['injections'];target=F(d['target'])
        src=next(v for v in source['results'].values() if F(v['observable_C'])==C and F(v['observable_B'])==B)
        c=1-F(4,3)*F(d['nominal_idle_rate_for_design_only'])
        for mode,row in d['policy_thresholds'].items():
            rr=src['results'][mode][str(n)];co=tuple(box(rr[k]) for k in KEYS)
            if row['status']=='IMPOSSIBLE_EVEN_BEST_SPLIT':
                assert box(rr['best_class_fidelity_interval'])[1]<target
            else:
                lo=F(row['required_c_lower'])
                if lo*lo>C:assert score(co,lo,n)[1]<target or row['status']=='FULL_CLASS_CERTIFIED'
                if row['required_c_upper'] is not None:
                    hi=F(row['required_c_upper']);assert hi>=lo and hi*hi>=C
                    # The stored worst-case endpoint is sufficient in
                    # FULL_CLASS cases; otherwise use concave envelope.
                    assert (box(rr['worst_class_fidelity_interval'])[0]>=target if row['status']=='FULL_CLASS_CERTIFIED'
                            else safe_poly(co,hi,n)[0]>=target)
            thresholds+=1
        cand=[v for v in d.get('calibration_candidates',[]) if v['status']=='CERTIFIED_SUFFICIENT_DECISION_BUDGET']
        for v in cand:
            k=v['ticks'];N=v['replicates'];hi=F(d['policy_thresholds'][v['policy']]['required_c_upper'])
            q=phase_event(B**4,c,k);crit=phase_event(B**4,hi,k)
            a=L/(3*N);radius=a+sqrt_iv((a*a+2*L*q[1]/N,)*2)[1]
            h=min(O,q[1]+radius)
            upper=bern(h,N,L)[1]
            assert upper<=crit[0],(name,k,N)
            assert v['readout_records']==2*N and v['extra_pair_idle_locations']==3*k*N
            assert F(v['confidence_upper_in_planning_envelope_exact'])<=F(v['acceptance_threshold_lower_exact'])
            plans+=1
        for r in d.get('cost_selections',[]):
            if not cand:assert r['status']=='FALLBACK_NO_CERTIFIED_BUDGET';continue
            w=F(r['idle_weight'])
            def cost(v):return v['readout_records']+w*v['extra_pair_idle_locations']
            v=min(cand,key=lambda v:(cost(v),v['memory_bits_per_group'],v['replicates'],v['ticks'],v['policy']))
            assert (r['policy'],r['ticks'],r['replicates'],F(r['weighted_cost_exact']))==(v['policy'],v['ticks'],v['replicates'],cost(v));select+=1
    return {'thresholds_checked':thresholds,'sufficient_design_budgets_independently_rechecked':plans,'cost_selections_checked':select,'conditional_exact_C_B_assumption':True}

def persistent(x,C,k):
    # expansion of three adjacent sign products
    y=C*C
    return (1+2*x-x*y**(k-1)-2*x*y**k+x*x-x*y**(k+1))/8
def persist_oracle(C,B,k):
    # Independent character-level pair of physical lanes; use direct
    # Walsh inversion of the two-lane joint law. Keep four records.
    law={(d,r):(1+(-1)**d*C*C+(-1)**r*B*B+(-1)**(d^r)*B*B)/4 for d,r in product(range(2),repeat=2)}
    paths={(0,()):F(1,3),(1,()):F(2,3)}
    for t in range(k+3):
        nxt=defaultdict(F)
        for (x,h),p in paths.items():
            for (d,r),w in law.items():
                rec=h+(x^r,) if t in (0,1,k+1,k+2) else h
                nxt[x^d,rec]+=p*w
        paths=nxt
    return sum(p for (_,h),p in paths.items() if h[0]==h[1] and h[2]==h[3] and h[1]!=h[2])
def persist_inverse(x,p,k):
    a,b=x;l,u=p
    h=meet((max(Z,4+(1-b)**2/b-8*u/a),min(F(4),4+(1-a)**2/a-8*l/b)),(Z,F(4)))
    def fn(y):
        lo,hi=power(y,k-1)
        return lo*(1+y)**2,hi*(1+y)**2
    return sqrt_iv(inv_monotone(h,fn))
def region(x,y,ps,idles):
    B=sqrt_iv(sqrt_iv(x))
    C=(Z,O) if y is None else sqrt_iv(unit(div(y,x)))
    C=meet(C,(B[0],O))
    for k,p in ps:C=meet(C,persist_inverse(x,p,k))
    B=meet(B,(Z,C[1]))
    c=(sqrt_iv((C[0],C[0]))[0],O)
    for k,z in idles:c=meet(c,root(unit(div(z,x)),2*k))
    return C,B,c
def envelopes(C,B):
    a,b=C;u,v=B;G=1<<44
    lo=tuple(F(floor(x,G),G) for x in (1-b,(a+u)/2,max(Z,(a-v)/2)))
    hi=tuple(F(ceil(x,G),G) for x in (1-a,(b+v)/2,min(O,(b-u)/2)))
    return lo,hi
def params(w):
    K=sum(w);assert K>0
    return (w[1]+w[2])/K,(w[1]-w[2])/K,K
def ref_score(w,mode,n,c):
    C,B,K=params(w)
    return score(coeff_run(C,B,mode,(n,))[n],c,n),K
TASKS={'moderate_16':(16,F(99,100)),'moderate_32':(32,F(99,100)),'moderate_64':(64,F(99,100)),
       'weak_96':(96,F(999,1000)),'readout_32_strict':(32,F(98525,100000)),'readout_32_high_target':(32,F(99,100))}
def verify_region(dec,reg,truth,n,target):
    if not dec['policy_bounds']:assert dec['status']=='MORE_BASELINE_CONTRAST_REQUIRED';return 0
    saved=tuple(box(dec[key]) for key in ('observable_C_interval','observable_B_interval','c_interval'))
    # Require exact containment of our independently refined 88-bit
    # intervals and of the rounded-count synthetic design point.
    for s,v,t in zip(saved,reg,truth):
        assert s[0]<=t<=s[1]
        assert s[0]<=v[0]<=v[1]<=s[1],(s,v)
    lo,hi=envelopes(*saved[:2])
    assert tuple(map(F,dec['lower_mixture_weights']))==lo
    assert tuple(map(F,dec['upper_mixture_weights']))==hi
    assert sum(hi)==F(dec['upper_envelope_scale']) and sum(lo)<=1<=sum(hi)
    # Pointwise domination follows by nonnegative mixture components.
    C,B,c=truth;ww=(1-C,(C+B)/2,(C-B)/2)
    assert all(a<=b<=d for a,b,d in zip(lo,ww,hi))
    rows=dec['policy_bounds'];assert tuple(rows)==MODES
    good=[];bad=[]
    for m,v in rows.items():
        a=F(v['fidelity_lower_exact']);b=O if v['fidelity_upper_exact'] is None else F(v['fidelity_upper_exact'])
        assert 0<=a<=b<=1 and v['memory_bits_per_group']==MEM[m]
        if a>=target:good.append(m)
        if b<target:bad.append(m)
    if dec['status']=='CERTIFIED_ACCEPT':
        assert good and dec['selected']==min(good,key=lambda m:(MEM[m],-F(rows[m]['fidelity_lower_exact']),m))
    elif dec['status']=='CERTIFIED_REJECT_LIBRARY':assert len(bad)==len(rows)
    else:assert not good and len(bad)<len(rows)
    return 1

def terminal(dec,n,target):
    st=dec['status'];rows=dec['policy_bounds']
    if st not in ('CERTIFIED_ACCEPT','CERTIFIED_REJECT_LIBRARY'):return 0
    c=box(dec['c_interval']);lo=tuple(map(F,dec['lower_mixture_weights']));hi=tuple(map(F,dec['upper_mixture_weights']))
    if st=='CERTIFIED_ACCEPT':
        m=dec['selected'];a,K=ref_score(hi,m,n,c[0]);b,_=ref_score(hi,m,n,O)
        # Same mathematically conservative lower envelope, independent
        # transfer. Use the worst of the two lower endpoints.
        cert=max(Z,1-K**(9*n)*(1-min(a[0],b[0])))
        assert cert>=target,(st,n,m,float(cert),float(target))
        upper=max(Z,1-K**(9*n)*(1-a[1]))
        assert F(rows[m]['fidelity_lower_exact'])<=upper
        return 1
    for m in rows:
        a,J=ref_score(lo,m,n,c[1])
        cert=min(O,1-J**(9*n)*(1-a[1]))
        assert cert<target,(st,n,m,float(cert),float(target))
        lower=min(O,1-J**(9*n)*(1-a[0]))
        assert F(rows[m]['fidelity_upper_exact'])>=lower
    return len(rows)

def audit88_89(j,which):
    total=0;term=0;costs={};tails=0
    for name,d in j['results'].items():
        n,target=TASKS[name];truth=factors(d['design_rates_for_comparison_only']);C,B,c=truth;xtrue=B**4
        x=(Z,O);y=(Z,O) if which==88 else None;ps=[];idles=[]
        countB=countP=countI=records=idle=0;spent=Z
        for i,r in enumerate(d['looks'],1):
            delta=F(1,100*i*(i+1));spent+=delta
            L=F(r['Bernstein_L'] if which==88 else r['L'])
            assert F(r['conditional_failure_budget'] if which==88 else r['delta'])==delta
            assert 6/taylor(L)<=delta;tails+=1
            if which==88:
                nb=r['baseline_trials_fresh'];k0,k1=r['baseline_counts']
                rounded_check(k0,nb,(F(3,4)*(1-xtrue),)*2)
                rounded_check(k1,nb,(F(3,4)*(1-xtrue*C*C),)*2)
                x=meet(x,moment(k0,nb,L));y=meet(y,moment(k1,nb,L))
                countB+=nb;records+=3*nb
            else:
                nb,kb,nc,k,kc=(r[t] for t in ('B_trials','B_nonzero_count','persistent_trials','lag','persistent_count'))
                rounded_check(kb,nb,(F(3,4)*(1-xtrue),)*2)
                rounded_check(kc,nc,(persistent(xtrue,C,k),)*2)
                x=meet(x,moment(kb,nb,L));ps.append((k,bern(F(kc,nc),nc,L)))
                countB+=nb;countP+=nc;records+=2*nb+(k+3)*nc
            dec=r['after_baseline'];reg=region(x,y,ps,idles) if x[0]>0 else None
            if reg:total+=verify_region(dec,reg,truth,n,target)
            if 'after_probe' in r:
                k=r['probe_ticks'];ns=r['probe_trials_fresh'] if which==88 else r['probe_trials'];s=r['probe_nonzero_count'] if which==88 else r['probe_count']
                assert dec.get('probe_needed') is True
                rounded_check(s,ns,phase_event(xtrue,c,k))
                idles.append((k,moment(s,ns,L)));countI+=ns;records+=2*ns;idle+=3*k*ns
                dec=r['after_probe'];total+=verify_region(dec,region(x,y,ps,idles),truth,n,target)
        assert spent<F(1,100) and dec==d['decision']
        if which==88:
            assert (countB,countI,records,idle,records+idle)==tuple(d[k] for k in ('baseline_trials','probe_trials','total_readout_records','extra_pair_idle_locations','weighted_cost_equal_record_and_idle'))
            assert spent==F(d['spent_failure_budget_exact'])
        else:
            assert (countB,countP,countI,records,idle,records+idle)==tuple(d[k] for k in ('B_trials','persistent_trials','idle_probe_trials','readout_records_all_intermediate_counted','extra_pair_idle_locations','equal_record_and_idle_cost'))
            assert records==d['calibration_injection_slots']
        term+=terminal(dec,n,target)
        costs[name]=(dec['status'],records+idle)
        print('QN'+str(which).zfill(3),name,dec['status'],'cost',records+idle,flush=True)
    return {'confidence_looks_checked':tails,'confidence_regions_and_decision_logic_checked':total,
            'terminal_policy_certificates_independently_recomputed':term},costs

def main():
    here=Path(__file__).resolve().parent.parent;js={}
    for q,h in HASHES.items():
        p=here/q
        assert sha256((p/'verify.py').read_bytes()).hexdigest()==h,(q,'source hash mismatch')
        j=json.loads((p/'verification.json').read_text());assert j['checkpoint']==q and j['status']=='PASS' and j['physical_validation_claim'] is False
        js[q]=j
    old=audit_old(js);a=audit86(js['QN086']);b=audit87(js['QN087'],js['QN086'])
    c,cost=audit88_89(js['QN088'],88);d,new=audit88_89(js['QN089'],89)
    count=0;comp={}
    for name,(st,n) in new.items():
        ost,o=cost[name];r=js['QN089']['results'][name]['QN088_comparison']
        yes=ost==st and st in ('CERTIFIED_ACCEPT','CERTIFIED_REJECT_LIBRARY') and n<o
        assert (o,n,yes)==(r['old_equal_record_idle_cost'],r['new_equal_record_idle_cost'],r['reduced_cost_same_terminal_decision'])
        assert abs(float(F(o,n))-r['cost_ratio_old_over_new'])<1e-12
        comp[name]={'same_certified_decision_with_reduced_cost':yes,'old_cost':o,'new_cost':n,'ratio_exact':str(F(o,n))}
        count+=int(yes)
    assert count==5
    oracle_checks=0
    for C,B in ((O,F(9,10)),(F(8,10),F(7,10)),(F(999,1000),F(97,100)),(O,O)):
        for k in (1,2,5,16):
            x=B**4;p=persistent(x,C,k);assert p==persist_oracle(C,B,k)
            if C==1:assert p==(1-x)**2/8
            oracle_checks+=1
    assert sqrt_iv((F(4),F(4)))==(F(2),F(2))
    witness=js['QN089']['results']['moderate_32']
    truth=factors(witness['design_rates_for_comparison_only'])
    corrupt=deepcopy(witness['decision'])
    reg=tuple(box(corrupt[k]) for k in ('observable_C_interval','observable_B_interval','c_interval'))
    corrupt['upper_mixture_weights'][0]='0'
    try:verify_region(corrupt,reg,truth,32,F(99,100))
    except AssertionError:pass
    else:raise AssertionError('corrupt envelope accepted')
    report={'corrupt_mixture_certificate_rejected':True,'sqrt_boundary_control':True,'checkpoint':'QN090','status':'PASS','source_sha256':HASHES,'prior_verifier_imports':False,
            'QN081_QN085':old,'QN086':a,'QN087':b,'QN088':c,'QN089':d,
            'independent_persistent_event_replays':oracle_checks,'resource_comparison':comp,'certified_cost_reductions':count,
            'independent_finite_sample_theory_scope':'Bernstein inversion, union budget, count and confidence reconstruction; terminal policy decisions independently re-certified',
            'nonterminal_transfer_coefficients_not_all_recomputed':True,
            'independent_interval_overlap_not_bitwise_coefficient_reproduction':True,
            'global_sample_or_policy_optimum_claim':False,'physical_validation_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN090 — Independent observable-noise and calibration audit')
if __name__=='__main__':main()
