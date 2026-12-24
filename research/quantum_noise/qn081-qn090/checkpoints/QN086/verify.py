#!/usr/bin/env python3
"""QN086: recovery over observable noise-equivalence classes.

Under QN081's independent homogeneous Pauli model, no added idle,
clean initial code, commuting T injections, known virtual frames,
fresh ideal resources and ideal final decoder, use C and B alone.
All-horizon polynomial certificate for fixed relative-record policies.
No physical validation or finite-observation calibration claim.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from functools import lru_cache
from math import isqrt
from pathlib import Path
import json
import numpy as np

Z=F(0);O=F(1)
BASE=1<<26;S=BASE*BASE
MASKS=(0,1,2,4)
MODES=('NONE','RUN1','BLOCK2','RUN2','RUN3','RUN4')
BITS={'NONE':0,'RUN1':0,'BLOCK2':2,'RUN2':2,'RUN3':3,'RUN4':4}
def maj(m):return int(m.bit_count()>=2)
def syn(m):return m^(7*maj(m))
def sign(b):return -1 if b else 1

def from_rates(r):
    g,i,p=r;c=1-F(4,3)*i;a=1-F(16,15)*g;b=1-2*p
    assert 0<=a<=1 and 0<=b<=1 and 0<=c<=1
    return c,c*c*a,c*c*a*b

def rates_for(c,C,B):
    assert 0<C<=c*c and 0<=B<=C and c<=1
    return (F(15,16)*(1-C/(c*c)),F(3,4)*(1-c),(1-B/C)/2)

def projected_lane(C,B):
    p={(x,r):(1+sign(x)*C+sign(r)*B+sign(x^r)*B)/4
        for x,r in product(range(2),repeat=2)}
    # Signed conditional Z measure at c=1. Inversion of four v=1
    # Walsh characters gives nonnegative mass concentrated at dx=0.
    z={(x,r):F(int(x==0),2)*(C+sign(r)*B)
        for x,r in product(range(2),repeat=2)}
    assert sum(p.values())==1 and all(0<=z[k]<=p[k] for k in p)
    return p,z

def lane(C,B,c):
    p,z=projected_lane(C,B)
    law={(x,v,r):(p[x,r]+sign(v)*c*z[x,r])/2
        for x,v,r in product(range(2),repeat=3)}
    assert sum(law.values())==1 and all(v>=0 for v in law.values())
    return law

def primitive(rates):
    g,i,p=rates
    a=[1-i]+[i/3]*3;b=[1-g]+[g/15]*15;d=[1-p,p]
    law=defaultdict(F)
    for u,v,w,e,k in product(range(4),range(4),range(16),range(2),range(4)):
        x=(u&1)^(w&1)^(k&1)
        z=(u>>1)^(v>>1)^((w>>2)&1)^(k>>1)
        rx=(u&1)^(v&1)^((w>>1)&1)^e
        law[x,z,rx]+=a[u]*a[v]*b[w]*d[e]*a[k]
    assert sum(law.values())==1
    return dict(law)

@lru_cache(None)
def group(C,B):
    p,z=projected_lane(C,B)
    P=defaultdict(F);Q=defaultdict(F)
    for a,b,c in product(p,repeat=3):
        dx=a[0]+2*b[0]+4*c[0];rx=a[1]+2*b[1]+4*c[1]
        P[dx,rx]+=p[a]*p[b]*p[c]
        Q[dx,rx]+=z[a]*z[b]*z[c]
    assert sum(P.values())==1 and all(0<=Q[k]<=v for k,v in P.items())
    return dict(P),dict(Q)

def action(mode,s,k,r,t):
    if mode=='NONE':return 0,0,0
    if mode=='RUN1':return r,0,0
    if mode=='BLOCK2':
        if t%2==0:return 0,r,int(bool(r))
        return (r if r==s else 0),0,0
    depth=int(mode[-1])
    if not r:return 0,0,0
    if r!=s:return 0,r,1
    return (r,0,0) if k+1==depth else (0,r,k+1)

def key(st):
    x,s,k=st
    return (x.bit_count(),k,int(bool(x&s)))
def states(mode):
    if mode in ('NONE','RUN1'):m=[(0,0)]
    else:
        depth=2 if mode=='BLOCK2' else int(mode[-1])
        m=[(0,0)]+[(s,k) for k in range(1,depth) for s in MASKS[1:]]
    return [(x,s,k) for x,(s,k) in product(range(8),m)]

@lru_cache(None)
def matrices(C,B,mode,stage):
    P,Q=group(C,B); st=states(mode)
    rep=sorted(set(map(key,st))); ix={v:j for j,v in enumerate(rep)}
    d=len(rep); exact={};signed={}
    for state in st:
        x,s,k=state;i=ix[key(state)]
        p=[[Z]*d for _ in range(2)];q=[[Z]*d for _ in range(2)]
        for (dx,rx),w in P.items():
            rr=x^rx;m=maj(rr)
            a,ns,nk=action(mode,s,k,syn(rr),stage)
            j=ix[key((x^dx^a,ns,nk))]
            p[m][j]+=w;q[m][j]+=Q[dx,rx]
        assert sum(map(sum,p))==1
        assert all(0<=q[m][j]<=p[m][j] for m,j in product(range(2),range(d)))
        if i in exact:assert p==exact[i] and q==signed[i]
        else:exact[i]=p;signed[i]=q
    # Every row of the two-label ordinary kernel sums to one, every
    # signed row <= one. Integer entry floors are nonnegative.
    Pa=np.array([[[int(exact[i][m][j]*S) for j in range(d)] for i in range(d)] for m in range(2)],dtype=np.int64)
    Qa=np.array([[[int(signed[i][m][j]*S) for j in range(d)] for i in range(d)] for m in range(2)],dtype=np.int64)
    assert d<=32 and np.all(Qa<=Pa)
    return rep,Pa,Qa

def contract(v,M,axis):
    # Exact base-2^26 limb contraction: intermediate dot products
    # fit signed int64 for d<=32; floor only after full dot product.
    w=np.moveaxis(v,axis,-1);shape=w.shape;d=shape[-1]
    w=w.reshape(-1,d)
    vl=w%BASE;vh=w//BASE;ml=M%BASE;mh=M//BASE
    c0=vl@ml;c1=vh@ml+vl@mh+c0//BASE
    c2=vh@mh+c1//BASE
    assert np.all(c2>=0) and np.all(c2<=S)
    return np.moveaxis(c2.reshape(shape),-1,axis)

def even_step(v,mats):
    e=v;o=np.zeros_like(v)
    for axis,M in enumerate(mats):
        ae=contract(e,M[0],axis);be=contract(e,M[1],axis)
        ao=contract(o,M[0],axis);bo=contract(o,M[1],axis)
        e,o=ae+bo,be+ao
        assert int(e.sum())+int(o.sum())<=S
    return e

def sqrt_out(x):
    # Arbitrary rational square root bounds; choose precision relative
    # to the quantity so small C^(3n) is not lost (not needed near 1).
    scale=1<<80
    a=isqrt(x.numerator*scale*scale//x.denominator)
    lo=F(a,scale)
    return lo,lo if lo*lo==x else F(a+1,scale)
def interval(x,y):
    a,b=max(Z,x),min(O,y)
    assert a<=b
    return a,b

def evaluate(A,U,V,t):
    # F(t)=A+U*t-V*t^3, true derivative >=0 since U>=3V.
    # t enclosure, coefficient enclosures independent; monotonic
    # permits endpoints without cross-dependency overestimation.
    a,b=t
    lo,hi=interval(A[0]+U[0]*a-V[1]*a**3,A[1]+U[1]*b-V[0]*b**3)
    # Round outward again to a compact exact certificate representation.
    # Avoid serializing thousands of decimal digits at long horizons.
    T=1<<60
    l=F(lo.numerator*T//lo.denominator,T)
    h=F(-(-hi.numerator*T//hi.denominator),T)
    return l,h

def ivjson(v):return [str(v[0]),str(v[1])]
def num(v):return [float(x) for x in v]

def prefix(C,B,mode,horizons,nominal_c):
    reps,P,Q=matrices(C,B,mode,0);d=len(reps)
    start=reps.index((0,0,0))
    u=np.zeros(d,dtype=np.int64);u[start]=S
    v1=np.zeros((d,d,d),dtype=np.int64);v1[start,start,start]=S
    v3=v1.copy()
    good=np.array([int(k[0]>=2) for k in reps],dtype=np.int64)
    even=(good[:,None,None]^good[None,:,None]^good[None,None,:])==0
    rows={}
    for n in range(1,max(horizons)+1):
        stage=(n-1)%2 if mode=='BLOCK2' else 0
        rr,P,Q=matrices(C,B,mode,stage);assert rr==reps
        u=contract(u,P[0]+P[1],0)
        v1=even_step(v1,(Q,P,P))
        v3=even_step(v3,(Q,Q,Q))
        if n not in horizons:continue
        p=sum(int(u[j]) for j in range(d) if good[j]==0)
        q=sum(int(u[j]) for j in range(d) if good[j]==1)
        assert p+q<=S
        a=F(p**3+3*p*q*q,2*S**3)
        # Local u is a pointwise lower bound. Missing product mass
        # covers the entire unconditional parity success error.
        A=(a,min(F(1,2),a+(1-F((p+q)**3,S**3))/2))
        # One axis: at most 2d grid units in row loss (ordinary or
        # signed), plus <4d^3 floor losses in split parity contraction.
        # L1 error cannot grow under a substochastic transfer. Three
        # axes per step therefore give the following global bound.
        loss=F(3*n*(2*d+4*d**3),S)
        l1=F(int(v1[even].sum()),S);l3=F(int(v3[even].sum()),S)
        U=(3*l1/4,min(F(3,4),3*(l1+loss)/4))
        V=(l3/4,min(F(1,4),(l3+loss)/4))
        assert U[1]>=3*V[0]
        worst=evaluate(A,U,V,sqrt_out(C**(3*n)))
        best=evaluate(A,U,V,(O,O))
        nominal=evaluate(A,U,V,(nominal_c**(3*n),nominal_c**(3*n)))
        # Mathematical monotonicity allows these coupled interval orders.
        assert worst[0]<=nominal[1] and nominal[0]<=best[1]
        rows[str(n)]={'A_interval':ivjson(A),'U_interval':ivjson(U),'V_interval':ivjson(V),
            'worst_class_fidelity_interval':ivjson(worst),'worst_class_fidelity':num(worst),
            'best_class_fidelity_interval':ivjson(best),'best_class_fidelity':num(best),
            'nominal_fidelity_interval':ivjson(nominal),'nominal_fidelity':num(nominal),
            'signed_transfer_L1_error_upper':str(loss),'orbit_states':d,
            'class_continuum_certified':True,'additional_idle_ticks':0,
            'extra_quantum_measurements':0,'extra_physical_feedback_gates':0,
            'injection_pair_CNOTs':9*n,'memory_bits_per_group':BITS[mode]}
    return rows

# Independent short exact physical-Pauli paths, no compressed matrices.
@lru_cache(None)
def full_group(rates):
    L=primitive(rates);g=defaultdict(F)
    for (a,p),(b,q),(c,s) in product(L.items(),repeat=3):
        g[a[0]+2*b[0]+4*c[0],a[1]^b[1]^c[1],a[2]+2*b[2]+4*c[2]]+=p*q*s
    return {k:v for k,v in g.items() if v}

@lru_cache(None)
def exact_local(rates,mode,n):
    v={(0,0,0,0,0):O}
    for t in range(n):
        w=defaultdict(F)
        for (x,z,s,k,h),p in v.items():
            for (dx,dz,rx),q in full_group(rates).items():
                rr=x^rx;m=maj(rr)
                a,ns,nk=action(mode,s,k,syn(rr),t)
                w[x^dx^a,z^dz,ns,nk,h|(m<<t)]+=p*q
        v=w
    out=defaultdict(F)
    for (x,z,s,k,h),p in v.items():out[h,maj(x),z]+=p
    assert sum(out.values())==1
    return out

def direct_score(rates,mode,n,coef=False):
    local=exact_local(rates,mode,n);A=U=V=F(0);score=F(0)
    for (a,p),(b,q),(c,s) in product(local.items(),repeat=3):
        if a[1]^b[1]^c[1]:continue
        v=p*q*s;A+=v/2
        h=a[0]^b[0]^c[0]
        if h:
            score+=v/2
        else:
            lz=int(a[2]+b[2]+c[2]>=2)
            score+=v*(1-lz)
            U+=v*(sign(a[2])+sign(b[2])+sign(c[2]))/4
            V+=v*sign(a[2]^b[2]^c[2])/4
    if coef:
        assert 0<=3*V<=U and A+U-V==score
        return A,U,V
    return score

def inside(x,iv):
    l,h=map(F,iv);return l<=x<=h

def controls():
    C=F(99,100)**2;B=C*F(97,100)
    cseq=(F(99,100),F(199,200),O)
    primitive_checks=0
    for c in cseq:
        r=rates_for(c,C,B)
        assert primitive(r)==lane(C,B,c)
        primitive_checks+=2048
    count=0;checks=0
    for mode in ('NONE','RUN1','RUN2','BLOCK2','RUN3'):
        rows=prefix(C,B,mode,(1,2),O)
        for n in (1,2):
            A,U,V=direct_score(rates_for(O,C,B),mode,n,True)
            row=rows[str(n)]
            for k,v in [('A_interval',A),('U_interval',U),('V_interval',V)]:
                assert inside(v,row[k]);checks+=1
            last=Z
            for c in cseq:
                t=c**(3*n);expected=A+U*t-V*t**3
                direct=direct_score(rates_for(c,C,B),mode,n)
                assert expected==direct and direct>=last
                last=direct;count+=1
            assert inside(direct_score(rates_for(cseq[0],C,B),mode,n),row['worst_class_fidelity_interval'])
            assert inside(last,row['best_class_fidelity_interval'])
    return {'primitive_fault_paths_verified':primitive_checks,'exact_polynomial_fidelity_checks':count,
            'coefficient_interval_checks':checks,'direct_endpoint_checks':20}

def selection(rows,target):
    good=[];bad=[]
    for m,v in rows.items():
        a,b=map(F,v['worst_class_fidelity_interval'])
        if a>=target:good.append(m)
        if b<target:bad.append(m)
    if not good:
        return {'status':'FALLBACK_LIBRARY_INFEASIBLE' if len(bad)==len(rows) else 'INCONCLUSIVE',
                'certified_infeasible_policies':bad,'target':str(target)}
    m=min(good,key=lambda k:(BITS[k],-F(rows[k]['worst_class_fidelity_interval'][0]),k))
    minmem=all(k in bad for k in rows if BITS[k]<BITS[m])
    return {'status':'CERTIFIED_MINIMUM_LIBRARY_MEMORY' if minmem else 'CERTIFIED_FEASIBLE',
        'selected':m,'memory_bits_per_group':BITS[m],'target':str(target),
        'certified_lower':rows[m]['worst_class_fidelity'][0],
        'minimum_library_memory_certified':minmem,
        'feasible_policies':good,'certified_infeasible_policies':bad}

def main():
    ctrl=controls()
    cases={
      'moderate':((F(1,1000),F(1,100000),F(1,1000)),(16,32,64),F(99,100)),
      'weak':((F(1,10000),F(1,1000000),F(1,10000)),(32,64,96),F(999,1000)),
      'readout_dominated':((F(1,10000),F(1,1000000),F(1,100)),(16,32,64),F(197,200)),
      'QN081_base':((F(1,100),F(1,1000),F(1,200)),(1,4,8),F(99,100)),
    }
    results={}
    for name,(r,ns,target) in cases.items():
        c,C,B=from_rates(r); assert 0<B<=C<=1
        allrows={}
        for mode in MODES:
            allrows[mode]=prefix(C,B,mode,ns,c)
            v=allrows[mode][str(ns[-1])]
            print(name,mode,'n',ns[-1],'worst',v['worst_class_fidelity'],
                  'nominal',v['nominal_fidelity'],flush=True)
        dec={str(n):selection({k:v[str(n)] for k,v in allrows.items()},target) for n in ns}
        for n,res in dec.items():print('selection',name,n,res,flush=True)
        results[name]={'observable_C':str(C),'observable_B':str(B),
          'equivalence_class_c_interval_exact_outward':ivjson((sqrt_out(C)[0],O)),
          'nominal_rates_for_comparison_only':[str(x) for x in r],
          'results':allrows,'decisions':dec}
    report={'checkpoint':'QN086','status':'PASS','controls':ctrl,
      'all_horizon_polynomial':'F=A+U*c^(3n)-V*c^(9n), 0<=3V<=U, sqrt(C)<=c<=1',
      'observable_class_worst_c':'sqrt(C)','observable_class_best_c':'1',
      'worst_gate_rate_exact':'0','worst_idle_rate':'3/4*(1-sqrt(C))',
      'observable_geometry_requires_only_C_and_B':True,
      'hidden_gate_idle_split_not_required_for_worst_case_certificate':True,
      'directed_integer_scale':S,'results':results,
      'no_added_idle_or_quantum_syndrome_operations':True,
      'homogeneous_independent_uniform_Pauli_fault_model':True,
      'ideal_final_decoder_and_fresh_resource_assumptions':True,
      'population_observables_supplied_not_estimated':True,
      'finite_observation_confidence_claim':False,
      'global_policy_optimality_claim':False,'physical_validation_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN086 — Observable-class certified quantum recovery')

if __name__=='__main__':main()
