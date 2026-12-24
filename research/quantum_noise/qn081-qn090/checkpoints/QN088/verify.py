#!/usr/bin/env python3
"""QN088: finite-observation, adaptive recovery decision certificate.

Uses the hash-pinned QN086 transfer engine for exact reference loss
bounds. Confidence sets on observable population contrasts are built
from fresh iid batches, with summable conditional error allocations.
A normalized three-component mixture envelope transfers nonnegative
loss bounds to every compatible C,B,c. QN087's exact-C,B assumption
is removed. Baseline and probe examples use rounded expected counts,
not random or experimental data.
"""
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import isqrt
from pathlib import Path
import importlib.util,sys,argparse,json

HASH='6178a7b9de647676fb3bb19d7a630716c325d486598d4fcf124cb5f92c1f1807'
Z=F(0);O=F(1);S=1<<64;G=1<<44;OUT=1<<60
MODES=('NONE','RUN1','BLOCK2','RUN2','RUN3')
MEM={'NONE':0,'RUN1':0,'BLOCK2':2,'RUN2':2,'RUN3':3}
DELTA=F(1,100)
ENGINE=None

def load_engine():
    global ENGINE
    p=Path(__file__).resolve().parent.parent/'QN086'/'verify.py'
    assert sha256(p.read_bytes()).hexdigest()==HASH,'QN086 source hash mismatch'
    sp=importlib.util.spec_from_file_location('qn086_pinned',p)
    m=importlib.util.module_from_spec(sp);sys.modules[sp.name]=m;sp.loader.exec_module(m)
    ENGINE=m

def factors(r):
    pg,pi,pr=r;c=1-F(4,3)*pi;C=c*c*(1-F(16,15)*pg);B=C*(1-2*pr)
    assert 0<=B<=C<=c*c<=1
    return c,C,B

def sqrt_iv(x):
    assert x>=0
    a=isqrt(x.numerator*S*S//x.denominator)
    lo=F(a,S)
    return lo,lo if lo*lo==x else F(a+1,S)

def intersect(a,b):
    l,h=max(a[0],b[0]),min(a[1],b[1])
    if l>h:raise ValueError('empty simultaneous confidence region')
    return l,h
def unit(a):return intersect(a,(Z,O))
def div(a,b):
    if b[0]<=0:raise ValueError('zero contrast not excluded')
    return a[0]/b[1],a[1]/b[0]
def sqrt_pair(a):return sqrt_iv(a[0])[0],sqrt_iv(a[1])[1]

def pow_int(l,h,k):
    a=b=S
    while k:
        if k&1:a=a*l//S;b=(b*h+S-1)//S
        k//=2
        if k:l=l*l//S;h=(h*h+S-1)//S
    return a,b

def power_bounds(x,k):
    l=x.numerator*S//x.denominator;h=-(-x.numerator*S//x.denominator)
    a,b=pow_int(l,h,k)
    return F(a,S),F(b,S)
def nthroot(x,k):
    x=unit(x);assert k>=1
    if k==1:return x
    a,b=0,S
    while b-a>1:
        m=(a+b)//2
        if F(pow_int(m,m,k)[1],S)<=x[0]:a=m
        else:b=m
    lo=S if x[0]==1 else a
    a,b=0,S
    while b-a>1:
        m=(a+b)//2
        if F(pow_int(m,m,k)[0],S)>=x[1]:b=m
        else:a=m
    hi=0 if x[1]==0 else b
    assert lo<=hi
    return F(lo,S),F(hi,S)

def exp_certificate(delta):
    L=F(1,4)
    while True:
        term=v=O
        for k in range(1,33):term*=L/k;v+=term
        if 6/v<=delta:return L,v
        L+=F(1,4)

def ci(k,n,L):
    if not isinstance(k,int) or not isinstance(n,int) or not 0<=k<=n or n<=0:
        raise ValueError('invalid count')
    h=F(k,n);a=2*L/(3*n);b=4*L/(3*n)
    dl=sqrt_iv(a*a+2*L*h/n)[1]-a
    du=sqrt_iv(b*b+2*L*h/n)[1]+b
    return max(Z,h-dl),min(O,h+du)
def moment_ci(k,n,L):
    a,b=ci(k,n,L)
    return unit((1-F(4,3)*b,1-F(4,3)*a))

def region(x,y,probes):
    # x=B^4, y=B^4 C^2 from short lags. Each probe z=B^4 c^(2k).
    # Physical positive-sign domain. Avoid division without contrasts.
    if x[0]<=0:return None
    B=sqrt_pair(sqrt_pair(x))
    C=sqrt_pair(unit(div(y,x)))
    C=intersect(C,(B[0],O))
    B=intersect(B,(Z,C[1]))
    c=(sqrt_iv(C[0])[0],O)
    for k,z in probes:
        d=unit(div(z,x))
        c=intersect(c,nthroot(d,2*k))
    return C,B,c

def quant(x,up):
    if up:return F(-(-x.numerator*G//x.denominator),G)
    return F(x.numerator*G//x.denominator,G)
def envelopes(C,B):
    # At fixed c: weights w0=1-C, w1=(C+B)/2, w2=(C-B)/2.
    # First component uniform over (dx,dz,rx); other two have
    # dx=0, fixed rx and Z Bernoulli with sign expectation c.
    # A coordinatewise upper/lower envelope of these weights can
    # dominate/under-dominate the true law even without identifying c.
    a,b=C;u,v=B
    low=[1-b,(a+u)/2,max(Z,(a-v)/2)]
    high=[1-a,(b+v)/2,min(O,(b-u)/2)]
    low=tuple(quant(x,False) for x in low)
    high=tuple(quant(x,True) for x in high)
    assert all(0<=l<=h for l,h in zip(low,high))
    assert sum(low)<=1<=sum(high)
    return low,high

def ref_params(w):
    t=sum(w)
    if t==0:return None
    p=tuple(x/t for x in w);C=p[1]+p[2];B=p[1]-p[2]
    assert 0<=B<=C<=1
    return C,B,t

@lru_cache(None)
def reference(C,B,mode,n):
    assert ENGINE is not None
    # The QN086 envelope polynomial is valid for every c in [0,1]
    # for this algebraic probability mixture, even if c<sqrt(C).
    row=ENGINE.prefix(C,B,mode,(n,),O)[str(n)]
    return tuple(tuple(map(F,row[k])) for k in ('A_interval','U_interval','V_interval'))

def poly(co,c,n):
    A,U,V=co;t=c**(3*n)
    assert U[1]>=3*V[0]
    l=min(A[0]+U[0]*t-V[1]*t**3,A[0]+U[0]-V[1])
    u=A[1]+U[1]*t-V[0]*t**3
    return max(Z,l),min(O,u)
def compact(a,b):
    assert 0<=a<=b<=1
    return F(a.numerator*OUT//a.denominator,OUT),F(-(-b.numerator*OUT//b.denominator),OUT)

def required_c(co,n,target):
    """Only a sufficient threshold for this reference polynomial."""
    if poly(co,O,n)[0]<target:return None
    a,b=0,1<<32
    if poly(co,Z,n)[0]>=target:return Z
    while b-a>1:
        m=(a+b)//2
        if poly(co,F(m,1<<32),n)[0]>=target:b=m
        else:a=m
    return F(b,1<<32)

def certify(reg,n,target):
    if reg is None:return {'status':'MORE_BASELINE_CONTRAST_REQUIRED','policy_bounds':{}}
    C,B,c=reg;low,high=envelopes(C,B)
    hi=ref_params(high);lo=ref_params(low)
    assert hi
    Ch,Bh,K=hi;N=9*n;Kpow=K**N
    # Store every evaluated lower endpoint; the upper envelope is
    # normalized and reference evaluation uses the common c lower.
    rows={};coefs={}
    for mode in MODES:
        a=reference(Ch,Bh,mode,n)
        coefs[mode]=a
        F0=poly(a,c[0],n)[0]
        lower=max(Z,1-Kpow*(1-F0))
        lower=compact(lower,lower)[0]
        rows[mode]={'fidelity_lower_exact':str(lower),'fidelity_lower':float(lower),
                    'fidelity_upper_exact':None,'memory_bits_per_group':MEM[mode]}
    good=[m for m in rows if F(rows[m]['fidelity_lower_exact'])>=target]
    result={'policy_bounds':rows,'observable_C_interval':list(map(str,C)),
        'observable_B_interval':list(map(str,B)),'c_interval':list(map(str,c)),
        'upper_mixture_weights':list(map(str,high)),'lower_mixture_weights':list(map(str,low)),
        'upper_envelope_scale':str(K)}
    if good:
        m=min(good,key=lambda m:(MEM[m],-F(rows[m]['fidelity_lower_exact']),m))
        return dict(result,status='CERTIFIED_ACCEPT',selected=m,
          certified_fidelity_lower=rows[m]['fidelity_lower'],probe_needed=False)
    # Lower mixture envelope gives a nonnegative loss lower bound at
    # maximal c (the best phase split). Use to reject only when every
    # member of the finite policy library provably misses the target.
    for m in MODES:
        if lo is None: upper=O
        else:
            Cl,Bl,J=lo
            a=reference(Cl,Bl,m,n)
            upper=min(O,1-J**N*(1-poly(a,c[1],n)[1]))
        upper=compact(upper,upper)[1]
        assert F(rows[m]['fidelity_lower_exact'])<=upper
        rows[m]['fidelity_upper_exact']=str(upper)
        rows[m]['fidelity_upper']=float(upper)
    if all(F(v['fidelity_upper_exact'])<target for v in rows.values()):
        return dict(result,status='CERTIFIED_REJECT_LIBRARY',probe_needed=False)
    # Would learning c alone help at the present baseline precision?
    # Compute a sufficient c threshold after absorbing likelihood cost
    # into the reference target. c need not be numerically estimated.
    ref_target=1-(1-target)/Kpow
    need=[]
    for m,a in coefs.items():
        t=required_c(a,n,ref_target)
        if t is not None and t<=c[1]: need.append((t,MEM[m],m))
    if need:
        t,_,m=min(need)
        # If t is below the already guaranteed lower endpoint but
        # directed rounding prevented accept, request another baseline
        # instead of an unnecessary probe.
        if t>c[0]:
            return dict(result,status='PROBE_CAN_RESOLVE_IF_SUFFICIENT_CONTRAST',
                probe_needed=True,required_c_sufficient=str(t),probe_candidate=m)
    return dict(result,status='MORE_BASELINE_INFORMATION_REQUIRED',probe_needed=False)

def probe_ticks(csafe):
    # Choose first power of two with target attenuation at most 1/2.
    # This depends on past certificates, not on the actual hidden c.
    if csafe>=1:return None
    for j in range(21):
        k=1<<j
        if power_bounds(csafe*csafe,k)[1]<=F(1,2):return k
    return None

def nearest(p,n):return (2*p.numerator*n+p.denominator)//(2*p.denominator)

class Session:
    def __init__(self,n,target,delta):
        self.n=n;self.target=target;self.delta=delta
        self.x=(Z,O);self.y=(Z,O);self.probes=[]
        self.looks=[];self.baseline_trials=0;self.probe_trials=0
        self.extra_idle=0
    def begin(self,nb,counts):
        j=len(self.looks);d=self.delta/F((j+1)*(j+2))
        L,T=exp_certificate(d)
        self.baseline_trials+=nb
        row={'look':j+1,'conditional_failure_budget':str(d),
             'two_tail_three_stat_upper':str(6/T),'baseline_trials_fresh':nb,
             'baseline_counts':[int(k) for k in counts],
             'Bernstein_L':str(L)}
        self.looks.append(row)
        try:
            self.x=intersect(self.x,moment_ci(counts[0],nb,L))
            self.y=intersect(self.y,moment_ci(counts[1],nb,L))
            row['baseline_contrast_intervals']=[list(map(str,self.x)),list(map(str,self.y))]
            row['after_baseline']=certify(region(self.x,self.y,self.probes),self.n,self.target)
        except ValueError as e:
            row['after_baseline']={'status':'INCONSISTENT_OBSERVATIONS_STOP','reason':str(e)}
        return row,L
    def add_probe(self,row,L,k,ns,count):
        assert k>=1 and ns>=1 and 0<=count<=ns
        self.probe_trials+=ns;self.extra_idle+=3*k*ns
        row.update(probe_ticks=k,probe_trials_fresh=ns,probe_nonzero_count=count)
        try:
            self.probes.append((k,moment_ci(count,ns,L)))
            row['probe_contrast_interval']=list(map(str,self.probes[-1][1]))
            row['after_probe']=certify(region(self.x,self.y,self.probes),self.n,self.target)
        except ValueError as e:row['after_probe']={'status':'INCONSISTENT_OBSERVATIONS_STOP','reason':str(e)}
    def finish(self):
        row=self.looks[-1];v=row.get('after_probe',row['after_baseline'])
        return {'decision':v,'looks':self.looks,'looks_used':len(self.looks),
            'baseline_trials':self.baseline_trials,'probe_trials':self.probe_trials,
            'total_readout_records':3*self.baseline_trials+2*self.probe_trials,
            'extra_pair_idle_locations':self.extra_idle,
            'weighted_cost_equal_record_and_idle':3*self.baseline_trials+2*self.probe_trials+self.extra_idle,
            'confidence_lower_simultaneously_all_looks':str(1-self.delta),
            'spent_failure_budget_exact':str(sum(F(x['conditional_failure_budget']) for x in self.looks))}

STOP=('CERTIFIED_ACCEPT','CERTIFIED_REJECT_LIBRARY','INCONSISTENT_OBSERVATIONS_STOP')
def simulate(r,n,target,delta,sizes):
    # Deterministic rounded-population-count design demonstration.
    # The controller uses only counts and the target for decisions.
    c,C,B=factors(r);x=B**4;y=B**4*C*C
    ses=Session(n,target,delta);attempts=0
    for nb in sizes:
        row,L=ses.begin(nb,(nearest(F(3,4)*(1-x),nb),nearest(F(3,4)*(1-y),nb)))
        d=row['after_baseline']
        if d['status'] in STOP:break
        if d.get('probe_needed'):
            k=probe_ticks(F(d['required_c_sufficient']))
            if k is not None:
                ns=128*(4**attempts);attempts+=1
                a,b=power_bounds(c*c,k)
                event=F(3,4)*(1-x*(a+b)/2)
                ses.add_probe(row,L,k,ns,nearest(event,ns))
                if row['after_probe']['status'] in STOP:break
    out=ses.finish()
    if out['decision']['status'] not in STOP:out['budget_status']='INCONCLUSIVE_BUDGET_EXHAUSTED'
    # Deterministic example coverage check (not a statistical proof).
    reg=region(ses.x,ses.y,ses.probes)
    if reg is not None:
        assert all(a<=v<=b for (a,b),v in zip(reg,(C,B,c)))
    out['rounded_expected_counts_not_hardware']=True
    out['design_rates_for_comparison_only']=[str(v) for v in r]
    return out

def mixture_controls():
    checks=0
    # Exact lane mixture identity checks relative to QN086's
    # independently derived Walsh law, including an abstract c value
    # outside the original physical split but within the mixture domain.
    for C,B,c in ((F(99,100),F(98,100),F(999,1000)),(F(4,5),F(1,2),F(3,4)),(O,O,O)):
        L=ENGINE.lane(C,B,c)
        for (dx,z,rx),v in L.items():
            w=(1-C)/8
            if dx==0:w+=(C+(-1)**rx*B)/2*(1+(-1)**z*c)/2
            assert v==w
            checks+=1
    # Pointwise upper/lower domination on three confidence boxes.
    for Cbox,Bbox in (((F(98,100),F(99,100)),(F(96,100),F(98,100))),
                      ((F(9,10),O),(F(8,10),F(9,10))),((F(1,2),F(3,4)),(F(1,4),F(1,2)))):
        low,high=envelopes(Cbox,Bbox)
        a,b,K=ref_params(high);d,e,J=ref_params(low)
        for C,B in ((Cbox[0],Bbox[0]),(Cbox[1],Bbox[1]),((Cbox[0]+Cbox[1])/2,(Bbox[0]+Bbox[1])/2)):
            if B>C:continue
            for c in (Z,F(1,2),O):
                P=ENGINE.lane(C,B,c);Q=ENGINE.lane(a,b,c);R=ENGINE.lane(d,e,c)
                for key in P:
                    assert J*R[key]<=P[key]<=K*Q[key]
                    checks+=1
    # Degenerate and corrupt intervals must not yield a certificate.
    assert region((Z,F(1,2)),(Z,O),[]) is None
    try:intersect((Z,F(1,4)),(F(3,4),O))
    except ValueError:checks+=1
    else:raise AssertionError('empty confidence set accepted')
    return checks

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--observations',help='JSON input with fresh baseline/probe batches')
    args=ap.parse_args();load_engine()
    if args.observations:
        j=json.loads(Path(args.observations).read_text())
        ses=Session(int(j['injections']),F(j['target']),F(j.get('delta','1/100')))
        assert ses.n>=1 and 0<ses.target<=1 and 0<ses.delta<1
        for look in j['looks']:
            row,L=ses.begin(look['baseline_trials'],look['baseline_counts'])
            if row['after_baseline']['status'] in STOP:break
            if 'probe' in look:
                q=look['probe'];ses.add_probe(row,L,q['ticks'],q['trials'],q['count'])
                if row['after_probe']['status'] in STOP:break
        d=ses.finish()
        Path('adaptive_calibration_decision.json').write_text(json.dumps(d,indent=2)+'\n')
        print(json.dumps(d['decision'],indent=2));return
    controls=mixture_controls()
    mod=(F(1,1000),F(1,100000),F(1,1000))
    weak=(F(1,10000),F(1,1000000),F(1,10000))
    read=(F(1,10000),F(1,1000000),F(1,100))
    sizes=tuple(2**k for k in (10,13,16,19,22,25,28,31))
    cases={'moderate_16':(mod,16,F(99,100)),
          'moderate_32':(mod,32,F(99,100)),
          'moderate_64':(mod,64,F(99,100)),
          'weak_96':(weak,96,F(999,1000)),
          'readout_32_strict':(read,32,F(98525,100000)),
          'readout_32_high_target':(read,32,F(99,100))}
    results={}
    for name,(r,n,t) in cases.items():
        out=simulate(r,n,t,DELTA,sizes);results[name]=out
        print(name,out['decision']['status'],'selected',out['decision'].get('selected'),
              'fidelity lower',out['decision'].get('certified_fidelity_lower'),
              'looks',out['looks_used'],'baseline',out['baseline_trials'],'probe',out['probe_trials'],
              'readouts',out['total_readout_records'],'idle locations',out['extra_pair_idle_locations'],flush=True)
    assert results['moderate_16']['decision']['status']=='CERTIFIED_ACCEPT'
    assert results['moderate_64']['decision']['status']=='CERTIFIED_REJECT_LIBRARY'
    assert results['moderate_32']['decision']['status']=='CERTIFIED_ACCEPT'
    report={'checkpoint':'QN088','status':'PASS','source_sha256_QN086':HASH,
      'mixture_identity_and_pointwise_domination_controls':controls,
      'confidence_error_spending':'delta/((j+1)*(j+2)), j starts at 0',
      'standing_confidence_lower':str(1-DELTA),'fresh_batches_require_prechosen_sizes_and_duration':True,
      'conditional_validity_with_adaptive_probe_choice':True,
      'all_three_observable_parameters_interval_bounded_not_supplied_exactly':True,
      'policy_library':list(MODES),'results':results,
      'probability_envelopes_quantization_grid':G,'baseline_batch_sizes':list(sizes),
      'initial_geometry_for_calibration_can_be_unknown_independent_of_future_faults':True,
      'round_expected_count_design_examples_not_experimental_data':True,
      'resource_counts_exclude_base_gate_and_state_preparation_cost':True,
      'global_optimality_or_physical_validation_claim':False,'physical_validation_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN088 — Adaptive observable-confidence recovery decisions')

if __name__=='__main__':main()
