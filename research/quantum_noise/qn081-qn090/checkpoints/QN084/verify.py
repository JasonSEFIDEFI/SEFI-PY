#!/usr/bin/env python3
"""QN084 -- geometric contrast amplification with counted calibration cost.
Exact outward interval arithmetic; iid calibration replicates under
the QN081-QN083 homogeneous model. Design-point predictions, not
hardware observations. Controlled duration is k extra idle ticks;
the per-tick noise law must be the same as the modeled idle location.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import isqrt, comb
from pathlib import Path
from functools import lru_cache
import argparse,json

Z=F(0); O=F(1); S=1<<56
PROT=('CLEAN_TWO','UNKNOWN_THREE','CLEAN_THREE_SPLIT','UNKNOWN_FOUR_SPLIT')
MAX_RATES=(F(15,16),F(3,4),F(1,2))

def factors(r):
    g,i,m=r
    assert all(0<=x<=lim for x,lim in zip(r,MAX_RATES))
    c=1-F(4,3)*i; a=1-F(16,15)*g; b=1-2*m
    C=c*c*a; B=C*b
    return c,C,B

def quotient(mask):
    return ((mask&1)^((mask>>2)&1)) | ((((mask>>1)&1)^((mask>>2)&1))<<1)

def sqrt_out(x):
    assert x>=0
    k=isqrt((x.numerator*S*S)//x.denominator)
    lo=F(k,S)
    return lo,lo if lo*lo==x else F(k+1,S)

def sqrt_iv(x):
    return sqrt_out(x[0])[0],sqrt_out(x[1])[1]

def mul(a,b): return a[0]*b[0],a[1]*b[1]
def power(a,n): return a[0]**n,a[1]**n
def div(a,b):
    if b[0]<=0: raise ZeroDivisionError('positive observable contrast not certified')
    return a[0]/b[1],a[1]/b[0]
def unit(a):
    x,y=max(Z,a[0]),min(O,a[1])
    if x>y: raise ValueError('no intersection with physical parameter domain')
    return x,y
def scale_complement(x,k):
    x=unit(x)
    return k*(1-x[1]),k*(1-x[0])

@lru_cache(None)
def exponent_certificate(delta):
    """Rational upper bound on e^-L using the positive Taylor sum.
    Union bound on 3 two-sided Bernstein tests requires 6 e^-L <= delta.
    """
    assert 0<delta<1
    j=1
    while True:
        L=F(j,4); term=total=O
        for k in range(1,33):
            term*=L/k; total+=term
        if 6/total<=delta: return L,total
        j+=1
        if j>4000: raise ValueError('confidence requested beyond implementation budget')

def bernoulli_ci(mean,n,L):
    """Outer exact interval of p satisfying:
       n*(mean-p)^2 <= 2L*(p+abs(mean-p)/3).
    Bernstein on centered Bernoulli with variance <= p gives one-sided
    tail <= exp(-L) outside this set. Inversion uses exact bisection.
    On each side of mean the feasible set is an interval, because
    f is convex, f(mean)<=0; use outside endpoints conservatively.
    """
    assert 0<=mean<=1 and n>=1
    def f(p): return n*(mean-p)**2-2*L*(p+abs(mean-p)/3)
    if f(Z)<=0: lo=Z
    else:
        a,b=Z,mean
        for _ in range(48):
            m=(a+b)/2
            if f(m)>0: a=m
            else: b=m
        lo=a
    if f(O)<=0: hi=O
    else:
        a,b=mean,O
        for _ in range(48):
            m=(a+b)/2
            if f(m)<=0: a=m
            else: b=m
        hi=b
    assert 0<=lo<=mean<=hi<=1
    return lo,hi


# QN083's ordinary rational powers can be enormous at long durations.
# Compute conservative powers on a fixed grid with directed rounding.
def floor_scaled(x): return (x.numerator*S)//x.denominator
def ceil_scaled(x): return -((-x.numerator*S)//x.denominator)
def ipower(lo,hi,k):
    assert 0<=lo<=hi<=S and k>=0
    l=h=S
    while k:
        if k&1:
            l=l*lo//S
            h=(h*hi+S-1)//S
        k//=2
        if k:
            lo=lo*lo//S
            hi=(hi*hi+S-1)//S
    assert 0<=l<=h<=S
    return l,h
def bounded_power(x,k):
    a,b=ipower(floor_scaled(x[0]),ceil_scaled(x[1]),k)
    return F(a,S),F(b,S)

def root_iv(x,k):
    """Two monotone directed searches; no approximate log or exponent.
    Lower grid point v has upper(v^k)<=x.lower. Upper grid point w has
    lower(w^k)>=x.upper. Thus v<=root<=w even if rounding is ambiguous.
    """
    x=unit(x)
    assert k>=1
    if k==1: return x
    l,h=0,S
    while h-l>1:
        m=(l+h)//2
        _,u=ipower(m,m,k)
        if F(u,S)<=x[0]: l=m
        else: h=m
    lo=l
    l,h=0,S
    while h-l>1:
        m=(l+h)//2
        u,_=ipower(m,m,k)
        if F(u,S)>=x[1]: h=m
        else: l=m
    hi=h
    if x[0]==1: lo=S
    if x[1]==0: hi=0
    assert 0<=lo<=hi<=S
    return F(lo,S),F(hi,S)

def moments(r,p,k):
    """Intervals enclosing all three population character moments.
    For long sequences extra attenuation D=c^(2k); not approximated
    by exp(-2k(1-c)) or a floating point power.
    """
    c,C,B=factors(r)
    D=bounded_power((c*c,c*c),k)
    single=lambda v:(v,v)
    if p=='CLEAN_TWO':
        return single(B**2),mul(single(B**2*C**2),D),mul(single(B**4),D)
    if p=='UNKNOWN_THREE':
        return single(B**4),mul(single(B**4),D),mul(single(B**4*C**2),D)
    # A separate short baseline preserves C information, while the
    # last long interval amplifies the c dependence.
    if p=='CLEAN_THREE_SPLIT':
        return single(B**2),single(B**2*C**2),mul(single(B**4),D)
    if p=='UNKNOWN_FOUR_SPLIT':
        return single(B**4),single(B**4*C**2),mul(single(B**4),D)
    raise ValueError(p)

def event_means(r,p,k):
    return tuple((F(3,4)*(1-h),F(3,4)*(1-l)) for l,h in moments(r,p,k))

def inverse(ev,p,k):
    try:
        x,y,z=[unit((1-F(4,3)*h,1-F(4,3)*l)) for l,h in ev]
        if min(x[0],y[0],z[0])<=0:
            return 'FALLBACK_CONTRAST',tuple((Z,m) for m in MAX_RATES)
        if p=='CLEAN_TWO':
            D=unit(div(z,power(x,2)))
            C2=unit(div(mul(y,x),z))
            b2=unit(div(z,y))
        elif p=='UNKNOWN_THREE':
            D=unit(div(y,x))
            C2=unit(div(z,y))
            b2=unit(div(mul(sqrt_iv(x),y),z))
        elif p=='CLEAN_THREE_SPLIT':
            D=unit(div(z,power(x,2)))
            C2=unit(div(y,x))
            b2=unit(div(power(x,2),y))
        elif p=='UNKNOWN_FOUR_SPLIT':
            D=unit(div(z,x))
            C2=unit(div(y,x))
            b2=unit(div(mul(sqrt_iv(x),x),y))
        else: raise ValueError(p)
        c2=unit(root_iv(D,k))
        a2=unit(div(C2,power(c2,2)))
        return 'CERTIFIED_RATE_BOX',(
            scale_complement(sqrt_iv(a2),MAX_RATES[0]),
            scale_complement(sqrt_iv(c2),MAX_RATES[1]),
            scale_complement(sqrt_iv(b2),MAX_RATES[2]))
    except (ValueError,ZeroDivisionError):
        return 'FALLBACK_INCONSISTENT',tuple((Z,m) for m in MAX_RATES)

def contains(box,r): return all(a<=p<=b for (a,b),p in zip(box,r))
def subset(b,t): return all(a<=l<=h<=z for (l,h),(a,z) in zip(b,t))
def box_json(b): return [[str(l),str(h)] for l,h in b]
def widths(b): return [float(h-l) for l,h in b]

# Planning envelope for all data whose empirical moments fall in the
# simultaneous Bernstein bands at the stated design point. The exact
# expectation may itself be interval-valued due to directed long power.
def plan_event(p,n,L):
    a=L/(3*n)
    d=a+sqrt_out(a*a+2*L*p[1]/n)[1]
    h=(max(Z,p[0]-d),min(O,p[1]+d))
    eps=F(1,1<<48)
    return (max(Z,bernoulli_ci(h[0],n,L)[0]-eps),
            min(O,bernoulli_ci(h[1],n,L)[1]+eps))

def plan_box(m,n,p,k,L):
    return inverse(tuple(plan_event(v,n,L) for v in m),p,k)

RECORDS={'CLEAN_TWO':2,'UNKNOWN_THREE':3,'CLEAN_THREE_SPLIT':3,'UNKNOWN_FOUR_SPLIT':4}
CLEAN={'CLEAN_TWO','CLEAN_THREE_SPLIT'}
# Two separately stated cost measures: readout records and extra
# pair-idle locations. No unmodeled hardware costs are assumed free.
def resource(p,k,n):
    return {'calibration_replicates':n,'readout_records':RECORDS[p]*n,
            'extra_synchronous_idle_ticks':k*n,
            'extra_pair_idle_locations':3*k*n,
            'requires_clean_initial_state':p in CLEAN}

def budget(r,tol,p,k,L):
    t=tuple((max(Z,v-e),min(U,v+e)) for v,e,U in zip(r,tol,MAX_RATES))
    m=event_means(r,p,k)
    # Population-interval feasibility check before investing in budgets.
    st,b=inverse(m,p,k)
    if st!='CERTIFIED_RATE_BOX' or not subset(b,t):
        return {'protocol':p,'ticks':k,'status':'FALLBACK_POPULATION_INTERVAL'}
    # Search a powers-of-two library. Only selected budgets are claimed
    # sufficient. We check the previous exponent, but do not label this
    # an unrestricted minimum; all decisions use actual certified boxes.
    memo={}
    def at(j):
        if j not in memo:
            st,b=plan_box(m,1<<j,p,k,L)
            if st=='CERTIFIED_RATE_BOX': assert contains(b,r)
            memo[j]=(st=='CERTIFIED_RATE_BOX' and subset(b,t),b)
        return memo[j]
    if not at(60)[0]:
        return {'protocol':p,'ticks':k,'status':'FALLBACK_BUDGET'}
    lo,hi=0,60
    if at(0)[0]: hi=0
    else:
        while hi-lo>1:
            j=(hi+lo)//2
            if at(j)[0]: hi=j
            else: lo=j
    ok,b=at(hi); assert ok
    if hi: assert not at(hi-1)[0]
    n=1<<hi
    return {'protocol':p,'ticks':k,'status':'CERTIFIED_SUFFICIENT_BUDGET',
        'budget_power_of_two':hi,'resources':resource(p,k,n),
        'target_box_exact':box_json(t),'planning_rate_box_exact':box_json(b),
        'planning_rate_widths':widths(b),'budget_checks':len(memo),
        'preceding_tested_power_not_certified':bool(hi)}

# Joint finite-record oracle for small-k validation, not needed for
# long duration predictions. Exact rationals for short paths only.
def group_law(r):
    c,C,B=factors(r)
    lane={(x,y):(1+(-1)**x*C+(-1)**y*B+(-1)**(x^y)*B)/4
          for x,y in product(range(2),repeat=2)}
    out=defaultdict(F)
    for t in product(lane.items(),repeat=3):
        x=sum(v[0]<<j for j,(v,p) in enumerate(t))
        y=sum(v[1]<<j for j,(v,p) in enumerate(t))
        out[quotient(x),quotient(y)]+=t[0][1]*t[1][1]*t[2][1]
    return {k:p for k,p in out.items() if p}

def idle_law(r,k):
    c,C,B=factors(r)
    # Isotropic quotient law after k independent idle ticks:
    # use independent lane-X probabilities, not moment formula directly.
    flip=(1-c**k)/2
    out=defaultdict(F)
    for m in range(8):
        j=m.bit_count()
        out[quotient(m)]+=flip**j*(1-flip)**(3-j)
    return {k:p for k,p in out.items() if p}

def exact_joint(r,p,k):
    G=group_law(r)
    schedules={'CLEAN_TWO':(k,), 'UNKNOWN_THREE':(0,k),
        'CLEAN_THREE_SPLIT':(0,k),'UNKNOWN_FOUR_SPLIT':(0,0,k)}
    sch=schedules[p]
    states={(0,()):O} if p in CLEAN else {(x,()):F(1,4) for x in range(4)}
    for t in range(len(sch)+1):
        I=idle_law(r,sch[t] if t<len(sch) else 0)
        nxt=defaultdict(F)
        for (x,h),a in states.items():
            for (dx,rx),b in G.items():
                for u,c in I.items():
                    nxt[x^dx^u,h+(x^rx,)]+=a*b*c
        states=nxt
    out=defaultdict(F)
    for (x,h),v in states.items(): out[h]+=v
    assert sum(out.values())==1
    return dict(out)

def events(h,p):
    if p=='CLEAN_TWO': v=h[0],h[1],h[0]^h[1]
    elif p=='UNKNOWN_THREE': v=h[0]^h[1],h[1]^h[2],h[0]^h[2]
    elif p=='CLEAN_THREE_SPLIT': v=h[0],h[1],h[1]^h[2]
    elif p=='UNKNOWN_FOUR_SPLIT': v=h[0]^h[1],h[0]^h[2],h[2]^h[3]
    else: raise ValueError(p)
    return tuple(int(bool(x)) for x in v)

def arithmetic_controls():
    checks=0
    for x in (Z,F(1,1000),F(1,3),F(999,1000),O):
        for k in (1,2,3,8,32,64):
            l,h=bounded_power((x,x),k)
            assert l<=x**k<=h
            l,h=root_iv((x**k,x**k),k)
            assert l<=x<=h
            checks+=2
    # Very long near-one power: independently verify composition of
    # the same enclosure with two half durations.
    x=F(999999,1000000)
    l,h=bounded_power((x,x),2**20)
    a,b=bounded_power((x,x),2**19)
    assert max(l,a*a)<=min(h,b*b)
    assert h-l<F(1,10**9)
    return checks+1

def choose(rows,w):
    # w = explicit extra idle-location cost in readout-record units.
    # Compare certified allocations, NOT physical device costs.
    def cost(row):
        rr=row['resources']
        return F(rr['readout_records'])+w*rr['extra_pair_idle_locations']
    good=[x for x in rows if x['status']=='CERTIFIED_SUFFICIENT_BUDGET']
    if not good: return {'status':'FALLBACK_NO_CERTIFIED_CANDIDATE'}
    best=min(good,key=lambda x:(cost(x),x['resources']['calibration_replicates'],x['ticks'],x['protocol']))
    v=cost(best)
    assert all(cost(x)>=v for x in good)
    return {'status':'MINIMUM_COST_AMONG_CERTIFIED_ALLOCATIONS',
        'idle_location_weight_in_readout_units':str(w),'weighted_cost_exact':str(v),
        'protocol':best['protocol'],'ticks':best['ticks'],'resources':best['resources'],
        'planning_rate_widths':best['planning_rate_widths']}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--shots',type=int)
    ap.add_argument('--counts',type=int,nargs=3)
    ap.add_argument('--ticks',type=int,default=1)
    ap.add_argument('--protocol',choices=PROT,default='CLEAN_TWO')
    ap.add_argument('--delta',default='1/100')
    args=ap.parse_args(); delta=F(args.delta); assert 0<delta<F(1,2)
    L,T=exponent_certificate(delta)
    if args.shots is not None or args.counts is not None:
        if args.shots is None or args.counts is None or args.shots<1 or args.ticks<1 or any(k<0 or k>args.shots for k in args.counts):
            ap.error('valid --shots, --counts and positive --ticks required')
        ev=tuple(bernoulli_ci(F(k,args.shots),args.shots,L) for k in args.counts)
        st,b=inverse(ev,args.protocol,args.ticks)
        out={'status':st,'protocol':args.protocol,'ticks':args.ticks,
            'rate_box_exact':box_json(b),'rate_box_numeric':[[float(a),float(z)] for a,z in b],
            'confidence_lower':str(1-delta),'union_failure_upper_exact':str(6/T),
            'resources':resource(args.protocol,args.ticks,args.shots)}
        Path('calibration_result.json').write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps(out,indent=2)); return
    checks=arithmetic_controls()
    cases={
      'moderate':((F(1,1000),F(1,100000),F(1,1000)),(F(1,100000),F(1,1000000),F(1,100000))),
      'weak':((F(1,10000),F(1,1000000),F(1,10000)),(F(1,1000000),F(1,10000000),F(1,1000000))),
      'readout_dominated':((F(1,10000),F(1,1000000),F(1,100)),(F(1,100000),F(1,10000000),F(1,10000))),
      'QN081_base':((F(1,100),F(1,1000),F(1,200)),(F(1,1000),F(1,10000),F(1,1000))),
    }
    jc=0
    for r,_ in (cases['moderate'],cases['QN081_base']):
        for p in PROT:
            for k in (1,3):
                h=exact_joint(r,p,k)
                m=event_means(r,p,k)
                for j,(a,b) in enumerate(m):
                    v=sum(prob*events(rec,p)[j] for rec,prob in h.items())
                    assert a<=v<=b
                    jc+=1
                st,b=inverse(m,p,k)
                assert st=='CERTIFIED_RATE_BOX' and contains(b,r)
    # Stratified discrete duration library. Each candidate is a fixed,
    # physically distinct duration, with all extra idle locations counted.
    # Search over factor-four grid across six orders of magnitude,
    # plus short ticks to avoid missing inexpensive low-duration cases.
    ks=sorted(set((1,2,4,8,16,32,64)+tuple(4**j for j in range(4,11))))
    weights=(Z,F(1,1000),F(1,100),F(1,10),O)
    rows={}; candidate_count=0
    for name,(r,tol) in cases.items():
        cand=[]
        for protocol in PROT:
            for k in ks:
                q=budget(r,tol,protocol,k,L);cand.append(q);candidate_count+=1
            good=[q for q in cand if q['protocol']==protocol and q['status']=='CERTIFIED_SUFFICIENT_BUDGET']
            if good:
                v=min(good,key=lambda q:q['resources']['calibration_replicates'])
                print(name,protocol,'best shots',v['resources']['calibration_replicates'],'ticks',v['ticks'],flush=True)
        baseline=next(q for q in cand if q['protocol']=='UNKNOWN_THREE' and q['ticks']==1)
        assert baseline['status']=='CERTIFIED_SUFFICIENT_BUDGET'
        chosen=[choose(cand,w) for w in weights]
        # A clean reset may have uncounted resource cost. Preserve a
        # separate comparison restricted to unknown-initial protocols.
        unknown=[choose([q for q in cand if q['protocol'] not in CLEAN],w) for w in weights]
        base=baseline['resources']
        for obj in chosen+unknown:
            if obj['status']=='MINIMUM_COST_AMONG_CERTIFIED_ALLOCATIONS':
                w=F(obj['idle_location_weight_in_readout_units'])
                bc=F(base['readout_records'])+w*base['extra_pair_idle_locations']
                obj['baseline_weighted_cost_exact']=str(bc)
                obj['baseline_over_selected_weighted_cost']=float(bc/F(obj['weighted_cost_exact']))
                obj['baseline_over_selected_shots']=float(F(base['calibration_replicates'],
                    obj['resources']['calibration_replicates']))
                print('selection',name,'weight',str(w),'protocol',obj['protocol'],
                    'ticks',obj['ticks'],'shots',obj['resources']['calibration_replicates'],
                    'cost_reduction',obj['baseline_over_selected_weighted_cost'],flush=True)
        rows[name]={'rates_exact':[str(x) for x in r],'tolerances_exact':[str(x) for x in tol],
            'baseline_one_tick_unknown_three':baseline,
            'duration_candidates':cand,'resource_selections_allowing_clean_reset':chosen,
            'resource_selections_unknown_initial_only':unknown}
    # Zero contrast remains unidentifiable for arbitrary idle-only duration.
    for p in PROT:
        for k in (1,1024,2**20):
            m=event_means((F(1,100),F(1,1000),F(1,2)),p,k)
            st,b=inverse(m,p,k)
            assert st=='FALLBACK_CONTRAST'
    # At excessive duration contrast may be lost even at positive rates.
    st,b=inverse(event_means((F(1,100),F(1,100),F(1,100)), 'CLEAN_TWO',2**20),'CLEAN_TWO',2**20)
    assert st=='FALLBACK_CONTRAST'
    report={'checkpoint':'QN084','status':'PASS','duration_candidates':ks,
      'fixed_point_scale':S,'arithmetic_controls':checks,'independent_joint_record_moment_checks':jc,
      'confidence_lower_per_data_box':str(1-delta),'planning_probability_lower_at_design_point':str(1-delta),
      'union_failure_upper_exact':str(6/T),'total_design_candidates':candidate_count,
      'results':rows,'counted_readouts_and_extra_idle_locations':True,'unknown_initial_only_selection_reported':True,
      'no_new_measurement_type':True,'overlong_duration_negative_control':True,
      'zero_contrast_negative_control':True,'clean_initialization_and_trial_wall_clock_not_costed':True,
      'homogeneous_per_tick_independent_noise_required':True,
      'globally_minimal_sample_or_hardware_cost_claim':False,'physical_validation_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN084 — Cost-aware geometric contrast amplification')

if __name__=='__main__': main()
