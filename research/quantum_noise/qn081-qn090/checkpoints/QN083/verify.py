#!/usr/bin/env python3
"""QN083 -- finite-observation geometric calibration and resource bounds.

Standalone exact rational confidence construction for QN082's two
protocols. Input integer counts, independent replicates, homogeneous
modeled rates with symmetric lanes. Correlation of the three statistics
within a replicate is explicitly allowed. No experimental data used.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import isqrt, comb
from pathlib import Path
from functools import lru_cache
import argparse,json

Z=F(0); O=F(1); S=1<<56
PROT=('CLEAN_TWO','UNKNOWN_THREE')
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

def marginal_event_means(r,protocol):
    c,C,B=factors(r)
    if protocol=='CLEAN_TWO': moments=(B*B,B*B*C*C*c*c,B**4*c*c)
    elif protocol=='UNKNOWN_THREE': moments=(B**4,B**4*c*c,B**4*C*C*c*c)
    else: raise ValueError(protocol)
    # S3-invariant quotient: all nontrivial characters have equal
    # expectation M. Probability(nonzero quotient)=3(1-M)/4.
    return tuple(F(3,4)*(1-m) for m in moments)

def inverse_intervals(ev,protocol):
    """On simultaneous event-probability coverage, returned rate box
    contains true rates. No square roots computed with floating point.
    """
    try:
        x,y,z=[unit((1-F(4,3)*h,1-F(4,3)*l)) for l,h in ev]
        # Require strictly positive contrast lower bounds. The all-zero
        # contrast model cannot identify rates with idle-only probes.
        if min(x[0],y[0],z[0])<=0:
            return 'FALLBACK_CONTRAST_NOT_CERTIFIED',tuple((Z,m) for m in MAX_RATES)
        if protocol=='CLEAN_TWO':
            # x=B^2, y=B^2 C^2 c^2, z=B^4 c^2.
            c2=unit(div(z,power(x,2)))
            b2=unit(div(z,y))
            a2=unit(div(mul(y,power(x,5)),power(z,3)))
        elif protocol=='UNKNOWN_THREE':
            # x=B^4, y=B^4 c^2, z=B^4 C^2 c^2.
            c2=unit(div(y,x))
            b2=unit(div(mul(sqrt_iv(x),y),z))
            a2=unit(div(mul(z,power(x,2)),power(y,3)))
        else: raise ValueError(protocol)
        # a,b,c in [0,1]. pg=15/16(1-a), pi=3/4(1-c), pr=(1-b)/2.
        return 'CERTIFIED_RATE_BOX',(
            scale_complement(sqrt_iv(a2),MAX_RATES[0]),
            scale_complement(sqrt_iv(c2),MAX_RATES[1]),
            scale_complement(sqrt_iv(b2),MAX_RATES[2]))
    except (ValueError,ZeroDivisionError):
        return 'FALLBACK_INCONSISTENT_MOMENT_INTERVALS',tuple((Z,m) for m in MAX_RATES)

def contains(box,r): return all(l<=p<=h for (l,h),p in zip(box,r))
def subset(box,target): return all(a<=l<=h<=b for (l,h),(a,b) in zip(box,target))
def box_json(box): return [[str(l),str(h)] for l,h in box]
def widths(box): return [float(h-l) for l,h in box]

def confidence(counts,n,protocol,delta):
    assert n>=1 and len(counts)==3 and all(isinstance(k,int) and 0<=k<=n for k in counts)
    L,T=exponent_certificate(delta)
    ev=tuple(bernoulli_ci(F(k,n),n,L) for k in counts)
    status,box=inverse_intervals(ev,protocol)
    return status,box,ev,L,T

def event_envelope(p,n,L):
    # With probability >=1-2 exp(-L), empirical mean lies within
    # d=L/(3n)+sqrt((L/(3n))^2+2Lp/n).
    a=L/(3*n); d=a+sqrt_out(a*a+2*L*p/n)[1]
    return max(Z,p-d),min(O,p+d)

def planning_envelope(means,n,protocol,delta):
    """High probability envelope containing the observed confidence
    box (not a claim about data collected at this design point).
    For any mean within [mlo,mhi], the inverted confidence interval
    lies between the lower endpoint at mlo and upper endpoint at mhi.
    Reason: the admissible means for any p are [p-d(p),p+d(p)],
    so if p<mlo, replacing actual mean by mlo only reduces deviation,
    and similarly if p>mhi. Bisection is outward directed.
    """
    L,_=exponent_certificate(delta)
    h=tuple(event_envelope(p,n,L) for p in means)
    # Each finite bisection is outward by at most 2^-48; include
    # that allowance for any actual intermediate empirical mean.
    eps=F(1,1<<48)
    ev=tuple((max(Z,bernoulli_ci(l,n,L)[0]-eps),
              min(O,bernoulli_ci(u,n,L)[1]+eps)) for l,u in h)
    return inverse_intervals(ev,protocol)

def planned_budget(r,tol,protocol,delta):
    target=tuple((max(Z,p-e),min(M,p+e)) for p,e,M in zip(r,tol,MAX_RATES))
    p=marginal_event_means(r,protocol)
    prev=None
    for k in range(10,61):
        n=2**k
        status,b=planning_envelope(p,n,protocol,delta)
        if status=='CERTIFIED_RATE_BOX' and subset(b,target):
            assert contains(b,r)
            return {'status':'SUFFICIENT_DESIGN_POINT_BUDGET','shots':n,
                    'preceding_power_of_two_not_certified_by_this_bound':prev,
                    'readout_records':n*(2 if protocol=='CLEAN_TWO' else 3),
                    'additional_idle_locations_three_lane_group':3*n,
                    'planning_probability_lower':str(1-delta),
                    'target_box_exact':box_json(target),'planning_rate_box_exact':box_json(b),
                    'planning_widths':widths(b),
                    'not_minimum_sample_complexity':True}
        prev=n
    return {'status':'FALLBACK_BUDGET','max_shots':2**60,'target_box_exact':box_json(target)}

# Independent exact joint record oracle using full (dx,rx) per-lane
# Walsh law from QN081. Used to cross-check marginal formulas and
# calculate an information-theoretic lower bound on discrimination.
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

def extra_idle(r):
    # Independent binary X increments; sign expectation c.
    c,_,_=factors(r); p=(1-c)/2
    out=defaultdict(F)
    for m in range(8):
        k=m.bit_count()
        out[quotient(m)]+=p**k*(1-p)**(3-k)
    return {k:p for k,p in out.items() if p}

def joint_law(r,protocol,initial_uniform=False):
    G=group_law(r); I=extra_idle(r)
    sched=(1,) if protocol=='CLEAN_TWO' else (0,1)
    states={(x,()):F(1,4) for x in range(4)} if initial_uniform else {(0,()):O}
    for t in range(len(sched)+1):
        tick=I if t<len(sched) and sched[t] else {0:O}
        nxt=defaultdict(F)
        for (x,h),p in states.items():
            for (dx,rx),q in G.items():
                for u,w in tick.items(): nxt[x^dx^u,h+(x^rx,)]+=p*q*w
        states=nxt
    out=defaultdict(F)
    for (x,h),p in states.items(): out[h]+=p
    assert sum(out.values())==1
    return dict(out)

def event_vector(h,protocol):
    if protocol=='CLEAN_TWO': return int(bool(h[0])),int(bool(h[1])),int(bool(h[0]^h[1]))
    return int(bool(h[0]^h[1])),int(bool(h[1]^h[2])),int(bool(h[0]^h[2]))

def joint_events(law,protocol):
    d=defaultdict(F)
    for h,p in law.items(): d[event_vector(h,protocol)]+=p
    return dict(d)

def chi_square(P,Q):
    if any(p>0 and Q.get(k,Z)==0 for k,p in P.items()): return None
    return sum((P.get(k,Z)-q)**2/q for k,q in Q.items() if q)

def ceil_f(p): return -(-p.numerator//p.denominator)

def discrimination_lower(r1,r2,protocol,delta):
    P=joint_law(r1,protocol,protocol=='UNKNOWN_THREE')
    Q=joint_law(r2,protocol,protocol=='UNKNOWN_THREE')
    tv=sum(abs(P.get(k,Z)-Q.get(k,Z)) for k in P.keys()|Q.keys())/2
    assert tv>0
    chis=[x for x in (chi_square(P,Q),chi_square(Q,P)) if x is not None and x>0]
    # TV(P^n,Q^n)<=sqrt(n chi^2(P||Q)); from Hellinger affinity
    # A= sum sqrt(PQ), 2(1-A)<=chi^2 and TV<=sqrt(1-A^(2n)).
    # For both errors <=delta, TV>=1-2delta. Coupling also TV<=n TV1.
    coupling=ceil_f((1-2*delta)/tv)
    chi=ceil_f((1-2*delta)**2/min(chis)) if chis else 0
    return {'single_shot_TV_exact':str(tv),'single_shot_TV':float(tv),
            'necessary_shots_coupling':coupling,'necessary_shots_chi_square_hellinger':chi,
            'necessary_shots_combined':max(coupling,chi),
            'hypothesis_error_each_upper':str(delta),
            'full_readout_record_not_only_three_counts':True}

def coverage_controls(delta):
    L,T=exponent_certificate(delta); checks=0; maxfail=Z
    # Exact binomial coverage checks including extreme rare-event and
    # deterministic Bernoulli cases. The general guarantee is the
    # Bernstein derivation, not this finite grid.
    for n in (8,32,64):
        for p in (Z,F(1,1000),F(1,100),F(1,10),F(1,2),F(9,10),O):
            bad=Z
            for k in range(n+1):
                l,h=bernoulli_ci(F(k,n),n,L)
                if not l<=p<=h: bad+=comb(n,k)*p**k*(1-p)**(n-k)
                checks+=1
            assert bad<=delta/3
            maxfail=max(maxfail,bad)
    return checks,maxfail

def nearest_count(p,n): return (2*p.numerator*n+p.denominator)//(2*p.denominator)

def report_observed(counts,n,protocol,delta):
    status,b,ev,L,T=confidence(counts,n,protocol,delta)
    return {'status':status,'protocol':protocol,'shots':n,'counts':list(counts),
            'confidence_lower_exact':str(1-delta),'rate_order':['gate','idle','readout'],
            'event_probability_intervals_exact':box_json(ev),
            'rate_box_exact':box_json(b),'rate_box_numeric':[[float(a),float(z)] for a,z in b],
            'rate_widths':widths(b),'Bernstein_L':str(L),
            'union_failure_upper_exact':str(6/T),
            'physical_validation_claim':False}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--shots',type=int)
    ap.add_argument('--counts',type=int,nargs=3)
    ap.add_argument('--protocol',choices=PROT,default='CLEAN_TWO')
    ap.add_argument('--delta',default='1/100')
    args=ap.parse_args(); delta=F(args.delta)
    assert 0<delta<F(1,2)
    L,T=exponent_certificate(delta)
    if args.shots is not None or args.counts is not None:
        if args.shots is None or args.counts is None: ap.error('--shots and --counts must be used together')
        out=report_observed(args.counts,args.shots,args.protocol,delta)
        Path('calibration_result.json').write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps(out,indent=2))
        return
    checks,maxfail=coverage_controls(delta)
    cases={
      'moderate':((F(1,1000),F(1,100000),F(1,1000)),(F(1,100000),F(1,1000000),F(1,100000))),
      'weak':((F(1,10000),F(1,1000000),F(1,10000)),(F(1,1000000),F(1,10000000),F(1,1000000))),
      'readout_dominated':((F(1,10000),F(1,1000000),F(1,100)),(F(1,100000),F(1,10000000),F(1,10000))),
      'QN081_base':((F(1,100),F(1,1000),F(1,200)),(F(1,1000),F(1,10000),F(1,1000))),
    }
    rows={}; crosschecks=0; monotone=0
    for name,(r,tol) in cases.items():
        rows[name]={}
        for protocol in PROT:
            means=marginal_event_means(r,protocol)
            laws=joint_events(joint_law(r,protocol,protocol=='UNKNOWN_THREE'),protocol)
            assert tuple(sum(p*e[k] for e,p in laws.items()) for k in range(3))==means
            crosschecks+=3
            design={}
            last=None
            # Deterministic expected-count demonstrations, NOT random shots.
            for n in (10**5,10**7,10**9,10**11,10**13):
                counts=tuple(nearest_count(p,n) for p in means)
                result=report_observed(counts,n,protocol,delta)
                b=tuple(tuple(F(x) for x in v) for v in result['rate_box_exact'])
                assert contains(b,r)
                design[str(n)]=result
                # Rate-box envelope at fixed true design point is nested
                # up to outward bisection rounding. Check coarse widths.
                status,env=planning_envelope(means,n,protocol,delta)
                assert contains(env,r)
                w=widths(env)
                if last is not None: assert all(a<=b+1e-12 for a,b in zip(w,last))
                last=w; monotone+=1
            budget=planned_budget(r,tol,protocol,delta)
            rows[name][protocol]={'true_rates_exact':[str(x) for x in r],
              'event_probability_exact':[str(p) for p in means],
              'rounded_expected_counts_not_experimental_shots':design,
              'design_point_planning':budget}
            print(name,protocol,'100k widths',design['100000']['rate_widths'],
                '1e11 widths',design['100000000000']['rate_widths'],
                'sufficient planning shots',budget.get('shots'),flush=True)
    # Saturation: finite counts cannot certify positive contrast for this
    # central count example. Return physical domain, not fictitious rates.
    for prot in PROT:
        result=report_observed((750000,750000,750000),1000000,prot,delta)
        assert result['status']=='FALLBACK_CONTRAST_NOT_CERTIFIED'
        assert result['rate_box_exact']==box_json(tuple((Z,m) for m in MAX_RATES))
    # Purely mathematical counterexample from QN081.
    r1=cases['QN081_base'][0]
    _,C,B=factors(r1)
    i2=F(1,500); c2=1-F(4,3)*i2
    r2=(F(15,16)*(1-C/(c2*c2)),i2,r1[2])
    assert factors(r2)[1:]==(C,B)
    disc={p:discrimination_lower(r1,r2,p,delta) for p in PROT}
    print('necessary_discrimination_shots',json.dumps(disc),flush=True)
    # A uniform estimator with 1-delta accuracy +/- tol_idle at both
    # points gives a two-hypothesis test because their permitted
    # idle-rate intervals are disjoint. Preserve C,B exactly so the
    # extra idle exposure is the only distinguishing X-readout signal.
    precision_lower={}
    for name,(r,tol) in cases.items():
        _,C,B=factors(r); ni=r[1]+3*tol[1]
        nc=1-F(4,3)*ni
        alt=(F(15,16)*(1-C/(nc*nc)),ni,r[2])
        assert all(0<=x<=lim for x,lim in zip(alt,MAX_RATES))
        assert factors(alt)[1:]==(C,B) and alt[1]-r[1]>2*tol[1]
        precision_lower[name]={
          'design_rates':[str(x) for x in r],
          'alternative_rates':[str(x) for x in alt],
          'idle_absolute_accuracy':str(tol[1]),
          'bounds':{p:discrimination_lower(r,alt,p,delta) for p in PROT}}
        print('precision_lower',name,{p:v['necessary_shots_combined'] for p,v in precision_lower[name]['bounds'].items()},flush=True)
    # Exact inversion safety: interval endpoints enclosing arbitrary true
    # event probabilities must enclose rates. At exact (zero-width)
    # probabilities, only rational square-root outward rounding remains.
    for r,_ in cases.values():
        for p in PROT:
            m=marginal_event_means(r,p)
            st,b=inverse_intervals(tuple((x,x) for x in m),p)
            assert st=='CERTIFIED_RATE_BOX' and contains(b,r)
            assert max(h-l for l,h in b)<F(1,10**13)
            crosschecks+=1
    report={'checkpoint':'QN083','status':'PASS','arithmetic':'exact rational with outward integer-square-root intervals',
      'confidence_lower_per_calibration':str(1-delta),'Bernstein_L':str(L),
      'union_failure_upper_exact':str(6/T),'exact_binomial_coverage_grid_checks':checks,
      'grid_max_failure_probability_numeric':float(maxfail),'joint_oracle_formula_checks':crosschecks,
      'design_envelope_checks':monotone,'finite_sample_cases':rows,
      'necessary_discrimination_bounds':disc,'uniform_idle_precision_two_point_lower_bounds':precision_lower,'zero_contrast_fallback_verified':True,
      'counts_observed_from_hardware':False,'independent_calibration_replicates_required':True,
      'within_replicate_independence_not_required':True,
      'planning_guarantee_only_at_stated_design_noise':True,
      'globally_minimal_sample_count_claim':False,'physical_validation_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN083 — Certified finite-observation geometric calibration')

if __name__=='__main__': main()
