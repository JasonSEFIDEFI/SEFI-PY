#!/usr/bin/env python3
"""QN087: target-specific information for observable-class recovery.
Read the QN086 coefficient certificates, invert the monotone polynomial
and test a single additional lag contrast rather than reconstruct all
three physical rates. Conditional on exact population C,B, modeled iid
calibration replicates and homogeneous independent per-tick noise.
No hardware data and no global optimality claim.
"""
from fractions import Fraction as F
from math import isqrt
from hashlib import sha256
from pathlib import Path
import argparse,json

HASH='6178a7b9de647676fb3bb19d7a630716c325d486598d4fcf124cb5f92c1f1807'
Z=F(0);O=F(1);S=1<<72
WEIGHTS=(Z,F(1,100),F(1,10),O)
KS=tuple(2**k for k in range(21))
MAX_EXP=55

def iv(row,key):return tuple(map(F,row[key]))
def sqrt_out(x):
    a=isqrt(x.numerator*S*S//x.denominator)
    l=F(a,S)
    return l,l if l*l==x else F(a+1,S)
def coeff(row):
    A,U,V=(iv(row,k) for k in ('A_interval','U_interval','V_interval'))
    assert all(0<=v[0]<=v[1]<=1 for v in (A,U,V))
    assert U[1]>=3*V[0]
    return A,U,V
def poly_bounds(co,t):
    A,U,V=co
    # A concave cubic lower envelope can have a slight negative
    # derivative near 1 due to coefficient intervals. min(L(t),L(1))
    # is nondecreasing over [0,1] and still a valid lower envelope.
    l=min(A[0]+U[0]*t-V[1]*t**3,A[0]+U[0]-V[1])
    h=A[1]+U[1]*t-V[0]*t**3
    return max(Z,l),min(O,h)
def at_c(co,c,n):return poly_bounds(co,c**(3*n))
def crossing(co,n,t):
    """Grid bracket for the least c (on [0,1]) meeting the target.
    Upper envelope monotone since Uhi>=3Vlo; lower monotone by
    construction. No root-finding in floating point.
    """
    T=1<<44
    if at_c(co,O,n)[1]<t:return None,None
    if at_c(co,Z,n)[1]>=t:lo=Z
    else:
        a,b=0,T
        while b-a>1:
            m=(a+b)//2
            if at_c(co,F(m,T),n)[1]<t:a=m
            else:b=m
        lo=F(a,T)
        assert at_c(co,lo,n)[1]<t
    if at_c(co,O,n)[0]<t:return lo,None
    if at_c(co,Z,n)[0]>=t:hi=Z
    else:
        a,b=0,T
        while b-a>1:
            m=(a+b)//2
            if at_c(co,F(m,T),n)[0]>=t:b=m
            else:a=m
        hi=F(b,T)
        assert at_c(co,hi,n)[0]>=t
    assert lo<=hi
    return lo,hi

def threshold(row,n,target,C):
    co=coeff(row);w=iv(row,'worst_class_fidelity_interval');b=iv(row,'best_class_fidelity_interval')
    cmin=sqrt_out(C)
    if w[0]>=target:
        return {'status':'FULL_CLASS_CERTIFIED','required_c_lower':str(cmin[0]),
          'required_c_upper':str(cmin[1]),'max_idle_rate_sufficient':str(F(3,4)*(1-cmin[1])),
          'max_idle_rate_possible_upper':str(F(3,4)*(1-cmin[0]))}
    if b[1]<target:
        return {'status':'IMPOSSIBLE_EVEN_BEST_SPLIT','required_c_lower':None,'required_c_upper':None}
    lo,hi=crossing(co,n,target)
    if lo is None:raise AssertionError('inconsistent saved endpoint')
    lo=max(lo,cmin[0])
    out={'status':'NO_SUFFICIENT_THRESHOLD_CERTIFIED' if hi is None else
         'ADDITIONAL_INFORMATION_REQUIRED' if w[1]<target else 'WORST_CASE_BOUNDARY_INCONCLUSIVE',
         'required_c_lower':str(lo),'required_c_upper':None,
         'max_idle_rate_possible_upper':str(F(3,4)*(1-lo))}
    if hi is not None:
        hi=max(hi,cmin[1]); assert at_c(co,hi,n)[0]>=target
        assert lo<=hi
        out.update(required_c_upper=str(hi),max_idle_rate_sufficient=str(F(3,4)*(1-hi)),
                   sufficient_idle_rate_numeric=float(F(3,4)*(1-hi)),
                   threshold_width_numeric=float(hi-lo))
    return out

def power_bounds(x,k):
    # Directed fixed-point power, logarithmic in duration. Use a
    # different scale from QN084; all comparisons exact rationals.
    assert 0<=x<=1 and k>=1
    l=x.numerator*S//x.denominator;h=-(-x.numerator*S//x.denominator)
    a=b=S
    while k:
        if k&1:a=a*l//S;b=(b*h+S-1)//S
        k//=2
        if k:l=l*l//S;h=(h*h+S-1)//S
    assert 0<=a<=b<=S
    return F(a,S),F(b,S)
def event_probability(B,c,k):
    # Nonzero quotient of two de-framed records, arbitrary initial
    # hidden X independent of the future noise: E chi=B^4 c^(2k).
    l,h=power_bounds(c*c,k)
    return F(3,4)*(1-B**4*h),F(3,4)*(1-B**4*l)

def exp_bound(delta):
    L=F(1,4)
    while True:
        term=total=O
        for j in range(1,33):term*=L/j;total+=term
        # One statistic, two tails, no union over recovery policies:
        # the same confidence event supports every threshold.
        if 2/total<=delta:return L,total
        L+=F(1,4)

def ci(h,n,L):
    # Analytic outward inversion of QN083's Bernstein inequality.
    assert 0<=h<=1 and n>0
    a=2*L/(3*n);b=4*L/(3*n)
    dl=sqrt_out(a*a+2*L*h/n)[1]-a
    du=sqrt_out(b*b+2*L*h/n)[1]+b
    return max(Z,h-dl),min(O,h+du)
def design_envelope(q,n,L):
    a=L/(3*n);d=a+sqrt_out(a*a+2*L*q[1]/n)[1]
    h0,h1=max(Z,q[0]-d),min(O,q[1]+d)
    return ci(h0,n,L)[0],ci(h1,n,L)[1]

def plan_one(B,c,csafe,k,L):
    q=event_probability(B,c,k);crit=event_probability(B,csafe,k)
    if q[1]>=crit[0]:
        return {'status':'NO_CERTIFIED_ACCEPTANCE_MARGIN','ticks':k}
    memo={}
    def test(j):
        n=1<<j
        if j not in memo:memo[j]=design_envelope(q,n,L)[1]
        return memo[j]<=crit[0]
    if not test(MAX_EXP):return {'status':'FALLBACK_BUDGET','ticks':k}
    a,b=0,MAX_EXP
    if test(0): b=0
    else:
        while b-a>1:
            m=(a+b)//2
            if test(m):b=m
            else:a=m
    assert test(b) and (b==0 or not test(b-1))
    n=1<<b
    return {'status':'CERTIFIED_SUFFICIENT_DECISION_BUDGET','ticks':k,'replicates':n,
       'readout_records':2*n,'extra_pair_idle_locations':3*k*n,
       'true_event_probability_interval':list(map(str,q)),
       'acceptance_threshold_lower_exact':str(crit[0]),
       'confidence_upper_in_planning_envelope_exact':str(memo[b]),
       'event_margin_lower_numeric':float(crit[0]-q[1]),
       'preceding_power_not_certified_by_this_bound':bool(b)}

def choose(cand,w):
    good=[x for x in cand if x['status']=='CERTIFIED_SUFFICIENT_DECISION_BUDGET']
    if not good:return {'status':'FALLBACK_NO_CERTIFIED_BUDGET','idle_weight':str(w)}
    def cost(x):return x['readout_records']+w*x['extra_pair_idle_locations']
    x=min(good,key=lambda x:(cost(x),x['memory_bits_per_group'],x['replicates'],x['ticks'],x['policy']))
    assert all(cost(x)<=cost(y) for y in good)
    return {'status':'MINIMUM_AMONG_CERTIFIED_ALLOCATIONS','idle_weight':str(w),
      'policy':x['policy'],'ticks':x['ticks'],'replicates':x['replicates'],
      'readout_records':x['readout_records'],'extra_pair_idle_locations':x['extra_pair_idle_locations'],
      'weighted_cost_exact':str(cost(x)),'memory_bits_per_group':x['memory_bits_per_group']}

def decide_for_count(data,n,target,B,k,shots,count,L):
    prob=ci(F(count,shots),shots,L)
    good=[];bad=[]
    for p,a in data.items():
        if a['status']=='FULL_CLASS_CERTIFIED':good.append(p);continue
        if a['status']=='IMPOSSIBLE_EVEN_BEST_SPLIT':bad.append(p);continue
        lo=F(a['required_c_lower'])
        hi=F(a['required_c_upper']) if a['required_c_upper'] is not None else None
        # Strict q lower > q(c_lower) means c<c_lower, hence below
        # every true crossing for that policy. Accept by the opposite
        # one-sided check at sufficient upper crossing.
        if hi is not None and prob[1]<=event_probability(B,hi,k)[0]:good.append(p)
        elif prob[0]>event_probability(B,lo,k)[1]:bad.append(p)
    if good:st='CERTIFIED_ACCEPT'
    elif len(bad)==len(data):st='CERTIFIED_REJECT_LIBRARY'
    else:st='INCONCLUSIVE_MORE_INFORMATION_REQUIRED'
    return {'status':st,'feasible_policies':good,'excluded_policies':bad,
        'event_probability_CI':list(map(str,prob)),
        'target':str(target),'injections':n,'ticks':k,'replicates':shots,'nonzero_difference_count':count}

def case_results(src,name,n,target,L,plan=True):
    d=src['results'][name];C=F(d['observable_C']);B=F(d['observable_B'])
    r=tuple(map(F,d['nominal_rates_for_comparison_only']))
    nominal_c=1-F(4,3)*r[1]
    rows={m:rr[str(n)] for m,rr in d['results'].items()}
    th={m:threshold(v,n,target,C) for m,v in rows.items()}
    full=[m for m,v in th.items() if v['status']=='FULL_CLASS_CERTIFIED']
    viable=[m for m,v in th.items() if v['required_c_lower'] is not None]
    sufficient=[m for m,v in th.items() if v['required_c_upper'] is not None]
    out={'observable_C':str(C),'observable_B':str(B),'target':str(target),'injections':n,
      'policy_thresholds':th,'nominal_idle_rate_for_design_only':str(r[1])}
    if full:
        m=min(full,key=lambda m:(rows[m]['memory_bits_per_group'],-F(rows[m]['worst_class_fidelity_interval'][0]),m))
        out.update(status='NO_HIDDEN_RATE_CALIBRATION_REQUIRED',selected=m,
          guaranteed_fidelity_lower=rows[m]['worst_class_fidelity'][0],additional_calibration_replicates=0)
    elif not viable:
        out.update(status='FALLBACK_TARGET_IMPOSSIBLE_IN_LIBRARY_EVEN_BEST_SPLIT')
    elif not sufficient:
        out.update(status='INCONCLUSIVE_BEST_ENDPOINT')
    else:
        lo=min(F(th[m]['required_c_lower']) for m in viable)
        hi=min(F(th[m]['required_c_upper']) for m in sufficient)
        assert lo<=hi
        pol=min(sufficient,key=lambda m:(F(th[m]['required_c_upper']),rows[m]['memory_bits_per_group'],m))
        out.update(status='HIDDEN_IDLE_UPPER_BOUND_SUFFICIENT',
          minimum_library_required_c_interval=list(map(str,(lo,hi))),
          largest_library_idle_cap_interval=list(map(str,(F(3,4)*(1-hi),F(3,4)*(1-lo)))),
          safe_idle_cap_numeric=float(F(3,4)*(1-hi)),most_permissive_certified_policy=pol,
          nominal_point_certified_possible=nominal_c>=hi)
        if plan:
            cand=[]
            for m in sufficient:
                csafe=F(th[m]['required_c_upper'])
                for k in KS:
                    v=plan_one(B,nominal_c,csafe,k,L)
                    v.update(policy=m,memory_bits_per_group=rows[m]['memory_bits_per_group'])
                    cand.append(v)
            out['calibration_candidates']=cand
            out['cost_selections']=[choose(cand,w) for w in WEIGHTS]
            # At the weighted selection, demonstrate the count-level
            # decision on deterministic expected rounded counts (not
            # samples). The planning guarantee is independent of these.
            b=out['cost_selections'][-1]
            if b['status']=='MINIMUM_AMONG_CERTIFIED_ALLOCATIONS':
                k,shots=b['ticks'],b['replicates']
                q=event_probability(B,nominal_c,k)
                mean=(q[0]+q[1])/2
                count=(2*mean.numerator*shots+mean.denominator)//(2*mean.denominator)
                obs=decide_for_count(th,n,target,B,k,shots,count,L)
                assert obs['status']=='CERTIFIED_ACCEPT'
                out['rounded_expected_count_decision_not_hardware_data']=obs
    return out

def controls(L):
    checks=0
    # Exact closed polynomial with known crossing c=1/2 at n=1.
    A=(F(1,4),)*2;U=(F(1,2),)*2;V=(F(1,8),)*2
    co=(A,U,V); t=at_c(co,F(1,2),1)[0]
    l,h=crossing(co,1,t)
    assert l<=F(1,2)<=h and h-l<=F(1,1<<43);checks+=1
    assert crossing(co,1,F(99,100))==(None,None);checks+=1
    # Power enclosure and one-statistic probability against exact
    # short rational powers; zero tick not admitted by the control.
    for c in (Z,F(1,3),F(999,1000),O):
        for k in (1,3,19,64):
            a,b=event_probability(F(99,100),c,k)
            assert a<=F(3,4)*(1-F(99,100)**4*c**(2*k))<=b
            checks+=1
    # A small corrupted synthetic interval cannot certify a high-c
    # threshold. Test both positive and negative count decisions.
    fake={'POL':{'status':'ADDITIONAL_INFORMATION_REQUIRED',
        'required_c_lower':'99/100','required_c_upper':'99/100'}}
    yes=decide_for_count(fake,1,F(9,10),F(99,100),32,100000,0,L)
    no=decide_for_count(fake,1,F(9,10),F(99,100),32,100000,100000,L)
    assert yes['status']=='CERTIFIED_ACCEPT' and no['status']=='CERTIFIED_REJECT_LIBRARY';checks+=2
    return checks

def load_source():
    here=Path(__file__).resolve().parent.parent/'QN086'
    assert sha256((here/'verify.py').read_bytes()).hexdigest()==HASH,'QN086 source hash mismatch'
    j=json.loads((here/'verification.json').read_text())
    assert j['checkpoint']=='QN086' and j['status']=='PASS' and j['physical_validation_claim'] is False
    return j

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--case',choices=('moderate','weak','readout_dominated','QN081_base'))
    ap.add_argument('--injections',type=int)
    ap.add_argument('--target')
    ap.add_argument('--ticks',type=int)
    ap.add_argument('--shots',type=int)
    ap.add_argument('--count',type=int)
    ap.add_argument('--delta',default='1/100')
    args=ap.parse_args();delta=F(args.delta);assert 0<delta<F(1,2)
    L,T=exp_bound(delta);src=load_source()
    if args.case is not None:
        if None in (args.injections,args.target,args.ticks,args.shots,args.count) or args.ticks<1 or not 0<=args.count<=args.shots or args.shots<1:
            ap.error('provide --case --injections --target --ticks --shots --count')
        t=F(args.target);assert 0<t<=1
        out=case_results(src,args.case,args.injections,t,L,False)
        result=decide_for_count(out['policy_thresholds'],args.injections,t,F(out['observable_B']),args.ticks,args.shots,args.count,L)
        result.update(confidence_lower=str(1-delta),conditional_on_exact_B_and_C=True)
        Path('calibration_decision.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2));return
    c=controls(L);cases={}
    # Include robust-pass, boundary, calibrated-pass and impossible
    # targets. All priors are exact QN086 certificates.
    tasks=[
      ('moderate_16','moderate',16,F(99,100)),
      ('moderate_32','moderate',32,F(99,100)),
      ('moderate_32_strict','moderate',32,F(9915,10000)),
      ('moderate_64','moderate',64,F(99,100)),
      ('weak_32','weak',32,F(999,1000)),
      ('weak_64','weak',64,F(999,1000)),
      ('weak_96','weak',96,F(999,1000)),
      ('weak_96_strict','weak',96,F(9995,10000)),
      ('readout_32','readout_dominated',32,F(197,200)),
      ('readout_32_strict','readout_dominated',32,F(98525,100000)),
      ('readout_32_stricter','readout_dominated',32,F(9853,10000)),
      ('base_1','QN081_base',1,F(99,100)),
      ('base_4','QN081_base',4,F(99,100))]
    for name,case,n,t in tasks:
        a=case_results(src,case,n,t,L);cases[name]=a
        C=F(a['observable_C'])
        print(name,a['status'],'safe idle cap',a.get('safe_idle_cap_numeric'),flush=True)
        for s in a.get('cost_selections',[]):print(' decision',s,flush=True)
    assert cases['moderate_16']['status']=='NO_HIDDEN_RATE_CALIBRATION_REQUIRED'
    assert cases['moderate_64']['status']=='FALLBACK_TARGET_IMPOSSIBLE_IN_LIBRARY_EVEN_BEST_SPLIT'
    assert cases['moderate_32']['status']=='HIDDEN_IDLE_UPPER_BOUND_SUFFICIENT'
    assert cases['weak_96']['nominal_point_certified_possible']
    assert cases['readout_32_strict']['nominal_point_certified_possible']
    for name in ('moderate_32','weak_96','readout_32_strict'):
        assert cases[name]['cost_selections'][-1]['status']=='MINIMUM_AMONG_CERTIFIED_ALLOCATIONS'
    report={'checkpoint':'QN087','status':'PASS','source_sha256_QN086':HASH,
      'exact_threshold_and_direct_test_controls':c,'confidence_lower_per_decision':str(1-delta),
      'Bernstein_L':str(L),'one_statistic_two_tail_failure_upper_exact':str(2/T),
      'duration_library':list(KS),'results':cases,
      'population_C_and_B_supplied_not_estimated':True,
      'single_nonzero_relative_difference_statistic':True,
      'unknown_initial_X_allowed_if_independent_of_future_noise':True,
      'same_confidence_event_covers_all_policy_thresholds_for_fixed_calibration':True,
      'no_new_measurement_type':True,'no_clean_reset_required':True,
      'cost_excludes_base_injection_resource_and_wall_clock':True,
      'design_point_budgets_not_hardware_measurements':True,
      'adaptive_repeated_testing_guarantee_claim':False,
      'unrestricted_policy_or_sample_optimality_claim':False,'physical_validation_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN087 — Target-specific geometric information sufficiency')

if __name__=='__main__':main()
