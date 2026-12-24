#!/usr/bin/env python3
"""QN092 — Information limits for recovery-relevant calibration.

Conditional on exact population C,B, known virtual frames, independent
fresh two-record probe windows and homogeneous modeled idle ticks.
Construct physically legal same-record pairs on opposite sides of a
finite-library recovery target. Directed rational KL bounds certify
necessary information, adaptive expected-cost lower bounds, and
sufficient nonadaptive two-hypothesis decision budgets. Not a global
quantum-measurement lower bound or an experimental claim.
"""
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from itertools import product
from collections import defaultdict
import importlib.util,sys,json
Z=F(0);O=F(1)
HASH91='8e78389f5900f3d2e560e619d6d7c1a1c49d5113d7959df17e582987fdd06c82'
Q91=None;Q=None
EPS=F(1,100)
GRID=1<<96
# Cost accounting is the QN087 convention: two group records per
# fresh two-record probe + three pair-idle locations per extra tick.
DURATIONS=tuple(1<<j for j in range(21))
FRACTIONS=(2,8,32)
ROOTGRID=1<<42

def load():
    global Q91,Q
    p=Path(__file__).resolve().parent.parent/'QN091'/'verify.py'
    assert sha256(p.read_bytes()).hexdigest()==HASH91,'QN091 source hash mismatch'
    s=importlib.util.spec_from_file_location('qn091_pinned',p)
    Q91=importlib.util.module_from_spec(s);sys.modules[s.name]=Q91;s.loader.exec_module(Q91)
    Q91.load();Q=Q91.Q

def floor(x):return x.numerator*GRID//x.denominator
def ceil(x):return -floor(-x)
def updiv(a,b):return -(-a//b)
def compact(l,h):
    assert l<=h
    return F(floor(l),GRID),F(ceil(h),GRID)
def aslist(iv):return list(map(str,iv))
def log_unit(x):
    """For 1<=x<=2, log x = 2 atanh((x-1)/(x+1)).
    All terms positive. Directed grid arithmetic and geometric tail.
    """
    assert 1<=x<=2
    z=(x-1)/(x+1);a,b=floor(z),ceil(z)
    a2=a*a//GRID;b2=updiv(b*b,GRID)
    lo=hi=0
    for j in range(32):
        m=2*j+1
        lo+=2*a//m;hi+=updiv(2*b,m)
        a=a*a2//GRID;b=updiv(b*b2,GRID)
    # omitted powers z^65, z^67,...; denominator >=65.
    hi+=updiv(2*b*GRID,65*(GRID-b2))
    return F(lo,GRID),F(hi,GRID)
LN2=log_unit(F(2))

@lru_cache(None)
def log_iv(x):
    assert x>0
    if x<1:
        l,h=log_iv(1/x);return -h,-l
    e=0
    while x>2:x/=2;e+=1
    a,b=log_unit(x);return a+e*LN2[0],b+e*LN2[1]

@lru_cache(None)
def kl(p,q):
    """Natural-log Bernoulli divergence, exact outward rational."""
    assert 0<=p<=1 and 0<q<1
    if p==q:return Z,Z
    lo=hi=Z
    if p:
        a,b=log_iv(p/q);lo+=p*a;hi+=p*b
    if p<1:
        a,b=log_iv((1-p)/(1-q));lo+=(1-p)*a;hi+=(1-p)*b
    return compact(max(Z,lo),max(Z,hi))

def kl_box(p,q):
    # KL is convex separately in each Bernoulli parameter: the
    # maximum over a rectangle is at a corner. When intervals are
    # separated the minimum occurs at the two closest endpoints.
    assert 0<p[0]<=p[1]<1 and 0<q[0]<=q[1]<1
    u=max(kl(a,b)[1] for a,b in product(p,q))
    if p[1]<q[0]:l=kl(p[1],q[0])[0]
    elif p[0]>q[1]:l=kl(p[0],q[1])[0]
    else:l=Z
    return l,u

def event(B,c,k):
    a,b=Q.power_bounds(c,2*k)
    return F(3,4)*(1-B**4*b),F(3,4)*(1-B**4*a)

def require(C,B,c):
    assert 0<B<=C<=c*c<=1
    r=(F(15,16)*(1-C/(c*c)),F(3,4)*(1-c),(1-B/C)/2)
    cc,CC,BB=Q.factors(r)
    assert (CC,BB,cc)==(C,B,c)
    return r

def certificate(co,c,n,t):
    bounds={m:Q.compact(*Q.poly(v,c,n)) for m,v in co.items()}
    good=[m for m,v in bounds.items() if v[0]>=t]
    if good:st='CERTIFIED_ACCEPT'
    elif all(v[1]<t for v in bounds.values()):st='CERTIFIED_REJECT_LIBRARY'
    else:st='INCONCLUSIVE'
    return st,{m:aslist(v) for m,v in bounds.items()}

def bracket(C,B,n,t):
    co={m:Q.reference(C,B,m,n) for m in Q.MODES}
    a=Q.sqrt_iv(C)[1];a=F(-(-a.numerator*ROOTGRID//a.denominator),ROOTGRID)
    assert certificate(co,a,n,t)[0]=='CERTIFIED_REJECT_LIBRARY'
    assert certificate(co,O,n,t)[0]=='CERTIFIED_ACCEPT'
    i,j=int(a*ROOTGRID),ROOTGRID
    # Separate bisections on the monotone upper and lower envelopes.
    l,h=i,j
    while h-l>1:
        m=(l+h)//2
        if certificate(co,F(m,ROOTGRID),n,t)[0]=='CERTIFIED_REJECT_LIBRARY':l=m
        else:h=m
    bad=F(l,ROOTGRID)
    l,h=i,j
    while h-l>1:
        m=(l+h)//2
        if certificate(co,F(m,ROOTGRID),n,t)[0]=='CERTIFIED_ACCEPT':h=m
        else:l=m
    good=F(h,ROOTGRID)
    assert a<=bad<good<=1
    assert certificate(co,bad,n,t)[0]=='CERTIFIED_REJECT_LIBRARY'
    assert certificate(co,good,n,t)[0]=='CERTIFIED_ACCEPT'
    return co,a,bad,good

def fixed_probe(B,cb,cg,k,required,logeps):
    # p_bad > p_good since c_bad < c_good, both with same C,B.
    p=event(B,cb,k);q=event(B,cg,k)
    d0=kl_box(p,q);d1=kl_box(q,p)
    necessary=None
    if min(d0[1],d1[1])>0:
        necessary=max(-(-(required[0]/d0[1]).numerator//(required[0]/d0[1]).denominator),
                      -(-(required[0]/d1[1]).numerator//(required[0]/d1[1]).denominator))
    row={'ticks':k,'bad_event_interval':aslist(p),'good_event_interval':aslist(q),
         'KL_bad_to_good':aslist(d0),'KL_good_to_bad':aslist(d1),
         'necessary_fixed_replicates_lower':necessary,'sufficient_replicates':None}
    if q[1]>=p[0]:return row
    # Use a finite threshold library between the nearest endpoints.
    # Accept c_good side when empirical event rate <= h; reject when >h.
    # Conservative Chernoff exponents based on nearest p,q endpoints.
    opts=[]
    for w in (F(1,4),F(1,2),F(3,4)):
        h=q[1]+w*(p[0]-q[1])
        a=kl(h,p[0])[0];b=kl(h,q[1])[0];d=min(a,b)
        if d<=0:continue
        ratio=logeps[1]/d;N=-(-ratio.numerator//ratio.denominator)
        assert N*a>=logeps[1] and N*b>=logeps[1]
        # Integer rule exact: accept iff count <= floor(N*h).
        opts.append((N,w,h,a,b))
    if not opts:return row
    N,w,h,a,b=min(opts)
    if necessary is not None:assert N>=necessary
    row.update(sufficient_replicates=N,threshold_exact=str(h),threshold_weight=str(w),
       accept_if_nonzero_count_at_most=(N*h.numerator)//h.denominator,
       certified_bad_accept_exponent_lower=str(N*a),certified_good_reject_exponent_lower=str(N*b),
       readout_records=2*N,extra_pair_idle_locations=3*k*N,equal_weight_work=(2+3*k)*N,
       error_per_separated_hypothesis_upper=str(EPS))
    return row

def adaptive_lower(rows,required):
    # For any adaptive use of fresh probes from the duration library,
    # KL chain rule + data processing of the final binary decision.
    # Stop/abstain counts as failure; finite expected work assumed.
    out={}
    for label,weight in (('equal_record_idle_cost',lambda k:2+3*k),
                         ('readout_records',lambda k:2),
                         ('pair_idle_locations',lambda k:3*k)):
        e0=max(F(r['KL_bad_to_good'][1])/weight(r['ticks']) for r in rows)
        e1=max(F(r['KL_good_to_bad'][1])/weight(r['ticks']) for r in rows)
        assert min(e0,e1)>0
        bounds=(required[0]/e0,required[0]/e1)
        out[label]={'bad_expected_cost_lower':str(bounds[0]),'good_expected_cost_lower':str(bounds[1]),
                    'worst_expected_cost_lower':str(max(bounds)), 'worst_expected_cost_lower_numeric':float(max(bounds))}
    return out

def arbitrary_idle_lower(cb,cg,required):
    # One extra idle tick has an isotropic quotient-X increment with
    # nonzero probability 3/4(1-c^2). Probe output is a stochastic
    # function of common baseline difference and k iid increments.
    # Data processing bounds each orientation's probe KL by k*D_tick.
    p=F(3,4)*(1-cb*cb);q=F(3,4)*(1-cg*cg)
    a,b=kl(p,q),kl(q,p);assert min(a[1],b[1])>0
    x=3*required[0]/a[1];y=3*required[0]/b[1]
    return {'tick_nonzero_bad_exact':str(p),'tick_nonzero_good_exact':str(q),
            'KL_tick_bad_to_good':aslist(a),'KL_tick_good_to_bad':aslist(b),
            'bad_expected_pair_idle_locations_lower':str(x),'good_expected_pair_idle_locations_lower':str(y),
            'worst_expected_pair_idle_locations_lower':str(max(x,y)),
            'worst_expected_pair_idle_locations_lower_numeric':float(max(x,y)),
            'valid_for_arbitrary_nonnegative_integer_durations_in_fresh_probe_model':True}

def analyze_pair(C,B,cb,cg,n,t,co,required,logeps):
    r0=require(C,B,cb);r1=require(C,B,cg)
    bad,fr0=certificate(co,cb,n,t);good,fr1=certificate(co,cg,n,t)
    assert bad=='CERTIFIED_REJECT_LIBRARY' and good=='CERTIFIED_ACCEPT'
    rows=[fixed_probe(B,cb,cg,k,required,logeps) for k in DURATIONS]
    candidates=[r for r in rows if r['sufficient_replicates'] is not None]
    assert candidates
    chosen=min(candidates,key=lambda r:(r['equal_weight_work'],r['sufficient_replicates'],r['ticks']))
    adapt=adaptive_lower(rows,required);all_idle=arbitrary_idle_lower(cb,cg,required)
    # Each duration divergence also obeys data processing through the
    # k ticks. Compare its outward lower bound to k times tick upper.
    for r in rows:
        k=r['ticks']
        for key,tick in [('KL_bad_to_good','KL_tick_bad_to_good'),('KL_good_to_bad','KL_tick_good_to_bad')]:
            assert F(r[key][0])<=k*F(all_idle[tick][1])
    lower=F(adapt['equal_record_idle_cost']['worst_expected_cost_lower'])
    lower=max(lower,F(all_idle['worst_expected_pair_idle_locations_lower']))
    assert chosen['equal_weight_work']>=lower
    return {'bad_c_exact':str(cb),'good_c_exact':str(cg),'c_gap_exact':str(cg-cb),
            'bad_rates_gate_idle_readout':list(map(str,r0)),'good_rates_gate_idle_readout':list(map(str,r1)),
            'bad_library_status':bad,'good_library_status':good,'bad_policy_bounds':fr0,'good_policy_bounds':fr1,
            'same_C_B_exact':True,'ordinary_record_KL_exact':'0',
            'uniform_binary_decision_without_new_observable_impossible':True,
            'duration_candidates':rows,'adaptive_finite_duration_library_lower_bounds':adapt,
            'arbitrary_duration_pair_idle_lower_bound':all_idle,
            'chosen_sufficient_equal_weight_probe':chosen,
            'best_certified_lower_of_worst_expected_cost_exact':str(lower),
            'achievable_over_lower_ratio_numeric':float(F(chosen['equal_weight_work'])/lower)}

def quotient_controls(C,B,c):
    # Literal convolution of joint quotient increments and fresh
    # idle increments: verify full difference law and nonzero
    # uniformity. No claim that the full transcript with shared
    # endpoints is iid.
    g=Q91.exact_group(C,B);base=defaultdict(F)
    for (x,r),p in g.items():
        for (y,s),q in g.items():base[x^r^s]+=p*q
    idle={i:(1+3*c*c)/4 if i==0 else (1-c*c)/4 for i in range(4)}
    tests=0
    for k in range(6):
        ev=F(3,4)*(1-B**4*c**(2*k))
        assert base[0]==1-ev and all(base[i]==ev/3 for i in (1,2,3))
        nxt=defaultdict(F)
        for a,b in product(range(4),repeat=2):nxt[a^b]+=base[a]*idle[b]
        base=nxt;tests+=4
    return tests

def controls():
    # Independent alternating series for ln(2), with error bounded
    # by next term, is too slow at high precision; exact checking
    # using atanh with a separate rational power sum and tail.
    for x in (F(1,13),F(1),F(19,17),F(2),F(13)):
        inv=x<1;y=1/x if inv else x;e=0
        while y>2:y/=2;e+=1
        def literal(v):
            z=(v-1)/(v+1);s=2*sum(z**(2*j+1)/F(2*j+1) for j in range(40))
            return s,s+2*z**81/(81*(1-z*z))
        a,b=literal(y);l,h=literal(F(2));a+=e*l;b+=e*h
        if inv:a,b=-b,-a
        u,v=log_iv(x);assert u<=a<=b<=v
    # KL=0 at identical laws, finite positive in opposite direction.
    assert kl(F(1,3),F(1,3))==(Z,Z)
    assert kl(F(1,3),F(2,3))[0]>0
    total=0
    for C,B,c in ((F(9,10),F(8,10),F(99,100)),(F(99,100),F(97,100),F(999,1000)),(O,O,O)):
        total+=quotient_controls(C,B,c)
    return {'directed_log_literal_interval_checks':5,'full_quotient_probability_checks':total,
            'zero_KL_identity_checked':True,'directional_KL_positive_checked':True}

def main():
    load();ctrl=controls()
    required=kl(1-EPS,EPS);logeps=log_iv(1/EPS)
    assert required[0]>0 and logeps[0]>0
    p=Path(__file__).resolve().parent.parent/'QN091'/'verification.json'
    src=json.loads(p.read_text());assert src['checkpoint']=='QN091' and src['status']=='PASS' and src['physical_validation_claim'] is False
    out={}
    for name,d in src['cases'].items():
        if d['population_comparison']['status']!='IDENTICAL_RECORDS_OPPOSITE_LIBRARY_DECISION':continue
        c,C,B=Q.factors(tuple(map(F,d['design_rates'])));n=d['future_target_injections'];t=F(d['target'])
        co,a,l,h=bracket(C,B,n,t)
        margin=min(l-a,1-h)
        assert margin>0
        pairs={}
        for div in FRACTIONS:
            cb=l-margin/div;cg=h+margin/div
            v=analyze_pair(C,B,cb,cg,n,t,co,required,logeps);pairs[str(div)]=v
            r=v['chosen_sufficient_equal_weight_probe'];low=F(v['best_certified_lower_of_worst_expected_cost_exact'])
            print(name,'margin_divisor',div,'c_gap',float(cg-cb),'necessary_cost',float(low),
                  'sufficient_cost',r['equal_weight_work'],'ticks',r['ticks'],'replicates',r['sufficient_replicates'],
                  'ratio',v['achievable_over_lower_ratio_numeric'],flush=True)
        idle_lower=[F(pairs[str(div)]['arbitrary_duration_pair_idle_lower_bound']['worst_expected_pair_idle_locations_lower']) for div in FRACTIONS]
        assert all(a<b for a,b in zip(idle_lower,idle_lower[1:]))
        out[name]={'C_exact':str(C),'B_exact':str(B),'injections':n,'target':str(t),
            'library_crossing_bracket_exact':[str(l),str(h)],'physical_c_min_upper':str(a),'pairs':pairs,
            'narrowest_over_widest_arbitrary_idle_lower_ratio':float(idle_lower[-1]/idle_lower[0])}
    assert set(out)=={'moderate_32','weak_96','readout_32_strict'}
    report={'checkpoint':'QN092','status':'PASS','source_sha256_QN091':HASH91,'controls':ctrl,
      'two_hypothesis_error_requirement_each':'1/100','necessary_transcript_KL_interval_nats':aslist(required),
      'chernoff_log_inverse_error_interval':aslist(logeps),'results':out,'pairs_verified':sum(len(v['pairs']) for v in out.values()),
      'finite_duration_library':DURATIONS,'arbitrary_duration_idle_lower_bound':True,
      'uniform_binary_decision_impossible_at_identical_record_models_without_new_information':True,
      'abstention_counts_as_failure_for_information_lower_bound':True,
      'sufficient_tests_certified_only_on_separated_hypotheses_or_same_C_B_exterior_regions':True,
      'between_witnesses_no_binary_accuracy_guarantee':True,
      'exact_population_C_B_conditioned_not_estimated':True,
      'fresh_independent_probe_windows_required':True,
      'uniform_finite_cost_near_interior_decision_boundary_claimed':False,
      'interior_boundary_cost_divergence':'KL of positive idle-tick Bernoulli laws tends to zero as c pair coalesces; necessary expected idle cost diverges for fixed error probability',
      'global_optimality_over_all_quantum_measurements_claim':False,'physical_validation_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN092 — Minimum information for recovery-relevant calibration')
if __name__=='__main__':main()
