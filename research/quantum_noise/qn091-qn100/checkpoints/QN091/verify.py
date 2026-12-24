#!/usr/bin/env python3
"""QN091 — self-calibration from pre-existing computational records.

No extra calibration injections, idle locations or readout records are
requested by this controller. Prior computational jobs are NOT free:
their actual records and horizon are explicitly counted. No record
window may cross a reset/job boundary. Positive-contrast homogeneous
independent lane noise and the QN086 commuting-injection model are
assumptions, not experimental claims. Confidence is conditional on
the model, fixed job lengths and predeclared cumulative look schedule.
"""
from fractions import Fraction as F
from collections import deque, defaultdict
from itertools import product
from hashlib import sha256
from pathlib import Path
import importlib.util,sys,json,argparse,random

Z=F(0);O=F(1)
HASH89='bcc671e1272f355753c96fed059e8d88bf5e83af9b41f3145f831fd4ff820580'
Q89=None;Q=None
GROUPS=3
# Each window statistic depends only on independent fault draws in
# its spanned injection indices, AFTER deframing and differencing.
SPANS={'adjacent':2,'lag2':3,'persist1':4,'persist16':19}
LAGS={'persist1':1,'persist16':16}
STOP=('CERTIFIED_ACCEPT','CERTIFIED_REJECT_LIBRARY','INCONSISTENT_OBSERVATIONS_STOP')
# Cumulative completed jobs (not fresh batches at each look).
DEFAULT_LOOKS=tuple(4**i for i in range(10))
JOBLEN=64
DELTA=F(1,100)

def load():
    global Q89,Q
    p=Path(__file__).resolve().parent.parent/'QN089'/'verify.py'
    assert sha256(p.read_bytes()).hexdigest()==HASH89,'QN089 source hash mismatch'
    s=importlib.util.spec_from_file_location('qn089_pinned',p)
    Q89=importlib.util.module_from_spec(s);sys.modules[s.name]=Q89;s.loader.exec_module(Q89)
    Q89.load();Q=Q89.Q

def char(x):return x&1

def test(name,w):
    if name in ('adjacent','lag2'):return int(w[0]!=w[-1])
    k=LAGS[name]
    a,b,c,d=map(char,(w[0],w[1],w[k+1],w[k+2]))
    return int(a==b and b!=c and c==d)

class Accumulator:
    def __init__(self,length):
        assert isinstance(length,int) and length>=max(SPANS.values())
        self.length=length;self.jobs=0;self.count={k:0 for k in SPANS}
    def add(self,groups):
        # Prevalidate before mutating the counts. Input is ALREADY
        # deframed relative quotient records, NOT arbitrary raw bits.
        if not isinstance(groups,list) or len(groups)!=GROUPS:raise ValueError('need exactly three group streams per job')
        if any(not isinstance(g,list) or len(g)!=self.length or any(type(x)!=int or not 0<=x<=3 for x in g) for g in groups):
            raise ValueError('invalid record or fixed job length')
        for g in groups:
            ring=deque(maxlen=max(SPANS.values()))
            for x in g:
                ring.append(x);w=list(ring)
                for name,m in SPANS.items():
                    if len(w)>=m:self.count[name]+=test(name,w[-m:])
        self.jobs+=1
    def counts(self):
        return {name:(GROUPS*self.jobs*(self.length-m+1),self.count[name]) for name,m in SPANS.items()}

def means(C,B):
    x=B**4
    return {'adjacent':F(3,4)*(1-x),'lag2':F(3,4)*(1-x*C*C),
            **{name:Q89.persist(x,C,k) for name,k in LAGS.items()}}

def exp_certificate(delta):
    # Four event types; two tails per event, all use the same
    # simultaneous look confidence event. No policy union factor.
    L=F(1,4)
    while True:
        term=total=O
        for i in range(1,33):term*=L/i;total+=term
        if 8/total<=delta:return L,8/total
        L+=F(1,4)

def colored_ci(k,n,m,L):
    """Outer Bernstein interval with effective sample size n/m.

    Color by window start modulo its span m, within each job/group.
    Every color contains independent Bernoulli(p) variables.
    Generalized Holder gives log E exp(t sum centered) <=
    n/m * log E exp(m*t*(Bernoulli(p)-p)). Optimization of the
    ordinary Bernoulli Bernstein bound gives effective n/m,
    valid even when color sizes differ. No iid-window assumption.
    """
    assert type(k)==int and type(n)==int and 0<=k<=n and n>0 and m>=1
    h=F(k,n);a=2*L*m/(3*n);b=4*L*m/(3*n)
    dl=Q.sqrt_iv(a*a+2*L*m*h/n)[1]-a
    du=Q.sqrt_iv(b*b+2*L*m*h/n)[1]+b
    return max(Z,h-dl),min(O,h+du)

def region(ivs):
    a,b=ivs['adjacent'];x=Q.unit((1-F(4,3)*b,1-F(4,3)*a))
    if x[0]<=0:return None
    B=Q.sqrt_pair(Q.sqrt_pair(x))
    a,b=ivs['lag2'];y=Q.unit((1-F(4,3)*b,1-F(4,3)*a))
    C=Q.sqrt_pair(Q.unit(Q.div(y,x)));C=Q.intersect(C,(B[0],O))
    for name,k in LAGS.items():C=Q.intersect(C,Q89.inverse_persist(x,ivs[name],k))
    B=Q.intersect(B,(Z,C[1]))
    # No added idle probe, so the full unresolved physical split stays.
    return C,B,(Q.sqrt_iv(C[0])[0],O)

def as_json(reg):return None if reg is None else [list(map(str,iv)) for iv in reg]

def decide(reg,n,target):
    # Same QN088 likelihood envelopes and finite library, but do NOT
    # call its probe planner. This controller is deliberately passive.
    if reg is None:return {'status':'INCONCLUSIVE_ZERO_CONTRAST','policy_bounds':{}}
    C,B,c=reg;low,high=Q.envelopes(C,B)
    Ch,Bh,K=Q.ref_params(high);lo=Q.ref_params(low);N=9*n
    Kpow=K**N;rows={}
    for mode in Q.MODES:
        a=Q.reference(Ch,Bh,mode,n)
        lower=max(Z,1-Kpow*(1-Q.poly(a,c[0],n)[0]))
        lower=Q.compact(lower,lower)[0]
        rows[mode]={'lower_exact':str(lower),'lower':float(lower),'upper_exact':None}
    good=[m for m in rows if F(rows[m]['lower_exact'])>=target]
    out={'policy_bounds':rows,'observable_region_C_B_c':as_json(reg),
         'upper_mixture_scale':str(K),'upper_mixture_weights':list(map(str,high)),
         'lower_mixture_weights':list(map(str,low))}
    if good:
        m=min(good,key=lambda m:(Q.MEM[m],-F(rows[m]['lower_exact']),m))
        return dict(out,status='CERTIFIED_ACCEPT',selected=m,certified_fidelity_lower=rows[m]['lower'])
    for m in rows:
        if lo is None:upper=O
        else:
            Cl,Bl,J=lo
            a=Q.reference(Cl,Bl,m,n)
            upper=min(O,1-J**N*(1-Q.poly(a,c[1],n)[1]))
        upper=Q.compact(upper,upper)[1]
        assert F(rows[m]['lower_exact'])<=upper
        rows[m]['upper_exact']=str(upper);rows[m]['upper']=float(upper)
    if all(F(v['upper_exact'])<target for v in rows.values()):
        return dict(out,status='CERTIFIED_REJECT_LIBRARY')
    return dict(out,status='INCONCLUSIVE_PASSIVE_RECORDS')

def population(C,B,n,target):
    # Design-only exact-population comparison (never passed to the
    # passive controller). An ambiguity witness uses c_low=sqrt(C),
    # c_high=1 and the SAME C,B, hence identical record laws.
    a,b=Q.sqrt_iv(C);rows={}
    for m in Q.MODES:
        co=Q.reference(C,B,m,n)
        # Q.poly lower is safe at the lower c endpoint; upper at upper.
        w=(Q.poly(co,a,n)[0],Q.poly(co,b,n)[1])
        best=Q.poly(co,O,n)
        rows[m]={'worst':list(map(str,Q.compact(*w))),
                 'best':list(map(str,Q.compact(*best)))}
    yes=[m for m,v in rows.items() if F(v['worst'][0])>=target]
    no=all(F(v['best'][1])<target for v in rows.values())
    amb=all(F(v['worst'][1])<target for v in rows.values()) and any(F(v['best'][0])>=target for v in rows.values())
    assert sum(map(bool,(yes,no,amb)))<=1
    status='UNIFORM_ACCEPT_POSSIBLE' if yes else 'UNIFORM_REJECT_POSSIBLE' if no else 'IDENTICAL_RECORDS_OPPOSITE_LIBRARY_DECISION' if amb else 'POPULATION_BOUNDARY_INCONCLUSIVE'
    return {'status':status,'policy_endpoints':rows,'design_only':True,
            'c_low_square_exact':str(C),'c_high_exact':'1',
            'same_observable_C_B_at_both_endpoints':True}

class Controller:
    def __init__(self,n,target,length,delta):
        assert n>=1 and 0<target<=1 and length>=max(SPANS.values()) and 0<delta<1
        self.n=n;self.target=target;self.length=length;self.delta=delta
        self.looks=[];self.ivs={k:(Z,O) for k in SPANS}
    def look(self,jobs,counts):
        assert jobs>0 and (not self.looks or jobs>self.looks[-1]['completed_jobs'])
        j=len(self.looks);budget=self.delta/((j+1)*(j+2));L,tail=exp_certificate(budget)
        r={'completed_jobs':jobs,'group_records_consumed':GROUPS*jobs*self.length,
           'physical_binary_record_locations_consumed':3*GROUPS*jobs*self.length,
           'conditional_not_assumed_for_reused_prefixes':True,
           'unconditional_look_failure_budget':str(budget),'L':str(L),'tail_union_upper':str(tail),
           'counts':{},'confidence_event_intersection':{}}
        self.looks.append(r)
        try:
            for name,m in SPANS.items():
                n,k=counts[name];assert n==GROUPS*jobs*(self.length-m+1)
                iv=colored_ci(k,n,m,L);self.ivs[name]=Q.intersect(self.ivs[name],iv)
                r['counts'][name]={'overlapping_windows':n,'successes':k,'color_count':m,
                    'effective_independent_sample_size_exact':str(F(n,m)),
                    'look_event_interval':list(map(str,iv))}
                r['confidence_event_intersection'][name]=list(map(str,self.ivs[name]))
            reg=region(self.ivs);r['decision']=decide(reg,self.n,self.target)
            r['region']=as_json(reg)
        except ValueError as e:
            r['decision']={'status':'INCONSISTENT_OBSERVATIONS_STOP','reason':str(e)}
        return r['decision']['status']
    def result(self):
        last=self.looks[-1];return {'decision':last['decision'],'looks':self.looks,
           'existing_completed_jobs':last['completed_jobs'],'existing_group_records':last['group_records_consumed'],
           'existing_physical_binary_record_locations':last['physical_binary_record_locations_consumed'],
           'future_target_injections':self.n,'target':str(self.target),'job_length':self.length,
           'additional_calibration_injection_slots':0,'additional_calibration_group_records':0,'additional_pair_idle_locations':0,
           'confidence_lower':str(1-self.delta),'spent_failure_budget_exact':str(sum(F(r['unconditional_look_failure_budget']) for r in self.looks))}

def expected_counts(C,B,jobs,length):
    q=means(C,B)
    return {name:(n,Q.nearest(q[name],n)) for name,m in SPANS.items() for n in (GROUPS*jobs*(length-m+1),)}

def design_case(r,n,t,lookseq=DEFAULT_LOOKS,length=JOBLEN):
    c,C,B=Q.factors(r);pop=population(C,B,n,t)
    ctrl=Controller(n,t,length,DELTA)
    # Predetermined sequence of rounded population counts, NOT a
    # generated trajectory. These do not establish statistical power.
    for jobs in lookseq:
        st=ctrl.look(jobs,expected_counts(C,B,jobs,length))
        reg=ctrl.looks[-1].get('region')
        if reg:assert all(F(a)<=v<=F(b) for (a,b),v in zip(reg,(C,B,c)))
        if st in STOP:break
    out=ctrl.result();out.update(population_comparison=pop,design_only=True,rounded_expected_counts_not_record_trajectories=True,
                                design_rates=[str(v) for v in r])
    # Neither population certifiable ambiguity nor a lack of counts is
    # misreported as successful passive calibration.
    if pop['status']=='IDENTICAL_RECORDS_OPPOSITE_LIBRARY_DECISION':assert out['decision']['status']=='INCONCLUSIVE_PASSIVE_RECORDS'
    return out

def quotient(m):return ((m&1)^((m>>2)&1))|((((m>>1)&1)^((m>>2)&1))<<1)
def exact_group(C,B):
    # Positive mixture projected to ordinary (dx,rx) quotient law.
    p,_=Q.ENGINE.projected_lane(C,B);g=defaultdict(F)
    for t in product(p,repeat=3):
        dx=sum(a<<i for i,(a,b) in enumerate(t));rx=sum(b<<i for i,(a,b) in enumerate(t));v=O
        for x in t:v*=p[x]
        g[quotient(dx),quotient(rx)]+=v
    assert sum(g.values())==1
    return g

def trace(faults,initial,feedback):
    x=initial;frame=0;raw=[];clean=[]
    for t,(dx,rx) in enumerate(faults):
        r=x^rx;raw.append(r);clean.append(r^frame)
        a=(r if feedback and (t==0 or raw[-2]==r) else 0)
        x^=dx^a;frame^=a
    return clean

def controls():
    # Positive overlap covariance in pure readout model; using n iid
    # adjacent windows would be unjustified. For pure readout the
    # quotient record is iid with mass vector (1+3B²,1-B²,...)/4.
    B=F(9,10);p=((1+3*B*B)/4,)+((1-B*B)/4,)*3
    q=1-sum(x*x for x in p)
    joint=sum(x*(1-x)**2 for x in p);cov=joint-q*q
    assert cov>0
    # Disjoint windows are independent, even though unknown initial
    # data X carries across the boundary. Exhaustively compare the
    # de-framed xor differences on 4 primitive group paths.
    C=F(9,10);B=F(4,5);g=exact_group(C,B);mass=defaultdict(F);checks=0
    for a,b,c,d in product(g,repeat=4):
        f=(a,b,c,d);w=g[a]*g[b]*g[c]*g[d]
        if not w:continue
        x=trace(f,0,False)
        dx=(x[0]^x[1],x[2]^x[3])
        y=trace(f,3,True)
        assert dx==(y[0]^y[1],y[2]^y[3])
        mass[dx]+=w;checks+=1
    first=defaultdict(F);second=defaultdict(F)
    for (a,b),v in mass.items():first[a]+=v;second[b]+=v
    for a,b in product(range(4),repeat=2):assert mass[a,b]==first[a]*second[b]
    assert 1-first[0]==means(C,B)['adjacent']
    # Verify rolling windows against independent direct index scan;
    # no crossing between jobs, exact group-record accounting.
    rng=random.Random(791);ac=Accumulator(23);manual=dict.fromkeys(SPANS,0)
    for _ in range(5):
        gs=[[rng.randrange(4) for _ in range(23)] for _ in range(GROUPS)];ac.add(gs)
        for name,m in SPANS.items():
            for g0 in gs:
                manual[name]+=sum(test(name,g0[i:i+m]) for i in range(len(g0)-m+1))
    assert ac.count==manual and all(n==15*(23-m+1) for (name,m),(n,k) in zip(SPANS.items(),ac.counts().values()))
    before=ac.count.copy()
    try:ac.add([[0]*23]*2+[[0]*22])
    except ValueError:pass
    else:raise AssertionError('invalid job accepted')
    assert ac.count==before and ac.jobs==5
    # Both standard and persistence observations vanish in noiseless case.
    assert all(x==0 for x in means(O,O).values())
    return {'overlap_covariance_pure_readout_exact':str(cov),'nonoverlap_exact_path_checks':checks,
            'nonoverlap_joint_factorization_exact':True,'causal_deframing_and_unknown_initial_verified':True,
            'rolling_window_direct_scan_verified':True,'job_boundary_invalid_input_rejected':True}

def sampled_case():
    # Exact rational categorical draws (not physical observations).
    # Use a smaller relaxed-target control to exercise real stream input.
    c,C,B=Q.factors((F(1,1000),F(1,100000),F(1,1000)));g=exact_group(C,B)
    from math import lcm
    den=lcm(*(v.denominator for v in g.values()));cut=[];total=0
    for v,p in g.items():
        total+=int(p*den);cut.append((total,v))
    assert total==den
    from bisect import bisect_right
    limits=[a for a,v in cut];labels=[v for a,v in cut]
    rng=random.Random(9101);length=64;ac=Accumulator(length)
    ctrl=Controller(4,F(19,20),length,DELTA)
    # Fixed cumulative look schedule, not chosen for favorable counts.
    looks=(1,16,256,1024)
    for j in range(1,looks[-1]+1):
        groups=[]
        for _ in range(GROUPS):
            xx=rng.randrange(4);f=[labels[bisect_right(limits,rng.randrange(den))] for _ in range(length)]
            groups.append(trace(f,xx,True))
        ac.add(groups)
        if j in looks:
            s=ctrl.look(j,ac.counts())
            if s in STOP:break
    out=ctrl.result();out.update(actual_seeded_model_samples=True,hardware_samples=False,seed=9101)
    st=out['decision']['status'];pop=population(C,B,4,F(19,20))
    assert st!='CERTIFIED_REJECT_LIBRARY' # known design admits the target
    if st=='CERTIFIED_ACCEPT':assert pop['status']=='UNIFORM_ACCEPT_POSSIBLE'
    assert st!='INCONSISTENT_OBSERVATIONS_STOP'
    out['population_comparison']=pop
    return out

def replay_records(path,n,target,length,maxjobs,delta):
    # Input JSONL: each line {"groups":[[0..3,...],[...],[...]]}.
    # Values already deframed, with correct known virtual frame
    # removed. Each line one independent completed job; all three
    # streams have predeclared fixed job length. No crossing boundaries.
    ac=Accumulator(length);ctrl=Controller(n,target,length,delta)
    looks=set(j for j in DEFAULT_LOOKS if j<=maxjobs)|{maxjobs}
    with open(path) as f:
        for line in f:
            if not line.strip():continue
            ac.add(json.loads(line)['groups'])
            if ac.jobs in looks and ctrl.look(ac.jobs,ac.counts()) in STOP:break
            if ac.jobs==maxjobs:break
    if not ctrl.looks:raise ValueError('no scheduled completed looks')
    d=ctrl.result();d['records_supplied_by_user']=True;d['model_assumptions_required']=True
    if ac.jobs>d['existing_completed_jobs']:d['unassessed_after_last_predeclared_look']=ac.jobs-d['existing_completed_jobs']
    return d

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--records',help='JSONL of completed fixed-length jobs with three already-deframed quotient streams')
    ap.add_argument('--injections',type=int,default=16);ap.add_argument('--target',default='99/100')
    ap.add_argument('--job-length',type=int,default=64);ap.add_argument('--max-jobs',type=int,default=DEFAULT_LOOKS[-1]);ap.add_argument('--delta',default='1/100')
    args=ap.parse_args();load()
    if args.records:
        assert args.max_jobs>=1
        d=replay_records(args.records,args.injections,F(args.target),args.job_length,args.max_jobs,F(args.delta))
        Path('passive_decision.json').write_text(json.dumps(d,indent=2)+'\n');print(json.dumps(d['decision'],indent=2));return
    ctrl=controls();print('controls',ctrl,flush=True)
    mod=(F(1,1000),F(1,100000),F(1,1000));weak=(F(1,10000),F(1,1000000),F(1,10000));read=(F(1,10000),F(1,1000000),F(1,100))
    tasks={'moderate_16':(mod,16,F(99,100)), 'moderate_32':(mod,32,F(99,100)),
           'moderate_64':(mod,64,F(99,100)), 'weak_64':(weak,64,F(999,1000)),
           'weak_96':(weak,96,F(999,1000)), 'readout_32_strict':(read,32,F(98525,100000))}
    res={}
    for name,(r,n,t) in tasks.items():
        d=design_case(r,n,t);res[name]=d
        print(name,d['decision']['status'],'existing_jobs',d['existing_completed_jobs'],'records',d['existing_group_records'],
              'lower',d['decision'].get('certified_fidelity_lower'),'population',d['population_comparison']['status'],flush=True)
    sample=sampled_case()
    print('seeded_stream',sample['decision']['status'],'jobs',sample['existing_completed_jobs'],'records',sample['existing_group_records'],flush=True)
    assert res['moderate_16']['decision']['status']=='CERTIFIED_ACCEPT'
    assert res['moderate_64']['decision']['status']=='CERTIFIED_REJECT_LIBRARY'
    assert res['moderate_32']['population_comparison']['status']=='IDENTICAL_RECORDS_OPPOSITE_LIBRARY_DECISION'
    assert res['weak_96']['population_comparison']['status']=='IDENTICAL_RECORDS_OPPOSITE_LIBRARY_DECISION'
    assert all(d['additional_calibration_group_records']==0 for d in res.values())
    report={'checkpoint':'QN091','status':'PASS','source_sha256_QN089':HASH89,'controls':ctrl,'cases':res,
            'seeded_record_stream_control':sample,'windows_and_color_counts':SPANS,'job_length':JOBLEN,'groups_per_job':GROUPS,
            'predeclared_cumulative_job_looks':DEFAULT_LOOKS,'simultaneous_confidence_lower':'99/100',
            'fresh_batch_assumption_for_looks':False,'fixed_look_union_budget_with_reused_prefixes':True,
            'independent_faults_within_each_window_color_required':True,'fixed_job_lengths_and_homogeneous_noise_required':True,
            'no_extra_calibration_claim_relative_to_preexisting_workloads':True,'preexisting_workload_cost_not_free':True,
            'no_gate_idle_split_inference_without_new_information':True,'design_examples_not_statistical_power_guarantees':True,
            'global_policy_or_resource_optimum_claim':False,'physical_validation_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN091 — Self-calibrating geometric quantum recovery')
if __name__=='__main__':main()
