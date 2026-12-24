#!/usr/bin/env python3
"""QN089: persistent-change geometry for calibration cost reduction.

Four selected records at 0,1,k+1,k+2. Intermediate injection steps
are still counted, with no feedback (or known frame removed). All
calibration trials use independent fresh faults and homogeneous lane
law of QN081-088. No hardware data; rounded expected counts only.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from hashlib import sha256
from itertools import product
from collections import defaultdict
import importlib.util,sys,json,argparse
Z=F(0);O=F(1)
HASH88='288b86982e0ee93a39e33d4c104c5f5c320cadd1ffa66c1585c1cd29f4b41caf'
Q=None

def load():
    global Q
    p=Path(__file__).resolve().parent.parent/'QN088'/'verify.py'
    assert sha256(p.read_bytes()).hexdigest()==HASH88,'QN088 source hash mismatch'
    s=importlib.util.spec_from_file_location('qn088_pinned',p)
    Q=importlib.util.module_from_spec(s);sys.modules[s.name]=Q;s.loader.exec_module(Q)
    Q.load_engine()

def persist(x,C,k):
    return ((1+x)**2-x*C**(2*(k-1))*(1+C*C)**2)/8

def inverse_persist(x,p,k):
    if not isinstance(k,int) or k<1:raise ValueError('lag must be a positive integer')
    # h(y)=y^(k-1)(1+y)^2, y=C^2.
    # h=4+(1-x)^2/x-8p/x. Dependency-aware bounding:
    # (1-x)^2/x decreases on (0,1], p/x interval straightforward.
    a,b=x;l,u=p
    if a<=0:return Z,O
    hlo=max(Z,4+(1-b)**2/b-8*u/a)
    hhi=min(F(4),4+(1-a)**2/a-8*l/b)
    if hlo>hhi:raise ValueError('inconsistent persistent-change contrasts')
    # Monotone inverse via directed power bounds and bisection.
    S=Q.S
    def hb(m):
        y=F(m,S);vl,vh=Q.power_bounds(y,k-1)
        return vl*(1+y)**2,vh*(1+y)**2
    if hhi<hb(0)[0] or hlo>4:raise ValueError('incompatible physical contrast')
    lo,hi=0,S
    while hi-lo>1:
        m=(lo+hi)//2
        if hb(m)[1]<=hlo:lo=m
        else:hi=m
    lower=lo
    lo,hi=0,S
    while hi-lo>1:
        m=(lo+hi)//2
        if hb(m)[0]>=hhi:hi=m
        else:lo=m
    return Q.sqrt_iv(F(lower,S))[0],Q.sqrt_iv(F(hi,S))[1]

def region(x,obs,probes):
    if x[0]<=0:return None
    B=Q.sqrt_pair(Q.sqrt_pair(x)); C=(B[0],O)
    for k,p in obs:C=Q.intersect(C,inverse_persist(x,p,k))
    B=Q.intersect(B,(Z,C[1]))
    c=(Q.sqrt_iv(C[0])[0],O)
    for k,z in probes:c=Q.intersect(c,Q.nthroot(Q.unit(Q.div(z,x)),2*k))
    return C,B,c

def oracle(C,B,k):
    # Independent binary character replay of the two participating
    # lanes. The character-level joint (dx,rx) law is a convolution
    # of two independent physical lane laws.
    p,_=Q.ENGINE.projected_lane(C,B)
    g=defaultdict(F)
    for (x,r),(y,s) in product(p,repeat=2):g[x^y,r^s]+=p[x,r]*p[y,s]
    keep={0,1,k+1,k+2}
    hist={(0,()):F(2,5),(1,()):F(3,5)}
    for t in range(k+3):
        nxt=defaultdict(F)
        for (x,h),v in hist.items():
            for (dx,rx),w in g.items():
                hh=h+(x^rx,) if t in keep else h
                nxt[x^dx,hh]+=v*w
        hist=nxt
    assert sum(hist.values())==1
    return sum(v for (_,h),v in hist.items() if h[0]==h[1] and h[1]!=h[2] and h[2]==h[3])

def controls():
    n=0
    for C,B in ((O,O),(O,F(9,10)),(F(9,10),F(4,5)),(F(3,4),F(1,2)),(F(999,1000),F(998,1000))):
        x=B**4
        for k in (1,2,3,7,16):
            p=persist(x,C,k);assert 0<=p<=1
            assert oracle(C,B,k)==p
            a,b=inverse_persist((x,x),(p,p),k);assert a<=C<=b
            ex=F(1,10000);xx=(max(Z,x-ex),min(O,x+ex));pp=(max(Z,p-ex),min(O,p+ex))
            a,b=inverse_persist(xx,pp,k);assert a<=C<=b
            n+=3
    assert persist(F(9,10)**4,O,7)==(1-F(9,10)**4)**2/8
    return n

def compact_region(reg):return [[str(x) for x in iv] for iv in reg] if reg else None

STOP=('CERTIFIED_ACCEPT','CERTIFIED_REJECT_LIBRARY','INCONSISTENT_OBSERVATIONS_STOP')
# Fixed, predeclared resource schedule. Independent B baseline and
# persistent probes; k=16 reduces the readout-only contribution to
# the C uncertainty. Every intermediate injection is counted.
SCHEDULE=tuple((2**e,max(128,2**e//8),16) for e in (10,12,14,16,18,20,22,24,26,28,30))
class Session:
    def __init__(self,n,target,delta):
        self.n=n;self.target=target;self.delta=delta
        self.x=(Z,O);self.obs=[];self.probes=[];self.rows=[]
        self.nb=self.nc=self.ns=self.injections=self.records=self.idle=0
    def decision(self):
        return Q.certify(region(self.x,self.obs,self.probes),self.n,self.target)
    def look(self,nb,kb,nc,k,kc,probe=None):
        if not all(isinstance(v,int) for v in (nb,kb,nc,k,kc)) or min(nb,nc,k)<1 or not (0<=kb<=nb and 0<=kc<=nc):
            raise ValueError('invalid baseline count or persistent lag')
        j=len(self.rows);delta=self.delta/((j+1)*(j+2));L,v=Q.exp_certificate(delta)
        self.nb+=nb;self.nc+=nc;self.injections+=2*nb+(k+3)*nc
        # Conservative accounting: even the unused intermediate
        # readouts are counted as acquired and discarded.
        self.records+=2*nb+(k+3)*nc
        row={'look':j+1,'delta':str(delta),'L':str(L),'two_tail_three_event_bound':str(6/v),
             'B_trials':nb,'B_nonzero_count':kb,'persistent_trials':nc,'lag':k,'persistent_count':kc}
        self.rows.append(row)
        try:
            self.x=Q.intersect(self.x,Q.moment_ci(kb,nb,L))
            self.obs.append((k,Q.ci(kc,nc,L)))
            row['after_baseline']=self.decision()
        except ValueError as e:
            row['after_baseline']={'status':'INCONSISTENT_OBSERVATIONS_STOP','reason':str(e)}
        if probe is not None and row['after_baseline']['status'] not in STOP:self.probe(row,L,*probe)
        return row,L
    def probe(self,row,L,k,n,s):
        if not all(isinstance(v,int) for v in (k,n,s)) or min(k,n)<1 or not 0<=s<=n:raise ValueError('invalid idle probe')
        self.ns+=n;self.records+=2*n;self.injections+=2*n;self.idle+=3*k*n
        row.update(probe_ticks=k,probe_trials=n,probe_count=s)
        try:
            self.probes.append((k,Q.moment_ci(s,n,L)))
            row['after_probe']=self.decision()
        except ValueError as e:row['after_probe']={'status':'INCONSISTENT_OBSERVATIONS_STOP','reason':str(e)}
    def result(self):
        row=self.rows[-1];dec=row.get('after_probe',row['after_baseline'])
        return {'decision':dec,'looks':self.rows,'B_trials':self.nb,'persistent_trials':self.nc,'idle_probe_trials':self.ns,
              'calibration_injection_slots':self.injections,'readout_records_all_intermediate_counted':self.records,
              'extra_pair_idle_locations':self.idle,'equal_record_and_idle_cost':self.records+self.idle,
              'confidence_lower':str(1-self.delta)}

def simulate(r,n,target):
    c,C,B=Q.factors(r);x=B**4
    s=Session(n,target,F(1,100));attempts=0
    for nb,nc,k in SCHEDULE:
        row,L=s.look(nb,Q.nearest(F(3,4)*(1-x),nb),nc,k,Q.nearest(persist(x,C,k),nc))
        d=row['after_baseline']
        if d['status'] in STOP:break
        if d.get('probe_needed'):
            k=Q.probe_ticks(F(d['required_c_sufficient']))
            if k is not None:
                ns=128*4**attempts;attempts+=1
                a,b=Q.power_bounds(c*c,k)
                s.probe(row,L,k,ns,Q.nearest(F(3,4)*(1-x*(a+b)/2),ns))
                if row['after_probe']['status'] in STOP:break
    out=s.result()
    if out['decision']['status'] not in STOP:out['budget_status']='INCONCLUSIVE_BUDGET_EXHAUSTED'
    reg=region(s.x,s.obs,s.probes)
    assert all(a<=v<=b for (a,b),v in zip(reg,(C,B,c)))
    out['design_rates_for_comparison_only']=list(map(str,r))
    return out

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--observations',help='JSON of independent fresh B/persistent and optional idle-probe counts')
    args=ap.parse_args();load()
    if args.observations:
        j=json.loads(Path(args.observations).read_text());s=Session(int(j['injections']),F(j['target']),F(j.get('delta','1/100')))
        assert s.n>=1 and 0<s.target<=1 and 0<s.delta<1
        for v in j['looks']:
            p=v.get('probe')
            row,_=s.look(v['B_trials'],v['B_nonzero_count'],v['persistent_trials'],v['lag'],v['persistent_count'],
                         (p['ticks'],p['trials'],p['count']) if p else None)
            if row.get('after_probe',row['after_baseline'])['status'] in STOP:break
        out=s.result();Path('calibration_decision.json').write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps(out['decision'],indent=2));return
    checks=controls()
    mod=(F(1,1000),F(1,100000),F(1,1000));weak=(F(1,10000),F(1,1000000),F(1,10000));read=(F(1,10000),F(1,1000000),F(1,100))
    cases={'moderate_16':(mod,16,F(99,100)),'moderate_32':(mod,32,F(99,100)),
           'moderate_64':(mod,64,F(99,100)),'weak_96':(weak,96,F(999,1000)),
           'readout_32_strict':(read,32,F(98525,100000)),'readout_32_high_target':(read,32,F(99,100))}
    basepath=Path(__file__).resolve().parent.parent/'QN088'/'verification.json'
    base=json.loads(basepath.read_text());assert base['checkpoint']=='QN088' and base['status']=='PASS'
    results={}
    for name,(r,n,t) in cases.items():
        out=simulate(r,n,t);results[name]=out
        old=base['results'][name];oldcost=old['weighted_cost_equal_record_and_idle'];newcost=out['equal_record_and_idle_cost']
        dec=out['decision'];olddec=old['decision']['status']
        out['QN088_comparison']={'old_status':olddec,'old_equal_record_idle_cost':oldcost,'new_equal_record_idle_cost':newcost,
            'same_terminal_decision':olddec==dec['status'],'cost_ratio_old_over_new':float(F(oldcost,newcost)),
            'reduced_cost_same_terminal_decision':olddec==dec['status'] and olddec in STOP[:2] and newcost<oldcost}
        print(name,dec['status'],'selected',dec.get('selected'),'lower',dec.get('certified_fidelity_lower'),
              'records',out['readout_records_all_intermediate_counted'],'idle',out['extra_pair_idle_locations'],
              'old/new cost',float(F(oldcost,newcost)),flush=True)
    assert results['moderate_32']['decision']['status']=='CERTIFIED_ACCEPT'
    assert results['moderate_64']['decision']['status']=='CERTIFIED_REJECT_LIBRARY'
    assert sum(v['QN088_comparison']['reduced_cost_same_terminal_decision'] for v in results.values())==5
    report={'checkpoint':'QN089','status':'PASS','source_sha256_QN088':HASH88,'exact_oracle_and_inverse_checks':checks,
            'persistent_event':'chi(r0)=chi(r1) != chi(r{k+1})=chi(r{k+2})',
            'event_probability':'((1+x)^2-x*C^(2(k-1))*(1+C^2)^2)/8, x=B^4',
            'pure_readout_event_probability':'(1-x)^2/8',
            'schedule':SCHEDULE,'all_intermediate_injections_and_readouts_counted':True,
            'fresh_independent_batches_assumption':True,'conditional_confidence_lower':'99/100',
            'same_finite_recovery_library_as_QN088':True,
            'schedule_comparison_not_equal_schedule_or_global_optimization':True,'rounded_expected_counts_not_hardware':True,
            'cost_excludes_base_gate_implementation_and_preparation':True,
            'no_global_minimality_claim':True,'physical_validation_claim':False,'results':results}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN089 — Persistent-change geometric calibration')
if __name__=='__main__':main()
