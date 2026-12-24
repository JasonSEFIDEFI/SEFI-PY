#!/usr/bin/env python3
"""QN085: independent fixed-certificate audit of QN081-QN084.

Reads sibling verify.py and verification.json; no imports or optimizer
reruns of the prior verifiers. Independent primitive-location
convolution, short record oracle, analytic Bernstein quadratic
inversion, decimal-grid directed powers/roots and resource comparisons.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from functools import lru_cache
from math import isqrt,comb,factorial
from hashlib import sha256
from pathlib import Path
import json

HASHES={
'QN081':'55a2b1616ca12e68d2c82b86497b4fb2763ccd0529ff00f306248b017f2030b9',
'QN082':'463e59caa83731c06ec2aa657f1bc06ac11bac955332f5b6cf6a822db979f556',
'QN083':'90a030836a3fcee9b3abeb3479fa5c2d6b376aeb7690960643a70886d9e8e005',
'QN084':'792920bb5320da0f76f9eecd4db7e549692e6a203afaefde678fe44614df05a6'}
Z=F(0); O=F(1); D=10**30
LIMS=(F(15,16),F(3,4),F(1,2))
RECORDS={'CLEAN_TWO':2,'UNKNOWN_THREE':3,'CLEAN_THREE_SPLIT':3,'UNKNOWN_FOUR_SPLIT':4}

def params(r):
    g,i,b=r
    assert all(0<=v<=m for v,m in zip(r,LIMS))
    c=1-F(4,3)*i; C=c*c*(1-F(16,15)*g); B=C*(1-2*b)
    return c,C,B

def decode_rates(s): return tuple(map(F,s))
def qmask(m): return (m^(m>>2)*3)&3
def maj(m): return int(m.bit_count()>=2)
def syn(m): return m^(7*maj(m))
def char(m,k): return (-1)**((m&k).bit_count()&1)

def convolve(a,b):
    d=defaultdict(F)
    for x,p in a.items():
        for y,q in b.items(): d[x^y]+=p*q
    return {x:p for x,p in d.items() if p}

def mapped(p,n,transform):
    law=defaultdict(F)
    for j in range(n): law[transform(j)]+=1-p if not j else p/(n-1)
    return dict(law)

@lru_cache(None)
def lane(r):
    g,i,b=r
    # Encoded effect x+2z+4read. Independent XOR projection of
    # each location instead of enumerating full trajectories.
    L=({0:O},mapped(i,4,lambda j:j|((j&1)<<2)),
       mapped(i,4,lambda j:(j&2)|((j&1)<<2)),
       mapped(g,16,lambda j:(j&1)|((j&4)>>1)|((j&2)<<1)),
       {0:1-b,4:b},mapped(i,4,lambda j:j))
    V={0:O}
    for x in L: V=convolve(V,x)
    assert sum(V.values())==1
    return V

def xy(l):
    d=defaultdict(F)
    for m,p in l.items(): d[m&1|(m&4)>>1]+=p
    return {k:v for k,v in d.items() if v}

@lru_cache(None)
def group(r):
    d=defaultdict(F); l=xy(lane(r))
    for (a,p),(b,q),(c,s) in product(l.items(),repeat=3):
        dx=(a&1)|((b&1)<<1)|((c&1)<<2)
        rr=((a>>1)&1)|(((b>>1)&1)<<1)|(((c>>1)&1)<<2)
        d[qmask(dx),qmask(rr)]+=p*q*s
    assert sum(d.values())==1
    return dict(d)

@lru_cache(None)
def idle(r,k):
    c,_,_=params(r); f=(1-c**k)/2
    d=defaultdict(F)
    for m in range(8): d[qmask(m)]+=f**m.bit_count()*(1-f)**(3-m.bit_count())
    return {k:v for k,v in d.items() if v}

def raw_hist(r,sch,initial):
    st={(x,()):v for x,v in initial.items() if v}
    for t in range(len(sch)+1):
        nxt=defaultdict(F)
        for (x,h),p in st.items():
            for (dx,rr),q in group(r).items():
                for u,w in idle(r,sch[t] if t<len(sch) else 0).items():
                    nxt[x^dx^u,h+(x^rr,)]+=p*q*w
        st=nxt
    v=defaultdict(F)
    for (x,h),p in st.items(): v[h]+=p
    assert sum(v.values())==1
    return dict(v)
CLEAN={0:O}
UNIFORM={j:F(1,4) for j in range(4)}
NONUNIFORM={0:F(7,10),1:F(1,10),2:F(3,20),3:F(1,20)}

def transformed(h,mode):
    # Convert a de-framed record stream to actual virtual-feedback
    # records by a causal triangular bijection.
    f=0; a=[]; pending=0
    for y in h:
        s=y^f; a.append(s)
        if mode=='NONE': act=0
        elif mode=='RUN1': act=s
        elif mode=='RUN2':
            act=s if s and s==pending else 0
            pending=0 if act else s
        elif mode=='HISTORY': act=s if (sum(a[:-1])+len(a))%3==0 else 0
        else: raise ValueError(mode)
        f^=act
    return tuple(a)

def moment_dict(law,k):
    n=len(next(iter(law)))
    return ([sum(p*char(h[j],k) for h,p in law.items()) for j in range(n)],
            {f'{i}{j}':sum(p*char(h[i]^h[j],k) for h,p in law.items())
                for i in range(n) for j in range(i+1,n)})

def tv(A,B): return sum(abs(A.get(k,Z)-B.get(k,Z)) for k in A.keys()|B.keys())/2
def one_fidelity(r,mode):
    # Independently aggregate primitive group errors before combining
    # logical X/Z and explicitly averaging odd phase discrepancy.
    g=defaultdict(F)
    for (u,p),(v,q),(w,s) in product(lane(r).items(),repeat=3):
        dx=(u&1)|((v&1)<<1)|((w&1)<<2)
        rr=((u>>2)&1)|(((v>>2)&1)<<1)|(((w>>2)&1)<<2)
        z=((u^v^w)>>1)&1
        correction=syn(rr) if mode=='RUN1' else 0
        g[maj(dx^correction),z,maj(rr)]+=p*q*s
    total=Z
    for (a,p),(b,q),(c,w) in product(g.items(),repeat=3):
        X=a[0]^b[0]^c[0]; z=int(a[1]+b[1]+c[1]>=2)
        m=a[2]^b[2]^c[2]
        if X==0: total+=p*q*w*(F(1,2) if m else 1-z)
    return total

def audit81(j):
    rates={k:decode_rates(v['rates_gate_idle_readout']) for k,v in j['cases'].items()}
    checks=0; fidelity=0
    for k,r in rates.items():
        c,C,B=params(r); a=j['cases'][k]
        assert (F(a['C']),F(a['B']))==(C,B)
        assert sum(p for v,p in lane(r).items() if v&2)==F(a['data_Z_increment_probability_exact'])
        dist=xy(lane(r))
        for x,y in product(range(2),repeat=2):
            assert dist.get(x+2*y,Z)==(1+(-1)**x*C+(-1)**y*B+(-1)**(x^y)*B)/4
        h=raw_hist(r,(0,0,0),CLEAN)
        for ch in (1,2,3):
            s,m=moment_dict(h,ch)
            assert [s[0],m['01'],m['02']]==list(map(F,a['exact_temporal_moments']))
            checks+=3
        if B:
            z=a['reconstructed']; assert F(z['readout_rate'])==r[2]
        else: assert a['reconstructed']['status']=='UNIDENTIFIABLE_SATURATED'
    a,b=rates['base'],rates['indistinguishable_partner']
    assert group(a)==group(b) and lane(a)!=lane(b)
    A=raw_hist(a,(0,0,0),CLEAN);B=raw_hist(b,(0,0,0),CLEAN)
    assert A==B
    # Equal kernels imply equal observable laws under every causal
    # virtual controller by induction. Check four explicit bijections.
    count=0
    for p in ('NONE','RUN1','RUN2','HISTORY'):
        A1={transformed(h,p):v for h,v in A.items()}
        B1={transformed(h,p):v for h,v in B.items()}
        assert len(A1)==len(A) and A1==B1
        count+=len(A1)
    assert count==j['equal_record_transcript_probability_checks']
    for p,row in j['same_records_different_one_injection_logical_fidelity'].items():
        f,g=one_fidelity(a,p),one_fidelity(b,p)
        assert f==F(row['base_exact']) and g==F(row['partner_exact']) and f-g==F(row['signed_difference_exact'])!=0
        fidelity+=2
    for r in j['exact_equal_record_rate_family']:
        assert group(decode_rates(r))==group(a)
    return {'independent_moment_checks':checks,'equal_record_probability_checks':count,'fidelity_exact_checks':fidelity}

def audit82(j):
    checks=0; rates={}
    for n,row in j['cases'].items():
        r=decode_rates(row['rates_gate_idle_readout_exact']);rates[n]=r
        c,C,B=params(r)
        assert [c,C,B]==[F(row[x]) for x in ('c_exact','C_exact','B_exact')]
        for key,sch,initial in [('clean_two_record_moments',(1,),CLEAN),('unknown_three_record_moments',(0,1),NONUNIFORM)]:
            s,m=moment_dict(raw_hist(r,sch,initial),1)
            assert s==list(map(F,row[key]['single_record_moments_exact']))
            assert m=={k:F(v) for k,v in row[key]['pair_moments_exact'].items()}
            checks+=len(s)+len(m)
        assert (row['reconstructed_rates_exact'] is None)==(B==0)
        if B: assert decode_rates(row['reconstructed_rates_exact'])==r
    a,b=rates['QN081_base'],rates['QN081_equal_record_partner']
    A=raw_hist(a,(1,),CLEAN); B=raw_hist(b,(1,),CLEAN)
    for p,row in j['single_probe_separates_QN081_models'].items():
        x={transformed(h,p):w for h,w in A.items()};y={transformed(h,p):w for h,w in B.items()}
        assert tv(x,y)==F(row['total_variation_exact'])>0
        checks+=1
    q=rates['unknown_two_record_partner']
    assert raw_hist(a,(1,),UNIFORM)==raw_hist(q,(1,),UNIFORM)
    assert raw_hist(a,(0,1),UNIFORM)!=raw_hist(q,(0,1),UNIFORM)
    for n in ('saturated_readout','saturated_gate','saturated_idle'):
        v=raw_hist(rates[n],(2,1),NONUNIFORM)
        assert len(v)==64 and all(p==F(1,64) for p in v.values())
    return {'independent_exact_record_moment_and_TV_checks':checks,'unknown_initial_and_saturation_controls':True}

# Independent high precision decimal grid. 10^30 rather than 2^56.
def sqrt_bound(x):
    assert x>=0
    a=isqrt((x.numerator*D*D)//x.denominator)
    l=F(a,D)
    return l,l if l*l==x else F(a+1,D)

def round_grid(x,up):
    a=x.numerator*D; b=x.denominator
    return (a+b-1)//b if up else a//b

def directed_pow(a,k,up):
    z=D
    for bit in bin(k)[2:]:
        zz=z*z
        z=(zz+D-1)//D if up else zz//D
        if bit=='1':
            zz=z*a
            z=(zz+D-1)//D if up else zz//D
    return z

def attenuation(c,k):
    if k<=64:
        a=c**(2*k);return a,a
    return F(directed_pow(round_grid(c*c,False),k,False),D),F(directed_pow(round_grid(c*c,True),k,True),D)

def nthroot(l,h,k):
    if k==1:return l,h
    # Independent search with decimal-grid directed evaluation.
    def search(x,upper):
        a,b=0,D
        while b-a>1:
            m=(a+b)//2
            v=F(directed_pow(m,k,not upper),D)
            if upper:
                if v>=x:b=m
                else:a=m
            else:
                if v<=x:a=m
                else:b=m
        return F(b if upper else a,D)
    return (O if l==1 else search(l,False),Z if h==0 else search(h,True))

def clamp(l,h):
    a,b=max(Z,l),min(O,h)
    if a>b: raise ValueError('empty physical interval')
    return a,b

def sqrt_pair(v):
    return sqrt_bound(v[0])[0],sqrt_bound(v[1])[1]

def ratio(x,y):
    if y[0]<=0: raise ValueError('zero contrast')
    return x[0]/y[1],x[1]/y[0]

def times(x,y): return x[0]*y[0],x[1]*y[1]
def square(x): return x[0]**2,x[1]**2
def const(v):return (v,v)
def event_means(r,p,k):
    c,C,B=params(r); d=attenuation(c,k)
    if p=='CLEAN_TWO': m=(const(B*B),times(const(B*B*C*C),d),times(const(B**4),d))
    elif p=='UNKNOWN_THREE': m=(const(B**4),times(const(B**4),d),times(const(B**4*C*C),d))
    elif p=='CLEAN_THREE_SPLIT':m=(const(B*B),const(B*B*C*C),times(const(B**4),d))
    elif p=='UNKNOWN_FOUR_SPLIT':m=(const(B**4),const(B**4*C*C),times(const(B**4),d))
    else:raise ValueError(p)
    return tuple((F(3,4)*(1-h),F(3,4)*(1-l)) for l,h in m)

def inverse(ev,p,k,old=False):
    try:
        x,y,z=[clamp(1-F(4,3)*h,1-F(4,3)*l) for l,h in ev]
        if min(x[0],y[0],z[0])<=0:return tuple((Z,m) for m in LIMS)
        if p=='CLEAN_TWO':
            d=clamp(*ratio(z,square(x))); C2=clamp(*ratio(times(y,x),z));b2=clamp(*ratio(z,y))
        elif p=='UNKNOWN_THREE':
            d=clamp(*ratio(y,x));C2=clamp(*ratio(z,y));b2=clamp(*ratio(times(sqrt_pair(x),y),z))
        elif p=='CLEAN_THREE_SPLIT':
            d=clamp(*ratio(z,square(x)));C2=clamp(*ratio(y,x));b2=clamp(*ratio(square(x),y))
        elif p=='UNKNOWN_FOUR_SPLIT':
            d=clamp(*ratio(z,x));C2=clamp(*ratio(y,x));b2=clamp(*ratio(times(sqrt_pair(x),x),y))
        else:raise ValueError(p)
        c2=clamp(*nthroot(*d,k))
        if old:
            # QN083 forms a^2 directly, avoiding intermediate clipping.
            if p=='CLEAN_TWO':
                a2=clamp(y[0]*x[0]**5/z[1]**3,y[1]*x[1]**5/z[0]**3)
            else:
                a2=clamp(z[0]*x[0]**2/y[1]**3,z[1]*x[1]**2/y[0]**3)
        else:a2=clamp(*ratio(C2,square(c2)))
        ans=[]
        for M,w in zip(LIMS,(a2,c2,b2)):
            l,h=clamp(*sqrt_pair(w))
            ans.append((M*(1-h),M*(1-l)))
        return tuple(ans)
    except ValueError:return tuple((Z,m) for m in LIMS)

def subset(a,b):return all(c<=l<=h<=d for (l,h),(c,d) in zip(a,b))
def box(s):return tuple(tuple(map(F,row)) for row in s)
def singleton(r):return tuple((p,p) for p in r)

def analytic_ci(h,n,L):
    # Lower distance d=h-p: n d^2+(4L/3)d-2Lh<=0.
    # Upper distance d=p-h: n d^2-(8L/3)d-2Lh<=0.
    a=2*L/(3*n); b=4*L/(3*n)
    dl=sqrt_bound(a*a+2*L*h/n)[1]-a
    du=sqrt_bound(b*b+2*L*h/n)[1]+b
    return max(Z,h-dl),min(O,h+du)

def independently_check_L(j):
    L=F(j['Bernstein_L']) if 'Bernstein_L' in j else None
    if L is None:
        # QN084 did not record L directly. The exact Taylor-sum bound
        # uniquely identifies its quarter-grid choice (strict growth).
        expected=F(j['union_failure_upper_exact'])
        L=F(1,4)
        while True:
            term=total=O
            for k in range(1,33):term*=L/k;total+=term
            if 6/total<=expected:break
            L+=F(1,4)
        assert 6/total==expected
    total=sum(L**k/F(factorial(k)) for k in range(33))
    assert 6/total==F(j['union_failure_upper_exact'])
    assert 6/total<=1-F(j.get('confidence_lower_per_calibration',j.get('confidence_lower_per_data_box')))
    return L

def planning_ev(p,n,L):
    # At every p within interval, use a common outward radius.
    t=L/(3*n)
    d=t+sqrt_bound(t*t+2*L*p[1]/n)[1]
    lo,hi=max(Z,p[0]-d),min(O,p[1]+d)
    return analytic_ci(lo,n,L)[0],analytic_ci(hi,n,L)[1]

def planning_rate(r,p,k,n,L,old=False):
    ev=tuple(planning_ev(m,n,L) for m in event_means(r,p,k))
    return inverse(ev,p,k,old)
def check_budget(r,p,k,n,L,saved,target,old=False):
    a=planning_rate(r,p,k,n,L,old)
    assert subset(singleton(r),a)
    assert subset(a,saved),(p,k,n,'independent planning box not enclosed')
    assert subset(saved,target),(p,k,n,'saved planning box outside target')

def chi(P,Q):
    if any(p and not Q.get(k,Z) for k,p in P.items()):return None
    return sum((P.get(k,Z)-q)**2/q for k,q in Q.items() if q)
def ceil(x):return -((-x.numerator)//x.denominator)
def disc(r,s,p,delta,row):
    sch=(1,) if p=='CLEAN_TWO' else (0,1); ini=CLEAN if p=='CLEAN_TWO' else UNIFORM
    P=raw_hist(r,sch,ini);Q=raw_hist(s,sch,ini)
    t=tv(P,Q);chis=[x for x in (chi(P,Q),chi(Q,P)) if x is not None and x>0]
    a=ceil((1-2*delta)/t);b=ceil((1-2*delta)**2/min(chis)) if chis else 0
    assert t==F(row['single_shot_TV_exact'])
    assert (a,b,max(a,b))==(row['necessary_shots_coupling'],row['necessary_shots_chi_square_hellinger'],row['necessary_shots_combined'])

def audit83(j,r81):
    L=independently_check_L(j);delta=1-F(j['confidence_lower_per_calibration'])
    observed=plans=disc_checks=grid=0;worst=Z
    for n in (3,11,23,73):
        for p in (Z,F(1,777),F(1,25),F(1,3),F(2,3),F(99,100),O):
            bad=Z
            for k in range(n+1):
                l,h=analytic_ci(F(k,n),n,L)
                if not l<=p<=h: bad+=comb(n,k)*p**k*(1-p)**(n-k)
                grid+=1
            assert bad<=delta/3;worst=max(worst,bad)
    for name,designs in j['finite_sample_cases'].items():
        for p,row in designs.items():
            r=decode_rates(row['true_rates_exact'])
            m=event_means(r,p,1)
            assert m==tuple((F(x),F(x)) for x in row['event_probability_exact'])
            for num,d in row['rounded_expected_counts_not_experimental_shots'].items():
                n=int(num)
                ev=tuple(analytic_ci(F(k,n),n,L) for k in d['counts'])
                saved_ev=box(d['event_probability_intervals_exact']);assert subset(ev,saved_ev)
                a=inverse(ev,p,1,True);s=box(d['rate_box_exact'])
                assert subset(singleton(r),s) and subset(a,s)
                observed+=1
            d=row['design_point_planning'];n=d['shots']
            check_budget(r,p,1,n,L,box(d['planning_rate_box_exact']),box(d['target_box_exact']),True)
            plans+=1
    a=decode_rates(r81['cases']['base']['rates_gate_idle_readout']);b=decode_rates(r81['cases']['indistinguishable_partner']['rates_gate_idle_readout'])
    for p,row in j['necessary_discrimination_bounds'].items():disc(a,b,p,delta,row);disc_checks+=1
    for entry in j['uniform_idle_precision_two_point_lower_bounds'].values():
        a=decode_rates(entry['design_rates']);b=decode_rates(entry['alternative_rates'])
        assert params(a)[1:]==params(b)[1:]
        assert abs(a[1]-b[1])>2*F(entry['idle_absolute_accuracy'])
        for p,row in entry['bounds'].items():disc(a,b,p,delta,row);disc_checks+=1
    return {'independent_binomial_grid_checks':grid,'grid_max_failure_probability_numeric':float(worst),
        'synthetic_count_confidence_boxes_checked':observed,'sufficient_planning_boxes_checked':plans,'discrimination_bounds_reconstructed':disc_checks}

def audit84(j,j83):
    L=independently_check_L(j)
    candidates=certified=decisions=overlaps=0
    for name,d in j['results'].items():
        r=decode_rates(d['rates_exact']);tol=decode_rates(d['tolerances_exact'])
        tar=tuple((max(Z,p-e),min(m,p+e)) for p,e,m in zip(r,tol,LIMS))
        rows=d['duration_candidates']
        assert len(rows)==4*len(j['duration_candidates'])
        assert {(v['protocol'],v['ticks']) for v in rows}==set(product(RECORDS,j['duration_candidates']))
        candidates+=len(rows)
        good=[]
        for v in rows:
            p,k=v['protocol'],v['ticks']
            if v['status']!='CERTIFIED_SUFFICIENT_BUDGET':
                assert v['status'] in ('FALLBACK_POPULATION_INTERVAL','FALLBACK_BUDGET')
                continue
            n=v['resources']['calibration_replicates'];s=box(v['planning_rate_box_exact'])
            assert n==1<<v['budget_power_of_two']
            assert box(v['target_box_exact'])==tar
            check_budget(r,p,k,n,L,s,tar)
            rr=v['resources']
            assert rr['readout_records']==RECORDS[p]*n and rr['extra_synchronous_idle_ticks']==k*n and rr['extra_pair_idle_locations']==3*k*n
            assert rr['requires_clean_initial_state']==p.startswith('CLEAN')
            certified+=1;good.append(v)
            if k==1 and p in ('CLEAN_TWO','UNKNOWN_THREE'):
                assert n==j83['finite_sample_cases'][name][p]['design_point_planning']['shots']
                overlaps+=1
        baseline=d['baseline_one_tick_unknown_three']
        assert baseline in good and baseline['protocol']=='UNKNOWN_THREE' and baseline['ticks']==1
        for label,allow_clean in [('resource_selections_allowing_clean_reset',True),('resource_selections_unknown_initial_only',False)]:
            eligible=[v for v in good if allow_clean or not v['resources']['requires_clean_initial_state']]
            for s in d[label]:
                w=F(s['idle_location_weight_in_readout_units'])
                def cost(v):return v['resources']['readout_records']+w*v['resources']['extra_pair_idle_locations']
                v=min(eligible,key=lambda x:(cost(x),x['resources']['calibration_replicates'],x['ticks'],x['protocol']))
                assert (s['protocol'],s['ticks'],s['resources'])==(v['protocol'],v['ticks'],v['resources'])
                assert F(s['weighted_cost_exact'])==cost(v) and F(s['baseline_weighted_cost_exact'])==cost(baseline)
                decisions+=1
    assert candidates==j['total_design_candidates']
    # corruption control: a fabricated all-zero box cannot enclose the
    # independent planning interval at the positive-rate design point.
    r=decode_rates(j['results']['moderate']['rates_exact'])
    a=planning_rate(r,'UNKNOWN_THREE',1,2**40,L)
    assert not subset(a,((Z,Z),)*3)
    return {'candidate_rows_checked':candidates,'independent_sufficient_budget_replays':certified,
        'cost_selection_checks':decisions,'QN083_one_tick_budget_overlaps':overlaps,
        'corrupt_planning_box_rejected':True}

def main():
    here=Path(__file__).resolve().parent.parent
    data={}
    for n,d in HASHES.items():
        folder=here/n
        assert sha256((folder/'verify.py').read_bytes()).hexdigest()==d,(n,'source hash mismatch')
        x=json.loads((folder/'verification.json').read_text())
        assert x['checkpoint']==n and x['status']=='PASS' and x['physical_validation_claim'] is False
        data[n]=x
    out={}
    for n,fn,args in [
      ('QN081',audit81,(data['QN081'],)),
      ('QN082',audit82,(data['QN082'],)),
      ('QN083',audit83,(data['QN083'],data['QN081'])),
      ('QN084',audit84,(data['QN084'],data['QN083']))]:
        out[n]=fn(*args);print(n,'INDEPENDENT AUDIT PASS',out[n],flush=True)
    report={'checkpoint':'QN085','status':'PASS','source_sha256':HASHES,
        'independent_audits':out,'previous_verifier_imports':False,
        'optimizer_rerun':False,'independent_analytic_confidence_inversion':True,
        'independent_decimal_grid':D,'all_certified_QN084_budgets_independently_checked':True,
        'fallback_rows_not_claimed_impossible':True,'globally_minimal_sample_count_claim':False,
        'hardware_measurements_used':False,'physical_validation_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: QN085 — Independent geometric calibration audit')

if __name__=='__main__':main()
