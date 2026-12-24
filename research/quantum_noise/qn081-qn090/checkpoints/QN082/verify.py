#!/usr/bin/env python3
"""QN082: minimal extra idle exposure in the QN081 calibration family.

Exact population identifiability under homogeneous independent Pauli
faults, uniform nonidentity labels and known virtual X updates.
One synchronized extra idle tick (one additional idle location per
lane) in a calibration sequence. No extra measurement type, no physical
feedback gate and no finite-sample or experimental claim.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import json

Z=F(0); O=F(1)
POLICIES=('NONE','RUN1','RUN2','HISTORY')
def sign(bit): return -1 if bit else 1
def quotient(mask):
    return ((mask&1)^((mask>>2)&1)) | ((((mask>>1)&1)^((mask>>2)&1))<<1)

def character(v,k): return sign((v&k).bit_count()&1)

def rates_ok(r):
    g,i,m=r
    return 0<=g<=F(15,16) and 0<=i<=F(3,4) and 0<=m<=F(1,2)

def factors(r):
    assert rates_ok(r)
    g,i,m=r
    c=1-F(4,3)*i; a=1-F(16,15)*g; b=1-2*m
    C=c*c*a; B=C*b
    return c,a,b,C,B

def categorical(p,n): return [1-p]+[p/(n-1)]*(n-1)

def lane_oracle(r):
    """Independent literal replay of 2048 primitive Pauli paths.
    The calibration observation needs only data-X and resource-X.
    """
    assert rates_ok(r)
    g,i,m=r
    p=categorical(i,4); q=categorical(g,16); s=[1-m,m]
    law=defaultdict(F); checks=0
    for d,u,e,j,v in product(range(4),range(4),range(16),range(2),range(4)):
        # Input CNOT propagation: resource X ^= data X.
        # Data X otherwise remains unchanged through ideal CNOT.
        dx=(d&1)^(e&1)^(v&1)
        rx=(u&1)^(d&1)^((e>>1)&1)^j
        law[dx,rx]+=p[d]*p[u]*q[e]*s[j]*p[v]
        checks+=1
    assert sum(law.values())==1
    c,a,b,C,B=factors(r)
    for x,y in product(range(2),repeat=2):
        assert law[x,y]==(1+sign(x)*C+sign(y)*B+sign(x^y)*B)/4
    return {k:v for k,v in law.items() if v},checks

def group_oracle(r):
    lane,n=lane_oracle(r)
    out=defaultdict(F)
    for triple in product(lane.items(),repeat=3):
        x=sum(v[0]<<j for j,(v,p) in enumerate(triple))
        y=sum(v[1]<<j for j,(v,p) in enumerate(triple))
        out[quotient(x),quotient(y)]+=triple[0][1]*triple[1][1]*triple[2][1]
    assert sum(out.values())==1
    return {k:v for k,v in out.items() if v},n

def idle_oracle(i,ticks):
    """Extra tick: physical one-pair Pauli at every calibration lane.
    Z discarded only for this readout statistic, not claimed absent.
    """
    p=categorical(i,4)
    out={0:O}
    one=defaultdict(F)
    for t in product(range(4),repeat=3):
        x=sum((v&1)<<j for j,v in enumerate(t))
        one[quotient(x)]+=p[t[0]]*p[t[1]]*p[t[2]]
    assert sum(one.values())==1
    c=1-F(4,3)*i
    assert all(sum(w*character(v,k) for v,w in one.items())==c*c for k in (1,2,3))
    for _ in range(ticks):
        new=defaultdict(F)
        for x,a in out.items():
            for y,b in one.items(): new[x^y]+=a*b
        out={x:a for x,a in new.items() if a}
    assert sum(out.values())==1
    return out

def controller(mode,h):
    if mode=='NONE': return 0
    if mode=='RUN1': return h[-1]
    if mode=='RUN2':
        pending=act=0
        for s in h:
            act=s if s!=0 and s==pending else 0
            pending=0 if act else s
        return act
    if mode=='HISTORY': return h[-1] if (sum(h[:-1])+len(h))%3==0 else 0
    raise ValueError(mode)

def transcripts(r,initial,ticks,mode):
    """Exact independent primitive transition replay with adaptive updates.
    ticks[j] is number of EXTRA ticks after record j, before record j+1.
    initial is an arbitrary distribution on hidden X quotient, independent
    of future noise. Extra idle X is applied after known virtual update.
    """
    group,paths=group_oracle(r)
    assert sum(initial.values())==1 and all(p>=0 for p in initial.values())
    states={(x,()):p for x,p in initial.items() if p}
    for t in range(len(ticks)+1):
        idle=idle_oracle(r[1],ticks[t] if t<len(ticks) else 0)
        nxt=defaultdict(F)
        for (x,h),p in states.items():
            for (dx,rx),q in group.items():
                y=x^rx; hh=h+(y,)
                a=controller(mode,hh)
                for u,w in idle.items():
                    nxt[x^dx^a^u,hh]+=p*q*w
        states={k:v for k,v in nxt.items() if v}
    h=defaultdict(F)
    for (x,rec),p in states.items(): h[rec]+=p
    assert sum(h.values())==1
    return dict(h),paths

def deframe(h,mode):
    f=0; y=[]
    for j,v in enumerate(h):
        y.append(v^f)
        f^=controller(mode,h[:j+1])
    return y

def stats(h,mode):
    depth=len(next(iter(h)))
    ans={}
    for k in (1,2,3):
        s=[Z]*depth; m={(i,j):Z for i in range(depth) for j in range(i+1,depth)}
        for rec,p in h.items():
            y=deframe(rec,mode)
            for j in range(depth): s[j]+=p*character(y[j],k)
            for i,j in m: m[i,j]+=p*character(y[i]^y[j],k)
        ans[k]=(s,m)
    return ans

def sqrt_exact(x):
    if x<0: raise ValueError('negative exact square')
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    if a*a!=x.numerator or b*b!=x.denominator: raise ValueError('not an exact rational square')
    return F(a,b)

def reconstruct(B,C,c):
    if not 0<B<=C<=c*c<=1 or not c>0:
        raise ValueError('inconsistent observable moments for positive-sign model')
    pi=F(3,4)*(1-c)
    pg=F(15,16)*(1-C/(c*c))
    pr=(1-B/C)/2
    r=(pg,pi,pr)
    if not rates_ok(r): raise ValueError('rate outside modeled domain')
    assert factors(r)[3:]==(C,B)
    return r

def clean_two_inverse(s0,s1,m01):
    # s0=B^2, s1=B^2 C^2 c^2, m01=B^4 c^2.
    if s0==0 and s1==0 and m01==0: return None
    if min(s0,s1,m01)<=0 or max(s0,s1,m01)>1:
        raise ValueError('invalid positive-sign moments')
    B=sqrt_exact(s0)
    c=sqrt_exact(m01/(s0*s0))
    C=sqrt_exact(s1/(s0*c*c))
    return reconstruct(B,C,c)

def unknown_three_inverse(m01,m12,m02):
    # schedule extra ticks (0,1):
    # m01=B^4, m12=B^4 c^2, m02=B^4 C^2 c^2.
    if m01==m12==m02==0: return None
    if min(m01,m12,m02)<=0 or max(m01,m12,m02)>1:
        raise ValueError('invalid positive-sign moments')
    B=sqrt_exact(sqrt_exact(m01))
    c=sqrt_exact(m12/m01)
    C=sqrt_exact(m02/m12)
    return reconstruct(B,C,c)

def same_C_partner(r,new_i):
    c,a,b,C,B=factors(r); nc=1-F(4,3)*new_i
    p=(F(15,16)*(1-C/(nc*nc)),new_i,r[2])
    assert rates_ok(p) and factors(p)[3:]==(C,B)
    return p

def unknown_two_partner(r):
    """Even with one idle tick, a uniform unknown initial state has
    only m01=B^4 c^2 in its de-framed two-record law.
    Choose c'=c*t^2, B'=B/t, C'=C to preserve that moment.
    """
    c,a,b,C,B=factors(r); t=F(999,1000)
    nc=c*t*t; nB=B/t
    p=reconstruct(nB,C,nc)
    assert factors(p)[4]**4*factors(p)[0]**2==B**4*c*c
    assert p!=r
    return p

def exact_dict(s,m):
    return {'single_record_moments_exact':[str(x) for x in s],
            'pair_moments_exact':{f'{i}{j}':str(p) for (i,j),p in m.items()}}

def compare_h(a,b):
    assert set(a)==set(b)
    return sum(abs(a[k]-b[k]) for k in a)/2

def main():
    base=(F(1,100),F(1,1000),F(1,200))
    other=same_C_partner(base,F(1,500))
    two_partner=unknown_two_partner(base)
    cases={
        'QN081_base':base,'QN081_equal_record_partner':other,
        'unknown_two_record_partner':two_partner,
        'weak':(F(1,10000),F(1,1000000),F(1,10000)),
        'readout_dominated':(F(1,10000),F(1,1000000),F(1,100)),
        'zero_idle':(F(1,100),Z,F(1,100)),
        'zero_gate':(Z,F(1,100),F(1,50)),
        'zero_readout':(F(1,100),F(1,1000),Z),
        'noiseless':(Z,Z,Z),
        'saturated_readout':(F(1,100),F(1,1000),F(1,2)),
        'saturated_gate':(F(15,16),F(1,1000),F(1,20)),
        'saturated_idle':(F(1,100),F(3,4),F(1,20)),
    }
    clean={0:O}
    initials={'uniform':{i:F(1,4) for i in range(4)},
              'nonuniform':{0:F(7,10),1:F(1,10),2:F(3,20),3:F(1,20)},
              'unknown_fixed_nonzero':{2:O}}
    report={}; identities=0; inverse_checks=0; primitive_paths=0
    for name,r in cases.items():
        c,a,b,C,B=factors(r)
        primitive_paths+=2048
        rr={'rates_gate_idle_readout_exact':[str(x) for x in r],
            'c_exact':str(c),'C_exact':str(C),'B_exact':str(B),
            'clean_two_record_status':None,'unknown_three_record_status':None}
        for mode in POLICIES:
            h,_=transcripts(r,clean,(1,),mode)
            for k,(s,m) in stats(h,mode).items():
                assert (s[0],s[1],m[0,1])==(B*B,B*B*C*C*c*c,B**4*c*c)
                identities+=3
                inv=clean_two_inverse(s[0],s[1],m[0,1])
                assert inv==(r if B else None)
                inverse_checks+=1
                if mode=='NONE' and k==1: rr['clean_two_record_moments']=exact_dict(s,m)
            for initname,init in initials.items():
                h,_=transcripts(r,init,(0,1),mode)
                for k,(s,m) in stats(h,mode).items():
                    assert (m[0,1],m[1,2],m[0,2])==(B**4,B**4*c*c,B**4*C*C*c*c)
                    identities+=3
                    inv=unknown_three_inverse(m[0,1],m[1,2],m[0,2])
                    assert inv==(r if B else None)
                    inverse_checks+=1
                    if mode=='NONE' and initname=='nonuniform' and k==1: rr['unknown_three_record_moments']=exact_dict(s,m)
        status='IDENTIFIED_EXACTLY' if B else 'UNIDENTIFIABLE_ZERO_OBSERVABLE_CONTRAST'
        rr['clean_two_record_status']=rr['unknown_three_record_status']=status
        rr['reconstructed_rates_exact']=[str(x) for x in r] if B else None
        report[name]=rr
        print(name, status, 'rates',rr['rates_gate_idle_readout_exact'],flush=True)
    # Minimum extra-idle-count certificate in the selected control family:
    # zero extras retains equal observation kernel (QN081), one extra
    # globally separates all positive-contrast rates by explicit inverse.
    no_extra_checks=0; probe_dist={}
    for mode in POLICIES:
        group1,_=group_oracle(base);group2,_=group_oracle(other)
        assert group1==group2
        h0,_=transcripts(base,clean,(0,0,0),mode)
        h1,_=transcripts(other,clean,(0,0,0),mode)
        assert h0==h1
        no_extra_checks+=len(h0)
        x,_=transcripts(base,clean,(1,),mode)
        y,_=transcripts(other,clean,(1,),mode)
        tv=compare_h(x,y); assert tv>0
        probe_dist[mode]={'total_variation_exact':str(tv),'total_variation':float(tv)}
        # Unknown initial state: two records plus one idle can still be
        # insufficient; three with (0,1) separate the same exact witness.
        x,_=transcripts(base,initials['uniform'],(1,),mode)
        y,_=transcripts(two_partner,initials['uniform'],(1,),mode)
        assert x==y
        x,_=transcripts(base,initials['uniform'],(0,1),mode)
        y,_=transcripts(two_partner,initials['uniform'],(0,1),mode)
        assert x!=y
    # At B=0, rx is fair and independent of dx. Extra independent idle
    # ticks cannot change the complete uniform record law.
    for mode in POLICIES:
        for name in ('saturated_readout','saturated_gate','saturated_idle'):
            r=cases[name]
            for schedule in ((0,0),(0,1),(2,1)):
                h,_=transcripts(r,initials['nonuniform'],schedule,mode)
                assert len(h)==64 and all(p==F(1,64) for p in h.values())
    # Negative controls are exact inconsistent population moments, not
    # noisy finite-sample estimates (which need interval inference).
    rejects=0
    for fn,args in (
        (clean_two_inverse,(F(1,4),F(1,4),F(1,8))), # c^2=2
        (clean_two_inverse,(F(1,2),F(1,2),F(1,4))), # irrational B
        (unknown_three_inverse,(F(1,16),F(1,8),F(1,16))), # c^2=2
        (unknown_three_inverse,(Z,F(1,16),Z)), # inconsistent zero anchor
    ):
        try: fn(*args)
        except ValueError: rejects+=1
        else: raise AssertionError('invalid moment tuple accepted')
    data={'checkpoint':'QN082','status':'PASS','exact_arithmetic':True,
          'cases':report,'enumerated_primitive_paths_for_primary_models':primitive_paths,
          'exact_moment_identity_checks':identities,'exact_inverse_checks':inverse_checks,
          'zero_added_idle_nonidentifiability_witness':True,
          'zero_added_idle_identical_transcript_probability_checks':no_extra_checks,
          'minimum_extra_synchronous_ticks_for_uniform_identifiability_in_positive_contrast_idle_only_family':1,
          'pointwise_minimum_not_claimed':True,
          'additional_idle_locations_per_three_lane_group':3,
          'clean_initial_calibration':{'records':2,'extra_idle_schedule':[1]},
          'unknown_initial_calibration':{'records':3,'extra_idle_schedule':[0,1]},
          'unknown_uniform_initial_two_record_nonidentifiability_witness':
             {'model_A':[str(x) for x in base],'model_B':[str(x) for x in two_partner]},
          'single_probe_separates_QN081_models':probe_dist,
          'zero_contrast_idle_only_impossibility':True,
          'inconsistent_exact_moment_controls_rejected':rejects,
          'new_measurement_types':0,'extra_physical_feedback_gates':0,
          'requires_existing_calibration_readout_records':True,
          'homogeneous_independent_noise_and_calibrated_idle_duration':True,
          'finite_sample_confidence_claim':False,
          'global_minimum_over_all_possible_calibration_experiments_claim':False,
          'physical_validation_claim':False}
    Path('verification.json').write_text(json.dumps(data,indent=2)+'\n')
    print('exact_inverse_checks',inverse_checks,'exact_moment_checks',identities,flush=True)
    print('probe_separation',json.dumps(probe_dist),flush=True)
    print('PASS: QN082 — Minimum additional geometric calibration')

if __name__=='__main__':main()
