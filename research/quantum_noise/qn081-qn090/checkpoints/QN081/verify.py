#!/usr/bin/env python3
"""QN081: exact identifiability of relative computational readout.

Model: same independent homogeneous Pauli-location law as QN076-QN080;
three lanes, virtual frame actions, zero added physical idle ticks,
uniform conditional nonidentity labels. Clean reset for first record
moment. No hardware data, no finite-sample confidence claim. This
standalone verifier does not import earlier checkpoint code.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import json

ZERO = F(0)
ONE = F(1)
def require_rates(rates):
    g, i, r = rates
    assert 0 <= g <= F(15,16)
    assert 0 <= i <= F(3,4)
    assert 0 <= r <= F(1,2)

def categorical(p, n):
    return [1-p]+[p/(n-1)]*(n-1)

def primitive_lane(rates):
    """Literal propagation of data/resource Pauli bits through CNOT.
    Return exact law on (data X increment, data Z increment, readout X).
    """
    require_rates(rates)
    g,i,r = rates
    one = categorical(i,4)
    two = categorical(g,16)
    detector = [1-r,r]
    out = defaultdict(F)
    checks = 0
    for d,s,k,b,u in product(range(4),range(4),range(16),range(2),range(4)):
        xd,zd = d&1,d>>1
        xr,zr = s&1,s>>1
        xr ^= xd
        zd ^= zr
        xd ^= k&1
        xr ^= (k>>1)&1
        zd ^= (k>>2)&1
        # Resource Z after CNOT is not observed or retained.
        read = xr^b
        xd ^= u&1
        zd ^= u>>1
        out[xd,zd,read] += one[d]*one[s]*two[k]*detector[b]*one[u]
        checks += 1
    assert sum(out.values()) == ONE and all(v>=0 for v in out.values())
    return dict(out),checks

def walsh(law, mask):
    return sum(p*((-1)**sum(a*b for a,b in zip(v,mask))) for v,p in law.items())

def xy_law(law):
    out=defaultdict(F)
    for (x,z,r),p in law.items():
        out[x,r]+=p
    return dict(out)

def signature(rates):
    g,i,r=rates
    a=1-F(16,15)*g
    c=1-F(4,3)*i
    b=1-2*r
    C=c*c*a
    B=C*b
    return a,c,b,C,B

def formula_xy(C,B):
    # Walsh inversion gives entire joint binary (dx,rx) law,
    # not merely its two marginal error probabilities.
    return {(x,r):(1+(-1)**x*C+(-1)**r*B+(-1)**(x^r)*B)/4
            for x,r in product(range(2),repeat=2)}

def exact_sqrt(x):
    assert x>=0
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    assert a*a==x.numerator and b*b==x.denominator
    return F(a,b)

def quotient(mask):
    """F2^3 / span(111), parity coordinates (b0^b2,b1^b2)."""
    return ((mask&1)^((mask>>2)&1)) | ((((mask>>1)&1)^((mask>>2)&1))<<1)

def majority(mask):
    return int(mask.bit_count()>=2)

def residual(mask):
    return mask^(7*majority(mask))

def representative(v):
    return next(m for m in (0,1,2,4) if quotient(m)==v)

def quotient_geometry():
    checks=0
    for x,y in product(range(8),repeat=2):
        assert quotient(x^y)==quotient(x)^quotient(y)
        assert quotient(x)==quotient(x^7)
        assert representative(quotient(x))==residual(x)
        assert (quotient(x)==quotient(y))==(x^y in (0,7))
        checks+=4
    return checks

def projected_group(law):
    """Three independent marginal lane fault laws; exact quotient law."""
    xy=xy_law(law)
    out=defaultdict(F)
    for triple in product(xy.items(),repeat=3):
        dx=sum(v[0]<<j for j,(v,p) in enumerate(triple))
        rr=sum(v[1]<<j for j,(v,p) in enumerate(triple))
        mass=triple[0][1]*triple[1][1]*triple[2][1]
        out[quotient(dx),quotient(rr)]+=mass
    assert sum(out.values())==1
    return {k:v for k,v in out.items() if v}

def action(mode, history):
    """Return quotient of virtual X action from all available records."""
    s=history[-1]
    if mode=='NONE': return 0
    if mode=='RUN1': return s
    if mode=='RUN2':
        pending=0
        a=0
        for observed in history:
            a=observed if observed and observed==pending else 0
            pending=0 if a else observed
        return a
    if mode=='HISTORY':
        # Nonstationary deterministic policy, to exercise feedback
        # equivalence beyond a memoryless rule.
        return s if (sum(history[:-1])+len(history))%3==0 else 0
    raise ValueError(mode)

def transcript_law(group,depth,mode='NONE'):
    """Complete relative-record probability law, including feedback.
    State is (hidden X quotient, recorded history). Exact finite replay.
    """
    states={(0,()):ONE}
    for _ in range(depth):
        out=defaultdict(F)
        for (x,h),p in states.items():
            for (dx,rr),q in group.items():
                observed=x^rr
                hh=h+(observed,)
                updated=x^dx^action(mode,hh)
                out[updated,hh]+=p*q
        states=out
    transcripts=defaultdict(F)
    for (x,h),p in states.items():
        transcripts[h]+=p
    assert sum(transcripts.values())==1
    return dict(transcripts)

def deframe(history,mode):
    """Undo prior known virtual updates in the recorded quotient."""
    f=0
    out=[]
    for t,s in enumerate(history):
        out.append(s^f)
        f^=action(mode,history[:t+1])
    return tuple(out)

def character(v,k):
    return (-1)**((v&k).bit_count()&1)

def moments(transcripts,mode):
    """All 3 nontrivial quotient characters have weight two physically."""
    ans={}
    for k in (1,2,3):
        first=lag1=lag2=ZERO
        for h,p in transcripts.items():
            y=deframe(h,mode)
            first+=p*character(y[0],k)
            lag1+=p*character(y[0]^y[1],k)
            lag2+=p*character(y[0]^y[2],k)
        ans[k]=(first,lag1,lag2)
    return ans

def infer(m):
    first,lag1,lag2=m
    if first==0:
        assert lag1==lag2==0
        return {'status':'UNIDENTIFIABLE_SATURATED','B':'0'}
    B=exact_sqrt(first)
    assert lag1==B**4>0
    C=exact_sqrt(lag2/lag1)
    assert 0<B<=C<=1
    return {'status':'IDENTIFIED_COMBINATIONS','C':str(C),'B':str(B),
            'readout_rate':str((1-B/C)/2)}

def equivalence_partner(rates,new_i):
    """Exact second point on the constant-C, constant-readout curve."""
    _,_,_,C,_=signature(rates)
    c=1-F(4,3)*new_i
    a=C/(c*c)
    p=(F(15,16)*(1-a),new_i,rates[2])
    require_rates(p)
    assert signature(p)[3:]==signature(rates)[3:]
    return p

def full_group(law):
    out=defaultdict(F)
    for triple in product(law.items(),repeat=3):
        dx=sum(v[0]<<j for j,(v,p) in enumerate(triple))
        z=triple[0][0][1]^triple[1][0][1]^triple[2][0][1]
        rr=sum(v[2]<<j for j,(v,p) in enumerate(triple))
        out[dx,z,rr]+=triple[0][1]*triple[1][1]*triple[2][1]
    assert sum(out.values())==1
    return out

def one_step_fidelity(law,mode):
    """QN080 one-injection logical score, independently reconstructed.
    Local phase mismatch M(rr) for clean data; global mismatch is XOR.
    Logical X = parity of three X majorities; logical Z = majority of
    three group Z parities. Odd phase mismatch averages the +/- S phase
    with entanglement score 1/2 if LX=0. Even phase mismatch is identity.
    """
    local=defaultdict(F)
    for (dx,z,rr),p in full_group(law).items():
        a=0 if mode=='NONE' else residual(rr)
        local[majority(dx^a),z,majority(rr)]+=p
    v=ZERO
    for t in product(local.items(),repeat=3):
        lx=t[0][0][0]^t[1][0][0]^t[2][0][0]
        lz=int(sum(e[0][1] for e in t)>=2)
        mismatch=t[0][0][2]^t[1][0][2]^t[2][0][2]
        score=ZERO if lx else F(1,2) if mismatch else F(1-lz)
        v+=t[0][1]*t[1][1]*t[2][1]*score
    assert 0<=v<=1
    return v

def inspect(name,rates,depth=4):
    law,paths=primitive_lane(rates)
    a,c,b,C,B=signature(rates)
    # Direct independent products of nontrivial categorical characters.
    # For mask (u,v,w), propagated data input sees (u^w,v),
    # resource input sees (w,v), idle sees (u,v), CNOT sees (u,v,w)
    # and the readout sees w.
    checks=0
    for u,v,w in product(range(2),repeat=3):
        expected=(c if (u^w or v) else 1)*(c if (w or v) else 1)
        expected*=c if (u or v) else 1
        expected*=a if (u or v or w) else 1
        expected*=b if w else 1
        assert walsh(law,(u,v,w))==expected
        checks+=1
    assert walsh(law,(1,0,0))==C
    assert walsh(law,(0,0,1))==B
    assert walsh(law,(1,0,1))==B
    assert walsh(law,(0,1,0))==c*C
    assert xy_law(law)==formula_xy(C,B)
    gl=projected_group(law)
    histories={}
    recovered=None
    for policy in ('NONE','RUN1','RUN2','HISTORY'):
        hist=transcript_law(gl,depth,policy)
        histories[policy]=hist
        for m in moments(hist,policy).values():
            assert m==(B**2,B**4,B**4*C**2), (name,policy,m)
            ans=infer(m)
            if B:
                assert ans['C']==str(C) and ans['B']==str(B)
                assert ans['readout_rate']==str(rates[2])
            if recovered is not None: assert recovered==ans
            recovered=ans
    zerr=(1-c*C)/2
    summary={'rates_gate_idle_readout':[str(x) for x in rates],
             'C':str(C),'B':str(B),
             'data_Z_increment_probability_exact':str(zerr),
             'data_Z_increment_probability_numeric':float(zerr),
             'primitive_fault_paths':paths,'walsh_checks':checks,
             'exact_temporal_moments':[str(B**2),str(B**4),str(B**4*C**2)],
             'reconstructed':recovered,
             'transcript_depth':depth,
             'observable_histories_per_policy':{k:len(v) for k,v in histories.items()}}
    print(name, json.dumps(summary),flush=True)
    return summary,law,histories

def main():
    geom=quotient_geometry()
    base=(F(1,100),F(1,1000),F(1,200))
    partner=equivalence_partner(base,F(1,500))
    assert base!=partner and base[0]!=partner[0]
    # Same first-record marginal B, different C, different second lag:
    # take cleaner gate/idle and compensate with detector noise.
    _,_,_,C,B=signature(base)
    higherC=F(999,1000)
    distinct=(F(15,16)*(1-higherC),ZERO,(1-B/higherC)/2)
    require_rates(distinct)
    assert signature(distinct)[4]==B and signature(distinct)[3]!=C
    cases={'base':base,'indistinguishable_partner':partner,
           'equal_first_record_distinct_temporal':distinct,
           'noiseless':(ZERO,ZERO,ZERO),
           'saturated_a':(F(1,100),F(1,1000),F(1,2)),
           'saturated_b':(F(1,10),F(1,20),F(1,2))}
    summaries={}; laws={}; histories={}
    for name,rates in cases.items():
        summaries[name],laws[name],histories[name]=inspect(name,rates)
    assert xy_law(laws['base'])==xy_law(laws['indistinguishable_partner'])
    assert projected_group(laws['base'])==projected_group(laws['indistinguishable_partner'])
    assert laws['base']!=laws['indistinguishable_partner']
    count=0
    for k,h in histories['base'].items():
        assert h==histories['indistinguishable_partner'][k]
        count+=len(h)
    assert summaries['base']['data_Z_increment_probability_exact']!=summaries['indistinguishable_partner']['data_Z_increment_probability_exact']
    fidelities={}
    for policy in ('NONE','RUN1'):
        x=one_step_fidelity(laws['base'],policy)
        y=one_step_fidelity(laws['indistinguishable_partner'],policy)
        assert x!=y
        fidelities[policy]={'base_exact':str(x),'partner_exact':str(y),
            'base':float(x),'partner':float(y),
            'signed_difference_exact':str(x-y),'signed_difference':float(x-y)}
        print('equal_records_different_recovery',policy,fidelities[policy],flush=True)
    # Clean first-record distributions match while temporal data separate.
    for policy in histories['base']:
        def first_marginal(h):
            d=defaultdict(F)
            for r,p in h.items(): d[r[0]]+=p
            return dict(d)
        assert first_marginal(histories['base'][policy])==first_marginal(histories['equal_first_record_distinct_temporal'][policy])
        assert histories['base'][policy]!=histories['equal_first_record_distinct_temporal'][policy]
    # Perfectly random readout makes rx independent of dx and
    # the quotient uniformly distributed conditional on every past.
    for policy in histories['saturated_a']:
        h=histories['saturated_a'][policy]
        assert h==histories['saturated_b'][policy]
        assert len(h)==4**4 and all(x==F(1,4**4) for x in h.values())
    assert signature(cases['saturated_a'])[3]!=signature(cases['saturated_b'])[3]
    # Continuum of equivalent models parametrized by c, admissible
    # whenever sqrt(C)<=c<=1. Verify several exact points on the curve.
    family=[]
    for i in (ZERO,F(1,2000),F(1,1000),F(3,2000),F(1,500),F(1,400)):
        q=equivalence_partner(base,i)
        law,_=primitive_lane(q)
        assert xy_law(law)==xy_law(laws['base'])
        family.append([str(x) for x in q])
    report={'checkpoint':'QN081','status':'PASS',
            'exact_rational_arithmetic':True,'quotient_geometry_checks':geom,
            'cases':summaries,
            'equal_record_transcript_probability_checks':count,
            'all_horizon_equivalence_by_equal_transition_observation_kernel':True,
            'any_causal_virtual_controller_equivalence_including_randomized_by_conditioning':True,
            'identified_combinations_when_B_positive':'C=(1-4*pi/3)^2*(1-16*pg/15); B=C*(1-2*pr)',
            'individual_readout_rate_identified_when_B_positive':True,
            'gate_and_idle_rates_generally_not_separately_identifiable':True,
            'exact_equal_record_rate_family':family,
            'different_hidden_Z_probability_verified':True,
            'same_records_different_one_injection_logical_fidelity':fidelities,
            'single_time_insufficient_temporal_control_verified':True,
            'saturated_readout_unidentifiability_verified':True,
            'extra_quantum_measurements':0,'additional_idle_ticks':0,
            'homogeneous_independent_rates_and_uniform_fault_labels':True,
            'clean_initial_state_for_first_moment':True,
            'finite_sample_confidence_claim':False,'physical_validation_claim':False,
            'global_recovery_optimality_claim':False}
    Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print('summary: exact identical records, distinct hidden phase-error rates and logical fidelities.')
    print('PASS: QN081 — Exact noise identifiability from computational records')

if __name__=='__main__': main()
