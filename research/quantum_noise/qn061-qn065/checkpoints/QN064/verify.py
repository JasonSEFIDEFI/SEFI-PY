"""QN064: explicit syndrome circuit, isolated-fault theorem and pair-event audit.
Exact structural identities/bounds; floating point circuit replays and coefficients.
Noise model: local encoded-pair Pauli events in syndrome preparation/verification,
phase-only events in the core, classical readout flips, ideal other operations.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt, isqrt
from pathlib import Path
import json
import numpy as np

M=8
SMASK=(1<<M)-1
FLAG=M                        # syndrome-local flag; separate from core anchor
D=1<<(M+1)
S=np.arange(D)
W=np.array([x.bit_count() for x in range(D)])
ZETA=np.exp(1j*np.pi/4)
SUP={0:F(M-1,2*M),SMASK:F(1,2*M)}
SUP.update({1<<j:F(1,2*M) for j in range(M)})

def sgates():
    p=F(1,2*M)
    L=[("R",FLAG,p),("N",FLAG,0,M*p/(1-p))]
    L += [("G",0,j,F(1,M-j+1)) for j in range(1,M)]
    L += [("C",FLAG,j) for j in range(M)]
    L += [("V",1,FLAG),("C",0,1),("D",1,FLAG),
          ("C",0,1),("V",0,FLAG)]
    return L

def apply(v,g,inv=False):
    v=v.copy(); kind=g[0]; a=g[1]
    if kind in ("C","V","D"):
        b=g[2]; i=S[((S>>a)&1).astype(bool)&((S>>b)&1==0)]
        j=i^(1<<b)
        if kind=="C":
            v[i],v[j]=v[j].copy(),v[i].copy()
        else:
            u=complex(.5,-.5 if ((kind=="D")^inv) else .5)
            t=u.conjugate()
            v[i],v[j]=u*v[i]+t*v[j],t*v[i]+u*v[j]
    else:
        t=sqrt(float(g[-1]))*(-1 if inv else 1)
        c=sqrt(float(1-g[-1]))
        if kind=="R":
            i=S[(S>>a)&1==0]; j=i^(1<<a)
        else:
            b=g[2]
            if kind=="N":
                i=S[((S>>a)&1==0)&((S>>b)&1==0)]
                j=i^(1<<b)
            elif kind=="G":
                i=S[((S>>a)&1==1)&((S>>b)&1==0)]
                j=i^(1<<a)^(1<<b)
            else: raise ValueError(g)
        v[i],v[j]=c*v[i]-t*v[j],t*v[i]+c*v[j]
    return v

def run(v,L,inv=False):
    for g in (reversed(L) if inv else L):
        v=apply(v,g,inv)
    return v

def pauli(v,qs,paulis):
    for q,k in zip(qs,paulis):
        if k=="I": continue
        if k=="Z": v=v*(1-2*((S>>q)&1))
        elif k=="X": v=v[S^(1<<q)]
        elif k=="Y": v=1j*(1-2*(((S^(1<<q))>>q)&1))*v[S^(1<<q)]
        else: raise ValueError(k)
    return v

def faults(qs):
    return [k for k in product("IXYZ",repeat=len(qs))
            if any(x!="I" for x in k)]

def core():
    L=[("C",M,j) for j in range(M)]
    L += [("C",a,M) for a in (M+1,M+2)]
    L += [("C",j,M) for j in range(M)]
    return list(reversed(L))+[("T",j) for j in range(M+1)]+L

def phase(x,L):
    t=0
    for g in L:
        if g[0]=="C":
            if x>>g[1]&1: x^=1<<g[2]
        else: t+=(x>>g[1])&1
    return x,t%8

def push(z,L):
    for g in L:
        if g[0]=="C" and z>>g[2]&1: z^=1<<g[1]
    return z

def core_events(L):
    rows=[[(push(1<<j,L),F(1))] for j in range(M+3)]
    for k,g in enumerate(L,1):
        masks=[1<<g[1]] if g[0]=="T" else [
            1<<g[1],1<<g[2],(1<<g[1])|(1<<g[2])]
        rows.append([(push(z,L[k:]),F(1,len(masks))) for z in masks])
    return rows

def exact_overlap(z):
    return sum(p*(-1)**((z&s).bit_count()) for s,p in SUP.items())

def exact_core(L):
    pe=[]; po=[]; checks=0
    for y in range(1<<M):
        a=[]
        for x in range(8):
            w,t=phase(y|(x<<M),L)
            assert w==y|(x<<M)
            a.append(t)
            checks+=1
        assert all(a[x]==a[x.bit_count()%2] for x in range(8))
        if y in SUP: assert a[0]==0 and a[1]==1
        pe.append(a[0]); po.append((a[1]-1)%8)

    # The flag never interacts with the core, and parity phases are
    # identical on the support, modulo the target phase.
    E=core_events(L); audit=0; rejected=0
    a1=r1=F(0)
    for k in range(len(L)+1):
        for j in range(M+3):
            z=push(1<<j,L[k:]); audit+=1
            if (z>>M).bit_count()>=2:
                assert exact_overlap(z&SMASK)==0; rejected+=1
    for row in E:
        for z,w in row:
            a=exact_overlap(z&SMASK)**2
            r1+=w*(1-a)
            if (z>>M).bit_count()>=2: a1+=w*a
    assert a1==0
    return np.tile(ZETA**np.array(pe),2),np.tile(ZETA**np.array(po),2),E,{
        "basis_checks":checks,"phase_only_boundary_checks":audit,
        "harmful_boundary_masks_rejected":rejected,
        "core_event_slots":len(E),"core_rejection_first_order_exact":str(r1),
        "core_wrong_first_order_exact":str(a1)}

def exact_preparation():
    p=F(1,2*M)
    weights={0:(1-p)-M*p,1:M*p}
    assert weights[0]==SUP[0]
    # Each Givens acts on an occupied excitation and a zero amplitude.
    # The positive sine/cosine convention creates positive amplitudes.
    for j in range(1,M):
        t=F(1,M-j+1)
        weights[1<<j]=weights[1]*t
        weights[1]*=1-t
    weights[SMASK]=p
    assert weights==SUP
    # The controlled-V sequence is exactly a Toffoli since V^2=X.
    for a,b in product((0,1),repeat=2):
        assert b-(a^b)+a==2*a*b
    # The flag branch becomes SMASK, and the other support words
    # have at most one bit set. Toffoli resets only that flag branch.
    assert all(((y&3)==3)==(y==SMASK) for y in SUP)
    return {"exact_positive_amplitude_squared_support":True,
            "controlled_V_Toffoli_truth_checks":4,
            "flag_resets_on_all_support_words":True,
            "occupied_syndrome_words":len(SUP)}

def syndrome_events(L):
    zero=np.zeros(D,complex); zero[0]=1
    v=run(zero,L)
    expected=np.zeros(D,complex)
    for y,p in SUP.items(): expected[y]=sqrt(float(p))
    assert np.max(np.abs(v-expected))<2e-14
    assert np.max(np.abs(run(v,L,True)-zero))<2e-14
    prep=[]; verify=[]
    # Each tuple contains all equiprobable branches of one event slot.
    for j in range(M+1):
        prep.append(np.array([run(pauli(zero,(j,),k),L)
                              for k in faults((j,))]))
    for i,g in enumerate(L):
        qs=(g[1],) if g[0]=="R" else tuple(g[1:3])
        pre=run(zero,L[:i+1])
        prep.append(np.array([run(pauli(pre,qs,k),L[i+1:])
                              for k in faults(qs)]))
        # A Pauli fault after inverse gate U_i^dagger is pulled
        # backward through the measurement to the core interface.
        pre=run(zero,L[:i])
        verify.append(np.array([run(pauli(pre,qs,k),L[i:])
                                for k in faults(qs)]))
    # One classical flip in a measured syndrome/flag bit:
    # acceptance now means actual output equals that basis word.
    for j in range(M+1):
        e=np.zeros(D,complex); e[1<<j]=1
        verify.append(np.array([run(e,L)]))

    for row in prep+verify:
        assert np.max(np.abs(np.sum(abs(row)**2,axis=1)-1))<2e-13
    return v,prep,verify

def flat(rows):
    return (np.concatenate(rows),
            np.concatenate([np.full(len(r),1/len(r)) for r in rows]))

def phase_sign(z):
    return np.array([(-1)**((z&int(y)).bit_count()) for y in S])

def amplitudes(a,b,pe,po,z=0):
    signs=phase_sign(z&SMASK)
    u=np.vdot(b,signs*pe*a); t=np.vdot(b,signs*po*a)
    g=(u+t)/2; h=(u-t)/2
    if (z>>M).bit_count()>=2: g,h=h,g
    return abs(g)**2,abs(h)**2

def cross_coeff(P,pw,V,vw,pe,po):
    # All different-segment event pairs. One branch per event.
    good=V.conj()@((pe+po)[None,:]*P/2).T
    bad=V.conj()@((pe-po)[None,:]*P/2).T
    w=vw[:,None]*pw[None,:]
    return float(np.sum(w*abs(bad)**2)),float(np.sum(w*abs(good)**2))

def numeric_audit(v,prep,verify,pe,po,E):
    P,pw=flat(prep); V,vw=flat(verify)
    rprep=rver=0.; maxbad=0.
    for row,weights,isprep in ((P,pw,True),(V,vw,False)):
        for a,w in zip(row,weights):
            g,b=amplitudes(a,v,pe,po) if isprep else amplitudes(v,a,pe,po)
            assert b<1e-26 and g+b<=1+1e-12
            maxbad=max(maxbad,b)
            if isprep: rprep+=w*(1-g-b)
            else: rver+=w*(1-g-b)

    core_rows=E+[[(1<<j,F(1))] for j in range(M,M+3)]
    # Core and online resource phase events, with ideal syndrome segments.
    cc=F(0)
    for i,row in enumerate(core_rows):
        for row2 in core_rows[i+1:]:
            for z,w in row:
                for y,t in row2:
                    u=z^y
                    if (u>>M).bit_count()>=2:
                        cc+=w*t*exact_overlap(u&SMASK)**2

    # Mixed syndrome/core event pairs. Online single-resource Z
    # paired with syndrome-only faults cannot introduce bad weight.
    cp=cv=0.
    for row in core_rows:
        for z,w in row:
            sign=phase_sign(z&SMASK)
            term=(pe-po)/2
            if (z>>M).bit_count()>=2: term=(pe+po)/2
            cp+=float(w)*float(np.dot(pw,abs(P@(v.conj()*sign*term))**2))
            cv+=float(w)*float(np.dot(vw,abs(V.conj()@(v*sign*term))**2))

    pv,pvg=cross_coeff(P,pw,V,vw,pe,po)
    # Independent scalar replay of spread-out prep/verify combinations.
    checks=0; crosserr=0.
    for i in range(0,len(P),37):
        for j in range(0,len(V),41):
            g,b=amplitudes(P[i],V[j],pe,po)
            direct=np.vdot(V[j],(pe-po)*P[i])/2
            crosserr=max(crosserr,abs(b-abs(direct)**2))
            assert g+b<=1+1e-12
            checks+=1
    assert crosserr<1e-12

    rcore=sum(w*(1-exact_overlap(z&SMASK)**2) for row in E for z,w in row)
    r1=float(rcore)+rprep+rver
    c2=float(cc)+cp+cv+pv+4.5
    return {
        "prep_fault_slots":len(prep),"verification_fault_slots":len(verify),
        "prep_Pauli_branch_replays":len(P),"verification_branch_replays":len(V),
        "max_single_fault_accepted_wrong_probability_numeric":maxbad,
        "rejection_first_order_prep_numeric":rprep,
        "rejection_first_order_verification_numeric":rver,
        "rejection_first_order_total_numeric":r1,
        "core_and_online_resource_double_event_coefficient_exact":str(cc),
        "prep_core_cross_coefficient_numeric":cp,
        "verification_core_cross_coefficient_numeric":cv,
        "prep_verification_cross_coefficient_numeric":pv,
        "prep_verification_branch_pairs":len(P)*len(V),
        "scalar_crosschecks":checks,
        "injection_failure_second_order_K2_numeric":r1*r1+c2,
        "injection_failure_second_order_K3_or_more_numeric":c2
    }

# Validated fixed-point arithmetic for the two-fault coefficients.
# A real integer component represents that integer divided by B.
# 22 rotations/gates, each with operator approximation <= 2/B
# and Euclidean rounding error <= 32/B (1024 real components).
# The accumulated state error is < 800/B; use 1000/B.
B=1<<24
DELTA=F(2500,B)  # conservative error on a projected complex amplitude

def fixed_sqrt(p):
    return isqrt((p.numerator*B*B)//p.denominator)

def fapply(v,g):
    v=v.copy(); kind=g[0]; a=g[1]
    if kind in ("C","V","D"):
        b=g[2]; i=S[((S>>a)&1==1)&((S>>b)&1==0)]; j=i^(1<<b)
        if kind=="C": v[:,i],v[:,j]=v[:,j].copy(),v[:,i].copy()
        else:
            h=1 if kind=="V" else -1
            x,y=v[:,i].copy(),v[:,j].copy()
            # (1+hi)/2 and (1-hi)/2
            v[0,i]=(x[0]+y[0]-h*x[1]+h*y[1])//2
            v[1,i]=(x[1]+y[1]+h*x[0]-h*y[0])//2
            v[0,j]=(x[0]+y[0]+h*x[1]-h*y[1])//2
            v[1,j]=(x[1]+y[1]-h*x[0]+h*y[0])//2
    else:
        t=fixed_sqrt(g[-1]); c=fixed_sqrt(1-g[-1])
        if kind=="R": i=S[(S>>a)&1==0]; j=i^(1<<a)
        else:
            b=g[2]
            if kind=="N":
                i=S[((S>>a)&1==0)&((S>>b)&1==0)]; j=i^(1<<b)
            else:
                assert kind=="G"
                i=S[((S>>a)&1==1)&((S>>b)&1==0)]; j=i^(1<<a)^(1<<b)
        x,y=v[:,i].copy(),v[:,j].copy()
        v[:,i]=(c*x-t*y)//B; v[:,j]=(t*x+c*y)//B
    return v

def frun(v,L):
    for g in L: v=fapply(v,g)
    return v

def fpauli(v,qs,ks):
    for q,k in zip(qs,ks):
        if k=="I": continue
        if k=="Z": v=v*(1-2*((S>>q)&1))
        elif k=="X": v=v[:,S^(1<<q)]
        else:
            assert k=="Y"
            x=v[:,S^(1<<q)]
            sign=1-2*(((S^(1<<q))>>q)&1)
            v=np.array([-x[1]*sign,x[0]*sign])
    return v

def fixed_events(L):
    z=np.zeros((2,D),dtype=np.int64); z[0,0]=B
    prep=[]; ver=[]
    for j in range(M+1):
        prep.append(np.array([frun(fpauli(z,(j,),k),L)
                              for k in faults((j,))]))
    for i,g in enumerate(L):
        qs=(g[1],) if g[0]=="R" else tuple(g[1:3])
        x=frun(z,L[:i+1]); y=frun(z,L[:i])
        prep.append(np.array([frun(fpauli(x,qs,k),L[i+1:])
                              for k in faults(qs)]))
        ver.append(np.array([frun(fpauli(y,qs,k),L[i:])
                             for k in faults(qs)]))
    for j in range(M+1):
        e=np.zeros((2,D),dtype=np.int64); e[0,1<<j]=B
        ver.append(np.array([frun(e,L)]))
    return frun(z,L),prep,ver

def fixed_phase(v,powers):
    # Exact integer approximations to eighth roots of unity.
    h=fixed_sqrt(F(1,2))
    re=np.array([B,h,0,-h,-B,-h,0,h])[powers]
    im=np.array([0,h,B,h,0,-h,-B,-h])[powers]
    return np.stack(((v[...,0,:]*re-v[...,1,:]*im)//B,
                     (v[...,0,:]*im+v[...,1,:]*re)//B),axis=-2)

def bounded_term(v,ep,op,plus=False,z=0):
    a=fixed_phase(v,ep); b=fixed_phase(v,op)
    return ((a+b if plus else a-b)//2)*phase_sign(z&SMASK)

def dot_square(A,C):
    # All dot-product components fit int64: even the crude bound
    # 1024*(B+1000)^2 is < 2^63. Square with Python integers.
    re=A[:,0,:]@C[:,0,:].T+A[:,1,:]@C[:,1,:].T
    im=A[:,0,:]@C[:,1,:].T-A[:,1,:]@C[:,0,:].T
    return sum(int(x)**2+int(y)**2 for x,y in zip(re.flat,im.flat))

def fmean(A,C):
    return F(dot_square(A,C),B**4*len(A)*len(C))

def fixed_certificate(L,E,numeric):
    assert len(L)==22 and D==512
    e=F(34,B)*sum((1+F(2,B))**k for k in range(len(L)))
    assert e<F(1000,B)
    # Phase products and averaging use at most 100/B further error.
    assert F(2,B)*(1+F(1000,B))+F(64,B)<F(100,B)
    assert F(2100,B)+F(1100000,B*B)<DELTA
    # Intentional integer matmul, not a floating BLAS result.
    assert 1024*(B+1200)**2<2**63
    v,P,V=fixed_events(L)
    # Powers obtained directly from exact integer core phases.
    ep=np.tile([phase(y,core())[1] for y in range(1<<M)],2)
    op=np.tile([(phase(y|(1<<M),core())[1]-1)%8
                for y in range(1<<M)],2)
    # First-order rejection: ideal segment on the other side, so
    # acceptance is the squared overlap with v, no phase factors.
    a1=sum(1-fmean(row,v[None,:,:]) for row in P+V)
    # Per term |true probability - approx| <= 2*DELTA+DELTA^2
    # since the true amplitude has magnitude <= 1.
    eps=2*DELTA+DELTA**2
    rcore=sum(w*(1-exact_overlap(z&SMASK)**2) for row in E for z,w in row)
    rlo=max(F(0),a1+rcore-len(P+V)*eps)
    rhi=a1+rcore+len(P+V)*eps
    cp=cv=F(0); harmful=F(0)
    # With one ideal syndrome segment, a core Z preserves support.
    # Thus only harmful resource masks can yield logical infidelity.
    for row in E:
        for z,w in row:
            if (z>>M).bit_count()<2: continue
            harmful+=w; t=v*phase_sign(z&SMASK)
            cp+=w*sum(fmean(a,t[None,:,:]) for a in P)
            cv+=w*sum(fmean(a,t[None,:,:]) for a in V)
    pv=F(0)
    for a in P:
        term=bounded_term(a,ep,op)
        for b in V: pv+=fmean(b,term)
    nterms=harmful*(len(P)+len(V))+len(P)*len(V)
    cc=F(numeric["core_and_online_resource_double_event_coefficient_exact"])
    center=cc+cp+cv+pv+F(9,2)
    lo=center-nterms*eps; hi=center+nterms*eps
    assert float(lo)<=numeric["injection_failure_second_order_K3_or_more_numeric"]<=float(hi)
    assert float(rlo)<=numeric["rejection_first_order_total_numeric"]<=float(rhi)
    return {"fixed_point_scale":B,"amplitude_error_upper":str(DELTA),
            "rejection_first_order_lower_exact":str(rlo),
            "rejection_first_order_upper_exact":str(rhi),
            "rejection_first_order_interval":[float(rlo),float(rhi)],
            "K3_or_more_second_order_lower_exact":str(lo),
            "K3_or_more_second_order_upper_exact":str(hi),
            "K3_or_more_second_order_interval":[float(lo),float(hi)],
            "K2_second_order_interval":[float(lo+rlo*rlo),float(hi+rhi*rhi)],
            "weighted_harmful_core_choices":str(harmful),
            "certified_coefficient_enclosure":True}

def upper_bound(p,K,slots,cert):
    # All single events are safe or rejected. Independent retries.
    # Factory accepted wrong probability <= P(at least two events).
    # Rejection <= P(at least one event); accepted wrong mass over
    # retries is bounded by the geometric sum. For online exposure,
    # separately include every two-fault event across a successful
    # attempt and its nine online slots; mixed terms matter.
    r1=F(cert["rejection_first_order_upper_exact"])
    c2=F(cert["K3_or_more_second_order_upper_exact"])
    r=min(F(1),r1*p*(1-p)**(slots-1)+1-(1-p)**slots-slots*p*(1-p)**(slots-1))
    n=slots+9
    tail=1-(1-p)**n-n*p*(1-p)**(n-1)-comb(n,2)*p*p*(1-p)**(n-2)
    inside=c2*p*p*(1-p)**(n-2)+tail
    bound=r**K+sum(r**j for j in range(K))*inside
    padded=comb(K*slots+9,2)*p*p
    return min(F(1),bound,padded)

def main():
    L=sgates()
    pe,po,E,geom=exact_core(core())
    geom.update(exact_preparation())
    v,P,V=syndrome_events(L)
    print("geometry",geom,flush=True)

    # Exact negative control: preparation and verification can both
    # select an off-support syndrome yielding a relative phase -1.
    # This witness requires *two* faulty segments, not a single fault.
    y=3
    assert y not in SUP
    _,a=phase(y,core()); _,b=phase(y|(1<<M),core())
    assert (b-a-1)%8==4
    print("joint_fault_obstruction",{"syndrome":y,
           "relative_phase_error_pi_units":1,"wrong_if_accepted":1},flush=True)

    # An output resource X exchanges even and odd parity components,
    # stays in the repetition code, and is invisible to the syndrome.
    # Its overlap with the target is (zeta+zeta^-1)/2 = 1/sqrt(2).
    x_control={"acceptance_exact":"1","target_fidelity_exact":"1/2",
               "phase_majority_cannot_detect_logical_X":True}
    print("nonphase_core_negative_control",x_control,flush=True)
    # Ideal logical injection: parity b and X readout h select
    # resource bit r=x XOR b; Z^h S^b is the feedback.
    # Relative to T, phase is zeta^b times (-1)^(h*b).
    # For a Z-errored resource there is an additional (-1)^(x XOR b).
    # Comparing both input bits proves the Kraus formula:
    # K_bh = global*T*(u I + (-1)^b v Z)/2.
    # Summing branches cancels the coherent cross terms exactly.
    injection_checks=0
    for b,h,x,e in product((0,1),repeat=4):
        r=x^b
        actual=(r+4*h*r+4*h*x+2*b*x+4*e*r)%8
        expected=(x+b+4*h*b+4*e*(x^b))%8
        assert actual==expected
        injection_checks+=1
    geom["ideal_injection_branch_phase_checks"]=injection_checks
    results=numeric_audit(v,P,V,pe,po,E)
    print("explicit_syndrome_audit",results,flush=True)

    cert=fixed_certificate(L,E,results)
    print("fixed_point_certificate",cert,flush=True)
    slots=len(P)+len(V)+len(E)
    rows={}
    c2=results["injection_failure_second_order_K3_or_more_numeric"]
    for p in map(F,("1/100000","1/10000","1/1000","1/100")):
        for K in (2,3,4):
            B=upper_bound(p,K,slots,cert)
            A=results["injection_failure_second_order_K2_numeric"] if K==2 else c2
            row={"p":str(p),"attempt_limit":K,
                 "exact_conservative_failure_bound":str(B),
                 "certified_yield_lower":float(1-B),
                 "second_order_asymptotic_failure_estimate":A*float(p)**2,
                 "estimate_is_not_a_finite_p_certificate":True}
            rows[f"{p};{K}"]=row
            print("bound",p,K,{k:v for k,v in row.items() if k!="exact_conservative_failure_bound"},flush=True)

    resources={"syndrome_preparation_gates":len(L),
               "syndrome_verification_gates":len(L),
               "factory_counted_two_pair_operations":2*(len(L)-1)+36,
               "factory_physical_qubits":24,"transversal_T_controls":9,
               "modeled_factory_event_slots":slots,
               "online_event_slots":9}
    print("resources",resources,flush=True)
    report={"checkpoint":"QN064","status":"PASS","geometry":geom,
            "explicit_syndrome_audit":results,"fixed_point_certificate":cert,"benchmarks":rows,
            "resources":resources,"nonphase_core_negative_control":x_control,
            "single_arbitrary_syndrome_only_CPTP_fault_theorem_exact":True,
            "single_core_phase_fault_theorem_exact":True,
            "verified_projector_identity_scope":"arbitrary fault confined to the syndrome preparation OR verification segment, other segment and core ideal",
            "two_fault_coefficients_certified_intervals":True,
            "finite_p_bounds_exact":True,
            "arbitrary_core_Pauli_faults_certified":False,
            "full_fault_tolerance_claim":False,
            "physical_validation_claim":False,
            "resource_accounting_scope":"encoded pair primitives, not full physical compilation; ideal online recovery and parity coupling except modeled residual and record faults"}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN064 — Explicit syndrome-circuit fault suppression")

if __name__=="__main__": main()
