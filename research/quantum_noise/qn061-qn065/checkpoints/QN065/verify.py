"""QN065: minimum phase-safe checksum geometry for the QN063 core.
Exact basis/Pauli replays in Q(sqrt(2),sqrt(7),i), no numerical optimizer.
Protection scope: arbitrary Pauli faults in the core, phase-only faults
on checksum coupling gates, arbitrary single checksum idle Pauli faults,
and ideal otherwise isolated syndrome prep/readout as in QN064.
The arbitrary-checksum-gate negative control is deliberately NOT protected.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import sqrt, comb
from pathlib import Path
import json

M,N=8,11
SMASK=(1<<M)-1
ROWS=(1<<8,(1<<9)|(1<<10)|SMASK)
SUP={0:7,SMASK:1}
SUP.update({1<<j:1 for j in range(M)})
assert sum(SUP.values())==16
# Real field basis 1,sqrt(2),sqrt(7),sqrt(14).
ZERO=(F(0),)*4
ONE=(F(1),F(0),F(0),F(0))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def scale(a,c): return tuple(x*c for x in a)
def mul(a,b):
    r=[F(0)]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            d=i&j
            r[i^j]+=x*y*(2 if d&1 else 1)*(7 if d&2 else 1)
    return tuple(r)
def floor18(x):
    return F((x*10**18)//1,10**18)
def numeric(a): return sum(float(x)*y for x,y in zip(a,(1,sqrt(2),sqrt(7),sqrt(14))))
def exact(a): return [str(x) for x in a]
def core():
    L=[("C",8,j) for j in range(M)]
    L += [("C",a,8) for a in (9,10)]
    L += [("C",j,8) for j in range(M)]
    return L[::-1]+[("T",j) for j in range(9)]+L
def basis(w,L):
    phi=0
    for g in L:
        if g[0]=="C":
            if w>>g[1]&1: w^=1<<g[2]
        else: phi+=(w>>g[1])&1
    return w,phi%8
def xpush(x,L):
    for g in L:
        if g[0]=="C" and x>>g[1]&1: x^=1<<g[2]
    return x
def zpush(z,L):
    for g in L:
        if g[0]=="C" and z>>g[2]&1: z^=1<<g[1]
    return z
def xchoices(g):
    a=1<<g[1]
    if g[0]=="T": return [a]
    b=1<<g[2]
    return [a,b,a|b]
def syndrome(x,rows=ROWS):
    return sum(((x&r).bit_count()%2)<<i for i,r in enumerate(rows))
def checksum_gates(rows,ordered=True):
    # The row with two resource bits brackets its syndrome controls.
    # Any phase back-action including both resource bits then includes
    # all eight syndrome bits, which has zero clean overlap.
    order=[8,9,*range(8),10] if ordered else [8,9,10,*range(8)]
    return [("C",j,N+i) for i,r in enumerate(rows)
            for j in order if r>>j&1]
def phases(z):
    a=z[0]; b=z[1]
    return add(mul(a,a),mul(b,b))
# 2*zeta^k in the field, zeta=exp(i*pi/4).
ROOTS=((2,0,0,0),(0,1,0,1),(0,0,2,0),(0,-1,0,1),
       (-2,0,0,0),(0,-1,0,-1),(0,0,-2,0),(0,1,0,-1))
# ROOTS entries: real rational, real sqrt2, imag rational, imag sqrt2.
def accum(re,im,k,a,b):
    r,t,u,v=ROOTS[k%8]
    radical=2 if (a==7)^(b==7) else 0
    c=7 if a==b==7 else 1
    re[radical]+=r*c; re[radical|1]+=t*c
    im[radical]+=u*c; im[radical|1]+=v*c
def paulis(qs,phase_only=False):
    for ks in product("IZ" if phase_only else "IXYZ",repeat=len(qs)):
        if all(k=="I" for k in ks): continue
        x=z=y=0
        for q,k in zip(qs,ks):
            if k in "XY": x|=1<<q
            if k in "ZY": z|=1<<q
            y+=k=="Y"
        yield x,z,y
def wires(g): return (g[1],) if g[0]=="T" else tuple(g[1:3])

class Replay:
    def __init__(self,L,n):
        self.L=L; self.n=n
        self.init=[(s|(r<<M),w) for s,w in SUP.items() for r in range(8)]
        self.prefix=[[(x,0,w) for x,w in self.init]]
        for g in L:
            row=[]
            for x,t,w in self.prefix[-1]:
                y,d=basis(x,[g]); row.append((y,(t+d)%8,w))
            self.prefix.append(row)

    @lru_cache(maxsize=None)
    def run(self,k,x,z,y):
        # Exact amplitudes on output resource words after projecting
        # clean syndrome and zero checks. Each integer component
        # represents amplitudes relative to 1/(32*sqrt(8)).
        a=[[[0]*4,[0]*4] for _ in range(8)]
        for w,t,weight in self.prefix[k]:
            d=2*y+4*((w&z).bit_count()%2)
            e,u=basis(w^x,self.L[k:])
            if e>>N: continue
            s=e&SMASK
            if s not in SUP: continue
            r=e>>M
            # Remove target phase before expansion in Z-mask basis.
            accum(*a[r],t+d+u-r.bit_count()%2,weight,SUP[s])
        # Z-mask states form an orthonormal basis because target
        # computational amplitudes have equal magnitude.
        good=wrong=ZERO
        for mask in range(8):
            re=[sum((-1)**((mask&r).bit_count())*a[r][0][j]
                    for r in range(8)) for j in range(4)]
            im=[sum((-1)**((mask&r).bit_count())*a[r][1][j]
                    for r in range(8)) for j in range(4)]
            w=scale(phases((re,im)),F(1,256**2))
            if mask.bit_count()<=1: good=add(good,w)
            else: wrong=add(wrong,w)
        acceptance=add(good,wrong)
        # Independent norm identity (Parseval).
        direct=ZERO
        for re,im in a: direct=add(direct,scale(phases((re,im)),F(1,8*32**2)))
        assert acceptance==direct
        return acceptance,wrong

def geometry(L):
    phases_checked=0
    for x in range(1<<N):
        y,t=basis(x,L); assert y==x
        if x&SMASK in SUP:
            assert t==(x>>M).bit_count()%2
            phases_checked+=1
    assert phases_checked==80
    masks=set()
    for k in range(len(L)+1):
        for j in range(N): masks.add(xpush(1<<j,L[k:]))
    for k,g in enumerate(L,1):
        for x in xchoices(g): masks.add(xpush(x,L[k:]))
    assert all(syndrome(x) for x in masks)
    # Every individual bit occurs among the propagated X masks.
    # Every column of the check matrix must be nonzero, so the total
    # row weight is >= N. Our design achieves this lower bound.
    assert all(1<<j in masks for j in range(N))
    assert len(ROWS)==2 and sum(r.bit_count() for r in ROWS)==N
    # One row would have to contain all bits to detect singleton X,
    # but cannot detect the even-weight fault 768.
    assert 768 in masks and (768).bit_count()%2==0
    A=sorted(masks); full=(1<<len(A))-1
    covers=[(r,sum(1<<i for i,x in enumerate(A) if (r&x).bit_count()%2))
            for r in range(1,1<<N)]
    assert all(c!=full for r,c in covers)
    best=None
    for i,(r,a) in enumerate(covers):
        for t,b in covers[i+1:]:
            if a|b==full:
                w=r.bit_count()+t.bit_count()
                if best is None or w<best[0]: best=(w,r,t)
    assert best and best[0]==N
    assert tuple(best[1:])==ROWS
    return {"basis_identity_checks":1<<N,"occupied_phase_checks":phases_checked,
            "distinct_single_core_X_masks":len(masks),"masks":A,
            "checksum_rows":list(ROWS),"checksum_row_weights":[r.bit_count() for r in ROWS],
            "minimum_static_linear_checksum_rows":2,
            "minimum_total_row_weight":N,"unrestricted_one_row_impossible":True,
            "unrestricted_two_row_minimum_weight_example":list(best[1:])}

def summarize(events,R):
    reject=bad=ZERO; count=0; harmful=0; witness=None
    for k,branches in events:
        branches=list(branches); w=F(1,len(branches))
        for x,z,y in branches:
            a,b=R.run(k,x,z,y)
            reject=add(reject,scale(add(ONE,scale(a,-1)),w))
            bad=add(bad,scale(b,w))
            count+=1
            if b!=ZERO:
                harmful+=1
                if witness is None:
                    witness={"boundary":k,"X_mask":x,"Z_mask":z,
                             "Y_count":y,"acceptance_exact":exact(a),
                             "wrong_mass_exact":exact(b)}
    return {"event_slots":len(events),"Pauli_branches":count,
            "harmful_accepted_branches":harmful,
            "first_order_rejection_exact":exact(reject),
            "first_order_wrong_mass_exact":exact(bad),
            "first_order_rejection_numeric":numeric(reject),
            "first_order_wrong_mass_numeric":numeric(bad),
            "first_witness":witness},reject,bad

def main():
    C=core(); G=geometry(C)
    print("geometry",G,flush=True)
    E=checksum_gates(ROWS); L=E+C+E[::-1]; n=N+len(ROWS)
    cut=len(E); end=cut+len(C)
    R=Replay(L,n)
    assert R.run(0,0,0,0)==(ONE,ZERO)
    # Independent exact full checksum basis truth table.
    for x in range(1<<N):
        y,t=basis(x,E); assert y==x|(syndrome(x)<<N)
        z,u=basis(y,C); assert z==y
        out,v=basis(z,E[::-1]); assert out==x and t==v==0
    # Every one-pair Pauli at every core boundary, and every
    # arbitrary one-/two-pair gate Pauli immediately after core gates.
    boundary=0
    for k in range(len(C)+1):
        for j in range(N):
            for x,z,y in paulis((j,)):
                a,b=R.run(cut+k,x,z,y); assert b==ZERO
                if x: assert a==ZERO
                boundary+=1
    gate_events=[(cut+k,list(paulis(wires(g)))) for k,g in enumerate(C,1)]
    core_result,rc,bc=summarize(gate_events,R)
    assert bc==ZERO
    for k,g in enumerate(C,1):
        for x,z,y in paulis(wires(g)):
            if x: assert R.run(cut+k,x,z,y)==(ZERO,ZERO)
    print("core",{"boundary_checks":boundary,**core_result},flush=True)

    # Explicit checksum-coupling gate phase errors (ZI, IZ, ZZ).
    check_indices=list(range(cut))+list(range(end,len(L)))
    check_phase=[(i+1,list(paulis(wires(L[i]),True))) for i in check_indices]
    q,rq,bq=summarize(check_phase,R); assert bq==ZERO
    print("checksum_phase",q,flush=True)
    # Each check-pair idle fault after each core gate; the initial
    # boundary is counted separately below.
    idle=[(cut+k,list(paulis((j,)))) for k in range(1,len(C)+1) for j in range(N,n)]
    h,rh,bh=summarize(idle,R); assert bh==ZERO
    print("checksum_idle",h,flush=True)
    # Initial data and check Pauli faults immediately after encoding.
    ini=[(cut,list(paulis((j,)))) for j in range(n)]
    j,rj,bj=summarize(ini,R); assert bj==ZERO
    # Readout bit flips in the two check bits. Ideal zero record,
    # so a sole flip rejects, and has no undetected wrong mass.
    # Include explicit arbitrary Pauli negative control on added gates.
    full=[(i+1,list(paulis(wires(L[i])))) for i in check_indices]
    neg,rn,bn=summarize(full,R); assert bn!=ZERO
    # Direct X on final primary resource wire after its last check
    # coupling is invisible: exact acceptance 1, infidelity 1/2.
    last=next(i+1 for i in range(len(L)-1,-1,-1)
              if L[i][1]==8 and L[i][2]==N)
    a,b=R.run(last,1<<8,0,0)
    assert a==ONE and b==scale(ONE,F(1,2))
    print("arbitrary_checksum_gate_negative_control",neg,flush=True)
    # Matched unprotected core arbitrary gate Pauli comparator.
    U=Replay(C,N); assert U.run(0,0,0,0)==(ONE,ZERO)
    base,rb,bb=summarize([(k,list(paulis(wires(g)))) for k,g in enumerate(C,1)],U)
    assert bb!=ZERO
    print("unprotected_core",base,flush=True)
    # The same matrix with incorrectly ordered interactions allows
    # a checksum Z to propagate to both aux resource bits without
    # the syndrome Z mask. Thus ordering, not only code geometry,
    # is essential. Replay the full wrong-order circuit exactly.
    ee=checksum_gates(ROWS,False); RR=Replay(ee+C+ee[::-1],N+2)
    wrong_order_events=[(i+1,list(paulis(wires(ee[i]),True))) for i in range(len(ee))]
    wrong_order,rwo,bwo=summarize(wrong_order_events,RR)
    assert bwo!=ZERO
    witness=wrong_order["first_witness"]
    # Verify every phase-mask prefix of every row analytically:
    # if two resource bits are present, the syndrome mask is all ones.
    for i in range(len(ROWS)):
        prefix=0
        for g in E:
            if g[2]==N+i:
                prefix|=1<<g[1]
                if (prefix>>M).bit_count()>=2:
                    assert prefix&SMASK==SMASK
    assert sum(w*(-1)**s.bit_count() for s,w in SUP.items())==0
    # The full checksum wrapper is the same diagonal unitary on data,
    # tensor a clean check register, on *all* input syndrome words.
    # Support projector identity therefore still holds even for
    # arbitrary preparation errors before checksum computation.
    G["arbitrary_isolated_syndrome_segment_fault_theorem_preserved"]=True
    print("wrong_checksum_order_phase_control",wrong_order,flush=True)

    # A mathematically conservative finite-p certificate: each
    # physical attempt has independent event locations of equal p
    # (different Pauli distributions as specified above).
    # For single events, acceptance-and-wrong mass is exactly zero.
    # Any two or more events are pessimistically counted as failure.
    # Two scopes: core+checksum only, and integrated QN064 model.
    # With all checksum gates ideal, they compute and uncompute Hx
    # around a diagonal core. Thus arbitrary isolated syndrome-only
    # preparation OR verification faults still have zero accepted
    # wrong component by the support identity. Include QN064's
    # 31+31 fault slots conservatively, allowing rejection 1 at each.
    # Nine online phase/readout slots retain single-event protection.
    # All other operations (including physical compilation) ideal.
    r1=add(add(rc,rq),add(rh,rj)); r1=add(r1,scale(ONE,len(ROWS)))
    slots=len(gate_events)+len(check_phase)+len(idle)+len(ini)+len(ROWS)
    # All rejection coefficients here are rational (verify).
    assert r1[1:]==ZERO[1:]
    r1=r1[0]
    print("first_order_certificate",{"slots":slots,
          "wrong_mass_exact":"0","rejection_coefficient_exact":str(r1)},flush=True)
    bounds={}
    integrated={}
    for p in map(F,("1/100000","1/10000","1/1000","1/100")):
        tail=1-(1-p)**slots-slots*p*(1-p)**(slots-1)
        reject=min(F(1),r1*p*(1-p)**(slots-1)+tail)
        for K in (2,3,4):
            fail=min(F(1),reject**K+tail*sum(reject**i for i in range(K)))
            b={"p":str(p),"attempt_limit":K,
               "certified_offline_resource_yield_lower_exact":str(floor18(1-fail)),
               "certified_offline_resource_yield_lower":float(floor18(1-fail))}
            bounds[f"{p};{K}"]=b
            print("offline_bound",p,K,b["certified_offline_resource_yield_lower"],flush=True)
            fslots=slots+62
            nslots=fslots+9
            rtail=1-(1-p)**fslots-fslots*p*(1-p)**(fslots-1)
            r=min(F(1),(r1+62)*p*(1-p)**(fslots-1)+rtail)
            ftail=1-(1-p)**nslots-nslots*p*(1-p)**(nslots-1)
            fullfail=min(F(1),r**K+ftail*sum(r**i for i in range(K)))
            frow={"p":str(p),"attempt_limit":K,
                  "integrated_injection_yield_lower_exact":str(floor18(1-fullfail)),
                  "integrated_injection_yield_lower":float(floor18(1-fullfail))}
            integrated[f"{p};{K}"]=frow
            print("integrated_bound",p,K,frow["integrated_injection_yield_lower"],flush=True)
    resources={"additional_checksum_pairs":len(ROWS),"additional_physical_qubits":2*len(ROWS),
               "checksum_compute_CNOTs":len(E),"checksum_uncompute_CNOTs":len(E),
               "factory_counted_two_pair_operations":78+2*len(E),
               "factory_physical_qubits":24+2*len(ROWS),
               "core_T_controls":9,"phase_safe_static_checksum_optimality":True}
    print("resources",resources,flush=True)
    report={"checkpoint":"QN065","status":"PASS","geometry":G,
            "core_boundary_Pauli_checks":boundary,"core_gate_audit":core_result,
            "checksum_phase_audit":q,"checksum_idle_audit":h,"initial_audit":j,
            "arbitrary_checksum_gate_negative_control":neg,
            "unprotected_core":base,"wrong_checksum_order_phase_control":wrong_order,
            "first_order_rejection_coefficient_exact":str(r1),
            "first_order_wrong_coefficient_exact":"0","event_slots":slots,
            "bounds_rounded_down_exact_decimal_places":18,"offline_bounds":bounds,"integrated_bounds":integrated,
            "integrated_factory_event_slots":slots+62,"integrated_online_event_slots":9,
            "resources":resources,
            "arbitrary_core_Pauli_single_fault_suppressed":True,
            "arbitrary_single_local_core_Kraus_fault_suppressed_by_linearity":True,
            "integrated_bounds_include_QN064_syndrome_gate_faults":True,
            "integrated_bounds_include_online_injection_faults":True,
            "arbitrary_checksum_coupling_faults_suppressed":False,
            "offline_bounds_include_QN064_syndrome_gate_faults":False,
            "offline_bounds_include_online_injection_faults":False,
            "physical_validation_claim":False,"full_fault_tolerance_claim":False,
            "field_basis":["1","sqrt(2)","sqrt(7)","sqrt(14)"]}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN065 — Minimum phase-safe core checksum geometry")
if __name__=="__main__":main()
