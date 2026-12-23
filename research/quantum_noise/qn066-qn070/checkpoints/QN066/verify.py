"""QN066: retained checksum geometry with an ideal output parity projector.
Exact arithmetic in Q(sqrt(2),sqrt(7),i). Discrete local Pauli fault model.
The retained resource is six encoded pairs (three copy tags).
Output parity verification and phase recovery are IDEAL, not fault-audited.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import sqrt,comb
from pathlib import Path
import json

M,N=8,11
SMASK=(1<<M)-1
SUP={0:7,SMASK:1}
SUP.update({1<<j:1 for j in range(M)})
ROWS=(256,512,1279)
assert sum(SUP.values())==16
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
def exact(a): return [str(x) for x in a]
def numeric(a): return sum(float(x)*y for x,y in zip(a,(1,sqrt(2),sqrt(7),sqrt(14))))
def floor18(x): return F((x*10**18)//1,10**18)
def square(re,im): return add(mul(re,re),mul(im,im))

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

def checksum(x,rows):
    return sum(((x&r).bit_count()%2)<<i for i,r in enumerate(rows))

def circuits(rows,keep=True,resource_first=True):
    order=[8,9,10,*range(M)] if resource_first else [*range(M),8,9,10]
    E=[("C",j,N+i) for i,r in enumerate(rows)
       for j in order if r>>j&1]
    D=[g for g in E[::-1] if not keep or g[1]<M]
    return E,core(),D

def paulis(qs):
    for ks in product("IXYZ",repeat=len(qs)):
        if all(k=="I" for k in ks): continue
        x=z=y=0
        for q,k in zip(qs,ks):
            if k in "XY": x|=1<<q
            if k in "ZY": z|=1<<q
            y+=k=="Y"
        yield x,z,y

def wires(g): return (g[1],) if g[0]=="T" else tuple(g[1:3])

# Real and imaginary coefficient vectors; 2*zeta^k in field.
ROOTS=((2,0,0,0),(0,1,0,1),(0,0,2,0),(0,-1,0,1),
       (-2,0,0,0),(0,-1,0,-1),(0,0,-2,0),(0,1,0,-1))
def accum(re,im,k,a,b):
    r,t,u,v=ROOTS[k%8]
    j=2 if (a==7)^(b==7) else 0
    c=7 if a==b==7 else 1
    re[j]+=r*c; re[j|1]+=t*c
    im[j]+=u*c; im[j|1]+=v*c

class Replay:
    def __init__(self,rows,keep=True,resource_first=True):
        self.rows=tuple(rows)
        self.E,self.C,self.D=circuits(rows,keep,resource_first)
        self.L=self.E+self.C+self.D
        self.keep=keep
        self.n=N+len(rows)
        self.output_rows=tuple(x>>M for x in rows) if keep else (0,)*len(rows)
        self.prefix=[[(s|(r<<M),0,w) for s,w in SUP.items() for r in range(8)]]
        for g in self.L:
            row=[]
            for x,t,w in self.prefix[-1]:
                y,d=basis(x,[g]); row.append((y,(t+d)%8,w))
            self.prefix.append(row)

    @lru_cache(maxsize=None)
    def run(self,k,x,z,y):
        # Project checks onto their retained parity subspace, and
        # syndrome onto the clean support state. Analysis decodes
        # the retained output by an ideal isometry (not physical gates).
        a=[[[0]*4,[0]*4] for _ in range(8)]
        for w,t,weight in self.prefix[k]:
            d=2*y+4*((w&z).bit_count()%2)
            e,u=basis(w^x,self.L[k:])
            s=e&SMASK; r=(e>>M)&7; tags=e>>N
            if tags!=checksum(r,self.output_rows) or s not in SUP: continue
            accum(*a[r],t+d+u-r.bit_count()%2,weight,SUP[s])
        good=wrong=ZERO
        for mask in range(8):
            re=[sum((-1)**((mask&r).bit_count())*a[r][0][j]
                    for r in range(8)) for j in range(4)]
            im=[sum((-1)**((mask&r).bit_count())*a[r][1][j]
                    for r in range(8)) for j in range(4)]
            w=scale(square(re,im),F(1,256**2))
            if mask.bit_count()<=1: good=add(good,w)
            else: wrong=add(wrong,w)
        direct=ZERO
        for re,im in a:
            direct=add(direct,scale(square(re,im),F(1,8*32**2)))
        assert add(good,wrong)==direct
        return direct,wrong

def audit(events,R):
    reject=bad=ZERO; count=harmful=0; witness=None
    for k,branches in events:
        w=F(1,len(branches))
        for x,z,y in branches:
            a,b=R.run(k,x,z,y)
            reject=add(reject,scale(add(ONE,scale(a,-1)),w))
            bad=add(bad,scale(b,w))
            count+=1
            if b!=ZERO:
                harmful+=1
                if witness is None:
                    witness={"boundary":k,"X_mask":x,"Z_mask":z,"Y_count":y,
                             "acceptance_exact":exact(a),"wrong_mass_exact":exact(b)}
    return {"event_slots":len(events),"Pauli_branches":count,
            "harmful_accepted_branches":harmful,
            "first_order_rejection_exact":exact(reject),
            "first_order_wrong_mass_exact":exact(bad),
            "first_order_wrong_mass_numeric":numeric(bad),
            "first_witness":witness},reject,bad

def output_code(rows):
    # On each encoded output, a Z on a tag is equivalent to Z
    # on the corresponding resource row; each resource Z is itself.
    # Three phase-repetition error syndromes are identified modulo
    # logical Z=111. A single error mask and its complement cannot
    # both be corrected for arbitrary logical inputs.
    masks=[1,2,4]+list(rows)
    pairs=[]
    for i,x in enumerate(masks):
        for j,y in enumerate(masks):
            if x^y==7:pairs.append((i,j))
    return {"single_Z_effective_masks":masks,
            "single_Z_phase_correctable":not pairs and 7 not in masks,
            "KL_logical_Z_obstructions":pairs,
            "all_single_X_detectable":all(any(r>>j&1 for r in rows) for j in range(3))
               and all(rows)}

def exact_minimality():
    trials=0; valid=[]
    for k in (0,1,2,3):
        for rows in product(range(1,8),repeat=k):
            trials+=1
            C=output_code(rows)
            if C["single_Z_phase_correctable"] and C["all_single_X_detectable"]:
                valid.append(rows)
    assert valid and min(map(len,valid))==3
    assert sorted({tuple(sorted(r)) for r in valid})==[(1,2,4)]
    return {"nonzero_row_families_tested":trials,
            "minimum_retained_output_tags":3,
            "minimum_tag_families_ordered":len(valid),
            "scope":"binary retained parity copies; detect all single X and correct all single Z"}

def make_events(R):
    cut=len(R.E); end=cut+len(R.C)
    E=[(k,list(paulis(wires(g)))) for k,g in enumerate(R.L,1)]
    return E[:cut],E[cut:end],E[end:]

def main():
    R=Replay(ROWS)
    cut=len(R.E); end=cut+len(R.C)
    assert R.run(0,0,0,0)==(ONE,ZERO)
    # Complete ideal map on the 2048 input basis words.
    occupied=0
    for x in range(1<<N):
        y,t=basis(x,R.L)
        r=x>>M
        assert y==x|(checksum(r,(1,2,4))<<N)
        if x&SMASK in SUP:
            assert t==r.bit_count()%2
            occupied+=1
    assert occupied==80
    G={"basis_checks":1<<N,"occupied_phase_checks":occupied,
       "retained_output_rows":[1,2,4],"checksum_rows":list(ROWS),
       "output_code":output_code((1,2,4)),
       "minimality":exact_minimality()}
    assert G["output_code"]["all_single_X_detectable"]
    assert G["output_code"]["single_Z_phase_correctable"]
    print("geometry",G,flush=True)
    im,coreg,un=make_events(R)
    A,ra,ba=audit(im,R); B,rb,bb=audit(coreg,R); C,rc,bc=audit(un,R)
    print("compute_gate_audit",A,flush=True)
    print("core_gate_audit",B,flush=True)
    print("syndrome_only_uncompute_gate_audit",C,flush=True)
    assert ba==bb==bc==ZERO
    # All single Pauli faults at all boundaries (not just involved gate wires).
    # Each branch is exact, including X/Y faults before a non-Clifford T.
    boundary=[(k,list(paulis((j,)))) for k in range(len(R.L)+1)
              for j in range(R.n)]
    D,rd,bd=audit(boundary,R); assert bd==ZERO
    print("all_boundary_audit",D,flush=True)
    # Idle event model avoids duplication of involved wire gate
    # locations: initial single-pair events, then idle wires at
    # each gate. Gate faults remain arbitrary joint two-pair Paulis.
    idle=[(0,list(paulis((j,)))) for j in range(R.n)]
    for k,g in enumerate(R.L,1):
        qs=wires(g)
        idle.extend((k,list(paulis((j,)))) for j in range(R.n) if j not in qs)
    I,ri,bi=audit(idle,R); assert bi==ZERO
    print("scheduled_initial_and_idle",I,flush=True)

    # Negative controls: retaining only two tags can no longer
    # correct both ordinary and tag single phase errors.
    T=Replay((256,1791))
    last=len(T.L)
    a,b=T.run(last,0,1<<(N+1),0)
    assert a==ONE and b==ONE
    two={"retained_output_rows":[1,6],
         "single_tag_Z_acceptance_exact":"1",
         "single_tag_Z_wrong_mass_exact":"1",
         "output_code":output_code((1,6))}
    assert not two["output_code"]["single_Z_phase_correctable"]

    # Remove retained copy tags using ordinary CNOTs; the final
    # non-phase fault again passes the clean checksum and syndrome.
    U=Replay(ROWS,keep=False)
    last=next(k for k,g in reversed(list(enumerate(U.L,1))) if g[1]==8 and g[2]==N)
    a,b=U.run(last,1<<8,0,0)
    assert a==ONE and b==scale(ONE,F(1,2))
    decode={"acceptance_exact":"1","wrong_mass_exact":"1/2"}
    print("two_tag_negative_control",two,flush=True)
    print("physical_uncompute_negative_control",decode,flush=True)

    # Two-fault witness in the retained code: correlated X on
    # resource and its copy is a logical pair X, not detected by
    # parity. It can occur after independent storage faults.
    a,b=R.run(len(R.L),(1<<8)|(1<<N),0,0)
    assert a==ONE and b==scale(ONE,F(1,2))
    correlated={"acceptance_exact":"1","wrong_mass_exact":"1/2"}
    # All single-Pauli wrong components vanish, so by linearity
    # arbitrary local Kraus faults at one audited location give
    # zero wrong component after ideal parity projection/recovery.
    r1=add(add(ra,rb),add(rc,ri))
    assert r1[1:]==ZERO[1:]
    r1=r1[0]
    slots=len(im)+len(coreg)+len(un)+len(idle)
    # Include QN064's 62 syndrome preparation/verification slots:
    # exact ideal support identity still holds for isolated faults.
    # We conservatively upper-bound their rejection coefficient by 62.
    fslots=slots+62
    print("first_order",{"scheduled_factory_slots":slots,
          "including_QN064_syndrome_slots":fslots,
          "rejection_coefficient_exact":str(r1),
          "accepted_wrong_coefficient_exact":"0"},flush=True)
    bounds={}
    # For finite p assume independent event slots with probabilities
    # p; all >=2 fault cases pessimistically counted as failures.
    # Offline output quality: no online gates or noisy final parity
    # extraction included. Retry before coupling to live data only.
    for p in map(F,("1/100000","1/10000","1/1000","1/100")):
        tail=1-(1-p)**fslots-fslots*p*(1-p)**(fslots-1)
        reject=min(F(1),(r1+62)*p*(1-p)**(fslots-1)+tail)
        for K in (2,3,4):
            fail=min(F(1),reject**K+tail*sum(reject**i for i in range(K)))
            v=floor18(1-fail)
            row={"offline_yield_lower_exact":str(v),"offline_yield_lower":float(v)}
            bounds[f"{p};{K}"]=row
            print("offline_bound",p,K,row["offline_yield_lower"],flush=True)
    # Independent rates for gate, idle and syndrome locations.
    # Exact Bernoulli 0/1-event accounting, even for unequal rates.
    rates={}
    ng=len(im)+len(coreg)+len(un)
    rg=add(add(ra,rb),rc)[0]
    assert ri[1:]==ZERO[1:]
    ni=len(idle)
    assert ng+ni==slots
    for pg,pi,ps in [
        (F(1,1000),F(1,1000),F(1,1000)),
        (F(1,1000),F(1,10000),F(1,1000)),
        (F(1,1000),F(1,100000),F(1,1000)),
        (F(1,1000),F(1,1000000),F(1,1000)),
        (F(1,10000),F(1,100000),F(1,10000))
    ]:
        groups=[(ng,rg,pg),(ni,ri[0],pi),(62,F(62),ps)]
        p0=F(1)
        for n,c,p in groups: p0*=(1-p)**n
        p1=p0*sum(n*p/(1-p) for n,c,p in groups)
        reject1=p0*sum(c*p/(1-p) for n,c,p in groups)
        tail=1-p0-p1
        assert 0<=reject1<=p1
        r=min(F(1),reject1+tail)
        v=floor18(1-min(F(1),r**4+tail*sum(r**i for i in range(4))))
        rates[f"{pg};{pi};{ps}"]={
            "gate_rate":str(pg),"idle_rate":str(pi),"syndrome_rate":str(ps),
            "attempt_limit":4,
            "offline_yield_lower_exact":str(v),"offline_yield_lower":float(v)}
        print("separate_rates",pg,pi,ps,float(v),flush=True)
    # Ideal parity-extraction instrument: a meter in |0>, two
    # data-control CNOTs, Z measurement. For every input word it
    # preserves the register and returns the exact three ZZ bits.
    meter_checks=0
    for x in range(64):
        for i in range(3):
            g=[("C",i,6),("C",i+3,6)]
            y,t=basis(x,g)
            assert y&63==x and t==0
            assert y>>6==(((x>>i)^(x>>(i+3)))&1)
            meter_checks+=1
    # A late X after the last CNOT does not change the meter
    # record but leaves the copy parity violated; ideal otherwise.
    late_checks=0
    for x in range(8):
        w=x|(x<<3)
        y,t=basis(w,[("C",0,6),("C",3,6)])
        y^=1<<3
        assert y>>6==0 and ((y^(y>>3))&1)==1
        late_checks+=1
    parity_extraction={"ideal_basis_checks":meter_checks,
                       "late_X_false_accept_witness_basis_checks":late_checks,
                       "candidate_two_pair_CNOT_count":6,
                       "candidate_peak_physical_qubits_with_meter_reuse":32,
                       "candidate_counted_two_pair_operations_with_basic_extraction":103,
                       "candidate_extraction_fault_tolerant":False}
    print("parity_extraction",parity_extraction,flush=True)
    resources={"checksum_compute_CNOTs":len(R.E),
               "syndrome_only_uncompute_CNOTs":len(R.D),
               "retained_resource_pairs":6,
               "factory_pairs_including_syndrome_flag":N+len(ROWS)+1,
               "factory_physical_qubits_before_parity_meter":2*(N+len(ROWS)+1),
               "factory_counted_two_pair_operations_before_parity_check":78+len(R.E)+len(R.D),
               "transversal_T_controls":9,
               "ideal_nondestructive_ZZ_output_parity_checks":3,
               "output_parity_extraction_circuit_cost_included":False,
               "phase_recovery_and_online_injection_circuit_cost_included":False}
    print("resources",resources,flush=True)
    report={"checkpoint":"QN066","status":"PASS","geometry":G,
            "compute_gate_audit":A,"core_gate_audit":B,"uncompute_gate_audit":C,
            "all_boundary_audit":D,"scheduled_initial_and_idle_audit":I,
            "two_tag_negative_control":two,"physical_uncompute_negative_control":decode,
            "two_resource_copy_X_negative_control":correlated,
            "first_order_rejection_coefficient_exact":str(r1),
            "first_order_accepted_wrong_coefficient_exact":"0",
            "scheduled_factory_fault_slots":slots,
            "including_QN064_syndrome_event_slots":fslots,
            "offline_bounds":bounds,"separate_rate_bounds":rates,
            "ideal_parity_extraction_and_late_fault_control":parity_extraction,
            "resources":resources,
            "arbitrary_single_local_Kraus_fault_suppression_with_ideal_projectors":True,
            "isolated_QN064_syndrome_segment_fault_theorem_preserved":True,
            "noisy_output_parity_extraction_audited":False,
            "noisy_output_parity_extraction_negative_control":True,
            "retained_code_noisy_online_injection_audited":False,
            "physical_validation_claim":False,"full_fault_tolerance_claim":False,
            "field_basis":["1","sqrt(2)","sqrt(7)","sqrt(14)"]}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN066 — Retained phase-safe output geometry")
if __name__=="__main__":main()
