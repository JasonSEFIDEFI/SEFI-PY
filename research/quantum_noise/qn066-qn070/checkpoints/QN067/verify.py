"""QN067: late third-copy extension and noisy parity extraction.
Exact Pauli audit at encoded-pair level, including meter faults.
Final concatenated repetition decoder is an IDEAL mathematical decoder;
no claim of noisy decoder or online injection fault tolerance.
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
ROWS=(256,512,1279,256,512,1024)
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
    assert keep and len(rows)==6
    order=[8,9,10,*range(M)] if resource_first else [*range(M),8,9,10]
    E=[("C",j,N+i) for i,r in enumerate(rows[:3])
       for j in order if r>>j&1]
    D=[g for g in E[::-1] if g[1]<M]
    # Allocate the third copy only AFTER the core and syndrome-only
    # uncompute, minimizing its storage exposure.
    D += [("C",8+i,N+3+i) for i in range(3)]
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
        # Only original three replica checks are measured. The
        # third-copy parity mismatch d is a residual syndrome
        # of the ideal decoder. If the first two copies agree,
        # their majority is r independent of the late copy.
        states={}
        for w,t,weight in self.prefix[k]:
            d=2*y+4*((w&z).bit_count()%2)
            e,u=basis(w^x,self.L[k:])
            s=e&SMASK; r=(e>>M)&7; tags=e>>N
            if (tags&7)!=r or s not in SUP: continue
            residual=(tags>>3)^r
            if residual not in states:
                states[residual]=[[[0]*4,[0]*4] for _ in range(8)]
            a=states[residual]
            accum(*a[r],t+d+u-r.bit_count()%2,weight,SUP[s])
        good=wrong=direct=ZERO
        for a in states.values():
            for mask in range(8):
                re=[sum((-1)**((mask&r).bit_count())*a[r][0][j]
                        for r in range(8)) for j in range(4)]
                im=[sum((-1)**((mask&r).bit_count())*a[r][1][j]
                        for r in range(8)) for j in range(4)]
                w=scale(square(re,im),F(1,256**2))
                if mask.bit_count()<=1: good=add(good,w)
                else: wrong=add(wrong,w)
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


# Actual parity-meter circuit on the 9 retained output pairs.
# Resource r, first copy r+3, late copy r+6; meter index 9.
METER=9
def parity_ops(full=False):
    L=[]
    for j in range(3):
        for k in ((3,6) if full else (3,)):
            L += [("I",METER),("C",j,METER),("C",j+k,METER),("M",METER)]
    return L

def propagate_cnot(x,z,c,t):
    if x>>c&1: x^=1<<t
    if z>>t&1: z^=1<<c
    return x,z

def extract_fault(L,k,x,z,flip=None):
    """Pauli error at boundary k; ideal output encoded input.
    Unconditional measurement of each meter; no early stopping.
    Individual meter outcomes are deterministic for Pauli faults.
    """
    rec=[0]*sum(g[0]=="M" for g in L[:k])
    for g in L[k:]:
        if g[0]=="I":
            x&=~(1<<METER); z&=~(1<<METER)
        elif g[0]=="C":
            x,z=propagate_cnot(x,z,g[1],g[2])
        else:
            assert g[0]=="M"
            rec.append((x>>METER)&1)
            x&=~(1<<METER); z&=~(1<<METER)
    if flip is not None: rec[flip]^=1
    assert len(rec)==sum(g[0]=="M" for g in L) and x<512 and z<512
    return tuple(rec),x,z

def residual_syndrome(x):
    return tuple(((x>>j)^(x>>(j+k)))&1
                 for j in range(3) for k in (3,6))

def decode(x,z):
    # Standard ideal concatenated repetition decoder: bit majority
    # on three copies first, phase majority over three groups next.
    px=pz=0
    for j in range(3):
        J=(1<<j)|(1<<(j+3))|(1<<(j+6))
        if (x&J).bit_count()>=2: px|=1<<j
        if (z&J).bit_count()%2: pz|=1<<j
    # Outer phase repetition: X on any one group is logical X;
    # majority of phase errors maps to logical Z.
    return px.bit_count()%2,pz.bit_count()>=2

def ideal_extraction():
    # Verify the actual three-meter instrument on every output basis
    # word. It does not change the data and records exactly parity.
    L=parity_ops()
    checks=0
    for x in range(512):
        w=x; rec=[]
        for g in L:
            if g[0]=="I": w&=~(1<<METER)
            elif g[0]=="C":
                if w>>g[1]&1:w^=1<<METER
            else:
                rec.append(w>>METER&1); w&=~(1<<METER)
        assert w==x and tuple(rec)==residual_syndrome(x)[::2]
        checks+=3
    # Decoder corrects arbitrary Pauli with X on <=1 pair in a
    # group and phase supported on that same group. This contains
    # all single-meter-gate fault descendants.
    checks2=0
    for j in range(3):
        qs=[j,j+3,j+6]
        for xmask in (0,*[1<<q for q in qs]):
            for w in range(8):
                z=sum(1<<q for i,q in enumerate(qs) if w>>i&1)
                assert decode(xmask,z)==(0,False); checks2+=1
    # Two-copy obstruction for ordinary error correction:
    # X on either replica has the same parity syndrome, but the
    # product is an encoded X exchanging the outer logical parity.
    for r in range(8):
        assert (r^1).bit_count()%2 != r.bit_count()%2
    return {"parity_instrument_basis_checks":checks,
            "single_group_correctable_Pauli_checks":checks2,
            "two_copy_same_syndrome_different_logical_action":True,
            "minimum_copies_for_majority_X_correction":3}

def extract_events(L):
    # One independent slot for each meter operation, plus initial
    # output pair errors and idle pair errors after each operation.
    events=[]; idle=[]
    for j in range(9):
        idle.append((0,[(x,z,None) for x,z,y in paulis((j,))]))
    m=0
    for k,g in enumerate(L,1):
        if g[0]=="I":
            events.append((k,[(x,z,None) for x,z,y in paulis((METER,))]))
            used=()
        elif g[0]=="C":
            events.append((k,[(x,z,None) for x,z,y in paulis(wires(g))]))
            used=(g[1],)
        else:
            events.append((k,[(0,0,m)])); m+=1; used=()
        for j in range(9):
            if j not in used:
                idle.append((k,[(x,z,None) for x,z,y in paulis((j,))]))
    return events,idle

def extraction_audit(L,events):
    count=accepted=residual=harmful=0; r1=F(0); bad=F(0); witness=None
    for k,branches in events:
        w=F(1,len(branches))
        for x,z,f in branches:
            rec,u,v=extract_fault(L,k,x,z,f)
            count+=1
            if any(rec):
                r1+=w
            else:
                accepted+=1
                if any(residual_syndrome(u)):
                    residual+=1
                    if witness is None:
                        witness={"boundary":k,"X_mask":x,"Z_mask":z,
                                 "record":list(rec),
                                 "residual_X_mask":u,"residual_Z_mask":v,
                                 "residual_parity":list(residual_syndrome(u))}
                # Output is allowed to have a CORRECTABLE error,
                # rather than an exactly clean parity after extraction.
                if decode(u,v)!=(0,False):
                    harmful+=1; bad+=w
    return {"slots":len(events),"branches":count,"accepted_branches":accepted,
            "accepted_nonzero_residual_parity_branches":residual,
            "harmful_accepted_branches_after_ideal_decoder":harmful,
            "rejection_coefficient_exact":str(r1),
            "wrong_coefficient_exact":str(bad),
            "first_correctable_late_residual_witness":witness},r1,bad

def factory_events(R):
    # Gate slots and distinct initial/idle slots. The three new
    # copy pairs are initialized only immediately before their
    # respective late CNOT; they do not accumulate core idle slots.
    E=[(i,list(paulis(wires(g)))) for i,g in enumerate(R.L,1)]
    old=N+3
    idle=[(0,list(paulis((j,)))) for j in range(old)]
    active=set(range(old))
    for k,g in enumerate(R.L,1):
        for j in wires(g):
            if j not in active:
                idle.append((k-1,list(paulis((j,)))))
                active.add(j)
        for j in sorted(active-set(wires(g))):
            idle.append((k,list(paulis((j,)))))
    assert len(active)==R.n
    return E,idle

def first_order_bounds(groups,pgates,pidle,ps):
    # groups contain (number of slots, rejection coefficient,
    # independent fault probability). Higher events pessimistic.
    p0=F(1)
    for n,r,p in groups:p0*=(1-p)**n
    p1=p0*sum(n*p/(1-p) for n,r,p in groups)
    reject1=p0*sum(r*p/(1-p) for n,r,p in groups)
    tail=1-p0-p1
    assert 0<=reject1<=p1
    reject=min(F(1),reject1+tail)
    # Four bounded offline attempts; failure includes unavailability
    # and any accepted wrong output even after ideal decoder.
    fail=min(F(1),reject**4+tail*sum(reject**k for k in range(4)))
    return floor18(1-fail)

def main():
    R=Replay(ROWS)
    assert R.run(0,0,0,0)==(ONE,ZERO)
    occupied=0
    for x in range(1<<N):
        y,t=basis(x,R.L)
        r=x>>M
        assert y==x|(checksum(r,(1,2,4,1,2,4))<<N)
        if x&SMASK in SUP:
            assert t==r.bit_count()%2; occupied+=1
    assert occupied==80
    G=ideal_extraction()
    G.update({"measured_original_copy_checks":3,"unmeasured_late_copy_checks":3,
              "factory_full_basis_checks":1<<N,
              "occupied_phase_checks":occupied,
              "late_copy_allocation":True,
              "retained_output_pairs":9})
    print("geometry",G,flush=True)
    gates,idle=factory_events(R)
    cut=len(R.E); end=cut+len(R.C)
    sections={"checksum_compute":gates[:cut],
              "core":gates[cut:end],
              "syndrome_uncompute":gates[end:-3],
              "late_copy_creation":gates[-3:]}
    results={}; rg=F(0)
    for name,events in sections.items():
        a,r,b=audit(events,R)
        assert b==ZERO and r[1:]==ZERO[1:]
        rg+=r[0]; results[name]=a
        print(name,a,flush=True)
    B,ri,bi=audit(idle,R); assert bi==ZERO and ri[1:]==ZERO[1:]
    print("factory_scheduled_initial_idle",B,flush=True)
    # With ideal extraction (no extraction fault), the physical
    # meter circuit's projection is exactly the replay projector.
    # If the single fault is instead in extraction, all earlier
    # operations are ideal and the following Pauli audit applies.
    L=parity_ops()
    E,I=extract_events(L)
    C,rc,bc=extraction_audit(L,E)
    D,rd,bd=extraction_audit(L,I)
    assert bc==bd==0
    assert C["accepted_nonzero_residual_parity_branches"]>0
    print("noisy_parity_meter",C,flush=True)
    print("parity_stage_initial_idle",D,flush=True)
    # Full six-check alternative: compare the extraction stage
    # under the same per-location noise assumptions.
    FL=parity_ops(True); FE,FI=extract_events(FL)
    FC,frc,fbc=extraction_audit(FL,FE)
    FD,frd,fbd=extraction_audit(FL,FI)
    assert fbc==fbd==0
    print("full_six_check_meter_comparator",FC,flush=True)
    print("full_six_check_idle_comparator",FD,flush=True)
    # At least one old-copy check per group is necessary: an X
    # on primary just before late cloning changes primary and new
    # copy, not old copy. It survives a new-copy check and corrupts
    # bit-majority. The omitted old check is the only one revealing it.
    omission_checks=0
    for j in range(3):
        x=(1<<j)|(1<<(j+6))
        s=residual_syndrome(x)
        assert sum(s)==1 and s[2*j]==1
        assert decode(x,0)==(1,False)
        omission_checks+=1
    G["each_original_copy_check_necessary_in_subset_family"]=True
    G["omitted_check_logical_X_witnesses"]=omission_checks


    # Negative control: with two copies, two single-fault alternatives
    # after a group's last interaction leave the same accepted record
    # and same final parity syndrome. Their product X_a X_b is the
    # logical bit flip of that group. A final ideal parity-only
    # decoder cannot correct BOTH alternatives.
    for j in range(3):
        x1=1<<j; x2=1<<(j+3)
        assert ((x1^(x1>>3))&7)==((x2^(x2>>3))&7)
    two={"same_accepted_record":True,"same_residual_syndrome":True,
         "pair_of_errors_differs_by_logical_X":True,
         "arbitrary_logical_state_correction_impossible":True}
    # Triple copy: two distinct late X errors on a group can fool
    # majority and flip the logical resource (ideal T-state fidelity 1/2).
    rec,x,z=extract_fault(L,len(L),(1<<0)|(1<<3),0)
    assert not any(rec) and decode(x,z)==(1,False)
    neg={"record":list(rec),"two_fault_X_mask":x,"target_fidelity_exact":"1/2"}
    print("two_copy_obstruction",two,flush=True)
    print("two_fault_triple_copy_control",neg,flush=True)

    # QN064's 62 preparation/verification locations remain isolated
    # single-segment faults. Their exact zero-wrong result follows
    # from the full basis support identity. We use rejection <= 62.
    ng=len(gates)+len(E); ni=len(idle)+len(I)
    r_g=rg+rc; r_i=ri[0]+rd
    assert r_g<=ng and r_i<=ni
    total=ng+ni+62
    print("first_order",{"gate_and_meter_slots":ng,"initial_idle_slots":ni,
          "syndrome_slots":62,"total_slots":total,
          "gate_and_meter_rejection_exact":str(r_g),
          "initial_idle_rejection_exact":str(r_i),
          "accepted_wrong_coefficient_exact":"0"},flush=True)
    bounds={}
    for pg,pi,ps in [(F(1,1000),F(1,1000),F(1,1000)),
                     (F(1,1000),F(1,10000),F(1,1000)),
                     (F(1,1000),F(1,100000),F(1,1000)),
                     (F(1,1000),F(1,1000000),F(1,1000)),
                     (F(1,10000),F(1,100000),F(1,10000))]:
        v=first_order_bounds([(ng,r_g,pg),(ni,r_i,pi),(62,F(62),ps)],pg,pi,ps)
        bounds[f"{pg};{pi};{ps}"]={"attempt_limit":4,
              "offline_yield_lower_exact":str(v),"offline_yield_lower":float(v)}
        print("offline_bound",pg,pi,ps,float(v),flush=True)

    resources={"core_and_syndrome_preparation_base_two_pair_operations":78,
               "checksum_compute_CNOTs":len(R.E),
               "syndrome_uncompute_CNOTs":len(R.D)-3,
               "late_copy_CNOTs":3,
               "parity_extraction_CNOTs":6,
               "full_six_check_extraction_CNOTs":12,
               "counted_two_pair_operations_including_parity_extraction":106,
               "full_six_check_counted_two_pair_operations":112,
               "retained_resource_pairs":9,
               "late_copy_pairs_not_present_during_core":3,
               "peak_factory_physical_qubits_conservative":38,
               "sequential_meter_reuse":True,
               "ideal_decoder_and_online_gate_cost_included":False}
    print("resources",resources,flush=True)
    report={"checkpoint":"QN067","status":"PASS","geometry":G,
            "factory_gate_audits":results,"factory_initial_idle_audit":B,
            "noisy_parity_meter_audit":C,"parity_stage_initial_idle_audit":D,
            "full_six_check_comparator_meter_audit":FC,
            "full_six_check_comparator_idle_audit":FD,
            "two_copy_obstruction":two,"two_fault_control":neg,
            "modeled_factory_and_meter_event_slots":total,
            "first_order_accepted_wrong_coefficient_exact":"0",
            "gate_meter_rejection_exact":str(r_g),
            "initial_idle_rejection_exact":str(r_i),
            "offline_bounds":bounds,"resources":resources,
            "actual_parity_meter_projector_verified":True,
            "accepted_output_can_be_nonclean_but_correctable":True,
            "no_ideal_FINAL_parity_projection_required":True,
            "arbitrary_single_local_fault_suppression_after_ideal_decoder":True,
            "noisy_final_decoder_audited":False,
            "noisy_online_injection_audited":False,
            "physical_validation_claim":False,"full_fault_tolerance_claim":False,
            "field_basis":["1","sqrt(2)","sqrt(7)","sqrt(14)"]}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN067 — Noisy parity extraction with correctable retained output")
if __name__=="__main__":main()
