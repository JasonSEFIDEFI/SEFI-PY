"""QN068: decoder-free encoded phase injection, with a logical S frame.
The resource and data each use 3 groups of 3 encoded pairs (Shor-type
concatenated repetition). No physical decoding or S correction is
performed. The mathematical ideal decoder is used ONLY to certify
the logical channel and the residual correctable error subspace.

Fault model: initially clean blocks except one modeled input error
family, or one arbitrary local Pauli event at an online CNOT/idle/
input location or one classical measurement flip. No noisy recovery,
general Clifford-frame execution, or physical compilation claim.

All phase/channel certificates exact (integer roots of unity/Fraction).
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from functools import lru_cache
from math import comb
from pathlib import Path
import json

N=9
MASK=(1<<N)-1
GROUPS=tuple((1<<j)|(1<<(j+3))|(1<<(j+6)) for j in range(3))
def parity(x): return x.bit_count()%2
def rep(x): return x|(x<<3)|(x<<6)
def majority(x): return sum(((x&g).bit_count()>=2)<<j for j,g in enumerate(GROUPS))
def zgroups(z): return sum(parity(z&g)<<j for j,g in enumerate(GROUPS))
def corr(z): return z if z.bit_count()<=1 else z^7
def floor18(x): return F((x*10**18)//1,10**18)

# A Pauli (x,z) on a block has ideal repetition decoder action
# X_L^parity(majority(x)) Z_L^[weight(zgroups(z))>=2].
# Nonidentity physical syndrome remains in the syndrome registers.
def logical(x,z): return parity(majority(x)), zgroups(z).bit_count()>=2

# Online CNOT transforms Pauli masks under conjugation.
# For branch computations global Pauli phases have no effect.
def CNOT(x,z,c,t):
    if x>>c&1: x^=1<<t
    if z>>t&1: z^=1<<c
    return x,z

def paulis(qs):
    for ks in product("IXYZ",repeat=len(qs)):
        if all(k=="I" for k in ks):continue
        x=z=0
        for j,k in zip(qs,ks):
            if k in "XY": x|=1<<j
            if k in "ZY": z|=1<<j
        yield x,z

def propagate(x,z,L):
    for c,t in L: x,z=CNOT(x,z,c,t)
    return x,z

# Final fault representation: (data X, data Z, resource X/readout
# flip, resource Z). Resource Z only contributes a global phase
# per measured word after propagation through the CNOTs.
# For pre-CNOT errors it MUST first propagate onto the data.
def split(x,z,flip=0):
    return x&MASK,z&MASK,(x>>9)^flip,z>>9

def join_error(a,b): return tuple(x^y for x,y in zip(a,b))

def input_resource(x,z):
    return split(*propagate(x<<9,z<<9,[(j,j+9) for j in range(9)]))
def input_data(x,z):
    return split(*propagate(x,z,[(j,j+9) for j in range(9)]))

def branch_phase(e,a,c):
    """Exact phase and logical output for one encoded data word a
    and ideal resource observation c after ideal analysis decoder.
    Before errors, amplitude exponent equals parity(a XOR c).
    Actual raw Z readout is rep(c) XOR resource-X/readout mask.
    """
    xd,zd,xr,zr=e
    m=parity(majority(rep(c)^xr))
    xg=majority(xd)
    zg=zgroups(zd)
    aa=a^xg
    # Ideal phase correction chosen from the syndrome (two
    # complementary phase masks share syndrome).
    ex=(parity(a^c)+4*parity(zd&rep(a))+4*parity(zr&rep(c))
        +4*parity(corr(zg)&aa)+2*m*parity(aa))%8
    return parity(aa),ex,m

@lru_cache(maxsize=None)
def audit_error(e):
    # Check the exact word-by-word logical Kraus action.
    # For each logical input b and measured c, all 4 data words
    # of that parity must retain the same amp phase (after decoder).
    # Actual branch magnitude is 1/sqrt(8), and is independent of b.
    # The two basis columns therefore certify arbitrary references.
    dd,zz,rx,rz=e
    flip,phase=logical(dd,zz)
    scores=[]
    for c in range(8):
        columns=[]
        for b in (0,1):
            out=set()
            for a in range(8):
                if parity(a)==b:
                    o,t,m=branch_phase(e,a,c);out.add((o,t))
            assert len(out)==1
            columns.append(next(iter(out)))
        (o0,t0),(o1,t1)=columns
        assert o0==flip and o1==(1^flip)
        if flip: score=F(0)
        else:
            # Entanglement fidelity relative to ideal logical T.
            d=(t1-t0-1)%8
            assert d%2==0
            score={0:F(1),2:F(1,2),4:F(0),6:F(1,2)}[d]
        scores.append(score)
    return sum(scores)/8

def unitary_ideal():
    L=[(j,j+9) for j in range(9)]
    checks=0
    for a,b in product(range(8),repeat=2):
        w=rep(a)|(rep(b)<<9)
        for c,t in L:
            if w>>c&1:w^=1<<t
        assert w==rep(a)|(rep(a^b)<<9)
        # Logical CNOT action on basis pairs.
        assert parity(a^b)==parity(a)^parity(b)
        checks+=1
    assert audit_error((0,0,0,0))==1
    # Each of 8 raw ideal group outcomes is a scaled T branch
    # after frame S^m, with phase zeta^m independent of input.
    for a,c in product(range(8),repeat=2):
        o,t,m=branch_phase((0,0,0,0),a,c)
        assert o==parity(a) and t==(parity(a)+parity(c))%8
    return {"transversal_basis_checks":checks,
            "exact_logical_T_branch_phase_checks":64,
            "ideal_raw_measurement_outcomes":8,
            "each_ideal_outcome_probability_exact":"1/8",
            "logical_branch_map":"zeta^m T / sqrt(8)",
            "reference_system_valid_by_identical_basis_branch_scalar":True}

def correctable_families():
    # Full correctable Pauli span relevant to retained QN067 output.
    # Inner X mask <=1 per group, outer phase parity <=1 group.
    # This is broader than just weight-one physical errors.
    X=[x for x in range(512) if majority(x)==0]
    Z=[z for z in range(512) if zgroups(z).bit_count()<=1]
    assert len(X)==64 and len(Z)==256
    for x,z in product(X,Z):
        assert audit_error(input_resource(x,z))==1
        assert audit_error(input_data(x,z))==1
    return {"correctable_X_masks":len(X),"correctable_Z_masks":len(Z),
            "resource_input_Pauli_branches":len(X)*len(Z),
            "data_input_Pauli_branches":len(X)*len(Z),
            "all_accepted_logical_branch_fidelities_exact":"1",
            "single_block_fault_contract":True,
            "coherent_Kraus_span_valid_by_linearity_and_ideal_syndrome_decoder":True}

def event(qs,L=()):
    return tuple(split(*propagate(x,z,L)) for x,z in paulis(qs))

def readout(j):return ((0,0,1<<j,0),)

def slots_parallel():
    L=[(j,j+9) for j in range(9)]
    E=[]
    # 18 input Pauli slots, 9 disjoint simultaneous CNOTs,
    # nine readouts and 9 idle data slots while reading resource.
    E += [event((j,),L) for j in range(18)]
    E += [event((c,t)) for c,t in L]
    E += [readout(j) for j in range(9)]
    E += [event((j,)) for j in range(9)]
    assert len(E)==45
    return E

def slots_sequential():
    L=[(j,j+9) for j in range(9)]
    E=[event((j,),L) for j in range(18)]
    for k,(c,t) in enumerate(L,1):
        E.append(event((c,t),L[k:]))
        E.extend(event((j,),L[k:]) for j in range(18) if j not in (c,t))
    # Data remain encoded throughout sequential destructive readout;
    # still-live resource pairs may incur idle faults.
    for j in range(9):
        E.append(readout(j))
        E.extend(event((k,)) for k in range(9))
        E.extend(event((k+9,)) for k in range(j+1,9))
    assert len(E)==297
    return E

def audit_slots(E):
    bad=F(0); count=0
    for row in E:
        for e in row:
            f=audit_error(e)
            bad+=(1-f)/len(row); count+=1
            assert f==1
    assert bad==0
    return {"slots":len(E),"branches":count,
            "first_order_infidelity_exact":str(bad)}

def fast_fidelity(e):
    # Independent shortcut from derived syndrome/phase relation.
    # For any X mask, group-wise majority of rep(c)^X equals
    # c XOR majority(X), so logical frame flip is independent of c.
    dx,dz,rx,rz=e
    lx,lz=logical(dx,dz)
    if lx:return F(0)
    if parity(majority(rx)):return F(1,2)
    return F(0 if lz else 1)

def pair_coefficient(E):
    # Exactly two failed locations; branches equiprobable
    # within their respective Pauli or readout event.
    # Group identical slot distributions to avoid redundant work.
    counts=Counter(tuple(sorted(row)) for row in E)
    items=list(counts.items())
    c2=F(0); pairs=0; distinct_pairs=0
    sample=0
    for i,(A,na) in enumerate(items):
        for j in range(i,len(items)):
            B,nb=items[j]
            mult=comb(na,2) if i==j else na*nb
            if not mult:continue
            f=F(0)
            for a,b in product(A,B):
                e=join_error(a,b)
                q=fast_fidelity(e)
                if sample<512 and distinct_pairs%7==0:
                    assert q==audit_error(e); sample+=1
                f+=1-q
                distinct_pairs+=1
            c2+=mult*f/(len(A)*len(B))
            pairs+=mult
    assert pairs==comb(len(E),2) and c2>0
    return {"exact_two_event_infidelity_coefficient":str(c2),
            "coefficient_numeric":float(c2),
            "location_pairs":pairs,
            "distinct_slot_distributions":len(items),
            "shortcut_crosschecks":sample}

def finite_bounds(n,c2,p):
    two=c2*p*p*(1-p)**(n-2)
    tail=1-(1-p)**n-n*p*(1-p)**(n-1)-comb(n,2)*p*p*(1-p)**(n-2)
    assert tail>=0
    low=floor18(max(F(0),1-two-tail))
    up=1-two
    # Upper is returned as a short upward-rounded rational.
    upper=1-floor18(1-up)
    return {"infidelity_lower_exact":str(floor18(two)),
            "fidelity_lower_exact":str(low),"fidelity_lower":float(low),
            "fidelity_upper_exact":str(upper),"fidelity_upper":float(upper)}

def omitted_transversal_control():
    # Omitting a gate within a group makes the raw readout
    # dependent on the data bit. Check ideal product basis:
    # all three target copies no longer agree for some input.
    # This is a syndrome-leakage witness, NOT a global minimality
    # proof over alternative decoder/injection designs.
    cases=0
    for j in range(9):
        witness=False
        for a,b in product(range(8),repeat=2):
            y=rep(b)^(rep(a)&(MASK^(1<<j)))
            if y!=rep(majority(y)): witness=True
        assert witness;cases+=1
    return {"single_omitted_CNOT_syndrome_leakage_controls":cases,
            "global_gate_count_optimality_claim":False}

def main():
    G=unitary_ideal()
    print("geometry",G,flush=True)
    FAM=correctable_families()
    print("input_error_contract",FAM,flush=True)
    seq=slots_sequential(); par=slots_parallel()
    results={}
    for k,E in (("parallel",par),("sequential",seq)):
        s=audit_slots(E); c=pair_coefficient(E); s.update(c)
        print(k,s,flush=True)
        c2=F(c["exact_two_event_infidelity_coefficient"])
        s["finite_probability_bounds"]={}
        for p in map(F,("1/10000","1/1000","1/100")):
            r=finite_bounds(len(E),c2,p)
            s["finite_probability_bounds"][str(p)]=r
            print("bound",k,p,r["fidelity_lower"],r["fidelity_upper"],flush=True)
        results[k]=s
    # Two individually correctable incoming errors in the
    # SAME inner group can combine in target measurement and
    # select the wrong logical S-frame. This is an exact failure.
    e=join_error(input_data(1,0),input_resource(1<<3,0))
    assert audit_error(e)==F(1,2)
    double={"data_input_X_mask":1,"resource_input_X_mask":1<<3,
            "each_individually_correctable":True,
            "combined_entanglement_fidelity_exact":"1/2"}
    print("simultaneous_input_error_control",double,flush=True)
    # Without the S byproduct frame, half the ideal branch
    # outcomes implement T-dagger rather than T. Average
    # entanglement fidelity = (1 + 1/2)/2.
    assert sum(parity(c) for c in range(8))==4
    noframe={"ideal_average_entanglement_fidelity_without_S_frame_exact":"3/4"}
    print("untracked_frame_control",noframe,flush=True)
    omission=omitted_transversal_control()
    resources={"resource_pairs":9,"data_pairs":9,
               "online_peak_physical_qubits":36,
               "online_pair_CNOTs":9,
               "destructive_pair_Z_readouts":9,
               "physical_decoding_gates":0,
               "physical_S_feedback_gates":0,
               "logical_S_frame_bit":1,
               "parallel_CNOT_layers":1,
               "parallel_readout_layers":1,
               "parallel_hardware_connectivity_assumed":True,
               "pair_level_not_full_physical_compilation":True}
    print("resources",resources,flush=True)
    report={"checkpoint":"QN068","status":"PASS","geometry":G,
            "input_error_contract":FAM,"online_fault_models":results,
            "two_input_fault_negative_control":double,
            "untracked_frame_control":noframe,"omission_control":omission,
            "resources":resources,
            "QN067_error_span_consumed_without_physical_decode":True,
            "ideal_final_decoder_used_only_for_logical_channel_certificate":True,
            "noisy_decoder_or_repeated_T_frame_propagation_certified":False,
            "fault_model_includes_full_physical_pair_gate_compilation":False,
            "physical_validation_claim":False,"global_fault_tolerance_claim":False}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN068 — Direct encoded phase injection and logical frame")
if __name__=="__main__": main()
