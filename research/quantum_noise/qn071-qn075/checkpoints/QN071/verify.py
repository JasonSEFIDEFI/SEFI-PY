"""QN071: explicit pair-level syndrome recovery for the QN067-070 code.

Nine inner protected pairs, three triples; X stabilizers have weight 6.
Direct two-CNOT ZZ checks and verified six-pair cat X checks. The
cat star preparation is ordered; search single parity-check choices.
Repeat COMPLETE syndrome rounds until two consecutive records agree
(max four); retry a rejected cat once before coupling it to the data.

Model: single arbitrary nonidentity local Pauli after each modeled
pair init, H, CNOT, feedback, or idle; a classical bit flip at readout.
Tracked ideal Pauli/stabilizer reference, no dense physical Hilbert
space. All ancilla and data idle locations in the specified sequential
clock schedule counted. One fault on clean input OR a correctable
input with fault-free recovery, NOT both. Correctability of residual
errors is assessed by an ideal analysis decoder. No physical
two-qubit-pair compilation, leakage or general coherent noise claim.
"""
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
import json

G=tuple((j,j+3,j+6) for j in range(3))
GM=tuple(sum(1<<q for q in g) for g in G)
DATA=511
CAT=tuple(range(9,15))
METER=15
ZS=tuple((j,j+k) for j in range(3) for k in (3,6))
XS=(G[0]+G[1],G[0]+G[2])
def parity(x): return x.bit_count()%2
def rep(x): return x|(x<<3)|(x<<6)
def maj(x):return sum(((x&g).bit_count()>=2)<<j for j,g in enumerate(GM))
def zg(z):return sum(parity(z&g)<<j for j,g in enumerate(GM))
def logical(x,z):return parity(maj(x)),int(zg(z).bit_count()>=2)
def stabilizer(x,z):return x==rep(maj(x)) and parity(maj(x))==0 and zg(z)==0
def syndrome(x,z):
    return tuple(((x>>a)^(x>>b))&1 for a,b in ZS)+tuple(
        parity(z & sum(1<<q for q in s)) for s in XS)
def correction(s):
    x=z=0
    for j in range(3):
        a,b=s[2*j:2*j+2]
        pos={(0,0):None,(1,1):j,(1,0):j+3,(0,1):j+6}[a,b]
        if pos is not None:x|=1<<pos
    a,b=s[6:]
    pos={(0,0):None,(1,1):0,(1,0):1,(0,1):2}[a,b]
    if pos is not None:z|=1<<pos
    return x,z
def cnot(x,z,c,t):
    if x>>c&1:x^=1<<t
    if z>>t&1:z^=1<<c
    return x,z
def had(x,z,q):
    b=(x^z)&(1<<q)
    return x^b,z^b
@lru_cache(None)
def paulis(qs):
    out=[]
    for kinds in product("IXYZ",repeat=len(qs)):
        if all(k=="I" for k in kinds):continue
        x=sum(1<<q for q,k in zip(qs,kinds) if k in ("X","Y"))
        z=sum(1<<q for q,k in zip(qs,kinds) if k in ("Z","Y"))
        out.append((x,z,0))
    return tuple(out)
READ=((0,0,1),)

def geometry():
    # Codewords: uniform over rep(a), parity(a)=logical bit.
    # X stabilizers permute the four words in each logical column;
    # ZZ stabilizers have eigenvalue +1 on every word.
    n=0
    for a in range(8):
        w=rep(a)
        for p,q in ZS:
            assert ((w>>p)^(w>>q))&1==0;n+=1
        for s in XS:
            v=w^sum(1<<q for q in s)
            assert v==rep(maj(v)) and parity(maj(v))==parity(a);n+=1
    # Ancilla cat X-basis outcomes induce (I+(-1)^parity S)/sqrt(128).
    # On a +1 eigenstate exactly 32 even words have p=1/32.
    for raw in range(64):
        amp=1+(-1)**parity(raw)
        assert F(amp*amp,128)==(F(1,32) if not parity(raw) else 0)
    assert sum(F((1+(-1)**parity(raw))**2,128) for raw in range(64))==1
    # The cat relative-Z verifier preserves both occupied words.
    for a,b in combinations(range(6),2):
        for w in (0,63):assert ((w>>a)^(w>>b))&1==0
    # Full QN068 incoming error family; exact fault-free correction.
    X=[x for x in range(512) if maj(x)==0]
    Z=[z for z in range(512) if zg(z).bit_count()<=1]
    for x,z in product(X,Z):
        a,b=correction(syndrome(x,z))
        assert stabilizer(x^a,z^b)
    return {"code_stabilizer_word_checks":n,
            "cat_X_measurement_record_checks":64,
            "each_ideal_even_cat_record_probability":"1/32",
            "correctable_input_family_size":len(X)*len(Z),
            "exact_syndrome_correction_checks":len(X)*len(Z)}

def cat_search():
    # All local X masks that can remain after star preparation
    # with one Pauli fault. Z does not spread to data from a control.
    # Include one-site X at every boundary (even inactive overapprox);
    # include all two-site X patterns after each actual CNOT.
    L=tuple((0,j) for j in range(1,6))
    masks=set()
    def tail(x,k):
        for c,t in L[k:]:
            if x>>c&1:x^=1<<t
        return x
    for k in range(6):
        for q in range(6):masks.add(tail(1<<q,k))
    for k,(c,t) in enumerate(L,1):
        for x in (1<<c,1<<t,(1<<c)|(1<<t)):masks.add(tail(x,k))
    harmful={x for x in masks if min(x.bit_count(),(x^63).bit_count())>1}
    assert harmful
    valid=[];counts={}
    for a,b in combinations(range(6),2):
        rem=[x for x in harmful if ((x>>a)^(x>>b))&1==0]
        counts[f"{a},{b}"]=len(rem)
        if not rem:valid.append((a,b))
    assert (0,1) in valid
    return {"star_preparation_distinct_single_fault_X_masks":len(masks),
            "harmful_masks_without_check":sorted(harmful),
            "single_parity_checks_tested":15,
            "valid_single_checks":[list(q) for q in valid],
            "unrejected_harmful_mask_count_by_check":counts,
            "minimum_checks_in_static_relative_parity_family":1,
            "selected_check":[0,1]}

class Machine:
    def __init__(self,check,initial=(0,0),fault=None,record=False):
        self.check=check;self.x,self.z=initial;self.fault=fault
        self.record=record;self.slots=[];self.n=0;self.injected=False
        self.active=set(range(9));self.count=Counter()
        self.history=[];self.rejected=0;self.rounds=0;self.max_active=9
        self.gate_counts=Counter()
        for q in range(9):self.event("initial",(q,))
    def event(self,kind,qs):
        self.n+=1
        cat="idle" if kind in ("idle","initial") else "gate"
        self.count[cat]+=1
        if self.record:
            self.slots.append((kind,qs))
        if self.fault is not None and self.n==self.fault[0]:
            x,z,b=self.fault[1]
            assert (x,z,b) in (READ if kind=="readout" else paulis(qs))
            self.x^=x;self.z^=z;self.injected=True
            return b
        return 0
    def after(self,kind,qs):
        self.gate_counts[kind]+=1
        bit=self.event(kind,qs)
        for q in sorted(self.active.difference(qs)):self.event("idle",(q,))
        return bit
    def prep(self,q):
        assert q not in self.active
        self.active.add(q);self.max_active=max(self.max_active,len(self.active))
        self.x&=~(1<<q);self.z&=~(1<<q)
        self.after("prep",(q,))
    def h(self,q):
        assert q in self.active
        self.x,self.z=had(self.x,self.z,q);self.after("H",(q,))
    def cn(self,c,t):
        assert c in self.active and t in self.active
        self.x,self.z=cnot(self.x,self.z,c,t);self.after("CNOT",(c,t))
    def measure(self,q,basis):
        assert q in self.active
        # Destructive measurement ideal-reference outcome is represented
        # as zero. For cat-X, only parity is used, so actual random
        # individual ideal bits may be dropped (ideal parity is zero).
        v=((self.x if basis=="Z" else self.z)>>q)&1
        flip=self.event("readout",(q,))
        self.gate_counts["readout"]+=1
        self.active.remove(q);self.x&=~(1<<q);self.z&=~(1<<q)
        for j in sorted(self.active):self.event("idle",(j,))
        return v^flip
    def zz(self,a,b):
        self.prep(METER);self.cn(a,METER);self.cn(b,METER)
        return self.measure(METER,"Z")
    def cat(self,s):
        for attempt in range(2):
            for q in CAT:self.prep(q)
            self.h(CAT[0])
            for q in CAT[1:]:self.cn(CAT[0],q)
            reject=0
            for a,b in self.check:
                reject|=self.zz(CAT[a],CAT[b])
            if reject:
                self.rejected+=1
                for q in CAT:self.measure(q,"Z")
                continue
            for q,t in zip(CAT,s):self.cn(q,t)
            result=0
            for q in CAT:result^=self.measure(q,"X")
            return result
        return None
    def round(self):
        z=tuple(self.zz(a,b) for a,b in ZS);x=[]
        for s in XS:
            v=self.cat(s)
            if v is None:return None
            x.append(v)
        return z+tuple(x)
    def run(self):
        last=None
        for r in range(1,5):
            s=self.round();self.rounds=r
            if s is None:return False
            self.history.append(s)
            if s==last:
                a,b=correction(s)
                # Actual syndrome-conditioned Pauli feedback gates.
                for q in range(9):
                    if (a|b)>>q&1:
                        if a>>q&1:self.x^=1<<q
                        if b>>q&1:self.z^=1<<q
                        self.after("feedback",(q,))
                return True
            last=s
        return False
    def result(self):return logical(self.x&DATA,self.z&DATA)

def simulate(check,initial=(0,0),fault=None,record=False):
    m=Machine(check,initial,fault,record)
    ok=m.run()
    if fault is not None:assert m.injected
    return ok,m

def abstract_round_check():
    # One arbitrary corrupted complete round, clean syndromes
    # before/after it. Two consecutive equal records must identify
    # one of the two clean syndromes; four rounds suffice.
    n=0
    for post,bad,k in product(range(256),range(256),range(4)):
        words=[0 if i<k else bad if i==k else post for i in range(4)]
        chosen=next((words[i] for i in range(1,4) if words[i]==words[i-1]),None)
        assert chosen is not None and chosen in (0,post)
        n+=1
    return n

def bound(base,paths,pg,pi):
    """All zero- and one-event paths, disjoint even with adaptive
    retry and stopping. Path probability uses its own executed
    gate/idle counts. Higher-event histories are not claimed safe.
    Uniform branch model conditional on a failed location."""
    groups={"gate":pg,"idle":pi}
    weights={}
    def p0(g,i):
        key=g,i
        if key not in weights:weights[key]=(1-pg)**g*(1-pi)**i
        return weights[key]
    val=p0(base.count["gate"],base.count["idle"])
    for (g,i,kind),w in paths.items():
        p=groups[kind]
        val+=w*p0(g,i)*p/(1-p)
    assert 0<=val<=1
    short=F((val*10**18)//1,10**18)
    return {"good_output_after_ideal_decoder_lower_exact":str(short),
            "good_output_after_ideal_decoder_lower":float(short)}

def audit(name,check,require=True):
    ok,base=simulate(check,record=True)
    assert ok and base.rounds==2 and base.result()==(0,0)
    input_checks=0
    for q,kind in product(range(9),("X","Y","Z")):
        a=1<<q if kind in ("X","Y") else 0
        b=1<<q if kind in ("Z","Y") else 0
        ok,m=simulate(check,(a,b))
        assert ok and stabilizer(m.x&DATA,m.z&DATA)
        input_checks+=1
    count=bad=unclean=retry=0;rounds=Counter();paths=defaultdict(F)
    first=None
    for i,(kind,qs) in enumerate(base.slots,1):
        opts=READ if kind=="readout" else paulis(qs)
        group="idle" if kind in ("initial","idle") else "gate"
        for fault in opts:
            ok,m=simulate(check,fault=(i,fault))
            count+=1
            wrong=(not ok or m.result()!=(0,0))
            if wrong:
                bad+=1
                if first is None:first={"slot":i,"location":kind,"qubits":list(qs),
                    "Pauli_X_mask":fault[0],"Pauli_Z_mask":fault[1],
                    "readout_flip":fault[2],"accepted":ok,
                    "residual_X_mask":m.x&DATA,"residual_Z_mask":m.z&DATA,
                    "logical_error":list(m.result()),"syndrome_records":[list(s) for s in m.history]}
                if require:raise AssertionError(first)
                # For the zero-check comparator only a counterexample
                # is required; no incomplete audit presented as exhaustive.
                return {"status":"REJECTED","first_witness":first,
                        "branches_searched_before_counterexample":count}
            else:
                if not stabilizer(m.x&DATA,m.z&DATA):unclean+=1
                if m.rejected:retry+=1
                rounds[m.rounds]+=1
                paths[(m.count["gate"],m.count["idle"],group)]+=F(1,len(opts))
    assert not bad and sum(paths.values())==len(base.slots)
    probs={}
    for p,i in (("1/10000","1/1000000"),("1/1000","1/100000"),
                ("1/1000","1/1000")):
        probs[p+";"+i]=bound(base,paths,F(p),F(i))
    result={"status":"CERTIFIED_SINGLE_FAULT_MODEL",
            "clean_schedule_gate_slots":base.count["gate"],
            "clean_schedule_initial_idle_slots":base.count["idle"],
            "clean_schedule_total_slots":len(base.slots),
            "clean_schedule_pair_CNOTs":base.gate_counts["CNOT"],
            "clean_schedule_pair_H":base.gate_counts["H"],
            "clean_schedule_pair_preparations":base.gate_counts["prep"],
            "clean_schedule_pair_readouts":base.gate_counts["readout"],
            "peak_simultaneously_live_pairs":base.max_active,
            "physical_qubits_at_peak_pair_encoding":2*base.max_active,
            "fault_free_single_input_Pauli_checks":input_checks,
            "single_fault_branches_replayed":count,
            "harmful_or_aborted_single_fault_branches":bad,
            "accepted_correctable_nonstabilizer_residual_branches":unclean,
            "single_fault_cat_retries":retry,
            "round_count_histogram":dict(sorted(rounds.items())),
            "zero_and_one_event_path_probability_lower_bounds":probs,
            "distinct_adaptive_path_count_classes":len(paths),
            "fault_scope":"one location on clean input, or correctable input with no circuit fault"}
    return result

def main():
    g=geometry();print("geometry",g,flush=True)
    s=cat_search();print("cat_checksum_search",s,flush=True)
    a=abstract_round_check();print("abstract_record_sequences",a,flush=True)
    one=audit("one",((0,1),));print("one_check",one,flush=True)
    full=audit("full",tuple((0,j) for j in range(1,6)));print("full_five_checks",full,flush=True)
    zero=audit("zero",(),False);print("no_check_control",zero,flush=True)
    assert zero["status"]=="REJECTED"
    assert one["accepted_correctable_nonstabilizer_residual_branches"]>0
    x=one["clean_schedule_pair_CNOTs"];y=full["clean_schedule_pair_CNOTs"]
    assert (x,y)==(76,108)
    resource={"one_check_pair_CNOTs":x,"full_check_pair_CNOTs":y,
              "pair_CNOT_reduction_exact":str(F(y-x,y)),
              "pair_CNOT_reduction_percent":100*(y-x)/y,
              "one_check_location_reduction_percent":100*(1-one["clean_schedule_total_slots"]/full["clean_schedule_total_slots"]),
              "cat_check_family_minimum_certified":True,
              "global_syndrome_circuit_minimality_claim":False}
    print("resource_comparison",resource,flush=True)
    report={"checkpoint":"QN071","status":"PASS","geometry":g,"cat_checksum_search":s,
            "abstract_round_sequences_verified":a,"one_check":one,"full_comparator":full,
            "no_check_negative_control":zero,"resource_comparison":resource,
            "actual_pair_level_ancilla_preparation_and_readout_faults":True,
            "explicit_idle_slots_in_sequential_schedule":True,
            "actual_syndrome_conditioned_pair_Pauli_feedback":True,
            "single_fault_input_and_circuit_simultaneous_claim":False,
            "ideal_analysis_decoder_used_for_residual_correctability":True,
            "noisy_decoder_composed_with_QN070_claim":False,
            "full_physical_pair_compilation_claim":False,
            "physical_validation_claim":False}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN071 — Ordered-cat fault-protected syndrome recovery")
if __name__=="__main__":main()
