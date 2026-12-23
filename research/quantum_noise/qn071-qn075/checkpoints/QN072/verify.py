"""QN072: sector-selective syndrome recovery with a zero-record fast path.

Uses the same ordered-cat extraction primitives and Pauli-location model
as QN071 (source SHA256 ac05bede672474ccd3b24b52bcee51e8d26a0939451e6efc7727a0ad82b75637).
A full first round measures eight syndrome bits. The four sectors are
three independent inner X-correction syndromes and one outer Z-correction
syndrome, each of width two. Reverify ONLY initially nonzero sectors,
using zero or agreement as the stop rule. Compare with QN071's two-full-
round policy, a global zero-fast-path policy, and unverified one-shot.

One circuit fault on clean input OR a correctable incoming error with
fault-free extraction. Includes adaptive retries, explicit pair-level
feedback and idle slots. Residual logical action uses ideal analysis
decoder; no noisy composition, leakage, or full physical cost claim.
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


class Adaptive(Machine):
    def __init__(self,policy,initial=(0,0),fault=None,record=False):
        super().__init__(((0,1),),initial,fault,record)
        self.policy=policy
        self.sector_records=[]
        self.sector_queries=0
        self.full_rounds=0
        self.chosen=None
    def finish(self,s):
        self.chosen=tuple(s)
        a,b=correction(s)
        for q in range(9):
            if (a|b)>>q&1:
                if a>>q&1:self.x^=1<<q
                if b>>q&1:self.z^=1<<q
                self.after("feedback",(q,))
        return True
    def full(self):
        self.full_rounds+=1
        s=self.round()
        if s is not None:self.history.append(s)
        return s
    def sector(self,k):
        self.sector_queries+=1
        if k<3:
            s=tuple(self.zz(a,b) for a,b in ZS[2*k:2*k+2])
        else:
            v=[]
            for support in XS:
                b=self.cat(support)
                if b is None:return None
                v.append(b)
            s=tuple(v)
        self.sector_records.append((k,s))
        return s
    def run(self):
        s=self.full()
        if s is None:return False
        if self.policy=="ONE_SHOT":return self.finish(s)
        if self.policy=="SECTOR":
            chosen=[0]*8
            for k in range(4):
                last=s[2*k:2*k+2]
                if not any(last):continue
                # At most two additional queries for this sector.
                # Under the single-fault contract, a nonzero first
                # record on clean input implies the fault already
                # occurred. For clean faulty-input recovery all
                # records are stable. On other histories abort if no
                # local agreement or zero occurs by the budget.
                for _ in range(2):
                    v=self.sector(k)
                    if v is None:return False
                    if not any(v):
                        break
                    if v==last:
                        chosen[2*k:2*k+2]=v;break
                    last=v
                else:return False
            return self.finish(tuple(chosen))
        # QN071 full-repeat or global zero-fast-path.
        if self.policy=="ZERO_GLOBAL" and not any(s):
            return self.finish(s)
        last=s
        for _ in range(3):
            s=self.full()
            if s is None:return False
            if s==last or (self.policy=="ZERO_GLOBAL" and not any(s)):
                return self.finish(s)
            last=s
        return False

def simulate(policy,initial=(0,0),fault=None,record=False):
    m=Adaptive(policy,initial,fault,record)
    ok=m.run()
    if fault is not None:assert m.injected
    return ok,m

def sector_algebra():
    # Every subset of TRUE sector corrections preserves
    # correctability of an incoming error in the declared family.
    # This covers skipped initially-zero sectors after one fault.
    X=[x for x in range(512) if maj(x)==0]
    Z=[z for z in range(512) if zg(z).bit_count()<=1]
    check=0
    for x,z in product(X,Z):
        s=syndrome(x,z)
        for subset in range(16):
            chosen=tuple(v if subset>>(j//2)&1 else 0 for j,v in enumerate(s))
            a,b=correction(chosen)
            assert maj(x^a)==0 and zg(z^b).bit_count()<=1
            check+=1
    # All 256 possible true syndromes have a correctable
    # representative, and stabilizer-equivalent errors give the
    # same input-syndrome geometry and logical action.
    count=0
    for word in range(256):
        s=tuple(word>>j&1 for j in range(8))
        x,z=correction(s)
        assert syndrome(x,z)==s and logical(x,z)==(0,0)
        ok,m=simulate("SECTOR",(x,z))
        assert ok and stabilizer(m.x&DATA,m.z&DATA)
        count+=1
    return {"subset_correction_exact_checks":check,
            "fault_free_full_syndrome_circuit_replays":count,
            "sector_count":4,"bits_per_sector":2}

def pbound(base,paths,pg,pi):
    # Exact probabilities of fault-free and one-fault histories.
    # A path-dependent stopping time changes the number of slots;
    # use the actual counts for each audited path.
    weights={}
    def p0(g,i):
        key=g,i
        if key not in weights:weights[key]=(1-pg)**g*(1-pi)**i
        return weights[key]
    B=p0(base.count["gate"],base.count["idle"])
    C=B*base.gate_counts["CNOT"]
    D=F(0)
    for (g,i,kind,cn,dirty),w in paths.items():
        p=pi if kind=="idle" else pg
        prob=w*p0(g,i)*p/(1-p)
        B+=prob;C+=prob*cn
        if dirty:D+=prob
    assert 0<=D<=B<=1 and B>0
    lo=F((B*10**18)//1,10**18)
    # A conditional cost ON THE CERTIFIED HISTORIES only, not full
    # unconditional expected execution cost at nonzero fault rate.
    mean=C/B
    return {"good_output_lower_exact":str(lo),
            "good_output_lower":float(lo),
            "mean_pair_CNOTs_conditioned_on_zero_or_one_event":float(mean),
            "correctable_nonstabilizer_residual_mass_on_certified_histories_lower_exact":str(F((D*10**18)//1,10**18)),
            "correctable_nonstabilizer_residual_given_certified_history":float(D/B),
            "conditioned_mean_pair_CNOTs_lower_exact":str(F((mean*10**12)//1,10**12))}
def audit(policy,require=True):
    ok,base=simulate(policy,record=True)
    assert ok and base.result()==(0,0)
    cost={}
    for typ in ("X","Y","Z"):
        for q in range(9):
            x=1<<q if typ in ("X","Y") else 0
            z=1<<q if typ in ("Z","Y") else 0
            ok,m=simulate(policy,(x,z))
            assert ok and stabilizer(m.x&DATA,m.z&DATA)
            cost.setdefault(typ,[]).append(m.gate_counts["CNOT"])
    paths=defaultdict(F);hist=Counter();n=residual=retry=0;maxcn=0
    for idx,(kind,qs) in enumerate(base.slots,1):
        opts=READ if kind=="readout" else paulis(qs)
        group="idle" if kind in ("initial","idle") else "gate"
        for f in opts:
            ok,m=simulate(policy,fault=(idx,f));n+=1
            if not ok or m.result()!=(0,0):
                witness={"slot":idx,"operation":kind,"qubits":list(qs),
                         "fault":list(f),"accepted":ok,
                         "residual_error":[m.x&DATA,m.z&DATA],
                         "logical_error":list(m.result()),
                         "full_records":[list(s) for s in m.history],
                         "sector_records":[[k,list(s)] for k,s in m.sector_records]}
                if require:raise AssertionError((policy,witness))
                return {"status":"REJECTED","witness":witness,
                        "branches_searched_before_counterexample":n}
            dirty=not stabilizer(m.x&DATA,m.z&DATA)
            residual+=dirty;retry+=bool(m.rejected)
            cn=m.gate_counts["CNOT"];maxcn=max(maxcn,cn)
            paths[(m.count["gate"],m.count["idle"],group,cn,dirty)]+=F(1,len(opts))
            hist[str((m.full_rounds,m.sector_queries))]+=1
    assert sum(paths.values())==len(base.slots)
    bounds={}
    for pg,pi in (("1/10000","1/1000000"),("1/1000","1/100000"),("1/1000","1/1000")):
        bounds[pg+";"+pi]=pbound(base,paths,F(pg),F(pi))
    return {"status":"CERTIFIED_SINGLE_FAULT_MODEL",
            "clean_pair_CNOTs":base.gate_counts["CNOT"],
            "clean_gate_slots":base.count["gate"],
            "clean_initial_idle_slots":base.count["idle"],
            "clean_total_locations":len(base.slots),
            "single_fault_branches_replayed":n,
            "harmful_or_aborted_single_fault_branches":0,
            "correctable_nonstabilizer_residual_branches":residual,
            "single_fault_histories_with_cat_retry":retry,
            "maximum_pair_CNOTs_over_single_fault_histories":maxcn,
            "full_round_sector_query_histogram":dict(sorted(hist.items())),
            "fault_free_weight_one_input_pair_CNOTs":{k:{"min":min(v),"max":max(v),
                "mean_exact":str(F(sum(v),len(v)))} for k,v in cost.items()},
            "zero_one_fault_path_bounds":bounds}

def incoming_plus_fault_control():
    # A correctable incoming X and a second data X during actual
    # extraction can form an undetectable logical X. No theorem
    # combining both faults is claimed.
    ok,base=simulate("SECTOR",(1,0),record=True)
    assert ok and stabilizer(base.x&DATA,base.z&DATA)
    for idx,(kind,qs) in enumerate(base.slots,1):
        if kind!="idle" or qs!=(3,):continue
        ok,m=simulate("SECTOR",(1,0),fault=(idx,(1<<3,0,0)))
        if ok and m.result()!=(0,0):
            return {"incoming_X_mask":1,"extra_idle_X_mask":8,
                    "fault_slot":idx,"accepted":True,
                    "logical_error":list(m.result())}
    raise AssertionError("Expected two-fault negative control")

def main():
    g=geometry(); print("geometry",g,flush=True)
    a=sector_algebra(); print("sector_algebra",a,flush=True)
    res={}
    for policy in ("FULL","ZERO_GLOBAL","SECTOR"):
        r=audit(policy);res[policy]=r;print(policy,r,flush=True)
    one=audit("ONE_SHOT",False);print("one_shot_control",one,flush=True)
    assert one["status"]=="REJECTED"
    neg=incoming_plus_fault_control();print("incoming_plus_fault_control",neg,flush=True)
    full,zero,sec=(res[k] for k in ("FULL","ZERO_GLOBAL","SECTOR"))
    assert full["clean_pair_CNOTs"]==76 and full["single_fault_branches_replayed"]==6799
    assert sec["clean_pair_CNOTs"]==zero["clean_pair_CNOTs"]==38
    assert sec["single_fault_branches_replayed"]==zero["single_fault_branches_replayed"]
    assert sec["correctable_nonstabilizer_residual_branches"]>zero["correctable_nonstabilizer_residual_branches"]
    assert sec["fault_free_weight_one_input_pair_CNOTs"]["X"]["mean_exact"]=="42"
    assert sec["fault_free_weight_one_input_pair_CNOTs"]["Z"]["mean_exact"]=="64"
    assert sec["fault_free_weight_one_input_pair_CNOTs"]["Y"]["mean_exact"]=="68"
    comparison={"clean_CNOT_reduction_from_QN071_exact":"1/2",
                 "clean_CNOT_reduction_from_QN071_percent":50,
                 "clean_location_reduction_exact":str(1-F(sec["clean_total_locations"],full["clean_total_locations"])),
                 "same_ordered_cat_extraction_used":True,
                 "same_single_fault_contract":True,
                 "selective_policy_leaves_more_correctable_residual_branches_than_zero_global":True,
                 "full_comparator_reproduces_QN071_branch_count":True,
                 "global_syndrome_circuit_minimum_claim":False}
    print("comparison",comparison,flush=True)
    report={"checkpoint":"QN072","status":"PASS","geometry":g,"sector_algebra":a,
            "results":res,"one_shot_control":one,"incoming_plus_fault_control":neg,
            "comparison":comparison,"exact_probability_bounds":True,
            "correctable_incoming_and_internal_fault_simultaneous_claim":False,
            "mean_cost_conditioned_on_certified_histories_only":True,
            "ideal_analysis_decoder_used_for_residual_correctability":True,
            "noisy_end_to_end_composition_claim":False,
            "full_physical_pair_compilation_claim":False,
            "physical_validation_claim":False}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN072 — Sector-selective fault-protected syndrome recovery")
if __name__=="__main__":main()
