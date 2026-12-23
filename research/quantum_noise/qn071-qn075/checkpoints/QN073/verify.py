"""QN073: composable residual error channel for QN068 and QN072.

Reuses QN072's actual pair-level circuit and stopping rules (source
SHA256 60eb7a1f9602ec5248edc44edba762e72f1f509fcbf3ad4e7a3d19381c32cc0e).
Factor the recovery into Pauli-transfer blocks. For every input
syndrome, retain ALL modeled zero- and one-location-fault histories,
including erroneous logical output and simultaneous incoming residual
and circuit fault. Repeat QN068 parallel positive-T injection with
a fresh ideal resource. Retain the actual residual X/Z class and
record discrepancy mod 4. Truncate >=2 faults PER gadget conservatively.
Integer directed rounding gives subprobabilities and rigorous fidelity
and expected counted CNOT intervals. Abort is failure. No factory
noise, noncommuting frame, physical pair compilation, or FT threshold.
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


# Quotient by X stabilizers (even full-group flips) and Z stabilizers
# (even parity inside each triple). There are 128*8 Pauli classes.
MX=tuple(maj(x) for x in range(512))
ZP=tuple(zg(z) for z in range(512))
PX=tuple(parity(m) for m in MX)
CX=tuple(x^rep(MX[x])^rep(PX[x]) for x in range(512))
XCL=tuple(sorted(set(CX)))
assert len(XCL)==128
ZKEY=tuple(("Z",a,b) for a,b in ZS)
XKEY=tuple(("X",*s) for s in XS)
INIT=("INIT",)
FB=tuple(("FB",q) for q in range(9))
KEYS=(INIT,)+ZKEY+XKEY+FB
SYN={(x,z):syndrome(x,z) for x,z in product(XCL,range(8))}
REP={}
for x,z in product(XCL,range(8)):
    s=SYN[x,z]
    a,b=correction(s)
    REP[s]=(CX[a],ZP[b])
assert len(REP)==256

def quotient_checks():
    for x in range(512):
        assert syndrome(x,0)==syndrome(CX[x],0)
        assert logical(x,0)==logical(CX[x],0)
        for r in range(512):
            assert PX[x^r]==PX[CX[x]^r]
    for z in range(512):
        assert syndrome(0,z)==syndrome(0,ZP[z])
        assert logical(0,z)==logical(0,ZP[z])
    return {"X_class_record_invariance_checks":512**2,
            "Pauli_quotient_classes":len(XCL)*8,
            "record_discrepancy_states":4,
            "joint_states":len(XCL)*8*4}

def block_run(key,initial=(0,0),fault=None,record=False):
    # Instantiate the original machine but remove its data-initial
    # events: those belong to the dedicated initial block exactly once.
    m=Machine(((0,1),),initial)
    m.n=0;m.count.clear();m.gate_counts.clear()
    m.record=record;m.slots=[];m.fault=fault;m.injected=False
    if key==INIT:
        for q in range(9):m.event("initial",(q,))
        v=0
    elif key[0]=="Z":v=m.zz(key[1],key[2])
    elif key[0]=="X":v=m.cat(key[1:])
    else:
        # The known Pauli feedback is applied by the controller.
        # Its new fault (gate + eight idles) is tracked here.
        m.after("feedback",(key[1],));v=0
    assert v is not None and m.active==set(range(9))
    if fault is not None:assert m.injected
    return v,m

def stats(m):return m.count["gate"],m.count["idle"],m.gate_counts["CNOT"]

# Exact one-fault block effect: dx, dz parity, record XOR, counts,
# fault-rate category. Weight sums 1/branch_count over fault paths.
def block_tables():
    table={}; nb=0;cov=0
    for key in KEYS:
        v,base=block_run(key,record=True)
        assert v==0 and base.x==base.z==0
        zero=(0,0,0,*stats(base))
        eff=defaultdict(F)
        for idx,(kind,qs) in enumerate(base.slots,1):
            opts=READ if kind=="readout" else paulis(qs)
            group=0 if kind not in ("idle","initial") else 1
            for f in opts:
                v,m=block_run(key,fault=(idx,f))
                effect=(CX[m.x&DATA],ZP[m.z&DATA],v,*stats(m),group)
                eff[effect]+=F(1,len(opts));nb+=1
                # Check representative incoming-error covariance at
                # the first and last branch of a boundary subset.
                if idx in (1,len(base.slots)//2,len(base.slots)) and f in (opts[0],opts[-1]):
                    for x,z in ((1,0),(0,2),(8,1),(rep(1),7)):
                        w,dirty=block_run(key,(x,z),fault=(idx,f))
                        ideal=(((x>>key[1])^(x>>key[2]))&1 if key[0]=="Z"
                               else parity(z&sum(1<<q for q in key[1:])) if key[0]=="X" else 0)
                        assert w==v^ideal and stats(dirty)==stats(m)
                        assert CX[dirty.x&DATA]==CX[x^m.x] and ZP[dirty.z&DATA]==ZP[z^m.z]
                        cov+=1
        assert sum(eff.values())==len(base.slots)
        table[key]=(zero,tuple(eff.items()))
    return table,{"single_fault_block_branches_replayed":nb,
                  "distinct_block_effect_classes":sum(len(t[1]) for t in table.values()),
                  "block_incoming_error_covariance_crosschecks":cov}

# Compact controller. The block effect applies by XOR on Pauli
# masks because a data Pauli leaves its data component unchanged
# through ideal syndrome extraction and XORs the stabilizer record.
# Cat verification happens before data coupling.
def controller(table,policy,x,z,fault=None,trace=False):
    g=i=c=idx=0;keys=[]
    def tick(key):
        nonlocal x,z,g,i,c,idx
        r=(((x>>key[1])^(x>>key[2]))&1) if key[0]=="Z" else 0
        # X stabilizer is two complete triples; z is already
        # their parity vector, with representative bits at 0,1,2.
        if key[0]=="X":
            groupmask=0
            for q in key[1:]:groupmask|=1<<(q%3)
            r=parity(z&groupmask)
        if trace:keys.append(key)
        e=table[key][0]
        if fault is not None and idx==fault[0]:
            assert key==fault[1]
            e=fault[2]
        idx+=1
        a,b,flip,gg,ii,cc=e[:6]
        x=CX[x^a];z^=b;g+=gg;i+=ii;c+=cc
        return r^flip
    def full():
        return tuple(tick(k) for k in ZKEY+XKEY)
    def sector(k):
        return tuple(tick(t) for t in (ZKEY[2*k:2*k+2] if k<3 else XKEY))
    def finish(s):
        nonlocal x,z
        a,b=correction(s)
        for q in range(9):
            if (a|b)>>q&1:
                if a>>q&1:x=CX[x^(1<<q)]
                if b>>q&1:z^=1<<(q%3)
                tick(("FB",q))
        return True
    def run():
        tick(INIT)
        s=full()
        if policy=="SECTOR":
            chosen=[0]*8
            for k in range(4):
                last=s[2*k:2*k+2]
                if not any(last):continue
                for _ in range(2):
                    v=sector(k)
                    if not any(v):break
                    if v==last:
                        chosen[2*k:2*k+2]=v;break
                    last=v
                else:return False
            return finish(tuple(chosen))
        last=s
        if policy=="ZERO_GLOBAL" and not any(s):return finish(s)
        for _ in range(3):
            s=full()
            if s==last or (policy=="ZERO_GLOBAL" and not any(s)):
                return finish(s)
            last=s
        return False
    ok=run()
    if fault is not None:assert idx>fault[0]
    return ok,x,z,g,i,c,tuple(keys)

# A row catalogs all complete recovery histories with 0/1 internal
# fault. The incoming error may be nonzero and/or logical. Unlike
# QN072's one-fault theorem, erroneous outcomes are retained, and
# aborts are counted as absorbing failures.
def recovery_row(table,policy,s):
    x,z=REP[s]
    ok,a,b,g,i,c,trace=controller(table,policy,x,z,trace=True)
    assert ok and (a,b)==(0,0)
    zero=(a,b,g,i,c)
    paths=defaultdict(F)
    for j,key in enumerate(trace):
        for effect,w in table[key][1]:
            ok,a,b,g,i,c,_=controller(table,policy,x,z,(j,key,effect))
            paths[(ok,a,b,g,i,c,effect[-1])]+=w
    assert sum(paths.values())==zero[2]+zero[3]
    return zero,paths

def full_reference(policy,table):
    # Exact independent comparison to the original fine-grained
    # QN072 Machine, clean-input branch enumeration. Includes all
    # adaptive path lengths AND residual error classes.
    s=(0,)*8
    z,paths=recovery_row(table,policy,s)
    ok,m=simulate(policy,record=True)
    assert ok and z==(0,0,*stats(m))
    actual=defaultdict(F);n=0
    for idx,(kind,qs) in enumerate(m.slots,1):
        opts=READ if kind=="readout" else paulis(qs)
        group=0 if kind not in ("idle","initial") else 1
        for f in opts:
            accepted,v=simulate(policy,fault=(idx,f));n+=1
            actual[(accepted,CX[v.x&DATA],ZP[v.z&DATA],*stats(v),group)]+=F(1,len(opts))
    assert actual==paths
    return n

def dirty_references(table,policy):
    # Cross-check fault-free execution for all 256 syndrome
    # representatives; sample actual single-fault dirty input
    # histories using complete original Machine on a deterministic
    # subset. Logical-Pauli covariance of the record/correction map
    # follows from the two stabilizer measurement propagation rules.
    count=dirty=0
    for s,(x,z) in REP.items():
        ok,a,b,g,i,c,_=controller(table,policy,x,z)
        accepted,m=simulate(policy,(x,z),record=True)
        assert (ok,a,b,g,i,c)==(accepted,CX[m.x&DATA],ZP[m.z&DATA],*stats(m))
        count+=1
        # The actual one-fault outcome must be represented in the
        # abstract row (not necessarily correctable). Use a range
        # of different syndrome weights including all 1-site ones.
        if (x.bit_count()+z.bit_count()) in (1,2):
            _,row=recovery_row(table,policy,s)
            for j in (1,len(m.slots)//3,len(m.slots)):
                kind,qs=m.slots[j-1]
                f=(READ if kind=="readout" else paulis(qs))[-1]
                good,t=simulate(policy,(x,z),fault=(j,f))
                group=0 if kind not in ("idle","initial") else 1
                key=(good,CX[t.x&DATA],ZP[t.z&DATA],*stats(t),group)
                assert key in row;dirty+=1
    return {"fault_free_syndrome_replays":count,
            "single_fault_dirty_input_path_crosschecks":dirty}

# QN068 parallel injection locations: 18 input pair slots, 9
# disjoint pair CNOTs, 9 destructive readouts, 9 data idle slots.
# Each one-event Pauli propagates linearly through remaining CNOTs.
def injection_locations():
    L=tuple((j,j+9) for j in range(9))
    def eff(x,z,flip=0):
        return CX[x&DATA],ZP[z&DATA],(x>>9)^flip
    events=[]
    for j in range(18):
        a=[]
        for x,z,_ in paulis((j,)):
            for c,t in L:x,z=cnot(x,z,c,t)
            a.append(eff(x,z))
        events.append((1,tuple(a)))
    for c,t in L:events.append((0,tuple(eff(x,z) for x,z,_ in paulis((c,t)))))
    for j in range(9):events.append((0,(eff(0,0,1<<j),)))
    for j in range(9):events.append((1,tuple(eff(x,z) for x,z,_ in paulis((j,)))))
    assert len(events)==45 and sum(len(a) for _,a in events)==225
    return events

def injection_record_checks(events):
    distinct={e for _,opts in events for e in opts}|{(0,0,0)}
    k=0
    for x,(_,_,rx),w in product(XCL,distinct,range(8)):
        assert parity(maj(rep(w)^x^rx))==parity(w)^PX[x^rx]
        k+=1
    return k

# Directed fixed-point probability arithmetic. All probabilities
# are integer *lower bounds* in units of 1/S. Loss from omission
# AND rounding is kept, not renormalized.
S=10**18
class Prob:
    def __init__(self,pg,pi):
        self.p=(pg,pi);self.pow=[[S],[S]];self.cache={}
    def power(self,k,n):
        v=self.pow[k];p=self.p[k]
        a,b=p.numerator,p.denominator
        while len(v)<=n:v.append(v[-1]*(b-a)//b)
        return v[n]
    def p0(self,g,i):return self.power(0,g)*self.power(1,i)//S
    def one(self,g,i,kind,w):
        key=(g,i,kind,w)
        if key not in self.cache:
            p=self.p[kind]
            self.cache[key]=self.p0(g,i)*p.numerator*w.numerator//((p.denominator-p.numerator)*w.denominator)
        return self.cache[key]

CAP={"FULL":208,"ZERO_GLOBAL":208,"SECTOR":156}
# All histories: each full round at most 12+2*(7+13)=52
# CNOTs; each active bit sector two extra 4-CNOT queries,
# and outer sector two extra 40-CNOT queries. Feedback has
# no CNOT. Early abort is included in these caps.
assert CAP["SECTOR"]==52+3*2*4+2*40

class Kernels:
    def __init__(self,table,prob,events):
        self.table=table;self.prob=prob;self.events=events
        self.rows={};self.inj={}
        weights=defaultdict(int)
        weights[(0,0,0)]+=prob.p0(18,27)
        for kind,opts in events:
            for e in opts:weights[e]+=prob.one(18,27,kind,F(1,len(opts)))
        assert sum(weights.values())<=S
        for x in XCL:
            row=defaultdict(int)
            for (dx,dz,rx),w in weights.items():
                a=CX[x^dx]
                if PX[x^rx]:
                    row[a,dz,1]+=w//2;row[a,dz,3]+=w//2
                else:row[a,dz,0]+=w
            self.inj[x]=tuple((a,b,d,w) for (a,b,d),w in row.items() if w)
    def representative_row(self,policy,s):
        key=(policy,s)
        if key in self.rows:return self.rows[key]
        base,paths=recovery_row(self.table,policy,s)
        a,b,g,i,c=base;cap=CAP[policy]
        out=defaultdict(lambda:[0,0,0])
        def add(a,b,w,c):
            assert c<=cap
            q=out[a,b];q[0]+=w;q[1]+=w*c;q[2]+=w*(cap-c)
        add(a,b,self.prob.p0(g,i),c)
        for (ok,a,b,g,i,c,kind),w in paths.items():
            # Explicit abort contributes no successful history.
            if ok:add(a,b,self.prob.one(g,i,kind,w),c)
        assert sum(t[0] for t in out.values())<=S
        self.rows[key]=tuple((a,b,*v) for (a,b),v in out.items() if v[0])
        return self.rows[key]
    def recovery(self,policy,x,z):
        s=SYN[x,z];u,v=REP[s]
        # Same syndrome => difference commutes with all stabilizers.
        # Ideal measurement records and Pauli fault additions
        # are covariant under that difference, independent of the
        # logical state; all controller decisions coincide.
        a=CX[x^u];b=z^v
        return ((CX[i^a],j^b,w,c,h) for i,j,w,c,h in self.representative_row(policy,s))

def forward(P,K,policy=None):
    # For each state separately track lower mass, expected CNOTs
    # spent on retained histories, and unused budget on those
    # histories. The latter yields an independent upper bound
    # on total cost, since all paths cost at most the cap.
    out=defaultdict(lambda:[0,0,0])
    for (x,z,d),(m,c,h) in P.items():
        if policy is None:
            for a,b,e,w in K.inj[x]:
                r=out[a,z^b,(d+e)%4]
                r[0]+=m*w;r[1]+=(c+9*m)*w;r[2]+=h*w
        else:
            for a,b,w,cost,waste in K.recovery(policy,x,z):
                r=out[a,b,d]
                r[0]+=m*w;r[1]+=c*w+m*cost;r[2]+=h*w+m*waste
    ret={}
    for k,(m,c,h) in out.items():
        # Explicit numerical pruning is allowed only by dropping
        # the entire lower-mass state, never renormalizing.
        m//=S
        if m>=10:ret[k]=(m,c//S,h//S)
    return ret

def summarize(P,budget,n,gap,policy):
    mass=sum(t[0] for t in P.values())
    twice=0;logical_wrong=0;dirty=0
    for (x,z,d),(m,_,_) in P.items():
        lx,lz=logical(x,z)
        f=0 if lx else (2,1,0,1)[(d+2*lz)%4]
        twice+=m*f
        if f<2:logical_wrong+=m
        if any(SYN[x,z]):dirty+=m
    lo=F(twice,2*S);hi=min(F(1),lo+1-F(mass,S))
    costlo=F(sum(t[1] for t in P.values()),S)
    costhi=F(budget)-F(sum(t[2] for t in P.values()),S)
    assert 0<=lo<=hi<=1 and 0<=costlo<=costhi<=budget
    return {"injections":n,"policy":policy,"interval":gap,
            "intermediate_recoveries":(n-1)//gap,
            "retained_mass_lower":mass/S,
            "discarded_or_unresolved_mass_upper":1-mass/S,
            "retained_nonideal_logical_action_mass_lower":logical_wrong/S,
            "retained_nonzero_syndrome_mass_lower":dirty/S,
            "fidelity_lower_exact":str(lo),"fidelity_upper_exact":str(hi),
            "fidelity_lower":float(lo),"fidelity_upper":float(hi),
            "pair_CNOT_expectation_lower_exact":str(costlo),
            "pair_CNOT_expectation_upper_exact":str(costhi),
            "pair_CNOT_expectation_lower":float(costlo),
            "pair_CNOT_expectation_upper":float(costhi),
            "pair_CNOT_budget_cap":budget,"live_boundary_states":len(P)}

def calculate(K,n,gap,policy):
    P={(0,0,0):(S,0,0)};cap=0
    for k in range(1,n+1):
        P=forward(P,K);cap+=9
        if k<n and k%gap==0:
            P=forward(P,K,policy);cap+=CAP[policy]
    return summarize(P,cap,n,gap,policy)

def main():
    g=quotient_checks();print("geometry",g,flush=True)
    table,a=block_tables();print("local_block_audit",a,flush=True)
    b={}
    for p in ("FULL","SECTOR"):
        n=full_reference(p,table)
        b[p]={"clean_full_location_replays":n,**dirty_references(table,p)}
        print("independent_reference",p,b[p],flush=True)
    assert b["FULL"]["clean_full_location_replays"]==6799
    assert b["SECTOR"]["clean_full_location_replays"]==3413
    events=injection_locations()
    ic=injection_record_checks(events)
    print("injection_record_checks",ic,flush=True)
    results={}
    # Exact ideal control.
    K=Kernels(table,Prob(F(0),F(0)),events)
    for p in ("FULL","SECTOR"):
        r=calculate(K,4,2,p)
        assert r["fidelity_lower_exact"]==r["fidelity_upper_exact"]=="1"
        assert r["pair_CNOT_expectation_lower_exact"]==r["pair_CNOT_expectation_upper_exact"]==str(36+(76 if p=="FULL" else 38))
    for name,pg,pi,n,target in (("weak",F(1,10000),F(1,1000000),12,F("999/1000")),
                ("moderate",F(1,1000),F(1,100000),12,F("99/100"))):
        K=Kernels(table,Prob(pg,pi),events);rows=[]
        for p,gap in (("NONE",n),("FULL",1),("FULL",3),("SECTOR",1),
                      ("SECTOR",2),("SECTOR",3),("SECTOR",6)):
            r=calculate(K,n,gap,p);rows.append(r)
            print(name,p,gap,{k:r[k] for k in (
                "intermediate_recoveries","fidelity_lower","fidelity_upper",
                "pair_CNOT_expectation_lower","pair_CNOT_expectation_upper",
                "discarded_or_unresolved_mass_upper","live_boundary_states")},flush=True)
        feasible=[r for r in rows if F(r["fidelity_lower_exact"])>=target]
        sel=min(feasible,key=lambda r:F(r["pair_CNOT_expectation_upper_exact"])) if feasible else None
        results[name]={"gate_rate":str(pg),"idle_rate":str(pi),"target":str(target),
                       "tested_fixed_schedules":rows,
                       "selection_status":"CERTIFIED_FEASIBLE_MINIMUM_UPPER_COST_IN_LIBRARY" if sel else "FALLBACK_REQUIRED_TARGET_NOT_CERTIFIED",
                       "selection":sel,"recovery_syndrome_rows_evaluated":len(K.rows)}
        print("selection",name,results[name]["selection_status"],
              (sel["policy"],sel["interval"]) if sel else None,flush=True)
    report={"checkpoint":"QN073","status":"PASS","geometry":g,"block_audit":a,
            "independent_reference_audit":b,"exact_injection_record_checks":ic,
            "results":results,"probability_fixed_point_scale":S,
            "directed_integer_rounding":True,"no_residual_clean_reset_assumption":True,
            "incoming_residual_plus_recovery_single_fault_paths_included":True,
            "logical_errors_and_abort_paths_not_silently_corrected":True,
            "two_or_more_faults_per_gadget_unresolved":True,
            "factory_resource_assumed_ideal":True,"commuting_T_only_frame":True,
            "final_decoder_ideal_analysis_only":True,
            "expected_cost_bounds_count_pair_CNOTs_only":True,
            "no_overall_cost_minimum_claim":True,
            "physical_validation_claim":False}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN073 — Composable residual-error and recovery channel bounds")
if __name__=="__main__":main()
