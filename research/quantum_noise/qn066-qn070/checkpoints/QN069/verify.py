"""QN069: exact causal Clifford-frame compilation for repeated QN068 injection.
Single logical qubit. Ideal logical Clifford primitives and ideal recorded
injection branches; each T consumes one QN068 resource. A frame is a projective
Clifford F such that actual = F ideal. Controller sees past outcomes only.
No noisy decoder, arbitrary multiqubit frame, physical cost, or FT claim.

Exact arithmetic: Q(zeta_8) with zeta_8^4=-1; rational coefficients.
Finite-library costs: each H,S,Sdg,X,Y,Z counts one logical Clifford
primitive. Exhaustive shortest-word library; all T injections counted
separately. Terminal objectives: restored quantum output or Z readout.
"""
from fractions import Fraction as Q
from collections import deque, Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import json

# Exact cyclotomic ring and 2x2 matrices (row-major).
O=(Q(0),)*4
E=(Q(1),Q(0),Q(0),Q(0))
@lru_cache(None)
def z(k):
    k%=8
    return tuple(Q((1 if k<4 else -1) if i==k%4 else 0) for i in range(4))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def neg(a): return tuple(-x for x in a)
def scale(a,q): return tuple(x*q for x in a)
@lru_cache(maxsize=200000)
def mul(a,b):
    v=[Q(0)]*4
    for i,x in enumerate(a):
        if not x: continue
        for j,y in enumerate(b):
            if y:
                k=i+j
                v[k%4]+=x*y*(1 if k<4 else -1)
    return tuple(v)
@lru_cache(None)
def conj(a):
    v=O
    for k,x in enumerate(a):
        if x: v=add(v,scale(z(-k),x))
    return v
def diag(a,b): return (a,O,O,b)
@lru_cache(maxsize=100000)
def mm(a,b):
    return tuple(add(mul(a[2*i],b[j]),mul(a[2*i+1],b[2+j]))
                 for i in range(2) for j in range(2))
def dag(a): return tuple(conj(a[i]) for i in (0,2,1,3))
def trace(a): return add(a[0],a[3])
def projective(a,b):
    # These arguments are unitary; zero pattern + common multiplier
    # suffices. The scalar then has modulus one.
    k=next(i for i,x in enumerate(b) if x!=O)
    return a[k]!=O and all(mul(x,b[k])==mul(y,a[k]) for x,y in zip(a,b))
I=diag(E,E)
X=(O,E,E,O)
Y=(O,z(-2),z(2),O)
Z=diag(E,neg(E))
S=diag(E,z(2))
SD=dag(S)
T=diag(E,z(1))
TD=dag(T)
h=scale(add(z(1),z(-1)),Q(1,2))
H=(h,h,h,neg(h))
G={"H":H,"S":S,"SDG":SD,"X":X,"Y":Y,"Z":Z}
ALL={**G,"T":T,"TDG":TD}
assert mul(h,h)==scale(E,Q(1,2))

# Signed axis representation: images of X,Y,Z under U sigma U^dag.
P={1:X,2:Y,3:Z,-1:tuple(neg(x) for x in X),
   -2:tuple(neg(x) for x in Y),-3:tuple(neg(x) for x in Z)}
def axis_key(U):
    return tuple(next(k for k,v in P.items() if mm(mm(U,p),dag(U))==v)
                 for p in (X,Y,Z))
ID=(1,2,3)
def image(f,a): return (1 if a>0 else -1)*f[abs(a)-1]
def compose(f,g): return tuple(image(f,a) for a in g)
def inverse(f): return tuple(next(a for a in P if image(f,a)==i) for i in (1,2,3))

def group():
    mats={ID:I}; words={ID:()}; todo=deque([ID])
    keys={g:axis_key(a) for g,a in G.items()}
    while todo:
        old=todo.popleft()
        for g,k in keys.items():
            new=compose(k,old)
            if new not in mats:
                mats[new]=mm(G[g],mats[old])
                words[new]=words[old]+(g,)
                todo.append(new)
    assert len(mats)==24
    for f,U in mats.items():
        assert mm(dag(U),U)==I
        assert axis_key(U)==f
        assert compose(f,inverse(f))==ID
        for g,V in mats.items():
            assert projective(mm(U,V),mats[compose(f,g)])
    return mats,words,keys
M,W,K=group()
FRAMES=tuple(M)
COST={f:len(W[f]) for f in FRAMES}
SI=K["SDG"]

# T (or inverse T) desired; only +T resource used.
# R=A F must map logical Z to sign*Z.
# Raw ideal injection, given m, is zeta^m S^-m T (ignoring 1/sqrt(2)).
def injection_transition(f,a,m,sign):
    r=compose(a,f)
    assert r[2]==3*sign
    return compose(SI,r) if m else r

def validate_local():
    # Independent logical CNOT+resource-Z measurement calculation:
    # for input b, output resource outcome m, amplitude zeta^(b xor m).
    for m in (0,1):
        measured=diag(z(m),z(1^m))
        raw=mm(SD if m else I,T)
        assert measured==tuple(mul(z(m),v) for v in raw)
        # Each conditional Kraus operator has (1/2) I effect.
        k=tuple(mul(h,v) for v in measured)
        assert mm(dag(k),k)==diag(scale(E,Q(1,2)),scale(E,Q(1,2)))
    n=0
    for f,a,sign in product(FRAMES,FRAMES,(1,-1)):
        r=compose(a,f)
        if r[2]!=3*sign:continue
        for m in (0,1):
            raw=mm(SD if m else I,T)
            actual=mm(mm(raw,M[a]),M[f])
            new=injection_transition(f,a,m,sign)
            desired=mm(M[new],T if sign==1 else TD)
            assert projective(actual,desired)
            n+=1
    assert n==384
    # All final frame-dependent measurements, both logical outcomes.
    reads=0
    for f,a in product(FRAMES,repeat=2):
        g=compose(a,f)
        if abs(g[2])!=3:continue
        U=mm(M[a],M[f])
        for b in (0,1):
            physical=b^(g[2]==-3)
            assert U[2*(1-physical)+b]==O
            v=U[2*physical+b]
            assert mul(v,conj(v))==E
            reads+=1
    return {"projective_clifford_frames":24,
            "exact_composition_checks":576,
            "exact_injection_transition_checks":n,
            "exact_terminal_readout_basis_checks":reads,
            "raw_branch_probability":"1/2",
            "max_shortest_clifford_word":max(COST.values()),
            "shortest_word_cost_histogram":dict(sorted(Counter(COST.values()).items()))}

# Causal dynamic program: next action chosen without knowing m.
# At a Clifford logical step C, choose any physical A and set
# F'=A F C^dag. At a T step choose A from the 4 aligning Cliffords,
# then both m=0 and m=1 lead to known, generally different next frames.
# Bellman minimum is over this exact action library, not hardware circuits.
def terminal(f,mode):
    if mode=="RESTORE":return inverse(f)
    return min((a for a in FRAMES if abs(compose(a,f)[2])==3),
               key=lambda a:(COST[a],W[a],a))

def solve(circuit,mode):
    V={f:Q(COST[terminal(f,mode)]) for f in FRAMES}
    policy=[]
    checks=0
    for g in reversed(circuit):
        row={}; nxt={}
        for f in FRAMES:
            cand=[]
            if g in ("T","TDG"):
                sign=1 if g=="T" else -1
                for a in FRAMES:
                    if compose(a,f)[2]!=3*sign:continue
                    f0=injection_transition(f,a,0,sign)
                    f1=injection_transition(f,a,1,sign)
                    cand.append((COST[a]+(V[f0]+V[f1])/2,a))
                assert len(cand)==4
            else:
                ci=inverse(K[g])
                for a in FRAMES:
                    out=compose(compose(a,f),ci)
                    cand.append((COST[a]+V[out],a))
            checks+=len(cand)
            value,a=min(cand,key=lambda q:(q[0],COST[q[1]],W[q[1]],q[1]))
            row[f]=a; nxt[f]=value
        V=nxt
        policy.append(row)
    return V[ID],list(reversed(policy)),checks

def greedy_policy(circuit):
    # Stronger inexpensive reference: always virtualize Cliffords,
    # and align T by the shortest immediate physical Clifford;
    # ties are deterministic, with no lookahead.
    policy=[]
    for g in circuit:
        if g in ("T","TDG"):
            sign=1 if g=="T" else -1
            row={f:min((a for a in FRAMES if compose(a,f)[2]==3*sign),
                       key=lambda a:(COST[a],W[a],a)) for f in FRAMES}
        else:row={f:ID for f in FRAMES}
        policy.append(row)
    return policy

def eager(circuit,mode):
    # A fair same-library reference: implement each specified
    # Clifford and promptly apply S^m after each T. For inverse T,
    # conjugate by X (same +T resource, two X), with S feedback.
    return Q(sum(g in G for g in circuit))+Q(sum(g in ("T","TDG") for g in circuit),2)+2*sum(g=="TDG" for g in circuit)

# Exhaustive replay: multiply actual 2x2 branch matrices independently
# of Bellman scoring. The entire circuit is known, not future outcomes.
# The branch phase and uniform branch probabilities cancel globally.
def replay(circuit,mode,policy):
    ideal=I
    for g in circuit:ideal=mm(ALL[g],ideal)
    Tcount=sum(g in ("T","TDG") for g in circuit)
    D=Counter(); total=2**Tcount
    for outcomes in product((0,1),repeat=Tcount):
        f=ID; U=I; count=0; i=0
        for idx,g in enumerate(circuit):
            a=policy[idx][f]
            # Replay actual shortest word, rather than trusting M[a].
            for primitive in W[a]:U=mm(G[primitive],U)
            count+=COST[a]
            if g in ("T","TDG"):
                m=outcomes[i];i+=1
                # Raw logical injection determined directly by CNOT
                # measurement amplitudes, not by transition formula.
                U=mm(diag(z(m),z(1^m)),U)
                f=injection_transition(f,a,m,1 if g=="T" else -1)
            else:
                f=compose(compose(a,f),inverse(K[g]))
        assert projective(U,mm(M[f],ideal))
        a=terminal(f,mode)
        for primitive in W[a]:U=mm(G[primitive],U)
        count+=COST[a]
        f=compose(a,f)
        if mode=="RESTORE":
            assert f==ID and projective(U,ideal)
        else:
            # Z readout after possible sign relabel, for arbitrary input:
            # conjugate projector effects, not just benchmark states.
            assert abs(f[2])==3
            for logical_b in (0,1):
                b=logical_b^(f[2]==-3)
                projector=diag(E,O) if b==0 else diag(O,E)
                reference=diag(E,O) if logical_b==0 else diag(O,E)
                assert mm(mm(dag(U),projector),U)==mm(mm(dag(ideal),reference),ideal)
        D[count]+=1
    assert sum(D.values())==total
    return sum(Q(k*v,total) for k,v in D.items()),dict(sorted(D.items())),total

# Independent forward recursion through the selected policy, including long
# circuits with exponentially many possible records. Only 24 states.
def forward(circuit,mode,policy):
    prob={ID:Q(1)}; cost=Q(0); visits=0
    for idx,g in enumerate(circuit):
        new={}
        for f,p in prob.items():
            a=policy[idx][f]; cost+=p*COST[a];visits+=1
            if g in ("T","TDG"):
                outputs=[injection_transition(f,a,m,1 if g=="T" else -1) for m in (0,1)]
            else:outputs=[compose(compose(a,f),inverse(K[g]))]
            for out in outputs:new[out]=new.get(out,Q(0))+p/len(outputs)
        prob=new
        assert sum(prob.values())==1
    cost+=sum(p*COST[terminal(f,mode)] for f,p in prob.items())
    return cost,visits

def negative_controls():
    # F=H, next desired T, but incorrectly inject on Z without
    # aligning and keep frame H at m=0. Actual logical gate is H T H.
    actual=mm(T,H); wanted=mm(H,T)
    assert not projective(actual,wanted)
    v=trace(mm(dag(wanted),actual))
    fe=scale(mul(v,conj(v)),Q(1,4))
    # (3+2 sqrt(2))/8, sqrt(2)=zeta+zeta^-1
    ref=add(scale(E,Q(3,8)),scale(add(z(1),z(-1)),Q(1,4)))
    assert fe==ref
    # Incorrect classical m bit leaves an S or Sdag residual.
    w=trace(S)
    assert scale(mul(w,conj(w)),Q(1,4))==scale(E,Q(1,2))
    return {"unadapted_H_frame_rejected":True,
            "unadapted_T_entanglement_fidelity":"(3+2*sqrt(2))/8",
            "incorrect_byproduct_bit_entanglement_fidelity":"1/2",
            "arbitrary_record_fault_immunity_claim":False}

def main():
    local=validate_local();print("local",local,flush=True)
    cases={
        "T_only_8":("T",)*8,
        "alternating_HT_6":("H","T")*6,
        "mixed_7":("H","T","S","T","H","T","X","T","SDG","T","H","T","T","Y"),
        "inverse_T_control":("H","TDG","T","S","TDG","H","T"),
        "Clifford_only_control":("H","S","H","X","SDG","Z","Y"),
        "long_256_injections":("H","T","S","T","T","H","T")*64,
        "phase_run_256":("T",)*256,
    }
    results={}
    for name,circuit in cases.items():
        results[name]={}
        for mode in ("RESTORE","Z_READOUT"):
            optimum,policy,checks=solve(circuit,mode)
            forward_cost,visits=forward(circuit,mode,policy)
            assert optimum==forward_cost
            base=eager(circuit,mode)
            assert optimum<=base
            greedy,_=forward(circuit,mode,greedy_policy(circuit))
            assert optimum<=greedy
            tcount=sum(g in ("T","TDG") for g in circuit)
            paths=0;hist=None
            if tcount<=8:
                value,hist,paths=replay(circuit,mode,policy)
                assert value==optimum
            r={"logical_gate_count":len(circuit),"resource_injections":tcount,
               "boundary":mode,"eager_expected_clifford_primitives_exact":str(base),
               "greedy_expected_clifford_primitives_exact":str(greedy),
               "greedy_expected_clifford_primitives":float(greedy),
               "minimum_expected_clifford_primitives_exact":str(optimum),
               "minimum_expected_clifford_primitives":float(optimum),
               "eager_expected_clifford_primitives":float(base),
               "count_reduction_percent":float((1-optimum/base)*100) if base else 0,
               "bellman_action_checks":checks,"forward_frame_visits":visits,
               "exhaustive_exact_branch_replays":paths,
               "branch_cost_histogram":hist,
               "no_future_measurement_outcome_used":True,
               "finite_library_optimality_certified":True}
            results[name][mode]=r
            print(name,mode,{k:r[k] for k in (
                "resource_injections","eager_expected_clifford_primitives",
                "greedy_expected_clifford_primitives","minimum_expected_clifford_primitives","count_reduction_percent",
                "exhaustive_exact_branch_replays","bellman_action_checks")},flush=True)
    assert results["T_only_8"]["Z_READOUT"]["minimum_expected_clifford_primitives_exact"]=="0"
    assert results["phase_run_256"]["Z_READOUT"]["minimum_expected_clifford_primitives_exact"]=="0"
    bad=negative_controls();print("negative_controls",bad,flush=True)
    report={"checkpoint":"QN069","status":"PASS","local_algebra":local,
            "results":results,"negative_controls":bad,
            "all_phase_injection_resources_positive_T":True,
            "optimizes_expected_logical_Clifford_primitive_count":True,
            "cost_library":list(G),
            "fixed_injection_slots_no_T_cancellation_or_resynthesis":True,
            "global_circuit_optimality_claim":False,
            "physical_control_gate_costs_equal_claim":False,
            "QN068_clean_logical_branch_contract_used":True,
            "QN068_physical_fault_audit_rerun":False,
            "noisy_frame_or_decoder_certified":False,
            "multiqubit_entangling_frame_certified":False,
            "full_physical_compilation_claim":False,
            "physical_validation_claim":False}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN069 — Exact causal Clifford-frame compilation")
if __name__=="__main__":main()
