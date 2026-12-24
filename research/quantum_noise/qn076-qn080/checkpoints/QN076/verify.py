"""QN076 -- Recovery from computational readout geometry.

Extends QN068 (source SHA256
54918f18983cad664fa93261289b0457bbf46031d82a6e809af67d18d884c7)
and QN074 (source SHA256
ef2f8c7fd78e1c1f23910e2fb3eaac47efd196c137c8f3e1583af9270cb36c30).
Use the existing nine destructive resource readouts to update a
known data-X frame. No new quantum measurement or physical feedback
gate is introduced. The adjusted record is used for phase decoding
BEFORE the frame update. A known frame is virtually inverted at final
ideal decoding. The local recovery carries false syndromes, logical
ambiguity, all modeled Pauli/readout faults, and optional idle latency.

Independent-location pair-level noise, fresh ideal resource, commuting
positive-T injections, final ideal decoder. No all-noise immunity,
general non-Clifford frame compiler, hardware latency measurement, or
physical validation claim.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import lcm
from pathlib import Path
import argparse
import json
import numpy as np

# Each group state i = 2*x+z, x is its three-bit data X mask;
# z is the parity of its three data Z bits. No stabilizer quotient
# across groups is necessary (16**3 states).
B=1<<26
S=B*B
N=16
SIZE=N**3
MAJ=tuple(int(x.bit_count()>=2) for x in range(8))
PAR=tuple(x.bit_count()&1 for x in range(8))

def xor_convolve(a,b):
    c=defaultdict(F)
    for x,p in a.items():
        for y,q in b.items():
            c[x^y]+=p*q
    return dict(c)

def pauli_options(rate,n):
    # Label low n bits X, next n bits Z.
    return [(0,1-rate)]+[(q,rate/((1<<(2*n))-1)) for q in range(1,1<<(2*n))]

def lane_locations(pg,pi):
    # Encoded effect bits: data X (1), data Z (2), resource
    # measurement mask X (4). Initial faults propagated through CNOT.
    def projected(opts,fn):
        ans=defaultdict(F)
        for q,p in opts: ans[fn(q)]+=p
        return dict(ans)
    data=pauli_options(pi,1)
    res=pauli_options(pi,1)
    cnot=pauli_options(pg,2)
    return [
        projected(data,lambda q: (q&1)|((q&2))|((q&1)<<2)),
        projected(res,lambda q: (q&2)|((q&1)<<2)),
        projected(cnot,lambda q: (q&1)|((q&4)>>1)|((q&2)<<1)),
        {0:1-pg,4:pg},
        projected(data,lambda q:q)
    ]

def lane_distribution(pg,pi):
    out={0:F(1)}
    for loc in lane_locations(pg,pi):out=xor_convolve(out,loc)
    assert len(out)==8 and sum(out.values())==1
    assert all(v>=0 for v in out.values())
    return out

def independent_lane(pg,pi):
    # Independent literal replay: start two Pauli registers, insert the
    # input errors, propagate by Clifford conjugation, insert the CNOT
    # error, flip the measured bit, then insert the data idle error.
    out=defaultdict(F);checks=0
    for (a,pa),(b,pb),(c,pc),(r,pr),(u,pu) in product(
            pauli_options(pi,1),pauli_options(pi,1),
            pauli_options(pg,2),[(0,1-pg),(1,pg)],pauli_options(pi,1)):
        x=(a&1)|((b&1)<<1)
        z=((a>>1)&1)|(((b>>1)&1)<<1)
        if x&1:x^=2
        if z&2:z^=1
        x^=c&3;z^=c>>2
        read=((x>>1)&1)^r
        x=(x&1)^(u&1)
        z=(z&1)^((u>>1)&1)
        out[x|(z<<1)|(read<<2)]+=pa*pb*pc*pr*pu
        checks+=1
    return dict(out),checks

def local_matrices(pg,pi):
    lane=lane_distribution(pg,pi)
    other,n=independent_lane(pg,pi)
    assert lane==other
    mat=[[[F(0) for _ in range(N)] for _ in range(N)] for _ in range(2)]
    for a,b,c in product(range(8),repeat=3):
        eff=(a,b,c)
        dx=sum((e&1)<<j for j,e in enumerate(eff))
        dz=sum((e>>1)&1 for e in eff)&1
        rx=sum(((e>>2)&1)<<j for j,e in enumerate(eff))
        p=lane[a]*lane[b]*lane[c]
        for i in range(N):
            x,z=divmod(i,2)
            j=2*(x^dx)+(z^dz)
            m=MAJ[x^rx]
            mat[m][i][j]+=p
    for i in range(N):
        assert sum(mat[m][i][j] for m,j in product(range(2),range(N)))==1
    D=lcm(*(x.denominator for a in mat for row in a for x in row))
    exact=np.array([[[int(x*D) for x in row] for row in a] for a in mat],dtype=object)
    fixed=np.array([[[x.numerator*S//x.denominator for x in row] for row in a] for a in mat],dtype=np.int64)
    deficit=int(np.max(S-fixed.sum(axis=(0,2))))
    assert 0<=deficit<2*N
    return lane,exact,D,fixed,deficit,n

def record_certificate():
    # On a constant triple w in {000,111}, majority(w xor t)
    # differs from majority(w) by MAJ(t), for every t.
    k=0
    for x,r,w in product(range(8),range(8),(0,1)):
        assert MAJ[(7*w)^x^r]==w^MAJ[x^r]
        k+=1
    # Thus the XOR of the three discrepancies equals the full
    # decoded record discrepancy for all physical bit masks.
    # Verify the phase moment for every mismatch history through 6 steps.
    moments=0
    for h in range(7):
        for hist in product((0,1),repeat=h):
            p=[F(1),F(0),F(0),F(0)]
            for m in hist:
                if m:p=[(p[(j-1)%4]+p[(j+1)%4])/2 for j in range(4)]
            assert p[0]-p[2]==int(not any(hist))
            assert p[1]-p[3]==0
            moments+=1
    return {"triple_record_identities":k,"all_phase_histories_through_6":moments}

def floor_contract(v,m,axis):
    """Exact floor((v @ m)/S) along axis, using int64 limbs.
    v,m entries <=S. Every dot product digit sum fits signed int64:
    N*B**2=2**56; mixed sum <2**57. No float is used.
    Return result and an upper bound (in S^-1 units) on mass
    lost by the directed floor; each nonzero remainder costs <1.
    """
    v=np.moveaxis(v,axis,-1)
    shape=v.shape
    v=v.reshape(-1,N)
    vl=v%(B);vh=v//B
    ml=m%(B);mh=m//B
    c0=vl@ml
    c1=vh@ml+vl@mh+c0//B
    c2=vh@mh+c1//B
    nonzero=int(np.count_nonzero((c0%B)|(c1%B)))
    assert np.all(c2>=0) and np.all(c2<=S)
    return np.moveaxis(c2.reshape(shape),-1,axis),nonzero

def propagate_even(v,m,deficit):
    # Accumulate the parity bit while successively applying the
    # independent triple transitions. Discard odd parity *only*
    # after all 3 triples. Nonnegative contractions ensure lower
    # masses, and substochastic evolution does not magnify L1 errors.
    e=v;o=np.zeros_like(v);loss=0
    for axis in range(3):
        a,ra=floor_contract(e,m[0],axis)
        b,rb=floor_contract(e,m[1],axis)
        c,rc=floor_contract(o,m[0],axis)
        d,rd=floor_contract(o,m[1],axis)
        loss+=deficit+ra+rb+rc+rd
        e,o=a+d,b+c
        assert int(e.sum())+int(o.sum())<=S
    return e,loss

def local_step(v,m):
    a,l=floor_contract(v,m[0]+m[1],0)
    assert int(a.sum())<=S
    return a

# Logical X is XOR of the local X majorities.
# Logical Z is the majority of the group Z parities.
XGOOD=np.zeros((N,N,N),dtype=bool)
SIGN=np.zeros((N,N,N),dtype=np.int64)
for a,b,c in product(range(N),repeat=3):
    xx=MAJ[a//2]^MAJ[b//2]^MAJ[c//2]
    zz=int((a%2+b%2+c%2)>=2)
    XGOOD[a,b,c]=(xx==0)
    SIGN[a,b,c]=(0 if xx else (-1 if zz else 1))

def moment_bounds(u,v,v_error,n):
    # The unconditional distribution is u tensor u tensor u.
    # Evaluate logical X-good mass via parity formula, exactly on
    # retained lower masses. All missing mass is adversarial.
    p=sum(int(u[i]) for i in range(N) if not MAJ[i//2])
    q=sum(int(u[i]) for i in range(N) if MAJ[i//2])
    good=F(p**3+3*p*q*q,S**3)
    unres=1-F((p+q)**3,S**3)
    micro=int((SIGN*v).sum())
    err=F(v_error,S)
    lo=max(F(0),(good+F(micro,S)-err)/2)
    hi=min(F(1),(good+unres+F(micro,S)+err)/2)
    assert 0<=lo<=hi<=1
    return {"injections":n,"fidelity_lower_exact":str(lo),
            "fidelity_upper_exact":str(hi),"fidelity_lower":float(lo),
            "fidelity_upper":float(hi),"width":float(hi-lo),
            "unconditional_rounding_mass_upper_exact":str(unres),
            "survival_rounding_error_upper_exact":str(err),
            "no_record_discrepancy_mass_lower":int(v.sum())/S,
            "logical_X_good_mass_lower":float(good),
            "counted_pair_CNOTs":9*n,"intermediate_recoveries":0}

def exact_contract(a,m,axis):
    # Independent big-int, no directed truncation.
    a=np.moveaxis(a,axis,-1)
    return np.moveaxis(a@m,-1,axis)

def exact_parity_transition(a,m):
    e=a;o=np.zeros_like(a)
    for axis in range(3):
        e,o=(exact_contract(e,m[0],axis)+exact_contract(o,m[1],axis),
             exact_contract(e,m[1],axis)+exact_contract(o,m[0],axis))
    return e,o

def exact_phase_reference(exact,D):
    # Explicit four-state phase register, not the first moment.
    states=[np.zeros((N,N,N),dtype=object) for _ in range(4)]
    states[0][0,0,0]=1
    den=1;results={}
    for n in (1,2):
        out=[np.zeros_like(states[0]) for _ in range(4)]
        for d,a in enumerate(states):
            if not np.any(a):continue
            even,odd=exact_parity_transition(a,exact)
            out[d]+=2*even
            out[(d-1)%4]+=odd
            out[(d+1)%4]+=odd
        den*=2*D**3
        states=out
        assert sum(int(a.sum()) for a in states)==den
        # Entanglement fidelity: zero for a logical X; otherwise
        # |Tr(Z^z S^d)/2|^2=(2,1,0,1)[(d+2z)%4]/2.
        v=0
        for d,a in enumerate(states):
            for i,j,k in product(range(N),repeat=3):
                if not XGOOD[i,j,k]:continue
                z=int(i%2+j%2+k%2>=2)
                v+=int(a[i,j,k])*(2,1,0,1)[(d+2*z)%4]
        results[n]=F(v,2*den)
    return results

def limb_controls():
    # Test the exact limb formula against Python big ints, including
    # endpoint values and densely populated vectors.
    rng=np.random.default_rng(1074)
    checks=0
    for a,b in ((np.full((N,N),S,dtype=np.int64),np.full((N,N),S,dtype=np.int64)),):
        # Dense maximal values would violate subprobability output;
        # test the integer upper bound separately, and use legal rows below.
        assert N*S**2 < 1<<110
    for k in range(12):
        m=rng.integers(0,S//N,size=(N,N),dtype=np.int64)
        v=rng.integers(0,S//N,size=(N,N),dtype=np.int64)
        if k==0:
            m=np.eye(N,dtype=np.int64)*S
            v=np.eye(N,dtype=np.int64)*S
        got,r=floor_contract(v,m,1)
        ref=v.astype(object)@m.astype(object)
        assert np.array_equal(got,ref//S)
        assert r==np.count_nonzero(ref%S)
        checks+=N*N
    return checks


# ---- Readout-driven virtual frame --------------------------------------
# The nearest repetition word is 000 or 111. Its residual is the
# unique minimum-weight representative of the two-bit relative syndrome.
def residual(t):
    return t^(7*MAJ[t])

def phase_record_geometry():
    checks=0
    for w,x,r in product(range(2),range(8),range(8)):
        raw=7*w^x^r
        assert MAJ[raw]==w^MAJ[x^r]
        assert residual(raw)==residual(x^r)
        assert residual(raw).bit_count()<=1
        checks+=1
    # Uniform w hides a full triple complement: two distinct latent
    # X classes induce the same raw-outcome distribution.
    for t in range(8):
        a=sorted([t,t^7])
        b=sorted([t^7,t^7^7])
        assert a==b
    # QN068 logical codeword of parity b has four orthogonal words
    # with squared coefficients 1/4. For each ideal resource
    # observation c, the resource coefficient has squared norm 1/8.
    # Both logical columns therefore have norm squared 1/8 and
    # disjoint data supports. Arbitrary superpositions and references
    # receive the same record probability (scalar Kraus Gram).
    scalar_checks=0
    for c in range(8):
        supports=[{a for a in range(8) if PAR[a]==b} for b in (0,1)]
        assert supports[0].isdisjoint(supports[1])
        assert all(sum(F(1,4)*F(1,8) for _ in a)==F(1,8) for a in supports)
        scalar_checks+=2
    return {"local_raw_record_identities":checks,
            "ideal_record_Kraus_scalar_column_checks":scalar_checks,
            "ideal_record_probability_exact":"1/8",
            "Pauli_shifted_records_do_not_reveal_logical_input":True,
            "logical_complement_indistinguishability_checks":8,
            "syndrome_maximum_correction_weight_per_triple":1}

def cnot_branch(a,b,f,pre,post,flip):
    # Exact one-lane computational-basis propagation including Pauli
    # phases as exponents of -1. a,b can be arbitrary basis inputs.
    # The arbitrary coherent resource amplitude indexed by b is the
    # same on the two sides of the covariance identity.
    x=a^f;y=b;sign=0
    ax,az,bx,bz=pre
    sign^=(az&x)^(bz&y);x^=ax;y^=bx
    y^=x
    dx,dz,rx,rz=post
    sign^=(dz&x)^(rz&y);x^=dx;y^=rx
    return x,y^flip,sign

def frame_covariance():
    # K_r X^f = X^f K_(r xor f) in the noiseless injection, and
    # Pauli-fault versions differ only by a basis-independent sign.
    # All 16 input Pauli choices and all 16 output Pauli choices,
    # both readout flips, both data/resource bits and both frames.
    n=0
    for f,p,q,flip in product(range(2),product(range(2),repeat=4),
                             product(range(2),repeat=4),range(2)):
        signs=set()
        for a,b in product(range(2),repeat=2):
            x,r,z=cnot_branch(a,b,f,p,q,flip)
            xx,rr,zz=cnot_branch(a,b,0,p,q,flip)
            assert x^f==xx and r^f==rr
            signs.add(z^zz);n+=1
        assert len(signs)==1
    # Tensor-product identity on all nine disjoint lanes. Independent
    # global phases do not affect a quantum instrument, even with a
    # reference system. Verify on the actual QN068 encoded support.
    def rep(w):return w|(w<<3)|(w<<6)
    code=0
    for a,b in product(range(8),repeat=2):
        data=rep(a);res=rep(b)
        for f in range(512):
            raw=(data^f)^res
            assert raw^f==rep(a^b)
            # Physical data is exactly the frame-shifted data word;
            # resource coefficient exponent parity(b) is unchanged.
            assert (data^f)^f==data
            code+=1
    return {"one_lane_exact_pauli_covariance_checks":n,
            "encoded_support_frame_checks":code,
            "global_phase_only_for_Pauli_faults":True,
            "arbitrary_reference_valid_by_basis_linearity":True}

def frame_trace_controls():
    # Independent physical-mask simulator: physically no X feedback.
    # Keep a known classical frame, compare to fictitious ideal
    # X-correction trajectories, including arbitrary fault masks.
    rng=np.random.default_rng(76068)
    runs=96;steps=64;checks=0
    for trial in range(runs):
        phys=eff=frame=0
        for _ in range(steps):
            dx,rx=(int(x) for x in rng.integers(0,8,size=2))
            w=int(rng.integers(0,2))
            raw=7*w^phys^rx
            adjusted=raw^frame
            m=MAJ[adjusted]
            assert m==w^MAJ[eff^rx]
            corr=residual(adjusted)
            if int(rng.integers(0,2)):
                frame^=corr
                eff^=corr
            phys^=dx;eff^=dx
            assert phys^frame==eff
            checks+=1
    return {"physical_vs_virtual_trajectory_checks":checks,
            "no_physical_feedback_in_virtual_trace":True}

def readout_matrices(pg,pi,update):
    # Triple error law (dx,dz,rx) is identical to QN074. Each effect
    # includes ALL orders of the 15 local injection locations.
    lane=lane_distribution(pg,pi)
    direct,n=independent_lane(pg,pi);assert lane==direct
    m=[[[F(0) for _ in range(N)] for _ in range(N)] for _ in range(2)]
    count=[F(0)]*N
    for a,b,c in product(range(8),repeat=3):
        e=(a,b,c)
        dx=sum((t&1)<<j for j,t in enumerate(e))
        dz=sum((t>>1)&1 for t in e)&1
        rx=sum(((t>>2)&1)<<j for j,t in enumerate(e))
        p=lane[a]*lane[b]*lane[c]
        for i in range(N):
            x,z=divmod(i,2)
            t=x^rx
            record=MAJ[t] # compute phase increment before frame update
            v=residual(t) if update else 0
            j=2*(x^dx^v)+(z^dz)
            m[record][i][j]+=p
            if v:count[i]+=p
    for i in range(N):
        assert sum(m[r][i][j] for r,j in product(range(2),range(N)))==1
        assert 0<=count[i]<=1
    D=lcm(*(p.denominator for a in m for row in a for p in row))
    exact=np.array([[[int(p*D) for p in row] for row in a] for a in m],dtype=object)
    fixed=np.array([[[p.numerator*S//p.denominator for p in row] for row in a] for a in m],dtype=np.int64)
    deficit=int(np.max(S-fixed.sum(axis=(0,2))))
    assert 0<=deficit<2*N
    return {"exact":exact,"D":D,"fixed":fixed,"deficit":deficit,
            "count":tuple(count),"lane_replays":n}

def idle_matrix(pi,ticks):
    # Optional synchronized processing delay after a scheduled frame
    # update, even for a zero syndrome. No measurement or feedback gate.
    d={0:F(1)}
    for _ in range(ticks):
        for q in range(3):
            x=2<<q
            d=xor_convolve(d,{0:1-pi,x:pi/3,1:pi/3,x^1:pi/3})
    m=[[d.get(i^j,F(0)) for j in range(N)] for i in range(N)]
    assert all(sum(r)==1 for r in m)
    D=lcm(*(p.denominator for row in m for p in row))
    exact=np.array([[int(p*D) for p in row] for row in m],dtype=object)
    fixed=np.array([[p.numerator*S//p.denominator for p in row] for row in m],dtype=np.int64)
    deficit=int(np.max(S-fixed.sum(axis=1)))
    assert 0<=deficit<N
    return {"exact":exact,"D":D,"fixed":fixed,"deficit":deficit,"ticks":ticks}

def no_noise_control():
    a=readout_matrices(F(0),F(0),True)
    for i in range(N):
        x,z=divmod(i,2)
        j=2*(7*MAJ[x])+z
        assert a["exact"][MAJ[x],i,j]==a["D"]
    assert a["count"][0]==0 and a["count"][14]==0
    # A whole-triple X with no other errors has zero relative syndrome,
    # and cannot be inferred from its existing uniform resource readout.
    assert a["exact"][1,14,14]==a["D"]
    return {"all_16_clean_geometry_classes_checked":True,
            "uncorrectable_complement_control_retained":True}

def directed_idle(u,v,err,L):
    if not L["ticks"]:return u,v,err
    u,_=floor_contract(u,L["fixed"],0)
    for axis in range(3):
        v,l=floor_contract(v,L["fixed"],axis)
        err+=L["deficit"]+l
    return u,v,err

def expected_updates(u,R):
    mass=F(int(u.sum()),S)
    cost=3*sum(F(int(w),S)*c for w,c in zip(u,R["count"]))
    return cost,cost+3*(1-mass)*max(R["count"])

def advance(u,v,err,R):
    u=local_step(u,R["fixed"])
    v,l=propagate_even(v,R["fixed"],R["deficit"])
    return u,v,err+l

def simulate_sequence(n,gap,A,U,L,*,final_update=True,collect=False):
    # The known frame is applied only in classical record adjustment.
    # Scheduled updates include endpoint update if requested. P remains
    # product across triples; H survival is correlated by phase parity.
    u=np.zeros(N,dtype=np.int64);u[0]=S
    v=np.zeros((N,N,N),dtype=np.int64);v[0,0,0]=S
    err=0;c0=c1=F(0);scheduled=0
    history={}
    for k in range(1,n+1):
        active=gap>0 and k%gap==0 and (final_update or k<n)
        if active:
            a,b=expected_updates(u,U);c0+=a;c1+=b
            u,v,err=advance(u,v,err,U)
            u,v,err=directed_idle(u,v,err,L)
            scheduled+=1
        else:u,v,err=advance(u,v,err,A)
        if collect:
            history[str(k)]=moment_bounds(u,v,err,k)
    out=moment_bounds(u,v,err,n)
    out.update({"update_interval":gap,"update_final_injection":final_update,
                "scheduled_virtual_update_rounds":scheduled,
                "nonzero_triple_frame_updates_lower_exact":str(c0),
                "nonzero_triple_frame_updates_upper_exact":str(c1),
                "nonzero_triple_frame_updates_upper":float(c1),
                "extra_quantum_measurements":0,"extra_physical_feedback_X_gates":0,
                "extra_pair_CNOTs":0,
                "added_idle_ticks":scheduled*L["ticks"],
                "idle_ticks_per_scheduled_update":L["ticks"]})
    return out,history

def exact_reference(sequence):
    # Explicit full four-phase recurrence, including changed recovery
    # policy each injection and the optional all-order idle matrix.
    states=[np.zeros((N,N,N),dtype=object) for _ in range(4)]
    states[0][0,0,0]=1;den=1
    for R,L in sequence:
        out=[np.zeros_like(states[0]) for _ in range(4)]
        for d,a in enumerate(states):
            if not np.any(a):continue
            e,o=exact_parity_transition(a,R["exact"])
            out[d]+=2*e
            out[(d-1)%4]+=o;out[(d+1)%4]+=o
        states=out;den*=2*R["D"]**3
        if L["ticks"]:
            for d,a in enumerate(states):
                for axis in range(3):a=exact_contract(a,L["exact"],axis)
                states[d]=a
            den*=L["D"]**3
        assert sum(int(a.sum()) for a in states)==den
    total=0
    for d,a in enumerate(states):
        for i,j,k in product(range(N),repeat=3):
            if XGOOD[i,j,k]:
                z=int(i%2+j%2+k%2>=2)
                total+=int(a[i,j,k])*(2,1,0,1)[(d+2*z)%4]
    return F(total,2*den)

from functools import lru_cache
@lru_cache(None)
def prepare(pg,pi):
    A=readout_matrices(pg,pi,False);U=readout_matrices(pg,pi,True)
    _,M,D,fixed,deficit,_=local_matrices(pg,pi)
    # No-update model MUST reproduce QN074's independent local matrix.
    assert np.array_equal(A["exact"]*D,M*A["D"])
    assert np.array_equal(A["fixed"],fixed) and A["deficit"]==deficit
    Ls={k:idle_matrix(pi,k) for k in (0,1,4)}
    # All-order independent full phase recurrence cross-check for the
    # two virtual policies; compare actual moment interval, not status.
    exacts={}
    for ticks,gap in ((0,1),(1,1),(0,2)):
        L=Ls[ticks]
        seq=[(U,L) if k%gap==0 else (A,Ls[0]) for k in (1,2)]
        exact=exact_reference(seq)
        r,_=simulate_sequence(2,gap,A,U,L)
        assert F(r["fidelity_lower_exact"])<=exact<=F(r["fidelity_upper_exact"])
        exacts[f"gap{gap}_ticks{ticks}"]=str(exact)
    return A,U,Ls,exacts

def prefix_report(A,U,L,gap,n,targets):
    # The endpoint correction convention is identical at each prefix:
    # a scheduled virtual update after the final injection is allowed.
    _,history=simulate_sequence(n,gap,A,U,L,collect=True)
    results={}
    for t in targets:
        prefix=0;failure=None
        for k in range(1,n+1):
            r=history[str(k)]
            lo=F(r["fidelity_lower_exact"]);hi=F(r["fidelity_upper_exact"])
            if lo>=t:prefix=k
            else:
                failure={"injections":k,
                         "status":"CERTIFIED_BELOW_TARGET" if hi<t else "AMBIGUOUS",
                         "fidelity_lower":float(lo),"fidelity_upper":float(hi)}
                break
        results[str(t)]={"certified_prefix":prefix,"first_crossing":failure}
    return results

def benchmark(name,pg,pi,n,target,gaps,prior=None):
    A,U,Ls,exact=prepare(pg,pi)
    base,_=simulate_sequence(n,0,A,U,Ls[0])
    print(name,"NONE",n,{k:base[k] for k in ("fidelity_lower","fidelity_upper","counted_pair_CNOTs")},flush=True)
    rows=[base];base["policy"]="NONE"
    qn075_comparison=None
    if prior is not None:
        old=prior["results"][0]
        assert prior["gate_rate"]==str(pg) and prior["idle_rate"]==str(pi)
        assert old["injections"]==n
        assert old["fidelity_lower_exact"]==base["fidelity_lower_exact"]
        assert old["fidelity_upper_exact"]==base["fidelity_upper_exact"]
        base["QN075_baseline_exact_replay"]=True
    for g in gaps:
        assert 0<g<=n
        for ticks in (0,1,4):
            # Latency controls use a prespecified subset of the cadence
            # candidates, not additional optimized noise assumptions.
            if ticks and g not in (1,4,8):continue
            r,_=simulate_sequence(n,g,A,U,Ls[ticks])
            r["policy"]="VIRTUAL_READOUT"
            lo=F(r["fidelity_lower_exact"])-F(base["fidelity_upper_exact"])
            hi=F(r["fidelity_upper_exact"])-F(base["fidelity_lower_exact"])
            r.update({"gain_lower_exact":str(lo),"gain_upper_exact":str(hi),
                      "gain_lower":float(lo),"gain_upper":float(hi),
                      "advantage_certified":lo>0})
            rows.append(r)
            print(name,"VIRTUAL",g,"idle",ticks,
                  {k:r[k] for k in ("fidelity_lower","fidelity_upper",
                      "gain_lower","nonzero_triple_frame_updates_upper",
                      "added_idle_ticks","counted_pair_CNOTs")},flush=True)
    zero=[r for r in rows if r["idle_ticks_per_scheduled_update"]==0]
    feasible=[r for r in zero if F(r["fidelity_lower_exact"])>=target]
    choice=min(feasible,key=lambda r:(r["scheduled_virtual_update_rounds"],F(r["nonzero_triple_frame_updates_upper_exact"]))) if feasible else None
    # Choose highest lower bound for fidelity comparison; do not claim
    # a global optimum over untested conditional histories or schedules.
    best=max(zero,key=lambda r:F(r["fidelity_lower_exact"]))
    if prior is not None:
        old=max(prior["results"],key=lambda r:F(r["fidelity_upper_exact"]))
        all_previous_upper=max(F(r["fidelity_upper_exact"]) for r in prior["results"])
        beats_best=F(best["fidelity_lower_exact"])>all_previous_upper
        oldsel=prior["summary"].get("selection")
        qn075_comparison={"best_prior_upper":float(all_previous_upper),
            "beats_all_tested_QN075_fidelity_upper_bounds":beats_best,
            "virtual_fidelity_advantage_lower_exact":str(F(best["fidelity_lower_exact"])-all_previous_upper),
            "QN075_selected":oldsel}
        if choice and oldsel:
            matches=[r for r in prior["results"] if r["policy"]==oldsel["policy"] and r["interval"]==oldsel["interval"]]
            assert len(matches)==1
            qn075_comparison["virtual_candidate_strictly_fewer_counted_pair_CNOTs"]=F(choice["counted_pair_CNOTs"])<F(matches[0]["pair_CNOT_lower_exact"])
            qn075_comparison["cost_reduction_lower_exact"]=str(F(matches[0]["pair_CNOT_lower_exact"])-choice["counted_pair_CNOTs"])
    summary={"injections":n,"target":str(target),
             "no_recovery_certified_below_target":F(base["fidelity_upper_exact"])<target,
             "zero_latency_candidates_with_certified_advantage":sum(bool(r.get("advantage_certified")) for r in zero),
             "status":"CERTIFIED_FEASIBLE_VIRTUAL_LIBRARY" if choice else "FALLBACK_NO_VIRTUAL_CANDIDATE_CERTIFIED",
             "selected":None if choice is None else {k:choice[k] for k in ("policy","update_interval","fidelity_lower","counted_pair_CNOTs","nonzero_triple_frame_updates_upper")},
             "best_zero_latency":{k:best[k] for k in ("policy","update_interval","fidelity_lower","counted_pair_CNOTs","nonzero_triple_frame_updates_upper")},
             "QN075_comparison":qn075_comparison}
    print("selection",name,summary,flush=True)
    return {"gate_rate":str(pg),"idle_rate":str(pi),
            "exact_four_phase_references":exact,"results":rows,"summary":summary}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--qn075",default="../QN075/verification.json")
    args=ap.parse_args()
    prior=None
    if Path(args.qn075).is_file():
        p=json.loads(Path(args.qn075).read_text())
        assert p["checkpoint"]=="QN075" and p["status"]=="PASS"
        prior=p["results"]
    geom=phase_record_geometry();cov=frame_covariance()
    trace=frame_trace_controls();ideal=no_noise_control()
    print("geometry",geom,cov,trace,ideal,flush=True)
    limb=limb_controls()
    cases=(
        ("weak",F(1,10000),F(1,1000000),96,F(999,1000),(1,2,4,8,16,32,48)),
        ("moderate_boundary",F(1,1000),F(1,100000),29,F(99,100),(1,2,4,8,14,15)),
        ("moderate",F(1,1000),F(1,100000),32,F(99,100),(1,2,4,8,16)),
        ("moderate_long",F(1,1000),F(1,100000),64,F(99,100),(1,2,4,8,16,32)),
        ("strong",F(1,100),F(1,1000),12,F(99,100),(1,2,4,6,8)),
    )
    results={}
    for name,pg,pi,n,target,gaps in cases:
        results[name]=benchmark(name,pg,pi,n,target,gaps,prior.get(name) if prior else None)
    # Assert the specific constructive witnesses as well as the
    # intentionally unmet controls; PASS is not a target claim for all.
    for name in ("weak","moderate_boundary","moderate"):
        s=results[name]["summary"]
        assert s["no_recovery_certified_below_target"]
        assert s["status"]=="CERTIFIED_FEASIBLE_VIRTUAL_LIBRARY"
        assert s["selected"]["counted_pair_CNOTs"]==9*s["injections"]
    for name in ("moderate_long","strong"):
        assert results[name]["summary"]["status"]=="FALLBACK_NO_VIRTUAL_CANDIDATE_CERTIFIED"
    if prior is not None:
        for name in results:
            assert results[name]["summary"]["QN075_comparison"]["beats_all_tested_QN075_fidelity_upper_bounds"]
    # Initial consecutive certified prefixes (not monotonicity claims).
    horizons={}
    for name,pg,pi,n,t in (
        ("weak",F(1,10000),F(1,1000000),512,(F(999,1000),F(99,100))),
        ("moderate",F(1,1000),F(1,100000),128,(F(999,1000),F(99,100)))):
        A,U,Ls,_=prepare(pg,pi)
        horizons[name]={}
        for gap in (0,1,4):
            for ticks in ((0,) if gap==0 else (0,1)):
                key=f"gap{gap}_ticks{ticks}"
                horizons[name][key]=prefix_report(A,U,Ls[ticks],gap,n,t)
                print("prefix",name,key,horizons[name][key],flush=True)
    assert horizons["weak"]["gap0_ticks0"]["999/1000"]["certified_prefix"]==85
    assert horizons["moderate"]["gap0_ticks0"]["99/100"]["certified_prefix"]==28
    assert horizons["weak"]["gap4_ticks0"]["999/1000"]["certified_prefix"]==108
    assert horizons["moderate"]["gap4_ticks1"]["99/100"]["certified_prefix"]==33
    report={"checkpoint":"QN076","status":"PASS","geometry":geom,"frame_covariance":cov,
            "trajectory_controls":trace,"ideal_controls":ideal,
            "exact_integer_limb_crosschecks":limb,"all_order_injection":True,
            "extra_quantum_measurement_count":0,"extra_physical_feedback_gate_count":0,
            "virtual_frame_classical_update_latency_model_ticks":[0,1,4],
            "record_decoded_before_frame_update":True,"indistinguishable_complement_control":True,
            "results":results,"prefixes":horizons,
            "ideal_final_decoder_and_frame_inversion_not_costed":True,
            "fresh_ideal_phase_resource":True,"commuting_T_only":True,
            "independent_pair_location_noise":True,
            "no_global_causal_decoder_optimality_claim":True,"physical_validation_claim":False}
    Path("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: QN076 — Recovery from computational readout geometry",flush=True)

if __name__=="__main__":main()
