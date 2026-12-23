from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
from itertools import product
import importlib.util
import json
import numpy as np

ROOT=Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location(
    "qn037",ROOT/"QN037"/"verify.py"
)
s=importlib.util.module_from_spec(spec)
spec.loader.exec_module(s)
m=s.m

prior=json.loads(
    (ROOT/"QN037"/"verification.json").read_text()
)
sens=json.loads(
    (ROOT/"QN036"/"verification.json").read_text()
)

def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def neg(x):
    return -x[1],-x[0]

def sub(x,y):
    return add(x,neg(y))

def mul(x,y):
    a=[u*v for u in x for v in y]
    return min(a),max(a)

def div(x,y):
    assert y[0]>0
    return mul(x,(1/y[1],1/y[0]))

def point(x):
    return Q(x),Q(x)

def clip(x,l,h):
    a=max(x[0],l)
    b=min(x[1],h)
    assert a<=b
    return a,b

def dot(a,b):
    x=point(0)
    for u,v in zip(a,b):
        x=add(x,mul(u,v))
    return x

def conjugate(A,r):
    return A@r@A.T

def superop(fn):
    out=np.empty((16,16),dtype=object)
    for i in range(16):
        r=np.zeros((4,4),dtype=object)
        r[i//4,i%4]=Q(1)
        out[:,i]=fn(r).reshape(16)
    return out

def propagate(M,L,U):
    P=np.maximum(M,0)
    N=np.minimum(M,0)
    return P@L+N@U,P@U+N@L

@lru_cache(None)
def operators(name,p):
    a,lam=m.PAR[name]

    I=np.eye(2,dtype=object)
    H=np.kron(
        np.array([[1,1],[1,-1]],dtype=object),I
    )
    J=np.array([[0,-1],[1,0]],dtype=object)
    X=np.array([[0,1],[1,0]],dtype=object)
    Z=np.diag([1,-1]).astype(object)
    K=np.diag([Q(1),a]).astype(object)
    L=np.array([[0,1],[0,0]],dtype=object)

    def at(M,q):
        return np.kron(M,I) if q==0 else np.kron(I,M)

    hg=superop(lambda r:conjugate(H,r)/Q(2))

    cx=[]
    for bit in (0,1):
        C=np.zeros((4,4),dtype=object)
        for j in range(4):
            C[j^int(bool(bit and j&2)),j]=1
        cx.append(superop(lambda r:conjugate(C,r)))

    choices=[]
    for i,(c,z) in enumerate(m.S[name]):
        q=i%2

        Kq,Lq,Jq,Xq,Zq=[
            at(M,q) for M in (K,L,J,X,Z)
        ]

        def background(r):
            r=conjugate(Kq,r)+(1-a*a)*conjugate(Lq,r)
            return (
                (1+lam)/2*r
                +(1-lam)/2*conjugate(Zq,r)
            )

        def active(r):
            r=background(r)

            if (c,z)==m.I:
                return r

            r=(
                (1+c)/2*r
                +(1-c)/2*conjugate(Jq,r)
                +z/2*(Jq@r+r@Jq.T)
            )

            return (
                (1-p)*r
                +p/4*(
                    r+conjugate(Jq,r)
                    +conjugate(Xq,r)
                    +conjugate(Zq,r)
                )
            )

        choices.append(
            (superop(background),superop(active))
        )

    return hg,cx,choices

@lru_cache(None)
def enclosure(name,p,node):
    # Propagate three affine input columns through
    # interval hulls of both local channel choices.

    hg,cx,choices=operators(name,p)

    start=np.zeros((16,3),dtype=object)
    start[[0,1,4,5],:]=np.array(
        [[0,1,0],[0,0,1],[0,0,1],[1,-1,0]],
        dtype=object
    )

    l=np.zeros((3,3),dtype=object)
    u=l.copy()

    for bit in (0,1):
        L=start.copy()
        U=start.copy()

        for t in range(3):
            L,U=propagate(
                cx[bit] if t==1 else hg,L,U
            )

            for i in (2*t,2*t+1):
                if node[i]==-1:
                    a,b=propagate(choices[i][0],L,U)
                    c,d=propagate(choices[i][1],L,U)

                    L=np.minimum(a,c)
                    U=np.maximum(b,d)

                else:
                    L,U=propagate(
                        choices[i][node[i]],L,U
                    )

        for out,M in ((l,L),(u,U)):
            out[0,:]+=(M[0,:]+M[10,:])/Q(2)
            out[1,:]+=(M[1,:]+M[11,:])/Q(2)

            ix=(0,5) if bit==0 else (10,15)
            out[2,:]+=(M[ix[0],:]+M[ix[1],:])/Q(2)

    assert np.all(l<=u)

    # Fully specified schedules must reproduce
    # the existing exact transfer representation.

    if -1 not in node:
        T,V=m.transfer(name,s.phase(name,node),p)

        E=np.array(
            [[1,0],[0,1],[0,1],[-1,0]],
            dtype=object
        )
        O=np.array([0,0,0,1],dtype=object)
        W=np.column_stack((O,E))

        check=np.vstack(
            ((V@W)[:2,:],m.TR@T@W)
        )

        assert np.array_equal(l,check)
        assert np.array_equal(u,check)

    return [
        [(l[i,j],u[i,j]) for j in range(3)]
        for i in range(3)
    ]

def solve_interval(M,b,k):
    det=sub(
        mul(M[0][0],M[1][1]),
        mul(M[0][1],M[1][0])
    )

    # For admissible A:
    # det(I-A)>0 and singular values of I-A
    # lie in [1-k,1+k].

    det=clip(det,(1-k)**2,(1+k)**2)

    return [
        div(
            sub(mul(M[1][1],b[0]),mul(M[0][1],b[1])),
            det
        ),
        div(
            sub(mul(M[0][0],b[1]),mul(M[1][0],b[0])),
            det
        )
    ]

@lru_cache(None)
def accuracy_upper(name,p,n,node):
    F=enclosure(name,p,node)

    b=[F[i][0] for i in range(2)]
    A=[F[i][1:] for i in range(2)]

    r0=F[2][0]
    q=F[2][1:]

    k=m.kappa(name)

    ini=[
        point(Q(1,2)),
        point(Q(-1,2))
    ]

    M=[
        [
            sub(point(int(i==j)),A[i][j])
            for j in range(2)
        ]
        for i in range(2)
    ]

    fixed=solve_interval(M,b,k)

    fixed=[
        clip(fixed[0],0,1),
        clip(fixed[1],Q(-1,2),Q(1,2))
    ]

    steady=clip(add(r0,dot(q,fixed)),0,1)

    y=solve_interval(
        M,
        [sub(ini[i],fixed[i]) for i in range(2)],
        k
    )

    center=add(
        steady,mul(dot(q,y),point(Q(1,n)))
    )

    tail=k**n/(n*(1-k))

    upper=min(
        Q(1),
        steady[1]+(1-k**n)/(n*(1-k)),
        center[1]+tail
    )

    if n<=64:
        x=ini
        acc=Q(0)

        for _ in range(n):
            acc+=clip(add(r0,dot(q,x)),0,1)[1]

            x=[
                add(b[i],dot(A[i],x))
                for i in range(2)
            ]

            x=[
                clip(x[0],0,1),
                clip(x[1],Q(-1,2),Q(1,2))
            ]

        upper=min(upper,acc/n)

    return upper

def bound(name,p,n,cost,node):
    g=node.count(1)

    # Upper bound on the QN037 robust lower-utility
    # objective, not unrestricted physical recovery.

    return (
        max(
            Q(0),
            accuracy_upper(name,p,n,node)
            -m.err(name,g,s.D,s.EPS)
        )
        -cost*g
    )

def search(name,p,n,cost,seed):
    active,zero=s.masks(name)

    root=tuple(
        -1 if i in active else 0
        for i in range(6)
    )

    order_data=next(
        r for r in sens["results"][name]
        if Q(r["gate_noise"])==p
    )

    order=[
        r["slot"]
        for r in sorted(
            order_data["add_sensitivities"],
            key=lambda r:(
                -abs(r["exact_stationary_utility_change"]),
                r["slot"]
            )
        )
    ]

    vals={}

    def eval_mask(z):
        if z not in vals:
            vals[z]=s.score(name,p,n,cost,z)
        return vals[z]

    eval_mask(zero)
    eval_mask(tuple(seed))

    def rank(z):
        return -vals[z][0],sum(z),z

    best=min(vals,key=rank)

    bounds={}
    frontier=[]
    pruned=[]

    def push(z):
        U=bound(name,p,n,cost,z)
        bounds[z]=U

        if U<vals[best][0]:
            pruned.append(z)
        else:
            frontier.append(z)

    push(root)

    # Capped branch search.
    # Unresolved nodes retain certified upper bounds.

    budget=2**len(active)-1
    expanded=0

    while frontier and expanded<budget:

        node=min(
            frontier,
            key=lambda z:(
                -bounds[z],z.count(-1),z
            )
        )

        frontier.remove(node)

        if bounds[node]<vals[best][0]:
            pruned.append(node)
            continue

        expanded+=1

        if -1 not in node:
            eval_mask(node)

            assert vals[node][0]<=bounds[node]

            best=min(vals,key=rank)
            continue

        j=next(i for i in order if node[i]==-1)

        for bit in (0,1):
            z=list(node)
            z[j]=bit
            push(tuple(z))

    U=max(
        [vals[best][0]]
        +[bounds[z] for z in frontier]
    )

    gap=U-vals[best][0]

    selected=(
        best
        if best!=zero and vals[best][0]>vals[zero][1]
        else zero
    )

    selected_gap=U-vals[selected][0]

    return (
        selected,best,vals,bounds,pruned,
        frontier,gap,selected_gap,expanded,budget
    )

def run(name,p,n,cost,seed):
    (
        selected,best,vals,bounds,pruned,
        frontier,gap,sgap,expanded,budget
    )=search(name,p,n,cost,seed)

    # Offline exhaustive verification of EVERY
    # generated subcube certificate.

    ref,rsel,opt,finalists=s.reference(
        name,p,n,cost
    )

    for node,U in bounds.items():

        actual=max(
            v[0]
            for z,v in ref.items()
            if all(
                i==-1 or i==j
                for i,j in zip(node,z)
            )
        )

        assert actual<=U,(
            name,p,n,cost,node,float(actual),float(U)
        )

    optimum=max(v[0] for v in ref.values())

    assert optimum-vals[best][0]<=gap
    assert optimum-vals[selected][0]<=sgap

    f,_=m.exact(
        name,s.phase(name,selected),p,n
    )

    zero=(0,)*6

    assert (
        selected==zero
        or ref[selected][0]>ref[zero][1]
    )

    eliminated=sum(
        2**z.count(-1) for z in pruned
    )

    out={
        "bits":n,
        "gate_noise":str(p),
        "cost_per_control":str(cost),
        "selected_mask":list(selected),
        "best_lower_bound_mask":list(best),
        "exhaustive_robust_selection":list(rsel),
        "action":"RECOVER" if selected!=zero else "SKIP",
        "selected_accuracy":float(f),
        "exact_selected_utility":float(
            f-cost*sum(selected)
        ),
        "nominal_gap_from_reference":float(
            opt-(f-cost*sum(selected))
        ),
        "robust_lower_objective_gap_upper":float(gap),
        "robust_lower_objective_gap_upper_exact":s.ceil(gap),
        "selected_lower_objective_gap_upper_exact":s.ceil(sgap),
        "certified_best_lower_objective":gap==0,
        "same_selection_as_reference":selected==rsel,
        "leaf_scores_evaluated":len(vals),
        "exhaustive_library_size":len(ref),
        "interval_nodes_bounded":len(bounds),
        "nodes_expanded":expanded,
        "node_budget":budget,
        "unresolved_subcubes":len(frontier),
        "pruned_subcubes":len(pruned),
        "pruned_mask_count":eliminated,
        "all_node_bounds_offline_verified":True,
        "generated_bounds":[
            {
                "node":list(z),
                "upper_exact":s.ceil(U)
            }
            for z,U in bounds.items()
        ]
    }

    print(
        name,p,n,cost,
        "leaf",len(vals),"/",len(ref),
        "nodes",len(bounds),
        "pruned",eliminated,
        "gap",float(gap),
        "match",selected==rsel,
        flush=True
    )

    return out

if __name__=="__main__":

    results={}

    for name,rows in prior["results"].items():
        results[name]=[]

        for row in rows:

            p=Q(row["gate_error_probability"])
            n=row["bits"]
            cost=Q(row["cost_per_control"])

            # Representative low/high control noise
            # and both processing horizons.

            if p not in (Q(1,100),Q(1,4)):
                continue

            results[name].append(
                run(
                    name,p,n,cost,
                    row["selected_mask"]
                )
            )

    rows=[
        r for z in results.values() for r in z
    ]

    assert len(rows)==16

    summary={
        "cases":len(rows),
        "all_bounds_verified":all(
            r["all_node_bounds_offline_verified"]
            for r in rows
        ),
        "certified_best_lower_objective_cases":sum(
            r["certified_best_lower_objective"]
            for r in rows
        ),
        "matching_exhaustive_robust_selections":sum(
            r["same_selection_as_reference"]
            for r in rows
        ),
        "total_leaf_scores":sum(
            r["leaf_scores_evaluated"]
            for r in rows
        ),
        "total_exhaustive_masks":sum(
            r["exhaustive_library_size"]
            for r in rows
        ),
        "total_interval_nodes":sum(
            r["interval_nodes_bounded"]
            for r in rows
        ),
        "total_pruned_masks":sum(
            r["pruned_mask_count"]
            for r in rows
        ),
        "max_remaining_objective_gap":max(
            r["robust_lower_objective_gap_upper"]
            for r in rows
        )
    }

    Path("verification.json").write_text(
        json.dumps(
            {
                "checkpoint":"QN038",
                "status":"PASS",
                "exact_interval_arithmetic":True,
                "offline_exhaustive_bound_audit":True,
                "robust_lower_objective_only":True,
                "physical_validation_claim":False,
                "summary":summary,
                "results":results
            },
            indent=2
        )+"\n"
    )

    print(json.dumps(summary,indent=2))
    print(
        "PASS: QN038 — Certified geometric subcube pruning"
    )
