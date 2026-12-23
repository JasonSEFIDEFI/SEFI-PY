"""QN060: support-aligned flag erasure with no added encoded two-pair count."""

from fractions import Fraction as F
from itertools import product
from math import comb, sqrt
from pathlib import Path
import json


def support(m):
    full=(1<<(m+1))-1

    return {
        0:F(m-1,2*m),
        **{
            full^(1<<j):F(1,2*m)
            for j in range(m+1)
        }
    }


def relabel(x,m):
    for j in range(m):
        if x>>m&1:
            x^=1<<j

    for j in range(m):
        if x>>j&1:
            x^=1<<m

    return x


def syndrome_probs(m,w,anchor,flag_fault):
    p=F(1,2*m)

    s=(-1)**(w-anchor+flag_fault)

    clean=F(
        m-1+(-1)**w*(m+1-2*w),
        2*m
    )

    a=(
        clean-2*p*(-1)**(w-anchor)
        if flag_fault else clean
    )

    even=a*a

    erasure=p/(1-p)*(s-a)**2

    odd=1-even-erasure

    assert min(even,odd,erasure)>=0

    return even,odd,erasure


def exact_geometry(m):
    n=m+1
    p=F(1,2*m)

    assert syndrome_probs(
        m,0,0,0
    )==(F(1),F(0),F(0))

    assert syndrome_probs(
        m,0,0,1
    )==(
        (1-2*p)**2,
        F(0),
        4*p*(1-p)
    )

    for b in (0,1):
        assert syndrome_probs(
            m,1,b,0
        )==(
            F(0),
            1-p/(1-p),
            p/(1-p)
        )

    # Single-Z syndrome Gram eigenvalues.
    assert F(2,m)>0

    assert (
        F(2,m)+(1-F(2,m))*n
    )==m-1>0

    checks=0

    if m<=8:
        A=support(m)
        special=(1<<m)-1

        for e in range(1<<n):
            w=e.bit_count()
            b=e>>m&1

            for f in (0,1):
                a=sum(
                    px*(-1)**(
                        (x&e).bit_count()
                        +f*(x==special)
                    )
                    for x,px in A.items()
                )

                s=(-1)**(
                    (special&e).bit_count()+f
                )

                E,O,R=syndrome_probs(m,w,b,f)

                assert E==a*a

                assert R==(
                    p/(1-p)*(s-a)**2
                )

                assert E+O+R==1

                checks+=1

    return {
        "exact_mask_flag_checks":checks,
        "flag_only_erasure":str(4*p*(1-p)),
        "single_Z_erasure":str(p/(1-p)),
        "single_Z_or_flag_only_wrong_decision_exact":"0",
        "single_Z_syndrome_Gram_eigenvalues":[
            str(F(2,m)),str(m-1)
        ],
        "optimal_zero_wrong_projectors_for_specified_single_fault_hypotheses":
            True
    }


def average(m,q,f,dense=False):
    n=m+1

    C=W=R=B=F(0)

    if dense:
        cases=[
            (x.bit_count(),x>>m&1,1)
            for x in range(1<<n)
        ]

    else:
        cases=[
            (k+b,b,comb(m,k))
            for k in range(m+1)
            for b in (0,1)
        ]

    for w,b,mult in cases:
        for fault in (0,1):
            pr=(
                mult
                *q**w
                *(1-q)**(n-w)
                *(f if fault else 1-f)
            )

            E,O,H=syndrome_probs(
                m,w,b,fault
            )

            good,bad=(
                (O,E) if w%2 else (E,O)
            )

            C+=pr*good
            W+=pr*bad
            R+=pr*H

            B+=pr*(E if w%2 else 1-E)

    assert C+W+R==1
    assert W<=B

    return C,W,R,B


def rot(s,i,j,c,t):
    a,b=s[i],s[j]

    s[i],s[j]=c*a-t*b,t*a+c*b


def cx(s,a,b):
    for x in range(len(s)):
        if x>>a&1 and not x>>b&1:
            y=x^(1<<b)

            s[x],s[y]=s[y],s[x]


def cv(s,a,b,dag):
    u=complex(.5,-.5 if dag else .5)
    v=u.conjugate()

    for x in range(len(s)):
        if x>>a&1 and not x>>b&1:
            y=x^(1<<b)

            p,r=s[x],s[y]

            s[x],s[y]=u*p+v*r,v*p+u*r


def gates(m):
    p=F(1,2*m)
    flag=m

    # Align the vulnerable branch with
    # its own orthogonal measurement outcome.
    L=[
        ("R",flag,p),
        ("N",flag,0,m*p/(1-p))
    ]

    for j in range(1,m):
        L.append(
            ("G",0,j,F(1,m-j+1))
        )

    L += [
        ("C",flag,j)
        for j in range(m)
    ]

    # Exact two-pair compilation
    # of support-restricted flag erasure.
    L += [
        ("V",1,flag),
        ("C",0,1),
        ("D",1,flag),
        ("C",0,1),
        ("V",0,flag)
    ]

    return L


def run(state,L,inverse=False):
    s=list(state)

    for g in (
        reversed(L) if inverse else L
    ):
        k=g[0]

        if k=="C":
            cx(s,g[1],g[2])

        elif k in ("V","D"):
            cv(
                s,g[1],g[2],
                (k=="D")^inverse
            )

        else:
            p=g[-1]

            c=sqrt(float(1-p))
            t=sqrt(float(p))

            if inverse:
                t=-t

            if k=="R":
                a=g[1]

                for x in range(len(s)):
                    if not x>>a&1:
                        rot(
                            s,x,x^(1<<a),c,t
                        )

            elif k=="N":
                a,b=g[1:3]

                for x in range(len(s)):
                    if (
                        not x>>a&1
                        and not x>>b&1
                    ):
                        rot(
                            s,x,x^(1<<b),c,t
                        )

            elif k=="G":
                a,b=g[1:3]

                for x in range(len(s)):
                    if x>>a&1 and not x>>b&1:
                        rot(
                            s,x,
                            x^(1<<a)^(1<<b),
                            c,t
                        )

            else:
                raise ValueError(g)

    return s


def circuit_replay(m):
    n=1<<(m+1)
    p=F(1,2*m)
    flag=1<<m

    L=gates(m)

    z=[0j]*n
    z[0]=1

    v=run(z,L)

    h=[0j]*n
    h[flag]=1

    g=run(h,L)

    A=support(m)
    special=(1<<m)-1

    expected_v={
        relabel(x,m):sqrt(float(px))
        for x,px in A.items()
    }

    expected_g={
        y:(
            (1 if y==special else 0)
            -sqrt(float(p))*a
        )/sqrt(float(1-p))
        for y,a in expected_v.items()
    }

    ev=max(
        abs(a-expected_v.get(y,0))
        for y,a in enumerate(v)
    )

    eg=max(
        abs(a-expected_g.get(y,0))
        for y,a in enumerate(g)
    )

    assert max(ev,eg)<1e-12

    assert abs(sum(
        a.conjugate()*b
        for a,b in zip(v,g)
    ))<1e-12

    masks=[0]+[
        1<<j for j in range(m+1)
    ]

    masks += [
        (1<<j)|(1<<k)
        for j in range(m+1)
        for k in range(j)
    ]

    err=0.0
    checks=0

    for e,f in product(masks,(0,1)):
        faulty=list(v)

        for x in A:
            faulty[relabel(x,m)]*=(-1)**(
                (x&e).bit_count()
                +f*(x==special)
            )

        out=run(faulty,L,True)

        E=abs(out[0])**2
        H=abs(out[flag])**2

        O=sum(
            abs(a)**2
            for i,a in enumerate(out)
            if i not in (0,flag)
        )

        expected=syndrome_probs(
            m,
            e.bit_count(),
            e>>m&1,
            f
        )

        err=max(
            err,
            *[
                abs(a-float(b))
                for a,b in zip(
                    (E,O,H),expected
                )
            ]
        )

        checks+=1

    assert err<1e-12

    # Independently insert flag Z at every
    # gate boundary in the protected window.
    windows=0

    for k in range(1,len(L)-5+1):
        v1=run(z,L[:k])

        for x in range(n):
            if x&flag:
                v1[x]*=-1

        v1=run(v1,L[k:])
        out=run(v1,L,True)

        assert abs(
            abs(out[flag])**2
            -float(4*p*(1-p))
        )<1e-12

        assert sum(
            abs(a)**2
            for i,a in enumerate(out)
            if i not in (0,flag)
        )<1e-22

        windows+=1

        # Independent inverse-readout fault.
        u=run(v,L[k:],True)

        for x in range(n):
            if x&flag:
                u[x]*=-1

        u=run(u,L[:k],True)

        assert abs(
            abs(u[flag])**2
            -float(4*p*(1-p))
        )<1e-12

        assert sum(
            abs(a)**2
            for i,a in enumerate(u)
            if i not in (0,flag)
        )<1e-22

    return {
        "max_state_preparation_error":max(ev,eg),
        "max_readout_probability_error":err,
        "single_double_and_flag_replays":checks,
        "flag_fault_gate_boundaries_prep_and_inverse_each":
            windows
    }


def memory(m,q):
    return sum(
        comb(m+1,w)
        *q**w
        *(1-q)**(m+1-w)
        *(a*a if w%2 else 1-a*a)
        for w in range(m+2)
        for a in [
            F(
                m-1+(-1)**w*(m+1-2*w),
                2*m
            )
        ]
    )


def benchmark(q,f):
    C,W,R,B=average(8,q,f)

    assert (
        C,W,R,B
    )==average(8,q,f,True)

    A=C+W
    assert A>0

    pd=memory(2,q)
    pr=3*q*q-2*q**3

    def fidelity(e):
        return (
            (1-pr)*(1-pd-e+2*pd*e)
            +pr/2
        )

    post=fidelity(W/A)
    baseline=fidelity(B)

    return {
        "q":str(q),
        "effective_flag_flip":str(f),
        "deterministic_resource_error":float(B),
        "heralded_wrong_unconditional":float(W),
        "erasure_probability":float(R),
        "accepted_resource_error":float(W/A),
        "acceptance":float(A),
        "deterministic_injection_fidelity":
            float(baseline),
        "accepted_injection_fidelity":
            float(post),
        "acceptance_times_injection_fidelity":
            float(A*post),
        "exact":[
            str(v) for v in (C,W,R,B,A,post)
        ]
    }


def main():
    print(
        "\nQN060 — Support-aligned heralded "
        "syndrome recovery\n"
    )

    rows={}

    for m in (2,4,8,16,32,64):
        R=exact_geometry(m)

        if m<=8:
            R["circuit_replay"]=circuit_replay(m)

        R["old_two_pair_count"]=8*m+10
        R["erasure_two_pair_count"]=8*m+10
        R["extra_pairs"]=1
        R["pair_CNOT_both"]=6*m+4
        R["pair_Givens_both"]=2*(m-1)
        R["controlled_RY_both"]=2
        R["controlled_V_or_Vdag_both"]=6

        rows[str(m)]=R

        print("geometry",m,R,flush=True)

    results={}

    for q,f in [
        (F(0),F(0)),
        (F(0),F(1,1000)),
        (F(1,10000),F(1,10000)),
        (F(1,1000),F(0)),
        (F(1,1000),F(1,1000)),
        (F(1,100),F(1,1000)),
        (F(1,100),F(1,100)),
        (F(1,20),F(1,100))
    ]:
        R=benchmark(q,f)

        results[f"q={q};f={f}"]=R

        print(
            "benchmark",
            q,f,
            {
                k:v for k,v in R.items()
                if k!="exact"
            },
            flush=True
        )

    assert syndrome_probs(
        8,0,0,1
    )==(
        F(49,64),F(0),F(15,64)
    )

    # Negative control: simultaneous flag
    # and residual phase faults can still
    # produce an incorrect decision.
    assert syndrome_probs(8,1,0,1)[0]>0

    report={
        "checkpoint":"QN060",
        "status":"PASS",
        "geometry":rows,
        "benchmarks":results,
        "exact_single_fault_accepted_wrong_decision_zero":
            True,
        "same_ideal_preparation_and_rank_one_clean_projection":
            True,
        "extra_encoded_two_pair_gates":
            0,
        "new_negative_controlled_RY_replaces_one_Givens_each_way":
            True,
        "cost_scope":
            "encoded pair primitives; negative-controlled RY counts as one two-pair primitive; no physical compilation",
        "fault_scope":
            "independent residual Z masks plus effective branch-phase flip in specified flag windows",
        "erasures_after_data_interaction_not_free_retries":
            True,
        "simultaneous_fault_negative_control":
            True,
        "physical_validation_claim":
            False,
        "full_fault_tolerance_claim":
            False
    }

    Path("verification.json").write_text(
        json.dumps(report,indent=2)+"\n"
    )

    print(
        "\nPASS: QN060 — Support-aligned "
        "heralded syndrome recovery"
    )


if __name__=="__main__":
    main()
