"""QN059: exact support-restricted flag erasure and two-pair compilation."""

from fractions import Fraction as F
from itertools import product
from math import comb, sqrt
from pathlib import Path
import json


def relabel(x,m):
    for j in range(m):
        if x>>m&1:
            x^=1<<j

    for j in range(m):
        if x>>j&1:
            x^=1<<m

    return x


def support(m):
    full=(1<<(m+1))-1

    return {
        0:F(m-1,2*m),
        **{
            full^(1<<j):F(1,2*m)
            for j in range(m+1)
        }
    }


def geometry(m):
    assert m>=2 and m%2==0

    full=(1<<m)-1
    beta=F(1,2*m)

    branches={
        (0,0):F(m-1,2*m),
        (1,0):beta
    }

    branches.update({
        (0,1<<j):beta
        for j in range(m)
    })

    out={}

    for (flag,x),p in branches.items():
        if flag:
            x^=full

        # On the populated support, two bits suffice.
        new=(x&3)==3
        old=x==full

        assert new==old
        assert flag^int(new)==0
        assert x not in out

        out[x]=p

    A=support(m)

    assert out=={
        relabel(x,m):p
        for x,p in A.items()
    }

    assert all(
        relabel(x^((1<<(m+1))-1),m)
        ==(relabel(x,m)^(1<<m))
        for x in A
    )

    assert sum(out.values())==1

    if m>2:
        assert (3&3)==3 and 3!=full

    count=0

    if m<=8:
        for e in range(1<<(m+1)):
            old=sum(
                p*(-1)**((e&x).bit_count())
                for x,p in A.items()
            )

            w=e.bit_count()

            assert old==F(
                m-1+(-1)**w*(m+1-2*w),
                2*m
            )

            count+=1

    return {
        "prepared_components":len(out),
        "exact_error_mask_checks":count,
        "flag_reset_on_support":True,
        "off_support_unitary_difference":m>2
    }


# Exact Gaussian rational arithmetic.

def cmul(a,b):
    return (
        a[0]*b[0]-a[1]*b[1],
        a[0]*b[1]+a[1]*b[0]
    )


def cadd(a,b):
    return a[0]+b[0],a[1]+b[1]


def toffoli_certificate():
    u=(F(1,2),F(1,2))
    v=(F(1,2),F(-1,2))

    # V squared equals X.
    assert cadd(
        cmul(u,u),cmul(v,v)
    )==(F(0),F(0))

    assert cadd(
        cmul(u,v),cmul(v,u)
    )==(F(1),F(0))

    for a,b in product((0,1),repeat=2):
        assert b-(a^b)+a==2*a*b

    return 8


def rotate(s,i,j,c,t):
    a,b=s[i],s[j]

    s[i],s[j]=c*a-t*b,t*a+c*b


def cnot(s,a,b):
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


def compiled_gate_list(m,alpha2):
    flag=m
    beta2=(1-alpha2)/(m+1)
    remaining=1-alpha2

    gates=[("R",flag,remaining)]

    for j in range(m):
        transfer=beta2/remaining

        gates.append(
            ("G",flag,j,transfer)
        )

        remaining-=beta2

    for j in range(m):
        gates.append(("C",flag,j))

    # Two-control flag erasure.
    # Exactly compiled into two-pair operations.
    gates += [
        ("V",1,flag),
        ("C",0,1),
        ("D",1,flag),
        ("C",0,1),
        ("V",0,flag)
    ]

    return gates


def run(s,gates,inverse=False):
    s=list(s)

    for g in (
        reversed(gates) if inverse else gates
    ):
        kind=g[0]

        if kind=="C":
            cnot(s,g[1],g[2])

        elif kind in ("V","D"):
            cv(
                s,g[1],g[2],
                (kind=="D")^inverse
            )

        elif kind=="R":
            a,p=g[1:]

            c=sqrt(1-float(p))
            t=sqrt(float(p))

            if inverse:
                t=-t

            for x in range(len(s)):
                if not x>>a&1:
                    rotate(
                        s,x,x^(1<<a),c,t
                    )

        elif kind=="G":
            a,b,p=g[1:]

            c=sqrt(1-float(p))
            t=sqrt(float(p))

            if inverse:
                t=-t

            for x in range(len(s)):
                if x>>a&1 and not x>>b&1:
                    rotate(
                        s,x,
                        x^(1<<a)^(1<<b),
                        c,t
                    )

        else:
            raise ValueError(g)

    return s


def numerical_replay(m,alpha2):
    n=1<<(m+1)

    gates=compiled_gate_list(m,alpha2)

    zero=[0j]*n
    zero[0]=1

    v=run(zero,gates)

    beta2=(1-alpha2)/(m+1)

    expected={
        0:sqrt(float(alpha2)),
        (1<<m)-1:sqrt(float(beta2))
    }

    expected.update({
        1<<j:sqrt(float(beta2))
        for j in range(m)
    })

    err=max(
        abs(a-expected.get(x,0))
        for x,a in enumerate(v)
    )

    assert err<1e-12

    back=run(v,gates,True)

    assert max(
        abs(a-b) for a,b in zip(back,zero)
    )<1e-12

    A=support(m)

    masks=[0]+[
        1<<j for j in range(m+1)
    ]

    masks += [
        (1<<j)|(1<<k)
        for j in range(m+1)
        for k in range(j)
    ]

    for e in masks:
        faulty=list(v)

        for x in A:
            y=relabel(x,m)

            faulty[y]*=(-1)**(
                (x&e).bit_count()
            )

        amp=run(faulty,gates,True)[0]

        target=sum(
            abs(v[relabel(x,m)])**2
            *(-1)**((x&e).bit_count())
            for x in A
        )

        assert abs(amp-target)<1e-12

    basis_checks=0

    for x in range(1<<m):
        if x in expected or x in (3,5,7):
            state=[0j]*n
            state[x]=1

            amp=run(state,gates,True)[0]

            assert abs(
                amp-expected.get(x,0)
            )<1e-12

            basis_checks+=1

    return {
        "numerical_max_preparation_error":err,
        "independent_error_insertion_checks":len(masks),
        "projection_basis_checks":basis_checks
    }


def rotated_alpha2(m,q):
    n=m+1
    t=1-2*float(q)

    a=(m-1)*t**n/(2*m)

    d=(
        t**n+m*t**(n-2)
    )/(2*m)

    b2=(m-1)*n*t*t/(4*m*m)

    return (
        1+(a-d)/sqrt((a-d)**2+4*b2)
    )/2


def counts(m):
    base=6*m
    givens=2*m

    old_toff=2*(2*m-3)
    new_toff=2

    old=base+givens+5*old_toff
    new=base+givens+5*new_toff

    return {
        "m":m,
        "old_Toffoli":old_toff,
        "new_Toffoli_equivalents":new_toff,
        "new_native_three_pair_gates":0,
        "old_compiled_two_pair_gates":old,
        "new_compiled_two_pair_gates":new,
        "new_total_pair_CNOT":base+2*new_toff,
        "new_controlled_V_or_Vdag":3*new_toff,
        "new_pair_Givens":givens,
        "flag_RY_both":2,
        "old_extra_pairs":m-1,
        "new_extra_pairs":1,
        "two_pair_gate_reduction_percent":
            100*(old-new)/old,
        "physical_qubits_removed_from_work_register":
            2*(m-2)
    }


def projection_error(m,q):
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


def resource_fidelity(q):
    pd=projection_error(2,q)
    pa=projection_error(8,q)

    pr=3*q*q-2*q**3

    return (
        (1-pr)*(1-pd-pa+2*pd*pa)
        +pr/2
    )


def main():
    print(
        "\nQN059 — Low-locality syndrome geometry\n"
    )

    checks=toffoli_certificate()

    T=[
        ("V",1,2),
        ("C",0,1),
        ("D",1,2),
        ("C",0,1),
        ("V",0,2)
    ]

    for x in range(8):
        state=[0j]*8
        state[x]=1

        target=x^(4 if x&3==3 else 0)

        v=run(state,T)

        assert all(
            abs(a-int(j==target))<1e-12
            for j,a in enumerate(v)
        )

    rows={}

    for m in (2,4,8,16,32,64):
        R={
            "geometry":geometry(m),
            "resources":counts(m)
        }

        if m<=8:
            R["clean_numeric"]=numerical_replay(
                m,F(m-1,2*m)
            )

            R["rotated_numeric"]=numerical_replay(
                m,rotated_alpha2(m,F(1,100))
            )

        rows[str(m)]=R

        print("m",m,R,flush=True)

    C=counts(8)

    assert C["old_compiled_two_pair_gates"]==194
    assert C["new_compiled_two_pair_gates"]==74
    assert C["new_extra_pairs"]==1

    # Negative control:
    # A single flag Z can produce a false syndrome.
    beta2=F(1,16)

    wrong=1-(1-2*beta2)**2

    assert wrong==F(15,64)

    gates=compiled_gate_list(8,F(7,16))

    z=[0j]*512
    z[0]=1

    v=run(z,gates[:9])

    for x in range(len(v)):
        if x>>8&1:
            v[x]*=-1

    v=run(v,gates[9:])

    observed=1-abs(
        run(v,gates,True)[0]
    )**2

    assert abs(observed-float(wrong))<1e-12

    print(
        "flag_Z_control",
        {
            "false_syndrome_probability_exact":
                str(wrong),
            "independent_numeric_probability":
                observed,
            "not_fault_tolerant":True
        }
    )

    budget={}

    q=F(1,1000)
    ideal=resource_fidelity(q)

    for eta in map(
        F,
        ("0","1/1000000","1/100000","1/10000")
    ):
        old=max(
            F(0),ideal-(194+2)*eta
        )

        new=max(
            F(0),ideal-(74+2)*eta
        )

        assert new>=old

        budget[str(eta)]={
            "old_lower":float(old),
            "new_lower":float(new),
            "old_lower_exact":str(old),
            "new_lower_exact":str(new)
        }

        print(
            "control_budget",
            eta,
            budget[str(eta)],
            flush=True
        )

    report={
        "checkpoint":"QN059",
        "status":"PASS",
        "results":rows,
        "exact_Toffoli_compilation_basis_cases":
            checks,
        "same_rank_one_projection_because_U_zero_is_unchanged":
            True,
        "all_inputs_unitary_equivalence_claim":
            False,
        "flag_Z_false_syndrome_probability":
            str(wrong),
        "extra_control_error_budget":
            budget,
        "budget_scope":
            "added half-diamond error per listed encoded operation; other errors as QN056; lower bounds only",
        "counts_scope":
            "encoded pair CNOT, CV, Givens, flag RY; no physical compilation or data recovery",
        "physical_validation_claim":False,
        "full_fault_tolerance_claim":False
    }

    Path("verification.json").write_text(
        json.dumps(report,indent=2)+"\n"
    )

    print(
        "\nPASS: QN059 — Low-locality syndrome geometry"
    )


if __name__=="__main__":
    main()
