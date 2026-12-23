"""QN049: exact non-Clifford protected computation."""

from collections import defaultdict, Counter
from fractions import Fraction as F
from pathlib import Path
import json

ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
SQ2 = (0, 1, 0, 0)
TNUM = (0, 1, 0, 1)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def scale(x, n):
    return tuple(a*n for a in x)


def conj(x):
    a,b,c,d = x
    return a,b,-c,-d


def mul(x,y):
    a,b,c,d = x
    e,f,g,h = y
    return (
        a*e+2*b*f-c*g-2*d*h,
        a*f+b*e-c*h-d*g,
        a*g+2*b*h+c*e+2*d*f,
        a*h+b*g+c*f+d*e
    )


def real(x, den=1):
    assert x[2:] == (0,0)
    return F(x[0],den), F(x[1],den)


def numeric(v):
    return float(v[0]) + 2**0.5*float(v[1])


def exact(v):
    return {
        "rational": str(v[0]),
        "sqrt2": str(v[1]),
        "numeric": numeric(v)
    }


def denominator(g):
    return 2 if g[0] in ("H", "T", "TDG") else 1


def action(g, x, physical=False):
    op,a,*tail = g

    def bit(j):
        return 2*j+1 if physical else j

    def flip(j):
        return (3 << (2*j)) if physical else (1 << j)

    v = (x >> bit(a)) & 1

    if op == "H":
        return [
            (x, scale(SQ2, (-1)**v)),
            (x^flip(a), SQ2)
        ]

    if op == "X":
        return [(x^flip(a), ONE)]

    if op in ("T", "TDG"):
        phase = TNUM if op == "T" else conj(TNUM)
        return [(x, phase if v else scale(ONE,2))]

    if op in ("CZ", "CCZ"):
        parity = v
        for j in tail:
            parity *= (x >> bit(j)) & 1
        return [(x, scale(ONE, (-1)**parity))]

    if op in ("CNOT", "TOFFOLI"):
        cond = v
        for j in tail[:-1]:
            cond *= (x >> bit(j)) & 1
        return [
            (x ^ (flip(tail[-1]) if cond else 0), ONE)
        ]

    raise ValueError(g)


def vector(m, gates, initial=0, physical=False):
    if physical:
        initial = sum(
            (2 if (initial>>j)&1 else 1) << (2*j)
            for j in range(m)
        )

    state, den, checks = {initial:ONE}, 1, 0

    for g in gates:
        out = defaultdict(lambda: ZERO)

        for x,v in state.items():
            for y,c in action(g,x,physical):
                out[y] = add(out[y],mul(v,c))

        state = {
            x:v for x,v in out.items() if v != ZERO
        }

        den *= denominator(g)

        norm = ZERO
        for v in state.values():
            norm = add(norm,mul(v,conj(v)))

        assert norm == scale(ONE,den*den)

        if physical:
            for x in state:
                for j in range(m):
                    assert ((x >> (2*j)) & 3) in (1,2)
                    checks += 1

    if physical:
        state = {
            sum(
                ((x>>(2*j+1))&1)<<j for j in range(m)
            ):v
            for x,v in state.items()
        }

    return state,den,checks


def vector_equal(A,B):
    s,d,_ = A
    r,e,_ = B

    return all(
        scale(s.get(x,ZERO),e) ==
        scale(r.get(x,ZERO),d)
        for x in s.keys()|r.keys()
    )


def success(A,target):
    s,d,_ = A
    v = s.get(target,ZERO)
    return real(mul(v,conj(v)),d*d)


def ccz(a,b,c):
    # Exact Boolean phase identity:
    # 4abc = a+b+c
    #        -(a xor b)-(a xor c)-(b xor c)
    #        +(a xor b xor c)

    out = [("T",j) for j in (a,b,c)]

    for j,k in ((a,b),(a,c),(b,c)):
        out += [
            ("CNOT",j,k),
            ("TDG",k),
            ("CNOT",j,k)
        ]

    out += [
        ("CNOT",a,c),
        ("CNOT",b,c),
        ("T",c),
        ("CNOT",b,c),
        ("CNOT",a,c)
    ]

    return out


def compile_gates(gates):
    out=[]

    for g in gates:
        if g[0]=="CCZ":
            out.extend(compile_gates(ccz(*g[1:])))

        elif g[0]=="TOFFOLI":
            a,b,c=g[1:]
            out.extend(
                compile_gates([
                    ("H",c),
                    ("CCZ",a,b,c),
                    ("H",c)
                ])
            )

        elif g[0]=="CNOT":
            a,b=g[1:]
            out.extend([
                ("H",b),
                ("CZ",a,b),
                ("H",b)
            ])

        else:
            out.append(g)

    return out


def grover(target, iterations):
    h=[("H",j) for j in range(3)]
    x=[("X",j) for j in range(3)]

    mask=[
        ("X",j)
        for j in range(3)
        if not (target>>j)&1
    ]

    oracle=mask+[("CCZ",0,1,2)]+mask

    diffusion=(
        h+x+[("CCZ",0,1,2)]+x+h
    )

    return h+(oracle+diffusion)*iterations


def adjoint(x,z,h,g):
    # Pauli convention: i^h X^x Z^z.
    op,a,*tail=g
    xa,za=(x>>a)&1,(z>>a)&1

    if op in ("T","TDG"):

        if not xa:
            return [(x,z,h,2,0)]

        sign = -1 if op=="T" else 1

        return [
            (x,z,h,0,1),
            (x,z^(1<<a),(h+1)%4,0,sign)
        ]

    if op=="H":
        if xa!=za:
            x^=1<<a
            z^=1<<a

        h+=2*xa*za

    elif op=="X":
        h+=2*za

    elif op=="CZ":
        b=tail[0]
        xb=(x>>b)&1

        z^=(xa<<b)|(xb<<a)
        h+=2*xa*xb

    else:
        raise ValueError(g)

    return [(x,z,h%4,1,0)]


def score_poly(m,gates,target,budget=150000):
    terms={
        (0,z,0,0):((-1)**((z&target).bit_count()),0)
        for z in range(1<<m)
    }

    den=1<<m
    peak=len(terms)
    expansions=0

    if peak>budget:
        return None,{
            "status":"INCONCLUSIVE_BUDGET",
            "term_budget":budget,
            "observed_terms":peak
        }

    for g in reversed(gates):
        out={}

        for (x,z,a,b),(c,d) in terms.items():

            a+=x.bit_count()

            b+=(
                int(g[0] in ("H","X")) *
                ((x>>g[1])&1)
            )

            h=(x&z).bit_count()%4

            for X,Z,H,e,f in adjoint(x,z,h,g):
                expansions+=1

                diff=(H-(X&Z).bit_count())%4
                assert diff in (0,2)

                s=1 if diff==0 else -1

                u=s*(c*e+2*d*f)
                v=s*(c*f+d*e)

                key=X,Z,a,b
                U,V=out.get(key,(0,0))

                out[key]=(U+u,V+v)

                if out[key]==(0,0):
                    del out[key]

                if len(out)>budget:
                    return None,{
                        "status":"INCONCLUSIVE_BUDGET",
                        "term_budget":budget,
                        "observed_terms":len(out)
                    }

        if g[0] in ("T","TDG"):
            den*=2

        terms=out
        peak=max(peak,len(terms))

    P=defaultdict(lambda:(0,0))

    for (x,z,a,b),(c,d) in terms.items():
        if not x:
            u,v=P[a,b]
            P[a,b]=(u+c,v+d)

    P={
        k:(F(c,den),F(d,den))
        for k,(c,d) in P.items()
        if c or d
    }

    return P,{
        "status":"EXACT",
        "peak_terms":peak,
        "score_terms":len(P),
        "branch_updates":expansions
    }


def evaluate(P,t,u):
    return tuple(
        sum(
            (
                v[j]*t**a*u**b
                for (a,b),v in P.items()
            ),
            F(0)
        )
        for j in (0,1)
    )


def density(m,gates,target,t,u):
    # Independent Schrodinger-picture verification.

    rho={(0,0):ONE}
    den=1

    for g in gates:
        out=defaultdict(lambda:ZERO)

        for (x,y),v in rho.items():
            for a,c in action(g,x):
                for b,d in action(g,y):

                    out[a,b]=add(
                        out[a,b],
                        mul(mul(c,v),conj(d))
                    )

        den*=denominator(g)**2

        for (a,b),v in out.items():

            h=(a^b).bit_count()

            extra=(
                int(g[0] in ("H","X")) *
                (((a^b)>>g[1])&1)
            )

            n=(
                t.numerator**h *
                t.denominator**(m-h)
            )

            n*=(
                u.numerator**extra *
                u.denominator**(1-extra)
            )

            out[a,b]=scale(v,n)

        den*=t.denominator**m*u.denominator

        rho={
            k:v for k,v in out.items()
            if v!=ZERO
        }

        trace=ZERO

        for (a,b),v in rho.items():
            if a==b:
                trace=add(trace,v)

        assert trace==scale(ONE,den)

    return real(
        rho.get((target,target),ZERO),den
    )


def main():
    truth=0

    for name in ("CCZ","TOFFOLI"):
        ideal=[(name,0,1,2)]
        compiled=compile_gates(ideal)

        for x in range(8):

            assert vector_equal(
                vector(3,ideal,x),
                vector(3,compiled,x,True)
            )

            truth+=1

    cases=[
        (
            "ramsey_T",
            1,
            [("H",0),("T",0),("H",0)],
            0,
            (F(1,2),F(1,4))
        ),
        (
            "toffoli",
            3,
            [
                ("X",0),
                ("X",1),
                ("TOFFOLI",0,1,2)
            ],
            7,
            (F(1),F(0))
        ),
        (
            "grover_3q_one_iteration",
            3,
            grover(5,1),
            5,
            (F(25,32),F(0))
        ),
        (
            "grover_3q_two_iterations",
            3,
            grover(5,2),
            5,
            (F(121,128),F(0))
        )
    ]

    results={}
    matches=0

    for name,m,ideal,target,expected in cases:

        gates=compile_gates(ideal)

        reference=vector(m,ideal)
        protected=vector(m,gates,physical=True)

        assert vector_equal(reference,protected)
        assert success(protected,target)==expected

        P,stats=score_poly(m,gates,target)

        assert P is not None,(name,stats)

        points={
            "ideal":(F(1),F(1)),
            "raw":(F(4,5),F(1)),
            "perfectly_shared":(F(1),F(1)),
            "imperfect_shared":(F(24,25),F(49,50))
        }

        scores={}

        for label,(t,u) in points.items():

            v=evaluate(P,t,u)

            assert v==density(
                m,gates,target,t,u
            ),(name,label)

            matches+=1
            scores[label]=exact(v)

        assert evaluate(P,F(1),F(1))==expected

        counts=Counter(g[0] for g in gates)

        R={
            "logical_qubits":m,
            "physical_qubits":2*m,
            "primitive_slots":len(gates),
            "T_and_TDG_count":
                counts["T"]+counts["TDG"],
            "code_membership_checks":protected[2],
            "recovery_operations_under_ideal_shared_noise":0,
            "scores":scores,
            **stats
        }

        results[name]=R

        print(
            name,
            {
                **R,
                "scores":{
                    k:v["numeric"]
                    for k,v in scores.items()
                }
            },
            flush=True
        )

    P,control=score_poly(
        1,cases[0][2],0,budget=2
    )

    assert P is None

    assert control["status"]=="INCONCLUSIVE_BUDGET"

    report={
        "checkpoint":"QN049",
        "status":"PASS",
        "exact_field":"Q(sqrt(2), i)",
        "CCZ_and_Toffoli_basis_action_checks":truth,
        "independent_exact_density_matches":matches,
        "results":results,
        "budget_control":control,
        "physical_validation_claim":False,
        "generic_efficient_classical_simulation_claim":False,
        "fault_tolerant_T_cost_claim":False
    }

    Path("verification.json").write_text(
        json.dumps(report,indent=2)+"\n"
    )

    print(
        "PASS: QN049 — Exact protected non-Clifford computation"
    )


if __name__=="__main__":
    main()
