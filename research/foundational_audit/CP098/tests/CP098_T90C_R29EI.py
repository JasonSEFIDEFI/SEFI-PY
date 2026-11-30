import sympy as S
import contextlib
import io
import hashlib

from pathlib import Path
from itertools import product
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EI =====")
print("SYMMETRIC-SECTOR COMMON-ROOT CLASSIFICATION")
print("SymPy:", S.__version__)

def red(expr):
    return S.factor(S.cancel(expr))

def check(label, expr):
    t = perf_counter()
    result = red(expr)

    assert result == 0, (label, result)

    print(
        f"PASS: {label} "
        f"({perf_counter()-t:.3f}s)",
        flush=True
    )

print("\nSTAGE 1: verified EH reconstruction")

source = Path(__file__).with_name(
    "CP098_T90C_R29EH.py"
)

raw = source.read_bytes()

digest = hashlib.sha256(raw).hexdigest()

assert digest == (
    "c43c46e7dfb0bb0362a134a62af2fd1387"
    "b2787798e29998c998ebcfbbc0a9f1"
)

print("PASS: EH source integrity")

code = raw.decode()

marker = (
    'print("\\nSTAGE 8: '
    'reproduce EG symmetric witnesses")'
)

assert code.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

with contextlib.redirect_stdout(io.StringIO()):
    exec(
        compile(
            code.split(marker,1)[0],
            str(source),
            "exec"
        ),
        env
    )

k,n,r,z,y,h,e,s,w,ps,pw = (
    env[name] for name in (
        "k","n","r","z","y","h","e",
        "s","w","ps","pw"
    )
)

c,m,T,F,l = (
    env[name] for name in (
        "c","m","T","F","l"
    )
)

Ystar = env["Ystar"]
Lstar = env["Lstar"]
E_dynamic = env["E_dynamic"]

terms = env["terms"]
fixed_at = env["fixed_at"]

assert len(terms) == 24

print("PASS: 24 derivative terms reconstructed")

print("\nSTAGE 2: symmetric Gram reduction")

Srequired = (
    S.Rational(3,4)/k
    +28*n/(961*w)
)

Q = (
    S.Rational(3,2)
    -2*k*s
    +56*k*n/(961*w)
)

check(
    "normal-force elimination",
    Q.subs(s,Srequired)
)

Ysym = fixed_at(Ystar)
Lsym = fixed_at(Lstar)
Esym = fixed_at(E_dynamic)
Tsym = fixed_at(T)

check("symmetric Lstar", Lsym)

minor = red(
    n*(Esym+Tsym**2)-Ysym**2
)

print(
    "Symmetric Gram residual = N*Z*minor"
)

assert not minor.has(r,ps,pw)

print("\nSTAGE 3: polynomial structure")

def polynomial(expr, variable):

    num,den = S.fraction(
        S.cancel(expr)
    )

    assert not den.has(variable), (
        "Unexpected variable denominator",
        den
    )

    return S.Poly(num,variable),den

mpoly,mden = polynomial(minor,z)

print("Gram minor degree:",mpoly.degree())

assert mpoly.degree() <= 2

# Establish a degree bound for E''
# without expanding the full sum.

term_degrees = []

for index,term in enumerate(terms,1):

    if term == 0:
        continue

    p,den = polynomial(term,z)

    term_degrees.append(p.degree())

    print(
        f"Term {index}: degree {p.degree()}",
        flush=True
    )

degree_bound = max(term_degrees)

print(
    "Second conservation degree bound:",
    degree_bound
)

print("\nSTAGE 4: exact common-root controls")

x = S.Symbol("x")

a = S.Poly(
    (x-1)*(x+2),x,domain=S.QQ
)

b = S.Poly(
    (x-1)*(x+3),x,domain=S.QQ
)

assert a.gcd(b).monic() == S.Poly(
    x-1,x,domain=S.QQ
)

a = S.Poly(
    x**2+1,x,domain=S.QQ
)

b = S.Poly(
    x-1,x,domain=S.QQ
)

assert a.gcd(b).degree() == 0

print("PASS: exact GCD controls")

print("\nSTAGE 5: rational parameter domain")

Kvalues = [
    S.Rational(1,4),
    S.Rational(1,2),
    S.Integer(1),
    S.Integer(3),
    S.Integer(8)
]

Nvalues = [
    S.Rational(1,4),
    S.Integer(1),
    S.Integer(4),
    S.Integer(16)
]

Wvalues = [
    S.Rational(1,4),
    S.Rational(1,2),
    S.Integer(1),
    S.Integer(2),
    S.Integer(4)
]

cases = list(product(
    Kvalues,Nvalues,Wvalues
))

assert len(cases) == 100

print("Exact parameter slices:",len(cases))

stats = {
    "slices":0,
    "A_non_PSD":0,
    "A_conservation_obstruction":0,
    "A_survivors":0,
    "B_coprime":0,
    "B_no_positive_common_root":0,
    "B_surviving_slices":0,
    "B_surviving_roots":0,
    "B_identically_zero_pair":0,
    "unresolved":0
}

survivors = []

a_positive = 0
a_negative = 0
a_zero = 0

def exact_sign(expr):

    expr = S.simplify(expr)

    if expr == 0 or expr.is_zero is True:
        return 0

    if expr.is_positive is True:
        return 1

    if expr.is_negative is True:
        return -1

    return None

print("\nSTAGE 6: classify both symmetric branches")

for index,(kv,nv,wv) in enumerate(cases,1):

    sv = (
        S.Rational(3,4)/kv
        +28*nv/(961*wv)
    )

    assert kv > 0
    assert nv > 0
    assert wv > 0
    assert sv > 0

    point = {
        k:kv,
        n:nv,
        w:wv,
        s:sv
    }

    assert Q.subs(
        point,simultaneous=True
    ) == 0

    def at(expr):

        return red(
            expr.subs(
                point,
                simultaneous=True
            )
        )

    # Restrict individual derivative
    # factors before combining them.

    minor_slice = at(minor)

    second_slice = red(
        sum(
            term.subs(
                point,
                simultaneous=True
            )
            for term in terms
        )
    )

    assert minor_slice.free_symbols <= {z}
    assert second_slice.free_symbols <= {z}

    # ---------------------------------
    # Branch A: Z=0
    # ---------------------------------

    ma = minor_slice.subs(z,0)
    ea = second_slice.subs(z,0)

    assert ma.is_Rational
    assert ea.is_Rational

    if ma < 0:

        stats["A_non_PSD"] += 1

    else:

        if ea > 0:
            a_positive += 1

        elif ea < 0:
            a_negative += 1

        else:
            a_zero += 1

        if ea != 0:

            stats[
                "A_conservation_obstruction"
            ] += 1

        else:

            stats["A_survivors"] += 1

            survivors.append(
                ("A",kv,nv,wv,S.Integer(0))
            )

            print(
                "BRANCH A SURVIVOR:",
                kv,nv,wv,
                flush=True
            )

    # ---------------------------------
    # Branch B: Z>0
    # ---------------------------------

    pn,pd = S.fraction(minor_slice)
    en,ed = S.fraction(second_slice)

    assert not pd.has(z)
    assert not ed.has(z)
    assert pd != 0
    assert ed != 0

    p = S.Poly(pn,z,domain=S.QQ)
    q = S.Poly(en,z,domain=S.QQ)

    assert p.is_zero or p.degree() <= 2

    assert (
        q.is_zero
        or q.degree() <= degree_bound
    )

    if p.is_zero and q.is_zero:

        stats[
            "B_identically_zero_pair"
        ] += 1

        survivors.append(
            ("B-continuum",kv,nv,wv)
        )

    else:

        gcd = p.gcd(q)

        if gcd.degree() == 0:

            stats["B_coprime"] += 1

            # Explicit Bezout certificate:
            # A*p+B*q=1.

            aa,bb,gg = p.gcdex(q)

            assert gg.degree() == 0
            assert aa*p+bb*q == gg

        else:

            positive_roots = []
            unknown = []

            for root in gcd.real_roots(
                radicals=False
            ):

                sign = exact_sign(root)

                if sign is None:

                    unknown.append(root)

                elif sign > 0:

                    positive_roots.append(root)

            if unknown:

                stats["unresolved"] += len(
                    unknown
                )

                print(
                    "UNRESOLVED ROOT SIGNS:",
                    unknown
                )

            if positive_roots:

                stats[
                    "B_surviving_slices"
                ] += 1

                stats[
                    "B_surviving_roots"
                ] += len(positive_roots)

                for root in positive_roots:

                    survivors.append(
                        ("B",kv,nv,wv,root)
                    )

                    print(
                        "BRANCH B SURVIVOR:",
                        kv,nv,wv,root,
                        flush=True
                    )

            elif not unknown:

                stats[
                    "B_no_positive_common_root"
                ] += 1

    stats["slices"] += 1

    if index % 5 == 0:

        print(
            f"Completed {index}/{len(cases)}; "
            f"A survivors={stats['A_survivors']}; "
            f"B roots={stats['B_surviving_roots']}",
            flush=True
        )

print("\nSTAGE 7: classification audit")

assert stats["slices"] == len(cases)

assert (
    stats["A_non_PSD"]
    +stats["A_conservation_obstruction"]
    +stats["A_survivors"]
    ==len(cases)
)

for name,value in stats.items():

    print(f"{name}: {value}")

print("\nPSD-admissible Branch A signs:")

print("E'' positive:",a_positive)
print("E'' negative:",a_negative)
print("E'' zero:",a_zero)

print("\nSurviving states:")

for item in survivors:

    print(item)

print("\nSTAGE 8: reproduce EG parameter slice")

point = {
    k:S.Integer(3),
    n:S.Integer(4),
    w:S.Integer(1),
    s:S.Rational(1409,3844)
}

minor_reg = red(
    minor.subs(
        point,simultaneous=True
    )
)

second_reg = red(
    sum(
        term.subs(
            point,simultaneous=True
        )
        for term in terms
    )
)

assert minor_reg.subs(z,0) > 0

check(
    "EG rational obstruction",
    second_reg.subs(z,0)
    +S.Rational(
        151975168122528419766344445,
        6879979703207078599196672
    )
)

pn,pd = S.fraction(minor_reg)
en,ed = S.fraction(second_reg)

p = S.Poly(pn,z,domain=S.QQ)
q = S.Poly(en,z,domain=S.QQ)

assert p.gcd(q).degree() == 0

print(
    "PASS: EG independent-sector "
    "common-root obstruction"
)

print("\nSTAGE 9: interpretation stop-gate")

if survivors:

    print(
        "Some selected states survive "
        "second conservation compatibility."
    )

    print(
        "Fourth and higher even derivatives "
        "remain necessary."
    )

elif stats["unresolved"]:

    print(
        "No confirmed survivors, "
        "but exact classifications remain open."
    )

else:

    print(
        "All selected symmetric slices "
        "excluded through second conservation."
    )

    print(
        "This is a finite-slice result, "
        "not a global obstruction theorem."
    )

print("\n===== R29EI SUMMARY =====")
print("EH SOURCE INTEGRITY: PASS")
print("SYMMETRIC GRAM REDUCTION: PASS")
print("POLYNOMIAL STRUCTURE: PASS")
print("EXACT GCD CONTROLS: PASS")
print("RATIONAL SLICES:",stats["slices"])
print("BRANCH A SURVIVORS:",stats["A_survivors"])
print(
    "BRANCH B SURVIVING ROOTS:",
    stats["B_surviving_roots"]
)
print(
    "BRANCH B ZERO PAIRS:",
    stats["B_identically_zero_pair"]
)
print("UNRESOLVED:",stats["unresolved"])
print("EG REGRESSION: PASS")
print("GLOBAL SIGN CLASSIFICATION: OPEN")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
