import sympy as S
import contextlib
import io
import hashlib

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EH =====")
print("EXACT REVERSING SYMMETRY")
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

print("\nSTAGE 1: verified source reconstruction")

source = Path(__file__).with_name(
    "CP098_T90C_R29EE.py"
)

raw = source.read_bytes()

assert hashlib.sha256(raw).hexdigest() == (
    "75b20126c8003cc935ecce95bc5b9b8"
    "ea807b1f96be73919d302208e304e5051"
)

print("PASS: EE source integrity")

code = raw.decode()

marker = (
    'print("\\nSTAGE 6: '
    'rank-deficient sector")'
)

assert code.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

with contextlib.redirect_stdout(io.StringIO()):
    exec(
        compile(
            code.split(marker, 1)[0],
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

variables = env["variables"]
rates = env["rates"]

assert len(variables) == 11

print("PASS: EE equations reconstructed")

print("\nSTAGE 2: full scalar reversing symmetry")

parity = {
    k:1,
    n:1,
    r:-1,
    z:1,
    y:1,
    h:-1,
    e:1,
    s:1,
    w:1,
    ps:-1,
    pw:-1
}

assert set(parity) == set(variables)

reflection = {
    x:sign*x
    for x,sign in parity.items()
}

def reverse(expr):
    return S.sympify(expr).xreplace(reflection)

for x in variables:
    check(
        f"involution {x}",
        reverse(reverse(x))-x
    )

check("C even", reverse(c)-c)
check("M even", reverse(m)-m)
check("T even", reverse(T)-T)
check("F even", reverse(F)-F)
check("lambda odd", reverse(l)+l)

for x,dx in zip(variables,rates):
    check(
        f"reversing vector field {x}",
        reverse(dx)+parity[x]*dx
    )

print("PASS: full scalar vector field reversible")

print("\nSTAGE 3: preservation hierarchy parity")

check("Ystar even", reverse(Ystar)-Ystar)
check("Lstar odd", reverse(Lstar)+Lstar)

check(
    "E_dynamic even",
    reverse(E_dynamic)-E_dynamic
)

delta = n*z-r**2

et = (
    E_dynamic+T**2
    -k*r**2/(4*c**2)
)

minor = n*et-Ystar**2
Jstar = n*Lstar-r*Ystar

check("transverse rank even", reverse(delta)-delta)
check("transverse norm even", reverse(et)-et)
check("Gram minor even", reverse(minor)-minor)
check("Gram off-diagonal odd", reverse(Jstar)+Jstar)

print("PASS: Gram residual is even")

print("\nSTAGE 4: reduced vector field")

dependent = {
    y:Ystar,
    h:Lstar,
    e:E_dynamic
}

independent = [
    k,n,r,z,s,w,ps,pw
]

rate_map = dict(zip(variables,rates))

reduced_rates = [
    S.sympify(rate_map[x]).subs(
        dependent,
        simultaneous=True
    )
    for x in independent
]

assert all(
    not dx.has(y,h,e)
    for dx in reduced_rates
)

for x,dx in zip(independent,reduced_rates):
    check(
        f"reduced reversibility {x}",
        reverse(dx)+parity[x]*dx
    )

print("\nSTAGE 5: conservation derivative parity")

gradient = [
    S.diff(E_dynamic,x)
    for x in independent
]

for x,g in zip(independent,gradient):
    check(
        f"gradient parity {x}",
        reverse(g)-parity[x]*g
    )

print("PASS: first conservation derivative is odd")

print(
    "Each directional derivative "
    "reverses observable parity."
)

print(
    "All odd conservation derivatives "
    "vanish at reflection-fixed states."
)

print("\nSTAGE 6: symmetric subspace")

fixed = {
    r:S.Integer(0),
    ps:S.Integer(0),
    pw:S.Integer(0)
}

def fixed_at(expr):
    return red(
        S.sympify(expr).subs(
            fixed,
            simultaneous=True
        )
    )

check("symmetric lambda", fixed_at(l))
check("symmetric Lstar", fixed_at(Lstar))
check("symmetric Gram off-diagonal", fixed_at(Jstar))

vfixed = [
    fixed_at(dx)
    for dx in reduced_rates
]

gfixed = [
    fixed_at(g)
    for g in gradient
]

check(
    "first conservation vanishes identically",
    sum(
        g*dx
        for g,dx in zip(gfixed,vfixed)
    )
)

print("Symmetric-subspace velocities:")

for x,dx in zip(independent,vfixed):
    print(f"{x}' = {dx}")

check(
    "symmetric pS velocity",
    vfixed[independent.index(ps)]+s
)

check(
    "symmetric pW velocity",
    vfixed[independent.index(pw)]+w+F
)

# Positivity is imposed on the stated
# mathematical domain, not inferred
# from the symbol names.

kp,np,sp,wp = S.symbols(
    "kp np sp wp",
    positive=True
)

positive_domain = {
    k:kp,
    n:np,
    s:sp,
    w:wp
}

assert (-s).subs(
    positive_domain
).is_negative is True

assert (-w-F).subs(
    positive_domain
).is_negative is True

print(
    "PASS: symmetric subspace "
    "is not dynamically invariant"
)

print("\nSTAGE 7: compact second derivative")

even_indices = [
    i for i,x in enumerate(independent)
    if parity[x] == 1
]

odd_indices = [
    i for i,x in enumerate(independent)
    if parity[x] == -1
]

assert len(even_indices) == 5
assert len(odd_indices) == 3

for i in even_indices:
    check(
        f"even velocity vanishes {independent[i]}",
        vfixed[i]
    )

for i in odd_indices:
    check(
        f"odd gradient vanishes {independent[i]}",
        gfixed[i]
    )

terms = []

# Hessian contribution:
# v^T Hess(E) v

for i in odd_indices:
    for j in odd_indices:

        hij = fixed_at(
            S.diff(
                gradient[i],
                independent[j]
            )
        )

        terms.append(
            vfixed[i]*hij*vfixed[j]
        )

# Vector-field acceleration contribution:
# grad(E)^T Jacobian(v) v

for i in even_indices:
    for j in odd_indices:

        aij = fixed_at(
            S.diff(
                reduced_rates[i],
                independent[j]
            )
        )

        terms.append(
            gfixed[i]*aij*vfixed[j]
        )

assert len(terms) == 24

second_fixed = sum(terms)

assert not second_fixed.has(r,ps,pw)

print(
    "PASS: symmetric second derivative "
    "constructed from 24 terms"
)

print(
    "Operation count:",
    S.count_ops(second_fixed)
)

print("\nSTAGE 8: reproduce EG symmetric witnesses")

d = S.Dummy("delta",real=True)

quadratic = S.Poly(
    23745224885420032*d**2
    +1281905879683828480*d
    -633296532474730535,
    d,
    domain=S.QQ
)

point = {
    k:S.Integer(3),
    n:S.Integer(4),
    s:S.Rational(1409,3844),
    w:S.Integer(1),
    z:d
}

second_slice = red(
    sum(
        term.subs(
            point,
            simultaneous=True
        )
        for term in terms
    )
)

expected_zero_rank = -S.Rational(
    151975168122528419766344445,
    6879979703207078599196672
)

check(
    "EG rational witness second derivative",
    second_slice.subs(d,0)-expected_zero_rank
)

assert expected_zero_rank < 0

num,den = S.fraction(second_slice)

pn = S.Poly(num,d,domain=S.QQ)
pd = S.Poly(den,d,domain=S.QQ)

mp = quadratic.monic()

assert pd.gcd(mp).degree() == 0

remainder = (
    pn.rem(mp)
    *S.invert(pd.rem(mp),mp)
).rem(mp)

expected_rank_two = (
    S.Rational(
        21749285481877937102389,
        1707353646974634230272
    )*d
    -S.Rational(
        205144701240651277324641657635,
        6510562879618730029316243456
    )
)

check(
    "EG algebraic witness second derivative",
    remainder.as_expr()-expected_rank_two
)

assert not remainder.is_zero

print("PASS: both EG obstructions reproduced")

print("\nSTAGE 9: general symmetric structure")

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

assert Srequired.subs(
    positive_domain
).is_positive is True

check(
    "symmetric Gram rank",
    fixed_at(delta)-n*z
)

print("Symmetric realizability conditions:")
print("K,N,IW > 0")
print("Z >= 0")
print("IS = 3/(4*K)+28*N/(961*IW)")
print("Lstar = 0")
print("Gram residual = N*Z*minor")
print("E_dynamic prime = 0")
print("E_dynamic second must vanish")

print("\n===== R29EH SUMMARY =====")
print("SOURCE INTEGRITY: PASS")
print("FULL SCALAR REVERSIBILITY: PASS")
print("PRESERVATION HIERARCHY PARITY: PASS")
print("REDUCED VECTOR FIELD REVERSIBILITY: PASS")
print("CONSERVATION DERIVATIVE PARITY: PASS")
print("SYMMETRIC FIRST DERIVATIVE: PASS")
print("SYMMETRIC SUBSPACE NONINVARIANCE: PASS")
print("COMPACT SECOND DERIVATIVE: PASS")
print("EG SYMMETRIC WITNESS REPRODUCTION: PASS")
print("GENERAL SIGN CLASSIFICATION: OPEN")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
