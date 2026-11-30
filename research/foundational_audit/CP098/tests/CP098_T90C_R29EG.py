import sympy as S
import contextlib
import io
import hashlib

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EG =====")
print("HIGHER PRESERVATION OF EXACT ADMISSIBLE STATES")
print("SymPy:",S.__version__)

def red(expr):
    return S.factor(S.cancel(expr))

def check(label,expr):

    t = perf_counter()
    result = red(expr)

    assert result == 0,(label,result)

    print(
        f"PASS: {label} "
        f"({perf_counter()-t:.3f}s)",
        flush=True
    )

print("\nSTAGE 1: reconstruct verified EE system")

source = Path(__file__).with_name(
    "CP098_T90C_R29EE.py"
)

raw = source.read_bytes()

digest = hashlib.sha256(raw).hexdigest()

assert digest == (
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
    "__file__":str(source),
    "__name__":"__main__"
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

variables = env["variables"]
rates = env["rates"]

assert len(variables) == 11

assert rates[6] == 0

print("PASS: canonical E conservation")

print("\nSTAGE 2: reconstructed dynamical system")

# Eliminate Y,L,E using the verified
# preservation identities.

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
    rate_map[x].subs(
        dependent,simultaneous=True
    )
    for x in independent
]

assert len(independent) == 8

assert all(
    not expr.has(y,h,e)
    for expr in reduced_rates
)

assert not E_dynamic.has(y,h,e)

def direction(expr):

    return sum(
        S.diff(expr,x)*dx
        for x,dx in zip(
            independent,reduced_rates
        )
    )

Q = (
    S.Rational(3,2)
    -2*k*s
    +56*k*n/(961*w)
)

check(
    "normal-force tangency",
    direction(Q)
)

check(
    "Y reconstruction tangency",
    direction(Ystar)
    -rate_map[y].subs(
        dependent,simultaneous=True
    )
)

check(
    "L reconstruction tangency",
    direction(Lstar)
    -rate_map[h].subs(
        dependent,simultaneous=True
    )
)

print("PASS: eight-variable reduced system")

print("\nSTAGE 3: exact algebraic state reconstruction")

d = S.Dummy("delta",real=True)

cubic = S.Poly(
    133828087454227300352*d**3
    +7307776607951946181632*d**2
    -1111944920982222517404*d
    +6008774682645325369,
    d,
    domain=S.QQ
)

quadratic = S.Poly(
    23745224885420032*d**2
    +1281905879683828480*d
    -633296532474730535,
    d,
    domain=S.QQ
)

cubic_roots = [
    root for root in cubic.real_roots(
        radicals=False
    )
    if root.is_positive is True
]

quadratic_roots = [
    root for root in quadratic.real_roots(
        radicals=False
    )
    if root.is_positive is True
]

assert len(cubic_roots) == 2
assert len(quadratic_roots) == 1

cases = [
    (-1,cubic_roots[0]),
    (-1,cubic_roots[1]),
    (0,S.Integer(0)),
    (0,quadratic_roots[0]),
    (1,cubic_roots[0]),
    (1,cubic_roots[1])
]

assert len(cases) == 6

print("PASS: all six EF roots reconstructed")

print("\nSTAGE 4: exact algebraic arithmetic")

def minimal_poly(root):

    if root.is_Rational:

        return S.Poly(
            d-root,d,domain=S.QQ
        )

    return S.Poly(
        S.minimal_polynomial(root,d),
        d,
        domain=S.QQ
    ).monic()

def algebraic_reduce(expr,mp):

    numerator,denominator = S.fraction(
        S.cancel(expr)
    )

    pn = S.Poly(
        numerator,d,domain=S.QQ
    )

    pd = S.Poly(
        denominator,d,domain=S.QQ
    )

    assert not pd.is_zero

    pd = pd.rem(mp)

    assert not pd.is_zero,(
        "vanishing algebraic denominator"
    )

    assert pd.gcd(mp).degree() == 0

    inverse = S.invert(pd,mp)

    return (
        pn.rem(mp)*inverse
    ).rem(mp)

# Exact arithmetic controls.

mp_test = S.Poly(
    d**2-2,d,domain=S.QQ
)

assert algebraic_reduce(
    d**2-2,mp_test
).is_zero

assert algebraic_reduce(
    1/d-d/2,mp_test
).is_zero

assert not algebraic_reduce(
    d+1,mp_test
).is_zero

print("PASS: algebraic remainder controls")

print("\nSTAGE 5: derivative preparation")

# Differentiate before any parameter
# restrictions are imposed.

gradient = [
    S.diff(E_dynamic,x)
    for x in independent
]

assert len(gradient) == 8

print("PASS: full conservation gradient")

# Hessian and vector-field Jacobian
# will be constructed only if needed.

hessian = None
jacobian = None

print("\nSTAGE 6: exact witness verification")

stats = {
    "verified_states":0,
    "first_order_obstructions":0,
    "second_order_obstructions":0,
    "higher_order_required":0
}

for index,(rv,root) in enumerate(cases,1):

    tcase = perf_counter()

    rv = S.Integer(rv)

    print(f"\n===== STATE {index} =====")

    print("R =",rv)
    print("delta =",root)
    print("delta approximate =",root.evalf(12))

    mp = minimal_poly(root)

    print("Minimal polynomial degree:",mp.degree())

    point = {
        k:S.Integer(3),
        n:S.Integer(4),
        r:rv,
        z:rv**2/4+d,
        s:S.Rational(1409,3844),
        w:S.Integer(1),
        ps:S.Integer(0),
        pw:S.Integer(0)
    }

    def at(expr):

        return red(
            expr.subs(
                point,simultaneous=True
            )
        )

    def field_value(expr):

        return algebraic_reduce(
            at(expr),mp
        )

    def field_zero(label,expr):

        remainder = field_value(expr)

        assert remainder.is_zero,(
            label,remainder.as_expr()
        )

        print("PASS:",label)

    ys = at(Ystar)
    hs = at(Lstar)
    es = at(E_dynamic)

    ts = at(T)
    cs = at(c)

    ns = point[n]
    ks = point[k]
    zs = point[z]

    et = (
        es+ts**2
        -ks*rv**2/(4*cs**2)
    )

    delta = ns*zs-rv**2

    minor = ns*et-ys**2

    jstar = ns*hs-rv*ys

    gram = red(
        delta*minor-jstar**2
    )

    assert algebraic_reduce(
        gram,mp
    ).is_zero

    print("PASS: exact Gram determinant")

    assert root.is_nonnegative is True

    minor_remainder = algebraic_reduce(
        minor,mp
    )

    minor_value = S.simplify(
        minor_remainder.as_expr().subs(
            d,root
        )
    )

    assert minor_value.is_nonnegative is True,(
        "unresolved PSD sign",
        minor_value
    )

    if root == 0:

        assert algebraic_reduce(
            jstar,mp
        ).is_zero

    print("PASS: exact Gram PSD")

    field_zero("normal-force constraint",Q)

    stats["verified_states"] += 1

    print("Ystar =",ys)
    print("Lstar =",hs)
    print("E_dynamic =",es)

    print("\nFirst conservation compatibility")

    velocity = [
        field_value(dx)
        for dx in reduced_rates
    ]

    grad_at = [
        field_value(g)
        for g in gradient
    ]

    first = S.Poly(
        0,d,domain=S.QQ
    )

    for g,vv in zip(grad_at,velocity):

        first = (
            first+g*vv
        ).rem(mp)

    print(
        "E_dynamic prime remainder:",
        first.as_expr()
    )

    if not first.is_zero:

        stats[
            "first_order_obstructions"
        ] += 1

        print(
            "EXACT OBSTRUCTION: "
            "E_dynamic prime is nonzero."
        )

        print(
            "Approximate residual:",
            first.as_expr().subs(
                d,root
            ).evalf(15)
        )

        print(
            "State elapsed:",
            f"{perf_counter()-tcase:.3f}s"
        )

        continue

    print("PASS: first conservation compatibility")

    print("\nSecond conservation compatibility")

    # E'' = v^T Hess(E) v
    #       + grad(E)^T Jacobian(v) v.
    #
    # Evaluate exact derivative factors
    # before combining them.

    if hessian is None:

        hessian = S.hessian(
            E_dynamic,independent
        )

        jacobian = S.Matrix(
            reduced_rates
        ).jacobian(independent)

        print(
            "PASS: second derivative "
            "structures constructed"
        )

    second = S.Poly(
        0,d,domain=S.QQ
    )

    for i in range(8):

        for j in range(8):

            if velocity[j].is_zero:
                continue

            if not velocity[i].is_zero:

                hij = field_value(
                    hessian[i,j]
                )

                second = (
                    second
                    +velocity[i]
                    *hij
                    *velocity[j]
                ).rem(mp)

            if not grad_at[i].is_zero:

                aij = field_value(
                    jacobian[i,j]
                )

                second = (
                    second
                    +grad_at[i]
                    *aij
                    *velocity[j]
                ).rem(mp)

    print(
        "E_dynamic second remainder:",
        second.as_expr()
    )

    if not second.is_zero:

        stats[
            "second_order_obstructions"
        ] += 1

        print(
            "EXACT OBSTRUCTION: "
            "E_dynamic second derivative "
            "is nonzero."
        )

        print(
            "Approximate residual:",
            second.as_expr().subs(
                d,root
            ).evalf(15)
        )

    else:

        stats[
            "higher_order_required"
        ] += 1

        print(
            "PASS: second conservation "
            "compatibility"
        )

        print(
            "Higher preservation required."
        )

    print(
        "State elapsed:",
        f"{perf_counter()-tcase:.3f}s"
    )

print("\nSTAGE 7: classification audit")

for name,value in stats.items():

    print(f"{name}: {value}")

assert stats["verified_states"] == 6

assert (
    stats["first_order_obstructions"]
    +stats["second_order_obstructions"]
    +stats["higher_order_required"]
    ==6
)

excluded = (
    stats["first_order_obstructions"]
    +stats["second_order_obstructions"]
)

print("Exact states excluded:",excluded)

if excluded == 6:

    print(
        "All six EF states fail "
        "higher conservation compatibility."
    )

    print(
        "This excludes these six states "
        "from persistent trajectories."
    )

else:

    print(
        "Some states survive the tested "
        "conservation orders."
    )

    print(
        "Survival does not prove "
        "persistent existence."
    )

print("\n===== R29EG SUMMARY =====")
print("EE SOURCE INTEGRITY: PASS")
print("REDUCED VECTOR FIELD: PASS")
print("SIX EXACT ROOTS: PASS")
print("ALGEBRAIC ARITHMETIC: PASS")
print("GRAM REALIZABILITY: PASS")
print("HIGHER CONSERVATION TESTS: COMPLETE")
print("EXACT STATES EXCLUDED:",excluded)
print(
    "STATES REQUIRING HIGHER ORDERS:",
    stats["higher_order_required"]
)
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
