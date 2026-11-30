import sympy as S
import contextlib
import io
import hashlib

from pathlib import Path
from itertools import product
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EF =====")
print("EXACT GRAM COMPATIBILITY INVESTIGATION")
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

print("\nSTAGE 1: reconstruct verified EE source")

source = Path(__file__).with_name(
    "CP098_T90C_R29EE.py"
)

raw = source.read_bytes()

print(
    "EE SHA256:",
    hashlib.sha256(raw).hexdigest()
)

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

required = (
    "k","n","r","z","y","h","e",
    "s","w","ps","pw",
    "c","m","T","F","l",
    "variables","rates",
    "Ystar","Lstar","E_dynamic",
    "delta","gram_residual",
    "minor_dynamic","Jstar"
)

assert all(name in env for name in required)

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

delta = env["delta"]
gram_residual = env["gram_residual"]
minor_dynamic = env["minor_dynamic"]
Jstar = env["Jstar"]

variables = env["variables"]
rates = env["rates"]

print("PASS: verified EE equations reconstructed")

print("\nSTAGE 2: admissible rank parameterization")

d = S.Dummy("delta",nonnegative=True)

Zparameter = r**2/n+d

check(
    "Gram minor parameterization",
    delta.subs(z,Zparameter)-n*d
)

Q = (
    S.Rational(3,2)
    -2*k*s
    +56*k*n/(961*w)
)

Srequired = (
    S.Rational(3,4)/k
    +28*n/(961*w)
)

check(
    "normal-force elimination",
    Q.subs(s,Srequired)
)

assert Srequired.is_positive is True

print("K > 0")
print("N > 0")
print("IW > 0")
print("IS determined by Q=0")
print("Z=R**2/N+delta")
print("delta >= 0")

print("\nSTAGE 3: polynomial degree certificates")

def degree_in_z(expr):
    num,den = S.fraction(
        S.cancel(expr)
    )

    assert not den.has(z)

    return S.Poly(num,z).degree()

dy = degree_in_z(Ystar)
dh = degree_in_z(Lstar)
de = degree_in_z(E_dynamic)

print("Degree Ystar:",dy)
print("Degree Lstar:",dh)
print("Degree E_dynamic:",de)

assert dy <= 1
assert dh <= 1
assert de <= 2

# Gram residual:
#
# Delta*(N*Etrans-Ystar**2)
# -(N*Lstar-R*Ystar)**2
#
# Therefore its degree is at most three.

degree_bound = max(
    1+max(de,2*dy),
    2*max(dh,dy)
)

assert degree_bound <= 3

print(
    "PASS: Gram residual degree bound =",
    degree_bound
)

print("\nSTAGE 4: exact PSD classification")

def exact_sign(expr):

    expr = S.simplify(expr)

    if expr == 0 or expr.is_zero is True:
        return 0

    if expr.is_positive is True:
        return 1

    if expr.is_negative is True:
        return -1

    return None

def classify_root(root,minor,jexpr):

    # delta must be nonnegative.
    rank_sign = exact_sign(root)

    if rank_sign is None:
        return "UNRESOLVED"

    if rank_sign < 0:
        return "NEGATIVE_RANK"

    # With N>0, the Schur complement
    # determines PSD of the Gram matrix.
    #
    # Its first diagonal entry is delta.
    # Its second is minor/N.
    #
    # At a determinant root, both
    # must be nonnegative.

    minor_value = minor.subs(d,root)
    minor_sign = exact_sign(minor_value)

    if minor_sign is None:
        return "UNRESOLVED"

    if minor_sign < 0:
        return "NON_PSD"

    if rank_sign == 0:

        jvalue = jexpr.subs(d,root)
        jsign = exact_sign(jvalue)

        if jsign is None:
            return "UNRESOLVED"

        if jsign != 0:
            return "NON_PSD"

    return "PSD_COMPATIBLE"

# Exact classifier controls.

assert classify_root(
    S.Integer(1),
    S.Integer(2),
    S.Integer(0)
) == "PSD_COMPATIBLE"

assert classify_root(
    S.Integer(1),
    S.Integer(-2),
    S.Integer(0)
) == "NON_PSD"

assert classify_root(
    S.Integer(-1),
    S.Integer(2),
    S.Integer(0)
) == "NEGATIVE_RANK"

assert classify_root(
    S.Integer(0),
    S.Integer(2),
    S.Integer(1)
) == "NON_PSD"

assert classify_root(
    S.Integer(0),
    S.Integer(2),
    S.Integer(0)
) == "PSD_COMPATIBLE"

print("PASS: exact PSD classifier controls")

print("\nSTAGE 5: rational parameter slices")

# 3*3*5*1*5 = 225 slices.
#
# These are selected exact test cases,
# not an exhaustive domain covering.

Kvalues = [
    S.Rational(1,2),
    S.Integer(1),
    S.Integer(3)
]

Nvalues = [
    S.Rational(1,2),
    S.Integer(1),
    S.Integer(4)
]

Rvalues = list(map(
    S.Integer,[-4,-1,0,1,4]
))

Wvalues = [S.Integer(1)]

momentum_pairs = [
    (0,0),
    (1,0),
    (-1,0),
    (0,1),
    (0,-1)
]

cases = list(product(
    Kvalues,
    Nvalues,
    Rvalues,
    Wvalues,
    momentum_pairs
))

assert len(cases) == 225

stats = {
    "slices":0,
    "negative_coefficients":0,
    "positive_coefficients":0,
    "mixed_coefficients":0,
    "zero_polynomials":0,
    "nonnegative_roots":0,
    "negative_roots":0,
    "PSD_COMPATIBLE":0,
    "NON_PSD":0,
    "UNRESOLVED":0
}

witnesses = []
unresolved = []
mixed_examples = []

print("Total exact slices:",len(cases))

print("\nSTAGE 6: exact polynomial investigation")

for index,case in enumerate(cases,1):

    kv,nv,rv,wv,momenta = case

    psv,pwv = map(
        S.sympify,momenta
    )

    sv = (
        S.Rational(3,4)/kv
        +28*nv/(961*wv)
    )

    point = {
        k:kv,
        n:nv,
        r:rv,
        w:wv,
        s:sv,
        ps:psv,
        pw:pwv
    }

    assert kv > 0
    assert nv > 0
    assert wv > 0
    assert sv > 0

    assert Q.subs(
        point,
        simultaneous=True
    ) == 0

    def slice_expr(expr):

        restricted = expr.subs(
            point,
            simultaneous=True
        )

        return red(
            restricted.subs(
                z,rv**2/nv+d
            )
        )

    # Substitute rational parameters
    # before combining large expressions.

    ys = slice_expr(Ystar)
    hs = slice_expr(Lstar)
    es = slice_expr(E_dynamic)

    ts = slice_expr(T)
    cs = slice_expr(c)

    ets = (
        es+ts**2
        -kv*rv**2/(4*cs**2)
    )

    minor = red(nv*ets-ys**2)
    jexpr = red(nv*hs-rv*ys)

    residual = red(
        nv*d*minor-jexpr**2
    )

    num,den = S.fraction(residual)

    assert not den.has(d)
    assert den.is_positive is True or \
           den.is_negative is True

    if den < 0:
        num = -num
        den = -den

    poly = S.Poly(num,d,domain=S.QQ)

    stats["slices"] += 1

    if poly.is_zero:

        stats["zero_polynomials"] += 1

        unresolved.append(
            (case,"identically zero residual")
        )

        continue

    assert poly.degree() <= degree_bound

    coeffs = poly.all_coeffs()

    # Uniform coefficient signs provide
    # exact sign certificates on d>0.

    if all(a <= 0 for a in coeffs):

        stats["negative_coefficients"] += 1

        # Strict negativity for d>0.
        assert any(a < 0 for a in coeffs)

    elif all(a >= 0 for a in coeffs):

        stats["positive_coefficients"] += 1

        assert any(a > 0 for a in coeffs)

    else:

        stats["mixed_coefficients"] += 1

        if len(mixed_examples) < 5:
            mixed_examples.append(
                (case,poly.as_expr())
            )

    # Exact real algebraic root isolation.
    # No floating-point root acceptance.

    roots = poly.real_roots(
        multiple=False,
        radicals=False
    )

    for root,multiplicity in roots:

        sign = exact_sign(root)

        if sign is None:

            stats["UNRESOLVED"] += 1

            unresolved.append(
                (case,root,"rank sign")
            )

            continue

        if sign < 0:

            stats["negative_roots"] += 1

            continue

        stats["nonnegative_roots"] += 1

        result = classify_root(
            root,minor,jexpr
        )

        assert result in (
            "PSD_COMPATIBLE",
            "NON_PSD",
            "UNRESOLVED"
        )

        stats[result] += 1

        if result == "PSD_COMPATIBLE":

            witnesses.append({
                "parameters":case,
                "IS":sv,
                "root":root,
                "multiplicity":multiplicity,
                "polynomial":poly.as_expr(),
                "minor":minor,
                "Ystar":ys,
                "Lstar":hs,
                "E_dynamic":es
            })

            print(
                "EXACT PSD-COMPATIBLE ROOT",
                flush=True
            )

            print("Parameters:",case)
            print("Root:",root)
            print("Multiplicity:",multiplicity)

        elif result == "UNRESOLVED":

            unresolved.append(
                (case,root,"PSD sign")
            )

    if index % 15 == 0:

        print(
            f"Completed {index}/{len(cases)} "
            f"slices; compatible roots="
            f"{stats['PSD_COMPATIBLE']}",
            flush=True
        )

print("\nSTAGE 7: rank-boundary certificate")

# At delta=0, the residual is
# exactly minus a square.

aa,bb,cc = S.symbols(
    "aa bb cc",real=True
)

dd = S.Symbol(
    "dd",nonnegative=True
)

abstract_residual = dd*aa-bb**2

check(
    "rank-boundary residual",
    abstract_residual.subs(dd,0)+bb**2
)

assert (-bb**2).is_nonpositive is True

print("At Delta=0, Gram residual=-Jstar**2.")

print("\nSTAGE 8: investigation results")

for name,value in stats.items():

    print(f"{name}: {value}")

assert stats["slices"] == len(cases)

assert (
    stats["negative_coefficients"]
    +stats["positive_coefficients"]
    +stats["mixed_coefficients"]
    +stats["zero_polynomials"]
    ==len(cases)
)

print("\nMixed-sign polynomial examples:")

for case,polynomial in mixed_examples:

    print("Parameters:",case)
    print("Polynomial:",polynomial)

print("\nPSD-compatible root examples:")

for witness in witnesses[:5]:

    for name,value in witness.items():

        print(f"{name}: {value}")

    print()

if unresolved:

    print("Unresolved exact classifications:")

    for item in unresolved[:10]:

        print(item)

print("\nSTAGE 9: interpretation stop-gate")

if witnesses:

    print(
        "Instantaneous geometric compatibility "
        "found in selected slices."
    )

    print(
        "Higher preservation and conservation "
        "must still be verified."
    )

elif unresolved:

    print(
        "No confirmed compatible root; "
        "some classifications remain unresolved."
    )

else:

    print(
        "No PSD-compatible root found "
        "in the selected exact slices."
    )

    print(
        "This does not establish "
        "a global obstruction."
    )

print("\n===== R29EF SUMMARY =====")
print("VERIFIED SOURCE RECONSTRUCTION: PASS")
print("ADMISSIBLE PARAMETERIZATION: PASS")
print("POLYNOMIAL DEGREE BOUND: PASS")
print("EXACT PSD CLASSIFIER: PASS")
print("RATIONAL SLICE INVESTIGATION: COMPLETE")
print("PSD-COMPATIBLE ROOTS:",len(witnesses))
print("UNRESOLVED RECORDS:",len(unresolved))
print("GLOBAL SIGN CLASSIFICATION: OPEN")
print("HIGHER CONSERVATION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
