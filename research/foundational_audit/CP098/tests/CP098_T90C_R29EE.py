import sympy as S
from time import perf_counter

start = perf_counter()

print("===== CP098 R29EE =====")
print("TRANSVERSE RANK AND SECOND PRESERVATION")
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

def positive(names):
    return tuple(
        S.Dummy(name,positive=True)
        for name in names.split()
    )

def real(names):
    return tuple(
        S.Dummy(name,real=True)
        for name in names.split()
    )

k,n,s,w = positive("K N IS IW")

r,z,y,h,e,ps,pw = real(
    "R Z Y L E pS pW"
)

c = S.Rational(31,8)*w

m = (
    S.Rational(17,8)
    +(s**2+w**2+ps**2+pw**2)/2
)

T = m-k*n/(4*c)

F = 2*k*n/(31*w**2)

l = (
    -ps/(2*s)
    -28*r/(961*w*s)
    -14*n*pw/(961*w**2*s)
)

variables = [
    k,n,r,z,y,h,e,s,w,ps,pw
]

rates = [
    2*l*k,
    -2*r-2*l*n,
    -z-y-l*r-k*n,
    -2*h-2*k*r,
    -h-l*y-k*n*r/(4*c**2),
    -e-k*y-T**2,
    S.Integer(0),
    ps,
    pw,
    -s,
    -w-F
]

assert len(set(variables)) == 11

def rate(expr):
    return sum(
        S.diff(expr,x)*dx
        for x,dx in zip(variables,rates)
    )

print("\nSTAGE 1: transverse rank evolution")

delta = n*z-r**2

delta_rate = (
    -2*l*delta+2*(r*y-n*h)
)

check(
    "exact transverse rank evolution",
    rate(delta)-delta_rate
)

print("Delta'=-2*l*Delta+2*(R*Y-N*L)")

print("\nSTAGE 2: transverse momentum norm")

et = e+T**2-k*r**2/(4*c**2)

G = S.Matrix([
    [n,r,y],
    [r,z,h],
    [y,h,et]
])

detG = G.det()

check(
    "Gram completed square",
    n*detG
    -delta*(n*et-y**2)
    +(n*h-r*y)**2
)

check(
    "rank-zero boundary derivative",
    delta_rate.subs({
        z:r**2/n,
        h:r*y/n
    },simultaneous=True)
)

print("At Delta=0, realizability implies Delta'=0.")

print("\nSTAGE 3: reconstruct ED elimination")

Ystar = (
    -c*m-k*n/4-z/2-pw*r/(2*w)
)

D = k*(y-Ystar)/c

compat = red(
    (rates[4]-rate(Ystar)).subs(
        y,Ystar
    )
)

check(
    "first compatibility L coefficient",
    S.diff(compat,h)+2
)

Lstar = red(
    compat.subs(h,0)/2
)

check(
    "first compatibility reconstruction",
    compat-2*(Lstar-h)
)

check(
    "D derivative reconstruction",
    rate(D).subs(y,Ystar)
    -2*k*(Lstar-h)/c
)

assert not Lstar.has(y,h,e)

print("Ystar and Lstar reconstructed.")

print("\nSTAGE 4: second preservation")

# Differentiate before substituting
# the dependent variables.

Lstar_rate = rate(Lstar)

Lstar_rate_reduced = (
    Lstar_rate.subs(
        {y:Ystar,h:Lstar},
        simultaneous=True
    )
)

# L'=-E-K*Y-T**2.
# Therefore L'=Lstar' determines E
# without dividing by Delta.

E_dynamic = red(
    -k*Ystar-T**2-Lstar_rate_reduced
)

assert not E_dynamic.has(y,h,e)

second_residual = (
    rates[5]-Lstar_rate
).subs(
    {y:Ystar,h:Lstar},
    simultaneous=True
)

check(
    "second compatibility E coefficient",
    S.diff(second_residual,e)+1
)

check(
    "second compatibility reconstruction",
    second_residual-(E_dynamic-e)
)

check(
    "dynamic E reconstruction",
    second_residual.subs(e,E_dynamic)
)

print("E_dynamic determined without Gram division.")

print(
    "E_dynamic operation count:",
    S.count_ops(E_dynamic)
)

print("\nSTAGE 5: division-free Gram compatibility")

# Instead of expanding the complete
# reconstructed determinant, retain
# its completed-square structure.

et_dynamic = (
    E_dynamic+T**2-k*r**2/(4*c**2)
)

Jstar = n*Lstar-r*Ystar

minor_dynamic = (
    n*et_dynamic-Ystar**2
)

gram_residual = (
    delta*minor_dynamic-Jstar**2
)

# Verify the general identity before
# inserting large reconstructed expressions.

aa,bb,cc,dd,ee,ff = real(
    "aa bb cc dd ee ff"
)

Gabstract = S.Matrix([
    [aa,bb,cc],
    [bb,dd,ee],
    [cc,ee,ff]
])

check(
    "division-free determinant identity",
    aa*Gabstract.det()
    -(aa*dd-bb**2)*(aa*ff-cc**2)
    +(aa*ee-bb*cc)**2
)

print("Necessary compatibility:")
print("Delta*(N*Etrans_dynamic-Ystar**2)")
print("    -(N*Lstar-R*Ystar)**2 = 0")

print("\nSTAGE 6: rank-deficient sector")

# Delta=0 and N>0.
# Gram compatibility reduces to Jstar=0.

check(
    "rank-deficient Gram identity",
    (
        (aa*dd-bb**2)*(aa*ff-cc**2)
        -(aa*ee-bb*cc)**2
    ).subs(dd,bb**2/aa)
    +(aa*ee-bb*cc)**2
)

print("Rank-deficient requirements:")
print("Z=R**2/N")
print("N*Lstar-R*Ystar=0")
print("N*Etrans_dynamic-Ystar**2 >= 0")

print("\nSTAGE 7: reduced rank dynamics")

delta_reduced = delta_rate.subs(
    {y:Ystar,h:Lstar},
    simultaneous=True
)

check(
    "reduced rank equation",
    delta_reduced
    +2*l*delta+2*Jstar
)

# On a persistent Delta=0 interval,
# Jstar must vanish identically.
#
# At an isolated rank-zero point,
# its second derivative is constrained
# by Gram nonnegativity.

delta_second = (
    -2*rate(l)*delta
    -2*l*delta_rate
    +2*rate(r*y-n*h)
)

check(
    "second rank derivative",
    rate(delta_rate)-delta_second
)

J = n*h-r*y

boundary_second = (
    -2*rate(J)
).subs(
    {z:r**2/n,h:r*y/n},
    simultaneous=True
)

check(
    "rank boundary second derivative",
    delta_second.subs(
        {z:r**2/n,h:r*y/n},
        simultaneous=True
    )-boundary_second
)

print("At a realizable Delta=0 point:")
print("Delta''=-2*J'")
print("A smooth realizable trajectory requires Delta''>=0.")

print("\nSTAGE 8: exact reconstructed-state regressions")

# These are scalar compatibility tests.
# They are not assumed to satisfy
# Gram realizability.

cases = [
    (1,1,0,2,1,0,0),
    (2,3,1,4,2,S.Rational(1,3),0),
    (3,2,-1,5,1,0,S.Rational(1,2))
]

for i,(kv,nv,rv,zv,wv,psv,pwv) in enumerate(
    cases,1
):

    kv,nv,rv,zv,wv,psv,pwv = map(
        S.sympify,
        (kv,nv,rv,zv,wv,psv,pwv)
    )

    sv = (
        S.Rational(3,4)/kv
        +28*nv/(961*wv)
    )

    point = {
        k:kv,n:nv,r:rv,z:zv,
        s:sv,w:wv,ps:psv,pw:pwv
    }

    def at(expr):
        return red(
            expr.subs(point,simultaneous=True)
        )

    yv = at(Ystar)
    hv = at(Lstar)
    ev = at(E_dynamic)

    point.update({
        y:yv,h:hv,e:ev
    })

    check(
        f"case {i} D",
        at(D)
    )

    check(
        f"case {i} D prime",
        at(rate(D))
    )

    check(
        f"case {i} second compatibility",
        at(second_residual)
    )

    # Independently differentiate D twice
    # through the original scalar vector field,
    # evaluating derivative factors first.

    Dprime = rate(D)

    Dsecond_at = sum(
        at(S.diff(Dprime,x))*at(dx)
        for x,dx in zip(variables,rates)
    )

    check(
        f"case {i} D second derivative",
        Dsecond_at
    )

    gv = G.applyfunc(at)

    check(
        f"case {i} Gram residual",
        at(gram_residual)
        -nv*gv.det()
    )

    print(f"CASE {i}")
    print("Delta =",at(delta))
    print("Ystar =",yv)
    print("Lstar =",hv)
    print("E_dynamic =",ev)
    print("Gram determinant =",gv.det())
    print("Realizability not assumed.")

print("\nSTAGE 9: conservation compatibility")

# E is conserved by the original
# canonical dynamics.
#
# Persistence therefore additionally
# requires E_dynamic'=0.

# Retain this condition in directional
# derivative form to avoid unnecessary
# symbolic expression expansion.

assert rates[6] == 0

assert not E_dynamic.has(e)

print("Remaining necessary condition:")
print("sum(dE_dynamic/dx * x') = 0")

print("Global conservation compatibility: OPEN")

print("\n===== R29EE SUMMARY =====")
print("TRANSVERSE RANK EVOLUTION: PASS")
print("GRAM BOUNDARY TANGENCY: PASS")
print("ED ELIMINATION RECONSTRUCTION: PASS")
print("SECOND PRESERVATION: PASS")
print("DIVISION-FREE DYNAMIC E ELIMINATION: PASS")
print("GRAM COMPATIBILITY RECONSTRUCTION: PASS")
print("RANK-DEFICIENT CONDITIONS: PASS")
print("SECOND RANK DERIVATIVE: PASS")
print("EXACT SCALAR REGRESSIONS: PASS")
print("GLOBAL CONSERVATION COMPATIBILITY: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
