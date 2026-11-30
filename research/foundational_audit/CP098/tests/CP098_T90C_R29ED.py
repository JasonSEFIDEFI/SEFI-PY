import sympy as S
from time import perf_counter

start = perf_counter()

print("===== CP098 R29ED =====")
print("GRAM REALIZABILITY AND DIFFERENTIATED COMPATIBILITY")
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

def positive_symbols(names):
    return tuple(
        S.Dummy(name,positive=True)
        for name in names.split()
    )

def real_symbols(names):
    return tuple(
        S.Dummy(name,real=True)
        for name in names.split()
    )

k,n,s,w = positive_symbols("K N IS IW")

r,z,y,h,e,ps,pw = real_symbols(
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

print("\nSTAGE 1: reduced scalar vector field")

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

assert len(variables) == len(rates)
assert len(set(variables)) == len(variables)

def rate(expr):
    return sum(
        S.diff(expr,x)*dx
        for x,dx in zip(variables,rates)
    )

check(
    "mass evolution",
    rate(m)+F*pw
)

check(
    "coupling evolution",
    rate(c)-S.Rational(31,8)*pw
)

Q = (
    S.Rational(3,2)
    -2*k*s
    +56*k*n/(961*w)
)

check(
    "normal-force preservation",
    rate(Q)
)

print("\nSTAGE 2: compact D elimination")

D = (
    k*m
    +k**2*n/(4*c)
    +k*y/c
    +k*z/(2*c)
    +31*k*pw*r/(16*c**2)
)

Yrequired = (
    -c*m-k*n/4-z/2
    -31*pw*r/(16*c)
)

check(
    "D elimination identity",
    D-k*(y-Yrequired)/c
)

check(
    "D vanishes at required Y",
    D.subs(y,Yrequired)
)

check(
    "unique Y coefficient",
    S.diff(D,y)-k/c
)

assert (k/c).is_positive is True

print("Required Y =")
print(Yrequired)

print("\nSTAGE 3: transverse Gram reconstruction")

# Adapted frame:
# u=(1,0,0,0)
# q=(0,sqrt(K),0,0)
#
# P and p1 have only transverse components.
# H=B=0 determine the longitudinal
# components of p0.

eta = S.diag(-1,1,1,1)

p2,p3,j2,j3,b2,b3 = real_symbols(
    "P2 P3 J2 J3 B2 B3"
)

uvec = S.Matrix([1,0,0,0])

qvec = S.Matrix([0,S.sqrt(k),0,0])

Pvec = S.Matrix([0,0,p2,p3])

Jvec = S.Matrix([0,0,j2,j3])

Bvec = S.Matrix([
    -T,
    -S.sqrt(k)*r/(2*c),
    b2,b3
])

def dot(a,b):
    return (a.T*eta*b)[0]

check(
    "unit timelike tangent",
    dot(uvec,uvec)+1
)

check(
    "curvature norm",
    dot(qvec,qvec)-k
)

check(
    "primary orthogonality",
    (uvec.T*Pvec)[0]
)

check(
    "secondary orthogonality",
    (qvec.T*Jvec)[0]
)

check(
    "p0 time projection",
    (uvec.T*Bvec)[0]+T
)

check(
    "p0 curvature projection",
    (qvec.T*Bvec)[0]+k*r/(2*c)
)

Etrans = (
    e+T**2-k*r**2/(4*c**2)
)

check(
    "transverse p0 norm",
    Etrans.subs(e,dot(Bvec,Bvec))
    -b2**2-b3**2
)

G = S.Matrix([
    [n,r,y],
    [r,z,h],
    [y,h,Etrans]
])

V = S.Matrix([
    [p2,j2,b2],
    [p3,j3,b3]
])

mapping = {
    n:p2**2+p3**2,
    r:p2*j2+p3*j3,
    z:j2**2+j3**2,
    y:p2*b2+p3*b3,
    h:j2*b2+j3*b3,
    e:dot(Bvec,Bvec)
}

Gactual = G.subs(
    mapping,simultaneous=True
)

# Etrans contains n and r inside T.
# Apply the same reconstruction to the
# remaining terms introduced by e.

Gactual = Gactual.applyfunc(
    lambda expr: expr.subs(
        mapping,simultaneous=True
    )
)

for i in range(3):
    for j in range(3):
        check(
            f"Gram entry {i},{j}",
            Gactual[i,j]-(V.T*V)[i,j]
        )

print("\nSTAGE 4: exact Gram certificates")

minor12 = n*z-r**2
minor13 = n*Etrans-y**2
minor23 = z*Etrans-h**2

# Independently reconstruct the minors
# using the two-dimensional transverse frame.

G2 = V.T*V

check(
    "P-p1 Gram minor",
    G2[:2,:2].det()
    -(p2*j3-p3*j2)**2
)

check(
    "P-p0 Gram minor",
    G2.extract([0,2],[0,2]).det()
    -(p2*b3-p3*b2)**2
)

check(
    "p1-p0 Gram minor",
    G2.extract([1,2],[1,2]).det()
    -(j2*b3-j3*b2)**2
)

check(
    "rank-two Gram determinant",
    G2.det()
)

Gdet = (
    n*z*Etrans
    +2*r*y*h
    -n*h**2
    -z*y**2
    -Etrans*r**2
)

check(
    "abstract Gram determinant",
    G.det()-Gdet
)

print("Necessary realizability conditions:")
print("N > 0")
print("Z >= 0")
print("Etrans >= 0")
print("N*Z-R**2 >= 0")
print("N*Etrans-Y**2 >= 0")
print("Z*Etrans-L**2 >= 0")
print("det(G) = 0")

print("\nSTAGE 5: Gram rank stratification")

delta = n*z-r**2

# Division-free determinant identity.

check(
    "Gram determinant rearrangement",
    Gdet-(
        delta*Etrans
        -n*h**2+2*r*y*h-z*y**2
    )
)

check(
    "Gram completed square",
    n*Gdet
    -delta*(n*Etrans-y**2)
    +(n*h-r*y)**2
)

# For delta=0, realizability requires
# L=R*Y/N.

check(
    "rank-one determinant reduction",
    Gdet.subs(z,r**2/n)
    +(n*h-r*y)**2/n
)

print("If delta > 0:")
print("Etrans=(N*L**2-2*R*Y*L+Z*Y**2)/delta")

print("If delta = 0:")
print("L=R*Y/N")
print("Etrans >= Y**2/N")

print("\nSTAGE 6: first differentiated compatibility")

# D=0 implies Y=Yrequired.
# Persistence requires equality of their
# derivatives along the EC scalar system.

Yrate = rates[4]

Yrequired_rate = rate(Yrequired)

compatibility = red(
    (Yrate-Yrequired_rate).subs(
        y,Yrequired
    )
)

Ddot = rate(D)

check(
    "D differentiated elimination",
    Ddot.subs(y,Yrequired)
    -k*compatibility/c
)

# Preserve the division-free numerator.

numerator,denominator = S.fraction(
    compatibility
)

assert denominator != 0

check(
    "compatibility rational reconstruction",
    compatibility-numerator/denominator
)

print("Compatibility numerator:")
print(numerator)

print("Compatibility denominator:")
print(denominator)

print("\nSTAGE 7: compatibility dependence on L")

Lcoefficient = red(
    S.diff(compatibility,h)
)

check(
    "affine L dependence",
    S.diff(compatibility,h,2)
)

check(
    "L coefficient",
    Lcoefficient+2
)

Lrequired = red(
    compatibility.subs(h,0)/2
)

check(
    "first preservation solves L",
    compatibility.subs(h,Lrequired)
)

print("Required L =")
print(Lrequired)

print("\nSTAGE 8: Gram reduction on D=Ddot=0")

Gdet_reduced = red(
    Gdet.subs(
        {y:Yrequired,h:Lrequired},
        simultaneous=True
    )
)

check(
    "reduced determinant E coefficient",
    S.diff(Gdet_reduced,e)-delta
)

# In the independent transverse sector,
# delta>0 determines E uniquely.

Erequired = red(
    -Gdet_reduced.subs(e,0)/delta
)

check(
    "rank-two E reconstruction",
    Gdet_reduced.subs(e,Erequired)
)

print("For delta>0:")
print("D=0 determines Y.")
print("Ddot=0 determines L.")
print("Gram rank determines E.")

print("\nSTAGE 9: exact realizability regression")

# Independent transverse vectors:
# P=(1,0), p1=(2,3), p0_perp=(4,5).

Gexample = S.Matrix([
    [1,2,4],
    [2,13,23],
    [4,23,41]
])

Vexample = S.Matrix([
    [1,2,4],
    [0,3,5]
])

assert Gexample == Vexample.T*Vexample
assert Gexample.rank() == 2

check(
    "example Gram determinant",
    Gexample.det()
)

assert Gexample[:2,:2].det() == 9

print("PASS: exact rank-two realizability")

# Negative control:
# an impossible negative principal minor.

Gbad = S.Matrix([
    [1,2,0],
    [2,1,0],
    [0,0,1]
])

assert Gbad[:2,:2].det() == -3

print("PASS: impossible Gram state rejection")

print("\n===== R29ED SUMMARY =====")
print("SCALAR VECTOR FIELD: PASS")
print("D ELIMINATION: PASS")
print("TRANSVERSE GRAM RECONSTRUCTION: PASS")
print("GRAM CERTIFICATES: PASS")
print("GRAM RANK STRATIFICATION: PASS")
print("FIRST DIFFERENTIATED COMPATIBILITY: PASS")
print("L ELIMINATION: PASS")
print("CONDITIONAL E ELIMINATION: PASS")
print("EXACT REALIZABILITY REGRESSIONS: PASS")
print("HIGHER PRESERVATION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
