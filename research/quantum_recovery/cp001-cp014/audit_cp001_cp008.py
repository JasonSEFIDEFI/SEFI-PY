import json,sys
from pathlib import Path
from itertools import combinations,product

import numpy as np
import sympy as s

root = Path(sys.argv[1])

r,I = s.sqrt(2),s.I

B = s.Matrix([
    [1,0],[0,1],
    [1/r,1/r],[1/r,I/r]
])

P = (
    B*(B.H*B).inv()*B.H
).applyfunc(s.simplify)

X = B*B.H
D = s.diag(*P.diagonal())

n = [(0,0),(1,0),(0,1),(2,2)]

grid = list(
    product(range(8),repeat=2)
)

zeta = [
    1,(1+I)/r,I,(-1+I)/r,
    -1,(-1-I)/r,-I,(1-I)/r
]

U = [
    s.Matrix([
        zeta[(k[0]*a+k[1]*b)%8]
        for a,b in n
    ])
    for k in grid
]

def can(x):

    return s.expand(s.radsimp(x))

def signq(x):

    x = can(x)

    a,b = x.coeff(r,0),x.coeff(r,1)

    assert a.is_Rational
    assert b.is_Rational

    if a == 0:
        return int(s.sign(b))

    if b == 0 or s.sign(a)==s.sign(b):
        return int(s.sign(a))

    return int(s.sign(a)*s.sign(a*a-2*b*b))

def exact_reconstruction(w,t):

    assert all(signq(v)>=0 for v in w)

    assert can(sum(w)-1)==0

    M = sum(
        (v*(u*u.H) for v,u in zip(w,U)),
        s.zeros(4)
    )

    assert (
        M-(s.eye(4)+t*(P-D))
    ).applyfunc(can) == s.zeros(4)

    return M

# Recheck CP002.

cp2 = json.loads(
    (root/"CP002-exact-positivity"/
     "weights_exact.json").read_text()
)

score = {
    tuple(a["k"]):s.sympify(a["score"])
    for a in cp2
}

w2 = {
    tuple(a["k"]):s.sympify(a["weight"])
    for a in cp2
}

t2 = (3*r-2)/4

assert set(score)==set(w2)==set(grid)

for k,u in zip(grid,U):

    expected = 2*s.re(sum(
        P[i,j]*s.conjugate(u[i])*u[j]
        for i,j in combinations(range(4),2)
    ))

    assert can(score[k]-expected)==0

    assert can(
        w2[k]-(1+t2*score[k])/64
    )==0

assert w2[(7,3)]==0
assert signq(score[(7,3)])<0

exact_reconstruction(
    [w2[k] for k in grid],t2
)

# Recheck CP003 primal-dual certificate.

cert = json.loads(
    (root/"CP003-optimal-disturbance"/
     "certificate.json").read_text()
)

w3 = {
    tuple(a["k"]):s.sympify(a["weight"])
    for a in cert["weights"]
}

t = s.sympify(cert["t"])

assert set(w3)==set(grid)

assert can(t-(206+50*r)/191)==0

assert sum(v!=0 for v in w3.values())==12

G = exact_reconstruction(
    [w3[k] for k in grid],t
).applyfunc(can)

A = [[1]*64+[0]]

for i,j in combinations(range(4),2):

    q = [
        u[i]*s.conjugate(u[j])
        for u in U
    ]

    A.append(
        [can(s.re(v)) for v in q]
        +[can(-s.re(P[i,j]))]
    )

    A.append(
        [can(s.im(v)) for v in q]
        +[can(-s.im(P[i,j]))]
    )

A = s.Matrix(A)

b = s.Matrix([1]+[0]*12)
c = s.Matrix([0]*64+[1])

x = s.Matrix(
    [w3[k] for k in grid]+[t]
)

y = s.Matrix([
    s.sympify(v) for v in cert["dual"]
])

slack = (A.T*y-c).applyfunc(can)

assert (A*x-b).applyfunc(can)==s.zeros(13,1)

assert all(signq(v)>=0 for v in slack)

assert can((b.T*y)[0]-t)==0

assert all(
    can(x[j]*slack[j])==0
    for j in range(65)
)

assert (
    slack-s.Matrix([
        s.sympify(v)
        for v in cert["dual_slacks"]
    ])
).applyfunc(can)==s.zeros(65,1)

# Recheck recovery primal-dual certificate.

Y = s.eye(4)+t*(s.eye(4)-D)

assert (P*P-P).applyfunc(can)==s.zeros(4)

assert (P.H-P).applyfunc(can)==s.zeros(4)

assert (
    Y-G-t*(s.eye(4)-P)
).applyfunc(can)==s.zeros(4)

assert ((Y-G)*X).applyfunc(can)==s.zeros(4)

assert all(
    can(X[j,j]-1)==0
    for j in range(4)
)

fstar = can(s.trace(G*X)/16)

assert can(fstar-s.trace(Y)/16)==0

# Recheck the CP004 equality witness.

delta = 2-4*s.sqrt(1+1/r)/(2+1/r)

gap = t*delta/16

FU = fstar-gap

v = s.Matrix([
    1,(1-I)/r,
    (s.sqrt(2+r)-I*s.sqrt(2-r))/2,
    (s.sqrt(2+r)+I*s.sqrt(2-r))/2
])

assert all(
    s.simplify(vv*s.conjugate(vv)-1)==0
    for vv in v
)

assert s.simplify(
    s.expand_complex(
        (v.H*G*v)[0]/16-FU
    )
)==0

# Independent numerical phase-grid audit.
# Maximize the fourth phase analytically.

Gn = np.array(G.evalf(),complex)
Xn = np.array(X.evalf(),complex)

nn = np.array(n)

dn2 = np.sum(
    (nn[:,None]-nn[None,:])**2,
    axis=2
)

def independent_grid(M,N=256):

    q = np.exp(
        2j*np.pi*np.arange(N)/N
    )

    v1 = q[:,None]
    v2 = q[None,:]

    values = (
        4+2*(
            np.real(
                M[0,1]*v1
                +M[0,2]*v2
                +M[1,2]*v1.conj()*v2
            )
            +np.abs(
                M[0,3]
                +M[1,3]*v1.conj()
                +M[2,3]*v2.conj()
            )
        )
    )/16

    low = float(np.max(values))

    remainder = (
        (np.pi/N)**2
        *(
            abs(M[0,1])+abs(M[0,2])
            +4*abs(M[1,2])
            +abs(M[1,3])+abs(M[2,3])
        )
        /16
    )

    return low,float(low+remainder)

lo,up = independent_grid(Gn)

assert lo-1e-10 <= float(FU) <= up+1e-10
assert up-lo < 1e-4

# Read and cross-check the replayed
# numerical and interval certificates.

def read(name):

    return json.loads(
        (root/name/"verification.json").read_text()
    )

cp1 = read("CP001-baseline")
cp4 = read("CP004-exact-unitary-optimum")
cp5 = read("CP005-optimized-oscillator")
cp6 = read("CP006-robustness")
cp7 = read("CP007-independent-timing")
cp8 = read("CP008-gaussian-broadening")

assert abs(cp1["primal_value"]-.28125)<1e-12

assert abs(
    cp4["unitary_optimum"]-float(FU)
)<1e-12

assert cp5["max_channel_error"]<1e-11
assert cp5["cross_solver_error"]<1e-11

assert abs(
    cp5["observed_witness_gap"]-float(gap)
)<1e-11

assert cp6[
    "worst_case_guaranteed_gap_at_simultaneous_budgets"
]>0

assert cp7["box_guaranteed_gap"]>0

assert cp7["max_direct_oscillator_error"]<1e-10

assert cp8["gauss_hermite_error"]<1e-11

broadened = []

for row in cp8["interval_certificates"]:

    assert row["strict_advantage_certified"]

    sigma = row["sigma"]

    M = Gn*np.exp(-2*sigma*sigma*dn2)

    low,upper = independent_grid(M)

    FC = float(
        np.trace(M@Xn).real/16
    )

    assert (
        row["gap_lower_numeric"]
        <= FC-low+1e-10
    )

    broadened.append({
        "sigma": sigma,
        "interval_certified_gap":
            row["gap_lower_numeric"],
        "independent_numeric_grid_lower":low,
        "independent_numeric_grid_upper":upper
    })

assert abs(
    cp8["shifted_gaussian_upper"]
    -cp8["shifted_gaussian_unitary_witness"]
)<1e-12

report = {
    "replayed_checkpoints":8,
    "exact_CP002_certificate":True,
    "exact_CP003_primal_dual_certificate":True,
    "exact_recovery_certificate":True,
    "exact_CP004_witness":True,
    "optimal_t":str(t),
    "optimal_CPTP_fidelity":float(fstar),
    "optimal_unitary_fidelity":float(FU),
    "exact_zero_width_gap":float(gap),
    "independent_numeric_unitary_bracket":[lo,up],
    "broadened_certificates":broadened,
    "direct_oscillator_error":cp5["max_channel_error"],
    "robustness_certificates_passed":True,
    "scope":"Integrated internal audit; not external peer review."
}

(root.parent/"audit_report.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "PASS: consolidated exact and numerical audit."
)
