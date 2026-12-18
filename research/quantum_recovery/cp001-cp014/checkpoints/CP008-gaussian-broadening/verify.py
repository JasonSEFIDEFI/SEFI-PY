"""
CP008: Gaussian-broadened disturbances.

SYMMETRIC-NOISE THEOREM

For a disturbance symmetric about its mean,
the correlation matrix is diagonally unitarily
equivalent to a real matrix.

The real correlation-matrix optimization
admits an extreme optimum of rank r satisfying

    r*(r+1)/2 <= d.

For d<=5, r<=2.

Write the real optimal matrix as

    C = a*a.T + b*b.T.

The vector v=a+i*b has unit-modulus entries,
and Re(v*v.H)=C.

For real G, both give the same objective.

Consequently F_CPTP=F_U for d<=5 under
a centrally symmetric disturbance law.

FINITE-WIDTH CONSTRUCTION

Convolve the CP003 distribution with an
independent isotropic Gaussian of variance
sigma^2 in each momentum coordinate.

The resulting correlation matrix is

 G(sigma)_bc = G(0)_bc *
     exp(-2*sigma^2*||n_b-n_c||^2).

GLOBAL UNITARY UPPER BOUND

Fix two unitary phases on a grid and
maximize the remaining phase analytically.

At the continuous optimum, the first
derivative vanishes.

Rounding either free phase by at most h=pi/M
gives an additive Taylor remainder of

 h^2/16 * (
     |G01|+|G02|+4*|G12|+|G13|+|G23|
 ).

Evaluate the finite grid using interval
arithmetic, then add this rigorous remainder.

This bounds all unitary phases, not merely
the outputs of a local optimizer.
"""

import json
from pathlib import Path
from itertools import combinations,product

import numpy as np
import sympy as s

from mpmath import iv
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent

cert = json.loads(
    (ROOT.parent /
     "CP003-optimal-disturbance" /
     "certificate.json").read_text()
)

r = s.sqrt(2)
t = s.sympify(cert["t"])

assert s.simplify(
    t-(206+50*r)/191
) == 0

B = s.Matrix([
    [1,0],[0,1],[1/r,1/r],[1/r,s.I/r]
])

P = (
    B*(B.H*B).inv()*B.H
).applyfunc(s.simplify)

X = B*B.H

G = s.eye(4)+t*(P-s.diag(*P.diagonal()))

n = np.array([
    [0,0],[1,0],[0,1],[2,2]
],int)

dn2 = np.sum(
    (n[:,None,:]-n[None,:,:])**2,
    axis=2
)

Gn = np.array(G.evalf(),complex)
Xn = np.array(X.evalf(),complex)

gap = float(
    t*(2-4*s.sqrt(1+1/r)/(2+1/r))/16
)

H = 1+np.abs(Xn)
np.fill_diagonal(H,0)

L = np.sum(
    H*np.abs(Gn)*dn2
)/8

# General analytical sufficient bound.

def analytic_lower(sigma):

    return gap-np.sum(
        H*np.abs(Gn)
        *(-np.expm1(-2*sigma*sigma*dn2))
    )/16

simple = float(np.sqrt(gap/L))

sharper = brentq(
    analytic_lower,0,.3
)

print(
    "Analytical sufficient radius:",
    simple,sharper,flush=True
)

# Interval arithmetic at 35 decimal digits.

iv.dps = 35

root = iv.sqrt(2)

def real_iv(expr):

    expr = s.expand(s.radsimp(expr))

    a = expr.coeff(r,0)
    b = expr.coeff(r,1)

    assert a.is_Rational
    assert b.is_Rational

    def rat(z):
        return iv.mpf(int(z.p))/int(z.q)

    return rat(a)+rat(b)*root

def complex_iv(z):

    return iv.mpc(
        real_iv(s.re(z)),
        real_iv(s.im(z))
    )

def interval_certificate(
    sigma_num,sigma_den,M=64
):

    sig = iv.mpf(sigma_num)/sigma_den

    A = {
        (i,j):complex_iv(G[i,j])
        *iv.exp(-2*sig**2*int(dn2[i,j]))
        for i,j in combinations(range(4),2)
    }

    FC = (
        4+2*sum(
            (A[i,j]*complex_iv(X[j,i])).real
            for i,j in A
        )
    )/16

    angles = [
        2*iv.pi*k/M for k in range(M)
    ]

    z = [
        iv.mpc(iv.cos(a),iv.sin(a))
        for a in angles
    ]

    a01 = [A[0,1]*a for a in z]
    a02 = [A[0,2]*a for a in z]
    a12 = [A[1,2]*a for a in z]

    a13 = [
        A[1,3]*iv.mpc(a.real,-a.imag)
        for a in z
    ]

    a23 = [
        A[2,3]*iv.mpc(a.real,-a.imag)
        for a in z
    ]

    gridmax = iv.mpf(0)

    for j,k in product(range(M),repeat=2):

        val = (
            4+2*(
                (a01[j]+a02[k]+a12[(k-j)%M]).real
                +abs(A[0,3]+a13[j]+a23[k])
            )
        )/16

        if val.b > gridmax:

            gridmax = val.b

    rem = (
        (iv.pi/M)**2
        *(
            abs(A[0,1])+abs(A[0,2])
            +4*abs(A[1,2])
            +abs(A[1,3])+abs(A[2,3])
        )
        /16
    )

    upper = (gridmax+rem).b

    lower = (FC.a-upper).a

    result = {
        "sigma": sigma_num/sigma_den,
        "grid": M,
        "fixed_cptp_lower": str(FC.a),
        "unitary_upper": str(upper),
        "gap_lower": str(lower),
        "gap_lower_numeric": float(lower),
        "strict_advantage_certified":
            bool(lower>0)
    }

    print(json.dumps(result,indent=2),flush=True)

    return result

results = [
    interval_certificate(2,25),
    interval_certificate(3,20)
]

assert all(
    row["strict_advantage_certified"]
    for row in results
)

# Independent Gauss-Hermite integration
# of the broadened disturbance.

sig = .08

nodes,ww = np.polynomial.hermite.hermgauss(16)

mesh = np.array(list(product(nodes,nodes)))

prob = np.outer(ww,ww).ravel()/np.pi

Gquad = np.zeros((4,4),complex)

for z in cert["weights"]:

    weight = float(s.sympify(z["weight"]))

    if weight == 0:
        continue

    p = (
        -np.pi*np.array(z["k"])/8
        +np.sqrt(2)*sig*mesh
    )

    u = np.exp(-2j*p@n.T)

    Gquad += weight*np.einsum(
        "k,ki,kj->ij",prob,u,u.conj()
    )

err = float(np.max(np.abs(
    Gquad-Gn*np.exp(-2*sig*sig*dn2)
)))

assert err < 1e-11

# Shifted anisotropic Gaussian:
# exact entrywise upper bound is attained
# by a diagonal unitary.

cov = np.array([
    [.08,.03],
    [.03,.12]
])

mu = np.array([.2,-.4])

D = n[:,None]-n[None,:]

M = np.exp(
    -2*np.einsum("bci,ij,bcj->bc",D,cov,D)
)

v = np.exp(-2j*n@mu)

Gaussian = M*v[:,None]*v.conj()[None,:]

Gaussian_upper = float(
    np.abs(Gaussian).sum()/16
)

Gaussian_witness = float(
    (v.conj()@Gaussian@v).real/16
)

assert abs(
    Gaussian_upper-Gaussian_witness
) < 1e-12

report = {
    "scope": (
        "Gaussian broadening of engineered kicks; "
        "ideal matched control"
    ),
    "simple_sufficient_sigma": simple,
    "sharper_sufficient_sigma": sharper,
    "interval_certificates": results,
    "gauss_hermite_error": err,
    "shifted_gaussian_upper": Gaussian_upper,
    "shifted_gaussian_unitary_witness":
        Gaussian_witness
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "PASS: broadened disturbance and "
    "interval-certified unitary upper bounds."
)
