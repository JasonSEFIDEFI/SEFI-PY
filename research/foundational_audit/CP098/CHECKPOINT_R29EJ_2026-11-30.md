# CP098 R29EA-R29EJ

## Exact Persistent-Sector Reduction, Conservation
## Obstructions, and Transverse Gram Rank Preservation

Date: 2026-11-30

Author: Jason Duran Dutton

Research program: Scientific Engineering and Field Integration

Repository: SEFI-PY

Branch: research/emergent-consciousness-math

Parent baseline:
13997754eacc7c206a586a579ff57659c00690b6

## 1. Scope

This milestone investigates the persistent degenerate
sector of the candidate geometric Hamiltonian model
developed in the preceding CP098 foundational audits.

The analysis is mathematical and model-dependent.

It does not establish empirical physical correspondence,
particle identification, consciousness, quantum error
correction performance, or experimental validation.

The candidate action and its canonical correspondence
remain distinct from a demonstrated equivalence to all
historical SEFI action formulations.

## 2. Domain

The persistent-sector reduction uses the fixed internal
branch

    IA = -3/2
    pA = 0

with positive internal coordinates IS and IW.

The adapted proper-time gauge is

    v = 1
    d = 0
    a = K

The geometric domain includes

    K > 0
    N > 0
    IW > 0

The normal-force constraint determines

    IS = 3/(4*K) + 28*N/(961*IW)

The internal coefficient and mass are

    C = 31*IW/8

    M = 17/8
        + (IS^2 + IW^2 + pS^2 + pW^2)/2

Define

    T = M - K*N/(4*C)

    F = 2*K*N/(31*IW^2)

The normal-force preservation multiplier is

    lambda = -pS/(2*IS)
             -28*R/(961*IW*IS)
             -14*N*pW/(961*IW^2*IS)

These restrictions specify the audited sector.
They are not claims about the unrestricted theory.

## 3. Checkpoint inventory

| Checkpoint | Primary result |
|---|---|
| EA | Canonical restriction derivative defect |
| EB | Exact geometric and internal evolution identities |
| EC | Adapted canonical vector and scalar dynamics |
| ED | Transverse Gram realizability and first elimination |
| EE | Second preservation and dynamic E reconstruction |
| EF | Exact algebraic Gram compatibility investigation |
| EG | Higher conservation obstruction for six states |
| EH | Exact reversing symmetry |
| EI | Symmetric-sector polynomial common-root classification |
| EJ | Gram propagation and conditional rank preservation |

All ten primary executions completed successfully.

Independent reproduction is a separate publication gate.

## 4. Canonical restriction defect

The fixed-branch restriction does not generally commute
with canonical differentiation.

R29EA verifies the correction

    D_fixed = Dstar + 4*W*IS*Q/v^2

where Q is the fixed-branch normal force.

Higher derivatives must retain the relevant product-rule
and normal-direction contributions.

The reduced compatibility equations remain necessary
conditions rather than unconditional existence results.

## 5. Reduced scalar dynamics

The adapted scalar system is

    K'  = 2*lambda*K
    N'  = -2*R - 2*lambda*N
    R'  = -Z - Y - lambda*R - K*N
    Z'  = -2*L - 2*K*R
    Y'  = -L - lambda*Y - K*N*R/(4*C^2)
    L'  = -E - K*Y - T^2
    E'  = 0

    IS' = pS
    IW' = pW
    pS' = -IS
    pW' = -IW - F

The scalar E is the conserved canonical momentum norm,
not an independently established physical energy.

The normal-force constraint and geometric preservation
conditions restrict admissible trajectories of this
system.

## 6. Preservation hierarchy

The first geometric elimination gives

    Ystar = -C*M - K*N/4 - Z/2 - pW*R/(2*IW)

and

    D = K*(Y-Ystar)/C

Preservation of D determines Lstar.

The next preservation equation determines E_dynamic
without division by the transverse Gram minor.

The reconstructed eight-variable vector field must
additionally satisfy

    E_dynamic' = 0

Higher directional derivatives provide further
necessary conditions for persistence.

## 7. Transverse Gram realizability

Define

    Eperp = E + T^2 - K*R^2/(4*C^2)

and the symmetric Gram matrix

        [ N  R  Y     ]
    G = [ R  Z  L     ]
        [ Y  L  Eperp ]

In the stated four-dimensional Lorentzian model,
the transverse complement of the timelike tangent
and nonzero orthogonal acceleration is Euclidean
and two-dimensional.

Consequently, realizability requires

    G positive semidefinite
    rank(G) <= 2
    det(G) = 0

Define the minors

    Delta = N*Z - R^2
    J     = N*L - R*Y
    Mperp = N*Eperp - Y^2

The exact determinant identity is

    N*det(G) = Delta*Mperp - J^2

This provides rank-sensitive realizability conditions
without requiring inversion of a singular Gram matrix.

## 8. Exact algebraic investigations

R29EF investigated 225 rational parameter slices.

Results:

- 220 nonpositive-coefficient polynomials.
- 5 mixed-sign polynomials.
- 14 nonnegative algebraic roots.
- 6 PSD-compatible roots.
- 8 non-PSD roots.
- No unresolved root classifications.

The six PSD-compatible states are instantaneous
geometric compatibility examples.

R29EG established exact higher conservation
obstructions for all six:

- Four fail the first conservation derivative.
- Two fail the second conservation derivative.

These are exact exclusions of the identified states,
not a global nonexistence theorem.

## 9. Reversing symmetry

R29EH verifies a reversing involution under which

    R, L, pS, pW

change sign while the remaining full scalar variables
are unchanged.

The reconstructed observables have parity

    Ystar: even
    Lstar: odd
    E_dynamic: even

The reduced vector field is reversible.

Consequently, successive directional derivatives
alternate parity, and all odd conservation derivatives
vanish at reflection-fixed states.

The reflection-fixed set is not dynamically invariant
on the positive internal-coordinate domain.

Even conservation derivatives remain necessary.

## 10. Symmetric-sector classification

R29EI examined 100 exact rational parameter slices
with

    R = pS = pW = 0

and normal-force elimination.

The symmetric Gram residual separates into

    Z = 0, Mperp >= 0

and

    Z > 0, Mperp = 0

For the first branch:

- 84 slices are geometrically inadmissible.
- 16 geometrically admissible states fail second
  conservation compatibility.
- Six residuals are positive.
- Ten residuals are negative.

For the second branch:

- All 100 slices have coprime compatibility
  numerator polynomials.
- Exact Bezout identities certify the absence
  of common roots.

There are no surviving states or unresolved
classifications in the tested slices.

The mixed residual signs rule out a universal
strictly negative second conservation residual
over the entire geometrically admissible domain.

The finite slice investigation does not exhaust
the continuous positive parameter domain.

## 11. Exact Gram propagation

R29EJ verifies

    G' = A^T*G + G*A + (R*D/C)*U

where

        [ -lambda  -K  -K*R/(4*C^2) ]
    A = [ -1        0   0           ]
        [  0       -1   0           ]

and U has only its final diagonal entry equal to one.

The determinant evolution is

    det(G)' = -2*lambda*det(G)
              + Delta*R*D/C

This identity remains valid for singular G.

No inverse Gram matrix is required.

## 12. Conditional congruence theorem

Along a smooth trajectory satisfying D=0,

    G' = A^T*G + G*A

Let Phi solve

    Phi' = Phi*A
    Phi(sigma0) = I

Then

    G(sigma) = Phi(sigma)^T*G(sigma0)*Phi(sigma)

For continuous A, the fundamental matrix remains
invertible on its interval of existence.

Therefore positive semidefiniteness and full Gram
rank are preserved along such trajectories.

This is a conditional mathematical theorem.
It does not construct a persistent trajectory.

## 13. Reduced reconstruction defect

For the reconstructed Gram matrix Gstar, the only
remaining scalar evolution defect is the conservation
derivative of E_dynamic.

The verified identity is

    Gstar' = Astar^T*Gstar
             + Gstar*Astar
             + E_dynamic'*U

Define

    Gamma = N*det(Gstar)

Then

    Gamma' = (-2*R/N - 4*lambda)*Gamma
             + N*Delta*E_dynamic'

On an interval with Delta>0, persistent Gamma=0
implies E_dynamic'=0.

Conversely, E_dynamic'=0 along an interval preserves
an initially vanishing Gamma.

The converse does not assert that the conservation
condition automatically holds for arbitrary
initial data.

## 14. Rank-boundary geometry

The exact minor evolution equations include

    Delta' = -2*lambda*Delta - 2*J

    J' = -Mperp
         + Delta*Y/N
         - (2*lambda + R/N)*J

At a PSD rank boundary with N>0 and Delta=0,

    J = 0
    Delta' = 0
    Delta'' = 2*Mperp

For full Gram rank two,

    Mperp > 0

and hence the boundary contact is isolated
and quadratic.

For full Gram rank one, all transverse two-vector
minors vanish.

The conditional congruence theorem preserves the
full Gram rank along D=0 trajectories.

## 15. Research integrity

The final EC source supersedes earlier development
versions that encountered performance and symbolic
substitution problems.

The selected EC primary log is the successful
isolated-symbol execution, not the alphabetically
last filename.

Earlier failed logs and source backups are retained
locally and are not represented as successful
checkpoint evidence.

The source and selected primary-log bytes are
recorded in the accompanying SHA256 manifest.

## 16. Reproduction environment

Python: 3.12 series

SymPy: 1.14.0

Arithmetic backend: python-flint

The optimized research environment uses single-thread
settings for OMP, OpenBLAS and MKL.

Each checkpoint is executable independently within
the repository dependency structure.

Independent reproduction of the publication candidate
is required before committing and pushing.

## 17. Open mathematical problems

- Existence of persistent rank-one trajectories.
- Existence of persistent rank-two trajectories.
- Complete higher conservation classification.
- Global continuous-domain obstruction or existence.
- Full unrestricted canonical compatibility.
- Historical action equivalence.
- Independent physical correspondence.
- Experimental validation.

## 18. Next research direction

Investigate rank-one geometry using the exact
vanishing-minor conditions.

Investigate rank-two geometry using the reduced
Gram propagation and conservation equivalence.

Treat rank-boundary contact separately without
dividing by Delta.

Retain exact identities, explicit assumptions,
and independent reproduction as research gates.

No physical validation is claimed.
