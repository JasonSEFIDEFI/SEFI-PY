# CP098 — R29EX–R29FB

## Conditional Canonical Reconstruction,
## Lorentz Covariance, and Geometric Equivalence

Date: 2026-12-01

### Research scope

This milestone concerns the regular proper-time
persistent internal sector of the audited
candidate Hamiltonian model.

Assumptions include:

- K > 0
- N > 0
- w > 0
- sigma > 0
- Four-dimensional Minkowski background
- Previously audited canonical Hamiltonian
- Persistent compatibility conditions

The milestone does not establish physical
particle identification, physical field
emergence, or experimental validation.

### R29EX — Pointwise reconstruction

The full canonical Gram matrix admits an
exact congruence decomposition:

    G ~ diag(-1, K, N, N*S)

where

    S = [[gamma,b],[b,d]]

Minkowski realizability is equivalent to:

    gamma >= 0
    d >= 0
    gamma*d-b^2 = 0

Explicit open-chart, boundary and rank-one
reconstructions were verified.

### R29EY — Moving-frame reconstruction

The reconstructed moving frame satisfies

    F' = F*A

The Gram evolution defect is supported in
the symmetric Q.Z entries and equals D.

When D vanishes throughout an interval,
the prescribed Gram matrix and reconstructed
Gram matrix satisfy the same linear
matrix differential equation.

Initial Gram agreement and ODE uniqueness
imply agreement throughout the common interval.

### R29EZ — Canonical correspondence

The unrestricted canonical Hamiltonian
was differentiated before restriction.

The adapted-frame geometric and internal
equations agree with the reduced equations.

The proper-time multiplier is a=K.

The internal compatibility condition is

    Qcompat = 3/2 - 2*K*sigma
              + 56*K*N/(961*w)

The unique multiplier preserving Qcompat is

    lambda = -ps/(2*sigma)
             -28*r/(961*w*sigma)
             -14*N*pw/(961*w^2*sigma)

Exact rational Lorentz transformation
regressions were verified.

### R29FA — Constraint preservation

The complete canonical identities are

    pA' = Qcompat

    g'' = 4*K*sigma*Qcompat

    B' = D + 4*K*sigma*Qcompat

Consequently B'=D on the persistent
internal compatibility sector.

The original development implementation
contained an incomplete Stage 9 identity.

The continuation corrected this identity
and reused 22 previously verified assertions.

The consolidated FA_FULL implementation
restored all 22 assertions without changing
their AST representations.

The corrected full implementation passed
isolated reproduction.

The original FA and continuation sources
are preserved as development provenance.
FA_FULL is the corrected verification source.

### R29FB — Conditional equivalence

The algebraic reconstruction audit passed.

The general covariance argument uses
Lorentz invariance of the Hamiltonian,
canonical pairing invariance, and the
symplectic transformation of its gradient.

Given a reduced scalar trajectory satisfying
the audited differential equations and
Qcompat=D=0 throughout an interval, with
initial Gram realizability, the moving-frame
ODE provides a conditional canonical lift.

The canonical variables are recovered by

    u = U
    q = Q
    P = eta*V
    p1 = eta*L
    p0 = eta*Z

The position follows by integrating X'=U.

Internal variables are recovered with
IA=-3/2 and pA=0.

This is a conditional reconstruction
argument supported by exact algebraic checks.
Formal mathematical proof review remains
required.

It does not establish existence of a
persistent compatible trajectory.

### Isolated reproduction

EX:       PASS, 5 seconds
EY:       PASS, 10 seconds
EZ:       PASS, 20 seconds
FA_FULL:  PASS, 4648 seconds
FB:       PASS, 23 seconds

Total: 4706 seconds.

Five checkpoints passed.
Zero checkpoints failed.

The initial reproduction harness incorrectly
classified EX as failed because it expected
a completion marker not emitted by EX.

The corrected harness used checkpoint-specific
acceptance markers and successful process exit.

No mathematical assertions were weakened.

Original and isolated source integrity passed.
Original repository status was unchanged.

The FB summary contains a historical
"CLEAN FA REPRODUCTION: PENDING" line.
That status is superseded by the successful
FA_FULL reproduction in this milestone.

Reproduction used the same symbolic software
environment and implementation in isolation.
It is not independent third-party replication.

### Remaining research obligations

- Formal proof review
- Persistent solution existence
- Global solution classification
- Differential-algebraic compatibility
- Correspondence with established physics
- Physical predictions and experimental testing

### Next research direction

Construct a polynomial differential system
equivalent to the rational reduced field on
its regular domain.

Investigate finite-order compatibility,
differential ideal stabilization and
admissible persistent solution existence.

No global classification or physical
validation is claimed.
