# CP098 — R29CM–R29CV

## Regular Hamiltonian Closure and Degenerate Branch Tangency

Date: 2026-11-29

Baseline:
d9afd1650c1285b140edf4073fc99f9933ed698c

## Scope

This milestone concerns the canonical candidate Hamiltonian
recovered from CP098_T90C_R27U.py.

The analysis distinguishes:

1. Exact canonical identities.
2. Regular-sector constraint closure.
3. Necessary degenerate-sector tangency conditions.
4. Restricted-family obstruction theorems.
5. Unresolved original action equivalence.
6. Unresolved physical correspondence.

No physical validation or consciousness claim is made.

## Checkpoint inventory

| Checkpoint | Objective | Initial execution |
|---|---|---|
| R29CM | Canonical source provenance | PASS |
| R29CN | Historical action and Q provenance | PASS |
| R29CO | Internal Legendre map | PASS |
| R29CP | Unrestricted primary propagation | PASS |
| R29CQ | Tertiary propagation | PASS |
| R29CR | Dirac matrix classification | PASS |
| R29CS | Constraint gradient independence | PASS |
| R29CT | Regular constraint closure | PASS |
| R29CU | Degenerate branch tangency | PASS |
| R29CV | Consolidated exact witness | PASS |

## Canonical domain

The regular geometric domain assumes:

- v > 0
- W > 0
- C != 0
- Smooth canonical Hamiltonian

Define:

    A = (3 + 2*IA)*IS

    g = 2*A*W/v**3

The regular constraint sector additionally requires g != 0.

The canonical phase space has dimension 30.

The specified primary constraints are phi1 and phi2.

## Exact constraint propagation

The following strong identities were verified:

    {phi1,phi2} = -phi1

    {phi1,H} = phi2 - chi

    {phi2,H} = -psi

    {chi,H} = theta

    {psi,H} = B

    theta = 2*psi - H

    {chi,psi} = psi + 2*g

    {theta,phi1} = chi - phi2

    {theta,phi2} = psi + 2*g

    {theta,H} = 2*B

The total Hamiltonian is initially

    HT = H + lambda1*phi1 + lambda2*phi2

The exact tertiary propagation equation is

    theta_dot =
        2*B
        + lambda1*(chi-phi2)
        + lambda2*(psi+2*g)

On the primary-secondary constraint surface,

    theta_dot = 2*psi_dot

The tertiary condition introduces no independent
multiplier equation.

## Five-constraint system

Use the ordered constraint vector

    Cvec = (phi1,phi2,chi,psi,H)

Its weak Dirac matrix is

    [0  0    0     0   0]
    [0  0    0    -g   0]
    [0  0    0    2g   0]
    [0  g   -2g    0   B]
    [0  0    0    -B   0]

For g != 0, this matrix has rank two and nullity three.

The second-class pair is

    (phi2,psi)

Its weak bracket determinant is g**2.

The first-class combinations are

    F1 = phi1

    F2 = chi + 2*phi2

    F3 = H - (B/g)*phi2

The change of constraint basis is invertible
throughout the regular sector.

## Functional independence

Let Jp denote the constraint Jacobian with respect
to the twelve geometric canonical momentum components.

A coordinate-independent test-direction matrix R
was constructed using the Lorentzian metric and
the vectors u and q.

The exact determinant certificate is

    det(Jp*R) = -v**6*W**2

Therefore all five constraint gradients are independent
throughout v > 0 and W > 0, where the Hamiltonian
is defined.

This conclusion does not require g != 0.

## Regular-sector closure

The multiplier equation gives

    lambda2 = -B/g

The effective Hamiltonian is

    HT = H - (B/g)*phi2 + lambda1*phi1

Phase-dependent multiplier corrections were included
using the Poisson Leibniz rule.

The exact constraint evolution has the form

    Cvec_dot = M_effective*Cvec

No division by a constraint is required.

This establishes local constraint-surface invariance
for smooth evolution within the regular domain.

## Local reduction

For the specified regular candidate Hamiltonian:

    Canonical phase-space dimension = 30
    Independent constraints = 5
    Constraint-surface dimension = 25
    First-class constraints = 3
    Second-class constraints = 2
    Local reduced dimension = 22
    Local canonical-pair count = 11

The count concerns local presymplectic reduction
of the specified candidate system.

It does not establish equivalence to the original
action or a global gauge quotient.

## Exact regular witness

    u  = (2,0,0,0)
    q  = (0,1,0,0)
    P  = (0,0,1,0)
    p1 = (0,-3/4,0,0)
    p0 = (-27/16,0,0,0)

    IA = 0
    IS = 1
    IW = 1

    pA = pS = pW = 0

At this witness,

    v = 2
    W = 1
    A = 3
    C = 2
    g = 3/4
    B = 0

All five constraints vanish exactly.

Direct canonical differentiation verifies:

- Dirac matrix rank two.
- Momentum Jacobian rank five.
- Effective Hamiltonian preservation.
- Arbitrary symbolic lambda1 at the witness.

This establishes that the regular constraint
surface is nonempty.

The witness is not a substitute for the general proof.

## Degenerate-sector analysis

At A = 0, instantaneous consistency requires B = 0.

The five-constraint weak Dirac matrix then vanishes.

Additional constraints may be required for
persistent degenerate evolution.

The unrestricted internal equations include

    IA_dot = v*pA

    IS_dot = v*pS

    pS_dot = -v*IS - (3+2*IA)*W/v**3

    A_dot = v*(2*IS*pA + (3+2*IA)*pS)

### Persistent IA branch

For IA = -3/2 and IS != 0, persistence requires

    pA = 0
    Q = 0

where

    Q =
        3*v/2
        + 56*v*W*P2/(961*IW)
        - 2*IS*W/v**3

Equivalently,

    IS =
        3*v**4/(4*W)
        + 28*P2*v**4/(961*IW)

These are necessary conditions, not sufficient
conditions for complete branch closure.

### Persistent IS-only branch

For IS = 0 and IA != -3/2, persistence requires pS = 0.

But

    pS_dot = -(3+2*IA)*W/v**3

cannot vanish when W > 0.

Therefore the persistent IS-only branch is obstructed.

### Persistent intersection

At IA = -3/2 and IS = 0, persistent intersection
requires pA = pS = 0.

The pA force is

    Q = 3*v/2 + 56*v*W*P2/(961*IW)

For v > 0, W > 0, IW > 0, and P2 >= 0,
this expression is strictly positive.

On the timelike primary surface, the transverse
covector norm P2 is nonnegative.

Therefore persistent intersection is obstructed
under the stated positivity assumptions.

### Scope restriction

Instantaneous A = 0 does not imply persistent A = 0.

Q = 0 is not a universal unrestricted constraint.

The earlier R29CL restricted-family obstruction
remains restricted to its certified family.

General crossing trajectories have not been excluded.

## Verification methodology

The milestone includes:

- Direct canonical symbolic differentiation.
- Exact rational witnesses.
- Coordinate-independent rank certificates.
- Constraint algebra reconstruction.
- Phase-dependent multiplier corrections.
- Exact matrix identities.
- Explicit domain restrictions.

Several checkpoints reuse previously verified identities.

They are dependent algebraic verifications, not
independent derivations from the original action.

Initial execution results require isolated staged-tree
reproduction before publication of this milestone.

## Open research gates

- Original action-Hamiltonian equivalence.
- Primary-set completeness relative to original action.
- Unrestricted persistent IA branch closure.
- General degenerate crossing dynamics.
- Singular geometric sectors.
- Global gauge quotient.
- Physical correspondence.
- Independent experimental validation.

Passing mathematical and computational assertions
does not establish a physical theory or subjective
experience.

Jason Duran Dutton
