# CP098 — R29EK–R29EW

## Exact Gram Reduction and Local Geometric Obstruction

Date: 2026-11-30

Program: SEFI-PY foundational mathematical audit

Branch: research/emergent-consciousness-math

Previous verified baseline:
f1de302869cdacf2336cb77f207c98af60173d1a

## Verification status

- Primary checkpoints: 13/13 PASS.
- Isolated reproduction: 13/13 PASS.
- Failed reproduction checkpoints: 0.
- Final source integrity: PASS.
- Original repository preservation: PASS.
- Physical validation: not claimed.

The isolated reproduction used the same research
computing environment. It is not external replication
by an independent research group.

## Checkpoint sequence

| Checkpoint | Result | Subject |
|---|---|---|
| EK | PASS | Exact rank-one reduction |
| EL | PASS | Six-variable rank-one dynamics |
| EM | PASS | Polynomial compatibility |
| EN | PASS | Exact higher-order exclusions |
| EO | PASS | Rank-two Gram reduction |
| EP | PASS | Seven-variable reconstruction |
| EQ | PASS | Regularized boundary dynamics |
| ER | PASS | Boundary-regular compatibility |
| ES | PASS | Unified Gram compatibility |
| ET | PASS | Continuous symmetric structure |
| EU | PASS | Higher-compatible algebraic existence |
| EV | PASS | Higher-order algebraic obstruction |
| EW | PASS | Local geometric obstruction theorem |

## Mathematical results

The rank-one and rank-two Gram sectors were reduced
to explicit scalar dynamical systems.

Regularized coordinates remove division by gamma
at the rank-two chart boundary.

The reconstructed seven-variable field satisfies

    R' = (6 alpha + 4 lambda) R - gamma C
    E' = -N C

where

    R = gamma d_star - b_star^2

and C is the final reconstructed compatibility defect.

The open-chart and regularized compatibility
conditions satisfy

    R = gamma^2 C7

on gamma > 0.

## Exact algebraic investigation

EN excluded 28 positive algebraic rank-one
candidates across 12 parameter lines.

EP identified seven positive symmetric rank-two
candidates across 48 parameter slices.

ES excluded all seven by exact higher compatibility.

ET established a quadratic symmetric compatibility
polynomial with strictly negative leading and
linear coefficients on the positive domain.

ET investigated 125 parameter slices and found
23 positive roots, with mixed higher-derivative
signs and no surviving sampled candidates.

EU established continuous existence of a
higher-compatible algebraic state along

    K = IW = 1/4
    N in [4,16].

Exact resultant isolation identified two roots.
One reconstructed state was admissible with
positive gamma; the other was excluded.

The admissible state has approximate coordinates

    N     = 4.85675634283191
    gamma = 1.66283731115845

These approximations are descriptive.
The algebraic certificates are exact.

## General propagation lemma

Suppose R(0)=0, N(0)>0, gamma(0)>0, and the
first nonvanishing derivative of C has order m.

Repeated differentiation of the propagation
identities gives

    R^(m+1)(0) = -gamma(0) C^(m)(0)
    E^(m+1)(0) = -N(0) C^(m)(0).

All lower positive-order derivatives of R and E
vanish under these assumptions.

The arbitrary-order identity follows by induction
using the product rule.

For odd m and positive C^(m)(0), the leading
nonzero determinant term is negative on both
sides of the initial state.

For even m, the leading determinant term changes
sign across the initial state.

## Exact local obstruction

EV and EW established for the EU algebraic state

    C(0)   = 0
    C'(0)  = 0
    C''(0) = 0
    C'''(0) > 0.

Approximate third derivative:

    1218.92207004506

Approximate fourth-order Taylor coefficients:

    Gram determinant: -84.4528790606230
    Canonical energy: -246.666978962318
    Schur complement: -50.7884195852108

All relevant signs were certified exactly.

For sufficiently small nonzero time, gamma remains
positive and the reconstructed Schur complement
is negative.

Consequently, the reconstructed Gram matrix is
not positive semidefinite in either time direction.

No persistent PSD canonical trajectory satisfying
the reconstructed conditions can pass through this
specific algebraic state.

## Scope and limitations

This is a mathematical result for the specified
candidate action, canonical constraints, and
reconstructed scalar system.

The results do not establish global nonexistence.

Persistent trajectories elsewhere in the continuous
admissible domain remain an open problem.

Finite parameter searches are not global proofs.

No physical correspondence, experimental validation,
or emergence of consciousness is claimed.

## Reproduction

Reports:
CP098_R29EK_R29EW_20261130_191549

Isolated working directory:
CP098_EK_EW_reproduction.fipKaP

SymPy version: 1.14.0

Reproduction results:

    EK PASS 17 seconds
    EL PASS 452 seconds
    EM PASS 79 seconds
    EN PASS 110 seconds
    EO PASS 22 seconds
    EP PASS 539 seconds
    EQ PASS 26 seconds
    ER PASS 241 seconds
    ES PASS 205 seconds
    ET PASS 363 seconds
    EU PASS 246 seconds
    EV PASS 253 seconds
    EW PASS 256 seconds

Total: 13 passed, 0 failed.

## Next research direction

Establish a canonical reconstruction theorem
for compatible scalar trajectories.

Investigate the continuous admissible domain
using differential-algebraic methods.

Distinguish necessary compatibility conditions
from sufficient conditions for persistent
canonical realizability.

Preserve all existing correction history and
unrelated research artifacts.

Author: Jason Duran Dutton
