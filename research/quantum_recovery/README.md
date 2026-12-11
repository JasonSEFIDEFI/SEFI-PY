# Residual-State Quantum Recovery

Author: Jason Duran Dutton

Research milestone: AQS-M01
Date: 2026-12-11

## Objective

Investigate exact mathematical limits of quantum
information recovery in residual-state Gram channels,
with particular attention to geometric coherence
constraints and recovery architecture.

## Mathematical results

1. Exact optimal logical CPTP recovery fidelity for
   two-dimensional residual Gram channels.

2. Gauge-invariant closed-cycle coherence products.

3. Exact symmetric qutrit recovery fidelity and
   geometric phase-frustration penalty.

4. A general spectral upper bound on logical CPTP
   recovery fidelity.

5. Exact saturation for circulant Gram channels.

6. Semidefinite characterization of optimal recovery.

7. An explicit four-dimensional channel admitting
   strictly superior nonunitary recovery.

8. A continuous family of physical Gram channels
   with an exact quantitative recovery separation.

## Exact parametric result

For the constructed four-dimensional family and
0 <= t <= 1:

    F_CPTP_opt = 1/4 + t/8

For every 0 < t <= 1:

    F_CPTP_opt - F_unitary_opt > t/1600

The separation is established analytically.
Numerical optimization is supporting evidence,
not the proof of the global bound.

## Verification

AQS-003 through AQS-007 passed their computational
verification checkpoints.

Original certificates are preserved without modification.
AQS-001 verified the existing displacement benchmark.
AQS-002 performed local source discovery.

The local inventory and raw logs are not included
because they contain machine-specific paths.

## Reproduction status

Scripts retain their original workstation paths and
certificate dependencies. A portable independent
reproduction package remains to be completed.

## Scientific limitations

- Recovery acts on the decoded logical register alone.
- Auxiliary-assisted recovery is not covered.
- Physical quantum-channel admissibility does not
  establish experimental hardware realization.
- Connection to the original saddle dynamics remains
  to be demonstrated.
- The general SDP is related to established quantum
  coherence optimization.
- Originality relative to published literature has
  not yet been established.
- No claim of practical fault tolerance is made.

This is an ongoing mathematical research milestone,
not a peer-reviewed publication.
