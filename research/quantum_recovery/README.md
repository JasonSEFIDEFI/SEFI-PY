# Geometry-Dependent Quantum Recovery

## Latest research release — CP001–CP014

The complete reproducible research package is available
in [CP001–CP014](cp001-cp014/README.md).

The latest construction establishes an optimal CPTP
fidelity of 53.125%, a certified advantage exceeding
0.0023337 over all logical unitaries, and robust
higher-fidelity recovery under finite Gaussian
momentum broadening.

Independent reproduction and research collaboration
are welcomed.

The results are theoretical and do not establish
practical fault-tolerant quantum error correction.

---

# Geometry-Dependent Quantum Recovery

Jason Duran Dutton

Scientific Engineering and Field Integration (SEFI)

## Current research status — AQS-M03

The mathematical construction and portable verification
package are complete for the prescribed channel model.

### Principal results

- Four-dimensional reversal-conjugation symmetry
  provides a sufficient condition for optimal
  diagonal unitary recovery.
- A constructed 64-outcome stochastic momentum
  distribution realizes an asymmetric channel.
- Optimal logical CPTP entanglement fidelity: 9/32.
- Every logical unitary achieves fidelity strictly
  below 1799/6400.
- Certified recovery advantage exceeds 1/6400.
- The optimal recovery uses two Kraus operators.

### Reproduction

See [portable verification](portable/README.md)
and [AQS-M03](MILESTONE_AQS_M03.md).

Using Python 3.12 and the recorded dependencies:

    cd portable
    bash run_all.sh

The portable package passed isolated-directory
verification using the existing scientific environment.

### Academic review

- [Central research programme](https://github.com/JasonSEFIDEFI/Research)
- [Mathematical results catalogue](https://github.com/JasonSEFIDEFI/Research/blob/main/THEOREM_CATALOGUE.md)
- [Technical research summary](https://github.com/JasonSEFIDEFI/Research/blob/main/QUANTUM-RECOVERY.md)
- [Geometry-aware QEC perspective](https://github.com/JasonSEFIDEFI/Research/tree/main/Geometric-QEC)

The December technical and perspective manuscripts
remain private for faculty consultation.

The mathematical recovery separation does not establish
hardware advantage, practical high-fidelity memory,
fault tolerance, or superiority over conventional encoders.
Independent proof review and literature positioning remain open.

## Historical AQS-M01 record

The original milestone documentation follows.
Its pending reproduction and oscillator-connection
statements describe the earlier research state and
are superseded by the completed AQS-M03 package.

---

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
