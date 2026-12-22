# Geometric Quantum Noise and Algorithm-Aware Recovery

**Researcher: Jason Duran Dutton**

Fourth computational research milestone: QN026–QN030.

## Scope

This package investigates geometry-dependent recovery in
entangling circuits, nonunital quantum channels, structured
spatial correlations, and quantum algorithm benchmarks.

## Checkpoints

| Checkpoint | Description |
|---|---|
| QN026 | Circuit-aware recovery under correlated two-qubit dephasing |
| QN027 | Nonunital circuit-aware recovery with amplitude damping |
| QN028 | Exact transfer-matrix recovery under structured spatial correlations |
| QN029 | Algorithm-aware recovery for Grover, Bernstein–Vazirani and Deutsch–Jozsa |
| QN030 | Fixed-certificate audit of all 35 preceding experimental cases |

## Selected results

- QN026 demonstrates certified circuit-fidelity improvements
  for constructed entangling circuits.
- QN027 demonstrates that a nonunital channel and its
  Pauli-twirled counterpart can have identical diagonal
  transfer data but yield different circuit-level behavior.
- QN028 evaluates a structured 4096-qubit noise model using
  a two-component transfer message. The demonstrated fidelity
  is approximately 0.405742, with a relative optimality-gap
  upper bound of approximately 0.004086 over product CPTP
  recovery operations.
- QN029 demonstrates task-specific improvements for small
  quantum algorithm ensembles using shared correction schedules.
- QN030 audits 35 cases using frozen certificates, without
  rerunning the correction optimizers.

## Reproduction

Use Python 3.12 and the NumPy version in requirements.txt.

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    sha256sum -c SHA256SUMS
    bash run_all.sh

The reproduction script operates in an isolated temporary
directory. Published reference reports and schedules are
not modified.

Both fixed-certificate evaluation and fresh optimizer replay
are performed.

Optimizer-dependent reports are compared quantitatively,
rather than requiring identical floating-point trajectories.

## Limitations

These are mathematical and computational results for
specified constructed noise models.

No quantum hardware experiment, general quantum speedup,
fault-tolerance threshold, arbitrary joint-recovery
optimality, or equal physical gate-cost claim is made.

The 4096-qubit result is an exact structured-model calculation,
not a simulation of a general 4096-qubit quantum computer.

Passing the computational audit does not establish physical
validation or publication novelty.
