# Geometric Quantum Recovery — Reproduction Package

Author: Jason Duran Dutton

## Purpose

Reproduce the exact mathematical construction,
logical quantum channel, reversal symmetry
reduction and direct oscillator simulation.

## Installation

Use Python 3.12 and the recorded dependencies.

    python -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt

## Execution

    bash run_all.sh

## Verification scripts

verify_exact.py
    Exact Fourier synthesis, primal-dual
    certificate and separation bound.

verify_channel.py
    Explicit noise and recovery Kraus operators,
    trace preservation, matrix-unit reconstruction
    and entanglement fidelity.

verify_symmetry.py
    Exact antiunitary symmetry reduction,
    diagonal constraint count and reversal defect.

verify_oscillator.py
    Direct forced oscillator Hamiltonian evolution
    at Fock cutoffs 8, 16, 24, 32, 48 and 64.

## Principal exact results

Optimal logical CPTP entanglement fidelity:
9/32

Strict logical unitary fidelity upper bound:
1799/6400

Certified strict recovery advantage:
greater than 1/6400

## Reproducibility

No historical certificates required.
No numerical optimization required.
No random seeds required.
No external research data required.
No postselection required.
No noise realization supplied to recovery.

## Limitations

The scripts verify a prescribed mathematical
oscillator model, not experimental hardware.

Finite oscillator convergence is numerical,
not a rigorous truncation error certificate.

The analytical proofs accompany the manuscript.

No practical high-fidelity memory demonstrated.
No superiority over conventional encoders established.
Scientific novelty remains under investigation.
