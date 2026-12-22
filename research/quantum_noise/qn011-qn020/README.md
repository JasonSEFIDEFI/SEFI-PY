# SEFI Geometric Quantum Noise Research

## Milestone II: QN011-QN020

Author: Jason Duran Dutton

This research investigates geometry-dependent quantum
noise characterization and computationally efficient,
certified quantum recovery.

It extends the preceding QN001-QN010 milestone.

## Checkpoints

| Checkpoint | Research objective |
|---|---|
| QN011 | Exact geometric phase recovery |
| QN012 | Minimal environmental geometry |
| QN013 | General channel geometric distinctions |
| QN014 | Certified near-optimal geometric recovery |
| QN015 | Geometric dual optimality certification |
| QN016 | Adaptive geometric recovery |
| QN017 | Computational benchmarking |
| QN018 | Exact geometric noise compression |
| QN019 | Robust approximate geometric compression |
| QN020 | Automatic geometric class discovery |

## Principal demonstrated result

For the constructed Schur noise families, recovery
optimization can be reduced to a smaller geometric
problem while retaining a mathematical certificate
of its optimality gap.

QN020 demonstrates:

- Logical dimension: 4096
- Distinct noise signatures: 4096
- Automatically discovered geometric classes: 6
- Original coherence matrix entries: 16777216
- Compressed coherence matrix entries: 36
- Certified fidelity lower bound: 0.8343097650569108
- Certified optimality gap upper bound:
  0.0005597310199255967

The algorithm also reports when compression or the
available certificate cannot meet its requested tolerance.

## Reproduction

Use Python 3.12 and the recorded dependencies.

    python3 -m pip install -r requirements.txt
    sha256sum -c SHA256SUMS
    bash run_all.sh

Wall-clock timings are recorded benchmark observations.
They are not deterministic reproduction requirements.

QN017 includes numerical solver comparisons. Solver
outputs may vary across platforms.

QN011 is a reconstructed and reverified checkpoint,
not a recovered copy of its missing original source.

## Scope and limitations

The principal recovery results concern finite-dimensional
Schur channels and the entanglement fidelity objective for
system-only CPTP recovery.

Compression requires an available noise-feature
representation. Automatic class discovery does not imply
automatic discovery of that representation from raw
experimental observations.

The test channels are mathematically constructed.
The results are not experimental quantum-hardware
validation, a general solution to quantum error correction,
or an established universal computational speed advantage.

Novelty relative to existing research requires a separate
literature assessment.

See MATHEMATICAL_AUDIT.md for the mathematical scope.
