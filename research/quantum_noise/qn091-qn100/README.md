# QN091-QN100: Certified Geometric Quantum Workloads

Author: Jason Duran Dutton

## Research objective

Determine the information, calibration and recovery resources
needed to support reliable quantum information processing under
explicit geometric noise models.

## Checkpoints

| Checkpoint | Subject |
|---|---|
| QN091 | Self-calibrating geometric quantum recovery |
| QN092 | Minimum information for recovery-relevant calibration |
| QN093 | Correlation-aware geometric inference |
| QN094 | Adaptive minimum-cost geometric calibration |
| QN095 | Joint calibration and recovery selection |
| QN096 | Certified calibration lifetime under noise drift |
| QN097 | Calibration under acquisition drift |
| QN098 | Whole-computation geometric reliability |
| QN099 | Optimal heterogeneous workload scheduling |
| QN100 | Integrated information and workload certificate audit |

## Reproduction

Run from this directory:

    python3 -m pip install -r requirements.txt
    bash run_all.sh

Earlier checkpoints are dependencies and must remain available
in their published milestone directories.

## Scope

The results establish conditional mathematical certificates and
computational reproducibility for specified noise models and finite
candidate libraries.

They do not establish universal fault tolerance, physical hardware
performance, or experimentally validated economic advantage.
