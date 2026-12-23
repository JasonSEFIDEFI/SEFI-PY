# SEFI Geometry-Native Quantum Computation

## Research milestone QN036–QN045

Author: Jason Duran Dutton

This milestone develops geometry-native quantum information
processing from certified geometric noise characterization,
recovery selection and passive invariance conditions.

The objective is to preserve encoded quantum information
through geometric construction, using recovery only when
the applicable invariance and robustness conditions fail.

## Checkpoints

| Checkpoint | Research objective |
|---|---|
| QN036 | Exact geometric control sensitivity |
| QN037 | Budget-limited geometric recovery selection |
| QN038 | Certified geometric subcube pruning |
| QN039 | Exact geometric sovereignty |
| QN040 | Automatic protected geometry discovery |
| QN041 | Exact geometric capacity and implicit encoding |
| QN042 | Exact protected logical gate synthesis |
| QN043 | Exact protected entangling quantum processing |
| QN044 | Robust geometric sovereignty and leakage bounds |
| QN045 | Dynamic protected geometry and transport |

## Principal results

- Exact passive protection conditions.
- Automatic discovery of common scalar eigenspaces.
- Structured protected-capacity calculations without
  enumerating the entire physical state space.
- Implicit classical rank/unrank maps for protected bases.
- Exact logical Hamiltonian synthesis with locality constraints.
- Protected controlled-Z and logical entangling operations.
- A universal logical gate construction under specified
  collective-phase disturbance assumptions.
- Conservative robustness and leakage bounds.
- Continuous transport of moving protected subspaces.

## Reproduction

From this directory, using Python 3.12:

    python3 -m pip install -r requirements.txt
    bash run_all.sh

Earlier published milestones must remain available as sibling
directories because some checkpoint sources may depend on them.

The replay runs from a temporary copy and compares regenerated
verification reports with frozen reference reports.

## Scope

These are mathematical and computational results for specified
models. They do not constitute experimental quantum hardware
validation, general fault tolerance, universal immunity to noise,
or a demonstrated quantum computational advantage.

Large-system certificates use combinatorial or local structural
arguments rather than full quantum-state simulations.
