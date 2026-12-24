# QN081–QN090 — Observable-noise geometry and certified calibration

The SEFI quantum-noise research programme tests how much noise information is
needed to make a certified quantum recovery decision, rather than requiring
complete identification of every modeled physical fault rate.

| Checkpoint | Result |
|---|---|
| QN081 | Exact noise identifiability from computational records |
| QN082 | Minimum additional geometric calibration in the restricted idle-only family |
| QN083 | Certified finite-observation geometric calibration |
| QN084 | Cost-aware temporal contrast amplification |
| QN085 | Independent audit of QN081–QN084 |
| QN086 | Observable-class certified quantum recovery |
| QN087 | Target-specific geometric information sufficiency |
| QN088 | Adaptive observable-confidence recovery decisions |
| QN089 | Persistent-change geometric calibration |
| QN090 | Independent observable-noise and calibration audit |

## Scope

The model uses independent homogeneous Pauli faults with uniform conditional
nonidentity labels, known virtual frame, a commuting protected T-injection
sequence, fresh ideal resources and ideal final decoding. Positive observable
contrasts are required for inversion. Calibration examples use rounded
population-expected counts, **not physical observations**. Resource accounting
is in explicitly counted readout records and idle locations, not hardware
cost, total gate count or execution time. No claim of universal fault tolerance,
general noise identification, globally optimal policy, or experimental
advantage is made.

The QN089 cost comparison, using unit weight per readout and extra pair-idle
location and counting every intermediate readout, shows reductions for five
matched certified decisions; the strict readout-dominated case remains
inconclusive. The differing chosen schedules are not optimized globally.

## Reproduce

Use the recorded Python and pinned NumPy environment:

```bash
python3 -m pip install -r requirements.txt
bash run_all.sh
```

The runner verifies archived checksums and executes each source in an isolated
temporary sibling tree. Every regenerated verification report must match its
archived original byte-for-byte. QN087 reads regenerated QN086 evidence; QN088
imports hash-pinned QN086, QN089 imports hash-pinned QN088, and QN090 reads
earlier regenerated reports without importing their verifiers.

See MATHEMATICAL_AUDIT.md for derivations, certificate limits and audit counts.
