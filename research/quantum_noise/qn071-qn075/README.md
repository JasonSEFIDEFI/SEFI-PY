# QN071–QN075 — Composable residual geometry and targeted recovery

**Research program:** SEFI geometric quantum noise and information processing  
**Researcher:** Jason Duran Dutton

This milestone continues QN066–QN070 with explicit syndrome circuits,
composable residual Pauli errors, all-order injection probabilities and a
targeted, synchronized recovery scheduler.

| Checkpoint | Scope |
|---|---|
| QN071 | Ordered-cat syndrome extraction; one-circuit-fault audit and checksum search |
| QN072 | Sector-selective syndrome confirmation, zero-fast-path policy, and negative controls |
| QN073 | Composable injection and recovery bounds, preserving incoming residual errors |
| QN074 | All-order independent-location injection and phase-moment reduction |
| QN075 | All-order **targeted** triple-ZZ recovery, noisy feedback, aligned idle padding and finite-library cadence selection |

## Main numerical findings

* QN071's selected one-parity-check cat circuit uses 76 counted pair CNOTs on the clean two-round path, versus 108 for its five-check comparator.
* QN072's sector policy uses 38 clean-path pair CNOTs; the original separate single-fault contracts still apply.
* QN074 certifies an initial no-intermediate-recovery prefix of 85 injections at the 0.999 entanglement-fidelity target for gate/idle rates 1/10000 and 1/1000000. At rates 1/1000 and 1/100000 the prefix is 28 injections at the 0.99 target. The first subsequent injections are certified below those targets.
* QN075's least-cost certified candidate in its tested weak-noise library uses two targeted recoveries at injections 32 and 64 of a 96-injection computation. Its conservative fidelity lower bound exceeds 0.99902805095; its expected counted pair CNOT cost upper bound is approximately 888.14230428, versus 864 without intermediate recovery. No recovery is certified below the 0.999 target.
* In the moderate-noise 29-injection boundary case, a targeted recovery after injection 15 gives an entanglement-fidelity lower bound above 0.99051459017 with expected counted pair CNOT cost at most approximately 273.366924. The no-recovery upper bound is below 0.99. The tested moderate 32- and 64-injection cases and strong 12-injection case do **not** reach their targets.

These are conditional mathematical/computational results, not measured
hardware performance. The QN075 architecture measures only the inner
triple ZZ checks and retains uncorrected outer Z-parity errors; it is not
an all-order implementation of the complete QN072 cat-based controller.
All injection models here assume fresh ideal resource states, commuting
positive-T operations with a virtual phase frame, and ideal final decoding.

## Reproduce

From this directory, in a Python 3.12 environment:

```bash
python3 -m pip install -r requirements.txt
bash run_all.sh
```

The runner first verifies the publication checksums, then replays the five
original, unmodified verifier sources in a temporary directory. QN074 and
QN075 consume the newly generated preceding reference, not a preloaded
reference. Each generated JSON must equal the original reference in all
keys and numerical/textual values. No numeric tolerance or optimizer replay
substitution is used. The supplied checksums provide byte-integrity
verification separately from JSON-value equality.

See [MATHEMATICAL_AUDIT.md](MATHEMATICAL_AUDIT.md) for the precise fault
contracts, derivations, numerical meaning and limitations. This package does
not assert universal noise immunity, physical fault tolerance, total hardware
cost savings or a global optimum over untested schedules.
