# QN076-QN080 — Computational-readout geometric recovery

This milestone of the SEFI quantum-noise research program develops recovery
from the relative geometry of existing computational readout records, rather
than adding physical syndrome gates at every opportunity. All claims concern
the explicitly modeled noise and protected T-injection process.

| Checkpoint | Result |
| --- | --- |
| QN076 | Virtual frame recovery from computational readout geometry |
| QN077 | Temporal inference using paired relative readout histories |
| QN078 | Streaming finite-state geometric memory and predictive recovery |
| QN079 | Robust low-memory policy selection over supplied noise-rate boxes |
| QN080 | Independent fixed-certificate and selected long-horizon audit |

## Reproduce

Use Python 3.12 and install the pinned NumPy dependency in a virtual environment.

```sh
python3 -m pip install -r requirements.txt
bash run_all.sh
```

The runner verifies the archived checksums, executes each original verifier in
an isolated temporary sibling tree and compares the regenerated reports
byte-for-byte against the original references. QN080 reads the regenerated
QN076-QN079 results. If QN076's original report included a QN075 comparison,
the precise published QN075 reference is bundled and pinned; otherwise the
runner explicitly disables that optional comparison.

The resource accounting excludes fresh resource production, initial/final
ideal decoding and frame inversion unless explicitly modeled. Absence of
extra recovery gates is not absence of total computational cost.

No physical validation, general fault-tolerance threshold, global causal
controller optimum, or noise-rate inference from unknown hardware is claimed.
See MATHEMATICAL_AUDIT.md for the mathematical scope.
