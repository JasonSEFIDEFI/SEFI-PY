# QN066–QN070: retained protected geometry and composable logical processing

This milestone extends [QN061–QN065](../qn061-qn065/) without
replacing or duplicating that publication. It includes the original
ASUS checkpoint sources and reference JSON results.

| Checkpoint | Subject |
|---|---|
| QN066 | Retained phase-safe output geometry |
| QN067 | Noisy parity extraction with correctable retained output |
| QN068 | Direct encoded phase injection and logical frame |
| QN069 | Exact causal Clifford-frame compilation |
| QN070 | Exact residual-error transport and recovery cadence |

The mathematical chain progresses from a retained factory output
to a directly consumed encoded T resource, ideal causal Clifford
frame management, and exact repeated diagonal-frame error evolution.

## Reproduce

Use Python 3.12 or later. QN066–QN070 require only the standard library.

```bash
bash run_all.sh
```

To reproduce the full QN061–QN070 chain, first install the previous
milestone's requirements into a virtual environment:

```bash
python3 -m pip install -r ../qn061-qn065/requirements.txt
bash ../qn061-qn065/run_all.sh
bash run_all.sh
```

Both replays run in isolated temporary directories and preserve the
original JSONs. SHA-256 verifies the archived source and reference data.
JSON structure, exact rational/algebraic values and discrete results
must match. QN066–QN067 floating-point presentation fields allow
relative tolerance 1e-12 and absolute tolerance 1e-14; QN068–QN070
require exact JSON equality, including numeric fields.

See [MATHEMATICAL_AUDIT.md](MATHEMATICAL_AUDIT.md) for proof scope,
negative controls and non-composable assumptions. These are reproducible
computational certificates under stated models; this is not an
experimental hardware result, a general fault-tolerance threshold,
or an assertion of superiority to other architectures.
