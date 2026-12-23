# QN061–QN065: protected phase-resource factories

This milestone extends the geometry-native quantum noise program
from offline heralded phase-resource preparation to explicit
syndrome circuits and a minimal static linear core checksum.
It contains original checkpoint sources and reference JSONs.

| Checkpoint | Subject |
|---|---|
| QN061 | Offline heralded resource factory |
| QN062 | Interleaved phase-protected resource conversion |
| QN063 | Closed phase-protected resource factory |
| QN064 | Explicit syndrome-circuit fault suppression |
| QN065 | Minimum phase-safe core checksum geometry |

## Reproduce

Use Python 3.12 and the NumPy version recorded in requirements.txt.
In a fresh virtual environment:

```bash
python3 -m pip install -r requirements.txt
bash run_all.sh
```

The replay copies each verifier into an isolated temporary directory.
Reference files are not overwritten. SHA-256 checksums cover the
publication files. Integers, strings (including exact rational
certificates), Boolean values and all JSON structure must match
exactly. Floating-point fields use relative tolerance 1e-10 and
absolute tolerance 1e-12; nonfinite results are rejected.

See MATHEMATICAL_AUDIT.md for assumptions and negative controls.
This is computational research evidence, not experimental hardware
validation or a claim of general fault tolerance.
