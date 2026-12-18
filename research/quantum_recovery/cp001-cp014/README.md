# Geometry-Dependent Quantum Recovery

**Jason Duran Dutton — SEFI Research Program**

## Reproducible research release

This package contains fourteen research checkpoints
investigating optimal recovery in geometry-dependent
logical quantum channels.

### Principal results

| Result | Verified value |
|---|---:|
| Original-family continuous optimum bracket | 1.661023 < t_max < 1.661387 |
| Generalized four-level optimal CPTP fidelity | 17/32 = 0.53125 |
| Certified advantage over every logical unitary | > 0.0023337 |
| Guaranteed fixed-recovery fidelity for 0 <= sigma <= 0.05 | > 0.5249 |
| Guaranteed advantage throughout that broadening range | > 0.00188 |

The package includes exact symbolic certificates,
interval-arithmetic bounds, oscillator simulations,
numerical convergence data and proof arguments.

### Reproduction

Python 3.12 is recommended.

    python3.12 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    bash run_all.sh

The runner executes the checkpoints in dependency order
using an isolated output directory. Published reference
results are not overwritten.

The original scientific environment is recorded in
requirements.txt.

### Open invitation to collaborate

I welcome collaboration with researchers and engineers
interested in quantum information theory, oscillator
encodings, quantum control, hardware noise characterization
and fault-tolerant quantum error correction.

I am particularly interested in independent proof review,
reproduction on other machines, extension to realistic
physical noise models, resource analysis, and integration
with established quantum error-correcting codes.

### Scientific limitations

These results establish a strict recovery advantage
within specified mathematical channel models.

They do not establish experimental hardware advantage,
scalable logical error suppression, practical fault
tolerance, or superiority over established error-correcting
codes.

The research uses engineered momentum distributions and
idealized oscillator controls. Independent technical review
and literature assessment remain welcome.

### License

This package follows the existing SEFI-PY Research License.
See the repository root LICENSE file.

### Author and research programme

Jason Duran Dutton

https://github.com/JasonSEFIDEFI/Research
