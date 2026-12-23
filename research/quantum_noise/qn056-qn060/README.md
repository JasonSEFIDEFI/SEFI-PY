# QN056–QN060: Protected Phase Injection and Heralded Syndrome Geometry

This milestone extends the SEFI geometric quantum noise research programme
through protected phase-state injection, adaptive parity polling, coherent
syndrome readout, low-locality control synthesis and heralded recovery.

## Checkpoints

| Checkpoint | Verified result |
|---|---|
| QN056 | Exact protected phase-state injection |
| QN057 | Adaptive parity polling and resource selection |
| QN058 | Geometric readout and coherent syndrome cost |
| QN059 | Low-locality syndrome geometry |
| QN060 | Support-aligned heralded syndrome recovery |

## Principal results

- QN057 reduces mean parity-meter CZ controls from 36 to 24.2376
  at independent meter error probability 0.01.
- QN058 computes exact classical readout likelihoods and rational
  spectral bounds for optimal coherent syndrome readout.
- QN059 reduces the constructed encoded two-pair gate count
  from 194 to 74 for the nine-pair resource.
- QN059 reduces extra ancillary pairs from seven to one.
- QN060 converts specified isolated flag and residual phase faults
  into either correct accepted decisions or declared erasures.

At residual pair and effective flag error probabilities of 0.001,
QN060 obtains:

- Acceptance probability: 0.999170900894082
- Accepted injection fidelity: 0.9999814443757232
- Acceptance times fidelity: 0.9991523606542567
- Deterministic comparison fidelity: 0.9997474431321464

The conditional improvement does not imply an improvement in total
successful computation yield.

## Reproduction

Requires Python 3.12 or compatible Python with the standard library.

Run:

    bash run_all.sh

The runner verifies SHA256 checksums and independently re-executes the
original checkpoint scripts in isolated temporary directories.

Exact reference values must match. Only explicitly identified numerical
roundoff diagnostics may vary within their specified tolerance.

## Scope

These are mathematical and computational certificates for specified
noise models and encoded control primitives. They do not establish
complete circuit-level fault tolerance, physical validation, universal
noise immunity, total hardware advantage, or novelty of standard
phase-state injection.

See MATHEMATICAL_AUDIT.md.
