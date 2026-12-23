# Mathematical Audit: QN056–QN060

## 1. General scope

The construction uses the protected pair encoding and outer phase
geometries established in QN054–QN055.

The results apply to specified residual phase disturbances, ideal encoded
operations and identified measurement faults. They do not demonstrate
protection against arbitrary circuit faults.

Mathematical reproduction is distinct from physical validation and
literature-based novelty assessment.

## 2. QN056 — Protected phase-state injection

The construction uses a three-pair data geometry and nine-pair resource
geometry.

Computational support parity equals logical Z parity. Joint logical
parity is measured through a CZ fan-in to an X-readout meter.

Exhaustive enumeration of 4096 subset masks identifies the full
12-pair mask as the unique valid mask in the tested subset-fanin model.

This is not a lower bound for arbitrary parity-measurement circuits.

The four ideal injection branches have probability 1/4 and implement
the intended logical T operation after feedback.

Standard phase-state injection is the underlying logical identity.
Its novelty is not claimed.

The nine-pair destructive X readout has 512 ambiguous records under
the specified possibility of a single residual phase error.

The performance model assumes ideal resource preparation and block
recovery. Initial meter and qubit resource counts exclude full preparation
and recovery overhead.

## 3. QN057 — Adaptive parity polling

The first record value to receive h votes determines the result.

The maximum number of polls is 2h-1.

Before the stopping condition, both parity hypotheses remain consistent
with the specified allowance of h-1 adversarial record errors.

The stopping-time guarantee is limited to deterministic decisions using
the observed binary record prefix.

For independent record error probability q, the correct stopping
probability at poll k is

    C(k-1,h-1)(1-q)^h q^(k-h).

The wrong stopping probability is obtained by exchanging q and 1-q.

For h=2,

    E[polls] = 2 + 2q(1-q).

At q=0.01, this gives 2.0198 expected polls and 24.2376 expected
parity-meter CZ controls rather than 36.

Additional polling increases storage exposure in the tested model.

The finite-library resource decision is not an unrestricted optimum
over every possible adaptive policy.

Negative controls include excessive storage noise, common measurement
inversion and additional logical readout noise.

## 4. QN058 — Geometric readout

For outer geometry parameter m, the code has n=m+1 pairs.

The first logical basis word consists of vacuum with squared amplitude

    (m-1)/(2m)

and n weight-m words, each with squared amplitude 1/(2m).

The second logical basis word is obtained by bitwise complementation.

For destructive X readout of weight w, the nonzero clean likelihood is

    (sqrt(m-1)+(-1)^w(n-2w))^2 / (m 2^n).

Exact quadratic-field calculations implement the independent
bit-flip convolution and the equal-prior maximum-likelihood
classical decision.

The three-pair geometry yields classical repetition readout.
The nine-pair geometry requires more information for protection
against isolated phase errors.

For the coherent syndrome ensemble, permutation symmetry reduces the
even-minus-odd hypothesis operator to a two-dimensional block together
with a repeated eigenspace.

The binary discrimination error is

    (1 - trace_norm(D))/2.

Rational square-root intervals bound the exact spectral result.

The clean-state projection and optimal rotated projection are distinct
measurement choices.

Resource preparation accounting is constructive, not minimized.
Encoded pair operations have not been fully compiled into physical
hardware operations.

## 5. QN059 — Low-locality syndrome geometry

The syndrome support contains only

- the vacuum,
- m single-excitation words,
- the all-ones word.

On this support, the all-ones condition is equivalent to the AND of
any two distinct coordinates.

Therefore a two-control flag reset replaces the all-m-control reset
without changing the prepared state.

This is not equality of the two unitaries on arbitrary input states.

Equality of the prepared state is sufficient for equality of the
ideal clean rank-one projection implemented by the inverse preparation.

The Toffoli equivalent is compiled into three controlled-V or
controlled-V-dagger gates and two CNOT gates, where V squared equals X.

Under this encoded-pair primitive accounting, preparation and readout
costs are

    Old: 28m-30 two-pair operations.
    New: 8m+10 two-pair operations.

For m=8:

    Old: 194.
    New: 74.
    Reduction: 61.855670103092784 percent.

Two flag rotations remain separately counted.

The required extra clean pairs decrease from m-1 to one.

These counts exclude physical compilation, initialization, data recovery,
measurement and other injection stages. The costs of different primitives
need not be equal on particular hardware.

The negative control demonstrates that a flag Z can produce a false
syndrome with probability

    4p(1-p) = 15/64,

where p=1/16 for the nine-pair geometry.

The simplified circuit is not independently fault-tolerant.

QN059's additional per-operation half-diamond error budget gives bounds
under specified hypothetical disturbances, not measured hardware errors.

## 6. QN060 — Support-aligned heralded recovery

Let v denote the clean syndrome state and a denote the distinguished
support word with probability p=1/(2m).

Define the normalized contrast

    g = (a - sqrt(p) v)/sqrt(1-p).

The new preparation maps the vacuum to v and a second initial basis
vector to g.

The measurement distinguishes

    Even: projection onto v.
    Erasure: projection onto g.
    Odd: projection onto the remaining orthogonal complement.

One negative-controlled RY replaces one Givens operation each way.

Under the specified encoded-pair gate library, no additional two-pair
operations or ancillary pairs are required relative to QN059.

This does not imply identical physical implementation costs.

For overlap a0 with the clean state and distinguished-branch sign s,
the outcome probabilities are

    even = a0^2
    erasure = p/(1-p) (s-a0)^2
    odd = 1-even-erasure.

An isolated flag phase flip produces

    even = (1-2p)^2
    erasure = 4p(1-p)
    odd = 0.

An isolated residual Z on one resource pair produces

    even = 0
    erasure = p/(1-p)
    odd = 1-p/(1-p).

The single-Z syndrome Gram matrix has positive eigenvalues 2/m and
m-1. Its vectors span the orthogonal complement of v.

Requiring clean acceptance and no incorrect accepted labels on the
specified isolated single-fault hypotheses forces the contrast
direction to be treated as an erasure.

At m=8, the flag-only erasure probability is 15/64 and the isolated
residual Z erasure probability is 1/15.

The nine-pair exact checks cover 512 residual phase masks both with
and without the effective flag phase flip.

Numerical circuit replay includes the specified single and double
phase-mask cases and 17 branch-preserving flag insertion boundaries
in preparation and inverse readout respectively.

The zero wrong accepted decision claim applies to the specified
isolated fault hypotheses. Simultaneous flag and residual phase faults
remain a negative control.

Errors within the flag-erasure compilation and general circuit faults
are not covered by the isolated-fault guarantee.

Conditional fidelity is calculated together with acceptance probability
and acceptance times fidelity.

A declared erasure after resource-data interaction is not a free retry.

## 7. Outstanding work

- Physical gate compilation and implementation costs.
- Circuit-level fault propagation.
- Leakage and general noise.
- Resource preparation under realistic noise.
- Economical computation-level erasure handling.
- Comparative benchmarking.
- Literature-grounded novelty assessment.
- Independent physical validation.

No universal immunity, full circuit fault tolerance, total physical
resource advantage, or physical validation is claimed.
