# Mathematical audit — QN071–QN075

## 1. Scope and conventions

The retained nine-pair code consists of three triples of pair-encoded
degrees of freedom. Within each triple, two ZZ checks resolve the inner
X-error syndrome. Two six-pair X checks resolve the outer Z-parity syndrome.
All Pauli masks denote errors in the effective pair representation. The
pair-level gate/noise model is not a compiled physical hardware circuit.

At each specified stochastic gate or idle location, the model independently
selects identity with probability 1 minus the location error rate and
otherwise a uniform nonidentity Pauli on the location's support. Readout
locations use a classical bit flip. Noiseless preparation/measurement
reference outcomes are represented in the tracked Clifford/Pauli geometry.

For the injection comparisons, a fresh ideal resource is assumed; injection
is parallel across the nine lanes. The virtual logical phase frame is
restricted to sequences of commuting positive-T injections, and decoding at
the endpoint is ideal. Reported fidelity is logical entanglement fidelity
relative to the intended computation, not arbitrary state fidelity.

## 2. QN071 — explicit ordered-cat syndrome extraction

The full syndrome consists of six two-CNOT ZZ meters and two verified
six-pair cat X meters. For the specified ordered star preparation, the
verifier searches the 15 possible single relative-parity checks and proves
one is sufficient in that static single-fault family; the no-check
comparator has a harmful-fault witness. This is a family-specific
minimality claim, not a minimum over possible syndrome circuits.

The controller requires two consecutive complete rounds to agree (at most
four rounds), retries a rejected cat once before data coupling, and applies
actual syndrome-conditioned Pauli feedback. Its single-fault enumeration
includes preparation, H, CNOT, feedback, readout, and explicit active-pair
idle locations. The verified clean-path CNOT counts are 76 (one relative
check) and 108 (five checks), a relative reduction of 8/27.

**Separate contracts:** one arbitrary modeled nonidentity fault on clean
input, or a correctable modeled input with fault-free recovery. These do not
imply a guarantee for their simultaneous occurrence. Some accepted
histories retain nonstabilizer but correctable residuals. This is why
ideal endpoint correctability is distinguished from a perfectly clean output.

## 3. QN072 — syndrome-sector confirmation

Each of the eight syndrome bits belongs to one of four two-bit sectors:
three inner X-correction sectors and one outer Z-correction sector. After a
full first round, requery only initially nonzero sectors; a zero result or
agreement terminates the local confirmation rule, with a finite query cap.

The clean-path pair CNOT count is 38 versus 76 for the QN071 full-repeat
policy. The separate one-fault contracts are explicitly retained. The
fault-free mean pair CNOT counts for weight-one X, Z, and Y inputs are 42,
64 and 68, respectively. The ONE_SHOT and simultaneous incoming-plus-new-
fault controls are rejected; the latter exhibits a logical error despite
acceptance. The sector policy leaves more accepted correctable residual
branches than the global zero-fast-path comparator. It is not generally
equivalent to a reset to clean geometry.

QN071 and QN072 compute zero-/one-event probability lower bounds from
classified complete adaptive paths. Costs restricted to certified histories
must not be confused with unrestricted expected costs.

## 4. QN073 — composable residual transfer

The verifier factors recovery into elementary extraction blocks with exact
zero-/one-fault Pauli transfers including record flips, adaptive lengths
and counted pair CNOTs. The quotient by the X and Z stabilizers has
128 x 8 = 1024 Pauli classes. Combining this class with a phase discrepancy
in Z/4Z gives 4096 boundary states. The controller is cross-checked for all
256 syndrome representatives and against the fine-grained clean-input
location replays (6799 FULL, 3413 SECTOR).

Composition retains residual errors, including an incoming residual and
a new fault in the next gadget. Logical-error outcomes are not reset or
relabelled as successes. Aborts are failures. The transfer enumerates at
most one new fault per individual gadget; histories with at least two are
unresolved rather than silently assigned a favorable result.

All propagated probabilities are integer lower bounds at scale 10^18.
For retained mass m and retained fidelity contribution f, the conservative
fidelity interval is [f, min(1, f + 1 - m)]. Dropped or rounded mass is never
renormalized. Expected counted pair CNOTs are bounded via retained spent
cost and retained unused budget, with a per-gadget cap for all histories.

This establishes composability with explicit omissions and no clean-reset
assumption. It does not establish exact all-order recovery for QN072.

## 5. QN074 — all-order injection closure

The independent-location injection circuit has 45 locations: 18 input
pair locations, nine pair CNOTs, nine destructive readouts and nine data
idle locations. Clifford propagation of each pair-level Pauli is linear
over binary masks, so the effects of arbitrary simultaneous faults combine
by XOR. Each of nine independent lanes can be contracted exactly, then
combined into three independent triples.

Each triple state consists of a three-bit X mask and a single Z-parity bit
(16 states). For the decoded measurement record, complementing a full
triple complements its majority. The XOR of the three local majority
discrepancies gives the global record discrepancy. When it is nonzero,
the virtual phase discrepancy takes a fair increment +1 or -1 modulo 4
under the injection model. Its first complex Fourier moment therefore
vanishes at the first nonzero record discrepancy.

Let A be the event that the logical X parity after ideal decoding is zero,
B the final logical Z parity, and H the event that all decoded record
discrepancies along the trajectory are zero. The resulting entanglement
fidelity is

```
F_e = ( P(A) + E[(-1)^B 1_A 1_H] ) / 2.
```

Thus a nonnegative unconditional Pauli transfer and a nonnegative
no-discrepancy surviving subdistribution suffice. This is not postselection:
all trajectories contribute to the unconditional term. The moment
reduction is specific to this commuting virtual-frame model.

The local matrices are exact rational matrices. The long-horizon
contractions use fixed-point scale 2^52 and directed integer floors,
including explicit bounds on row deficits and contraction rounding.
The independent four-phase exact big-integer recurrence checks one
and two injections. Fully randomized Pauli control gives fidelity 1/4.
The saved QN073 intervals at 12 injections contain the new all-order intervals.

The reported 85- and 28-injection certified prefixes are target-specific
initial consecutive prefixes, not a proof of monotonicity at all horizons.
QN074 has no intermediate physical recovery circuit.

## 6. QN075 — targeted recovery and cadence

QN075 changes the recovery architecture deliberately. Three independent
local triple-ZZ engines operate in parallel, each with one pair-encoded
meter. Each ZZ query uses two CNOTs, meter preparation, destructive Z
readout, and ten data idle locations (14 noisy locations total). A complete
local round has two such queries. The circuit corrects the inner X
syndrome only; the outer Z parity is propagated uncorrected.

The local ZZ channel is constructed in two ways: literal dynamic Pauli
transfer and XOR convolution of all location effects propagated through
their ideal suffixes. The matrices agree exactly on every incoming
local state and record/output pair. Branch-conditioned exact rational
matrices compose the recorded syndromes, time-aligned padded idle slots,
and noisy conditional X feedback. The 16-state local recovery matrices
have nonnegative entries and exact row sums of one.

The tested finite cadence library uses ONE, AGREE2, and ZERO_FAST3, plus
NO recovery. The MAJ3 policy is also a zero-noise geometry control.
ZERO_FAST3 begins with a local full round, queries nonzero records again,
and terminates on zero or agreement with a two-extra-query cap, retaining
unresolved residuals rather than silently discarding them. Groups that
finish early idle for the remaining clock slots. The feedback slot always
exists, with data idling if no correction is selected. In this specified
parallel architecture, conditional padding keeps independent group
transitions valid. It assumes the available pair-level controls can be
scheduled as modeled.

For each recovery, the unconditional local transfer gives an interval for
expected counted CNOTs and feedback X operations. The no-discrepancy moment
propagates under the same local recovery without introducing a new injection
record discrepancy. Directed rounding controls the total fidelity and
counted cost errors. An exact four-phase two-injection computation with
one intervening recovery checks the compressed recurrence.

The 89 benchmark rows span five cases. A candidate is certified feasible
only if its fidelity lower bound reaches the target. A certified finite
library cost minimum requires its cost upper bound to lie strictly below
the cost lower bound of every other candidate not certified infeasible.
No optimum over omitted schedules or alternative circuits is asserted.

| Case | No-recovery fidelity (approx.) | Selected / best modeled result |
|---|---:|---|
| weak, 96 injections | 0.99874830 | ZERO_FAST3 every 32, lower > 0.99902805095, expected counted pair CNOT upper approx. 888.142305, target 0.999 met |
| moderate, 29 injections | 0.98935867 | ZERO_FAST3 after 15, lower > 0.99051459017, expected counted pair CNOT upper approx. 273.366924, target 0.99 met |
| moderate, 32 injections | 0.98723145 | best lower approx. 0.98873031; target unmet |
| moderate, 64 injections | 0.95582090 | best lower approx. 0.96464030; target unmet |
| strong, 12 injections | 0.82388984 | no recovery best in tested library; target unmet |

The exact rational bounds, noise parameters, and selection details in
verification.json are authoritative; displayed numerical values above are
rounded summaries only.

## 7. Limits and next stop-gates

- QN075 is a new targeted architecture; all-order full cat recovery and
  its cost comparison remain open.
- Ideal fresh resource preparation and endpoint decoding are not included
  in the error/cost model. Pair-level controls and noise are not compiled
  into a device-specific physical gate set.
- Counted pair CNOTs are only one cost metric. Readouts, pair
  initialization, feedback, parallel recovery clock ticks, factories,
  connectivity and physical qubit-time must be accounted for before any
  hardware-economic claim.
- Independent-location stochastic Pauli/readout noise and commuting
  positive-T injections with a virtual phase frame are modeling premises.
  Leakage, correlated/coherent faults, noncommuting schedules, and an
  arbitrary fault-tolerant architecture are not certified by these tests.
- No hardware validation, threshold theorem, universal advantage, or
  publication acceptance is claimed. Exact numerical replay confirms these
  constructed models; it does not by itself establish novelty relative to
  the literature.
- Next mathematical direction: infer residual syndrome information from
  the injection readout itself, test retroactive/causal phase-frame
  estimation, and compare certified accuracy and full operation counts.

## 8. Source provenance

The published verifier files are byte-identical to the delivered QN071–075
sources. QN072 identifies the original QN071 source by SHA-256, QN073
identifies QN072, and QN075 identifies QN074. The README, this audit,
requirements, environment, reference JSONs, and runner are covered by
SHA256SUMS. The isolated replay regenerates QN073–QN075 in sequence and
checks the complete reference data rather than trusting status strings.
