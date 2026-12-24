# Mathematical audit — QN076-QN080

## Domain and assumptions

The primitive noise law is modeled independent Pauli fault locations in
commuting protected T-injection sequences, with known conditional labels,
independent fresh ideal resources, ideal final decoding and appropriate
classical frame interpretation. Gate, preparation/idle and readout rates are
model parameters, not measured hardware quantities. The noise is not arbitrary
correlated or adversarial noise. Noncommuting arbitrary circuits, preparation
faults beyond the specified model and final decoder faults require further
analysis.

## QN076: computational-readout geometry

Three binary lanes in a group produce a raw record r. The majority bit and
relative record are defined by M(r)=1 for Hamming weight at least two and
s(r)=r XOR (111*M(r)). The relative record takes values 000, 001, 010, 100.
The complement r XOR 111 preserves s and reverses M. Thus the relative
syndrome can be used for virtual correction but a common complement is
not distinguished by this observation alone.

For a known frame f, the branch relation is K_r X^f = X^f K_(r XOR f)
up to global phase. Decode the phase branch using the old frame before
updating the frame. Use the exact primitive lane law and group transfer
operators, tracking X mask, Z parity and phase discrepancy. The fidelity
certificate uses a nonnegative survival transfer and the signed Z moment.
The integer-limb directed-bound implementation is checked against exact
short references.

The explicitly modeled extra quantum measurements and physical feedback gates
are zero; the underlying injections and classical processing are not free.

## QN077 and QN078: temporal and streaming inference

Relative records carry statistical information across time, despite their
complement invariance. QN077 checks two-record policies and explicit
phase-history references. Both temporal parity labels must be retained for
the phase-sensitive calculation.

QN078 uses finite-state controllers with different confirmation lengths and
predictive policies. Simultaneous permutations of the three lanes commute
with the symmetric local transfer law. Aggregating by permutation orbit
reduces 64 microscopic (X mask, controller memory) states to 20 local orbit
states for the specified memory geometry; three groups reduce 262144 joint
states to 8000. Lumpability is checked for each mismatch label and expected
update count. This is a symmetry reduction of the particular transfer
model, not a universally applicable dimension bound.

## QN079: robust policy selection

For an independent binary fault location with p in [l,h], take a reference
q=h/(1+h-l). Both likelihood ratios p/q and (1-p)/(1-q), where defined, are
at most 1+h-l. Boundary cases follow from the corresponding support.
The reference q is within the specified interval. Conditional fault labels
must have the same law at reference and actual rates.

For independent locations indexed by i, a path likelihood is bounded by
C=product_i(1+h_i-l_i) times the reference likelihood. Thus for any
nonnegative loss L, E_actual[L] <= C E_ref[L]. With a lower reference
fidelity F_ref, this yields F_actual >= 1-C(1-F_ref), clipped to zero.
A product coupling bound independently controls changes in bounded
expectations using the maximum Bernoulli difference in each interval.
The implementation selects the stronger valid fidelity lower bound.

For a given horizon, the candidate library contains NONE, RUN1, BLOCK2,
RUN2, RUN3 and RUN4. The robust target tests use lower bounds for feasibility
and legal reference witnesses for infeasibility. A cost-minimum certificate
is restricted to this finite library, comparing temporal memory first and
worst-case expected frame updates second. If lower-cost candidates cannot be
excluded, the certificate is explicitly weaker or inconclusive. Supplied
calibration boxes are not estimated from the readout data.

## QN080: independent audit

QN080 checks original source hashes, reconstructs primitive Pauli paths,
checks exact short references, saved interval consistency, cross-checkpoint
overlap, robust candidate bounds, decision logic and selected 32-injection
long-horizon transfers using an independent integer-bound method. It does
not import earlier verifiers. It does not independently replay every long
trajectory, unsaved predictive-policy history or the optional QN075
comparison. Refer to its verification.json for the exact counts and
certificate endpoints. The corrupt-interval negative control must fail.

## Limits and next mathematical question

A recovery rule based on computed records is not a complete noise
spectrometer. A next step is to determine which combinations of physical
fault rates are identifiable from relative records, exhibit identical-record
models with different hidden errors where possible, and identify minimal
additional calibration controls. Physical benchmarking, correlated noise,
resource and implementation cost, and independently verified experimental
performance remain separate open questions.
