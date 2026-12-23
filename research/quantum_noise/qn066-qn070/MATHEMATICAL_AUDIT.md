# Mathematical audit: QN066–QN070

## Dependency map and scope

QN061–QN065 established offline heralding, ordered phase-resource
conversion, isolated syndrome fault suppression and a restricted-family
static checksum construction. That earlier publication remains intact.
QN066 and QN067 reuse the isolated QN064 syndrome preparation and
verification result; they do not rederive its full fault audit inside
each verifier. Replay of both milestones checks the dependency chain.

A PASS is a reproducible verifier result for a specified construction.
It does not establish experimental validity, universal fault tolerance,
or mathematical novelty relative to all prior literature.

## QN066 — Retained phase-safe output geometry

Retain a six-pair output with three copy tags, rather than physically
uncomputing the complete geometry. The core and checksum operations
are checked on exact basis/support data. The field representation is
Q(sqrt(2),sqrt(7)) for separated real and imaginary amplitudes during
phase replay. The first-order accepted-wrong coefficient is zero under
the modeled isolated faults and ideal projector/recovery contract.

Limit: the output parity checks and phase recovery are ideal for the
main certificate. The late X fault after the last extraction CNOT
is an explicit false-acceptance witness for a naive noisy extraction.
Two copies cannot distinguish all same-syndrome alternatives with
different logical action. No noisy parity-extraction FT theorem
follows from QN066.

## QN067 — Noisy parity extraction and retained correctability

Add late copy pairs to produce nine retained pairs, grouped in triples.
The explicit three-meter extraction circuit records the old-copy
parity checks. A single late fault may leave nonzero residual parity,
but the audited accepted output remains correctable by the ideal
concatenated repetition decoder. The full six-check comparator uses
12 pair CNOTs rather than six for the three-check stage.

The accepted-wrong coefficient is zero for the specified single-fault
location model. Two distinct late X errors in one triple are a
counterexample at second order. Necessity of each original-copy check
is restricted to the tested subset-check construction; it is not a
global lower bound on all syndrome instruments.

Offline yield bounds count higher-order events pessimistically and
assume the stated independent location probabilities and bounded
attempts. The isolated QN064 syndrome-fault segment is imported as
a prior certificate. A noisy final decoder is not audited.

## QN068 — Direct encoded T injection

Each logical block consists of nine pairs, three triples. Let rep(a)
repeat a three-bit word a across the three copies; logical bit b is
the parity of a. The transversal CNOT maps

    rep(a), rep(b) -> rep(a), rep(a xor b).

On the ideal encoded basis, measuring a resource group word c gives
a logical branch proportional to diag(zeta^m,zeta^(1 xor m)),
where zeta=exp(i*pi/4), m=parity(c), and every c has probability 1/8.
Multiplying by the recorded S^m frame recovers the desired T up to
a branch-global phase.

The exact audit checks 16,384 correctable Pauli-mask cases for each
incoming block separately, and all single-location branches for
the specified parallel and sequential online schedules. It verifies
the selected two-location infidelity coefficients under the stated
equiprobable event distributions. Higher-order terms are bounded
pessimistically.

Limit: the family contract is one incoming block with a correctable
error and otherwise ideal injection, OR one online fault with clean
input. Individually correctable incoming errors on both blocks can
combine to select a wrong frame (exact entanglement fidelity 1/2
in the negative control). Without tracking S, the clean average
entanglement fidelity is 3/4. The decoder is ideal for analysis,
not a verified noisy physical correction. Parallel costs assume
the indicated connectivity. No global gate-count optimality is claimed.

## QN069 — Exact causal Clifford-frame compilation

Let physical logical state equal F times intended state, where F
is a projective single-qubit Clifford. A desired Clifford C with
physical action A updates the frame to A F C^dagger. Before an
injection, require R=A F to map Z to +Z (desired T) or -Z
(desired inverse T). For ideal outcome m, the new frame is S^(-m) R.
There are four aligning choices per signed axis in the 24-frame
library. The underlying ideal T branch has uniform parity outcomes.

A backward Bellman recursion selects A using only prior outcomes
and the known circuit, minimizing expected counts of H, S, Sdagger,
X, Y and Z, each weighted as one abstract logical primitive.
Terminal choices either restore the full quantum state or read Z
with a frame-dependent basis and possible classical bit relabel.
The code checks all projective Clifford compositions, aligned T
transitions and terminal basis cases in exact cyclotomic arithmetic;
small schedules receive complete exact branch replays, longer ones
receive finite-state policy crosschecks.

The comparison uses immediate correction and greedy frame alignment
with a fixed injection schedule. A repeated T-only stress sequence
is not a claim about optimal circuit simplification (consecutive
phase gates may combine or cancel). No T-resource count reduction,
physical control cost equivalence, general multiqubit frame, or
noisy repeated-frame execution is established.

## QN070 — Residual-error transport and periodic recovery cadence

Restrict to commuting T injections with a diagonal frame. The data
Pauli mask X^x Z^z is propagated through the transversal CNOT; the
resource X mask and readout flips combine with propagated data X
in the recorded majority parity, while resource Z propagates
back to data. Actual and ideal record parity may differ. Conditional
ideal parity is uniform, so a parity disagreement contributes
equally likely +1 and -1 increments to the frame discrepancy Delta.

The compressed model tracks two 64-entry vectors indexed by the
three data-X triple weights: probability and the first Fourier
moment of Delta. It separately tracks eight outer phase parity
states. Let A be the probability of no logical X, B the real record
moment on that sector, and L the logical phase sign expectation.
With the declared independent X/Z event process, the final ideal-
decoded entanglement fidelity is exactly (A + B*L)/2.

The implementation checks raw codeword parity identities, compares
against independent full-mask / four-record-state small replays,
and verifies deterministic single-fault histories. Syndrome
corrections remove detectable errors but do not erase undetected
logical Pauli errors. Negative controls exhibit accumulation of
two individually correctable faults, record errors, and triple-phase
logical errors. Correlated phase and readout floors reject a target
rather than imply immunity.

The scheduler enumerates every fixed periodic interval for each
specified horizon and chooses the minimum intermediate reset
count attaining the exact target, if any. The same ideal analysis
decoder is used at the final boundary. A modeled recovery-induced
logical Z event permits a nonmonotone reliability/cost tradeoff.
Candidate score intervals are outward-rounded rational bounds;
selected and best candidates retain full exact witnesses.

Limits: these are effective stochastic pair-level pre-injection
events, not the factory and online gate-level fault distributions
from QN067–QN068. The independent X/Z model, ideal intermediate
syndrome correction and optional specified logical reset error
do not implement a noisy syndrome circuit. The count optimum is
only over periodic schedules and only for intermediate resets.
It neither optimizes arbitrary schedules nor general quantum
computation. Noncommuting frame propagation under noise remains
open. The 136-entry state representation reduces state count,
not a demonstrated hardware or bit-complexity speedup.

## Publication boundary

The milestone establishes a series of exact bounded constructions
and explicit counterexamples. Its proper claim is a reproducible,
geometry-aware path from retained-resource verification to
conditional logical processing and effective residual-error
scheduling. It does not multiply individual single-fault guarantees
to infer end-to-end fault tolerance.

Outstanding work:
- A compiled noisy data recovery and measurement/feedback model.
- Composition of accepted factory residual channels with realistic
  online event correlations, including simultaneous errors.
- Multiqubit and noncommuting logical-frame evolution under noise.
- Comparable physical qubit-time, routing, preparation and gate
  resource accounting and established-algorithm baselines.
- Independent mathematical review and targeted literature novelty
  audit before journal submission; hardware validation separately.
