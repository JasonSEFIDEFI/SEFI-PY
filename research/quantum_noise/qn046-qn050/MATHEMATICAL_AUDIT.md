# Mathematical Audit: QN046–QN050

## QN046: Protected algorithm benchmarks

The protected pair encoding uses the subspace

    C = span{|01>, |10>}.

The common two-member phase flip Z tensor Z acts as
minus the identity on this subspace.

Consequently, the modeled common phase-error channel
acts identically on encoded density operators.

The verified algorithm examples include Grover search,
Bernstein-Vazirani, Deutsch-Jozsa and GHZ preparation.

Perfect protection applies to the specified common-phase
noise model, not arbitrary physical noise.

## QN047: Resource break-even

Encoding is not automatically preferable.

The decision depends on the modeled physical noise,
correlation, additional encoded-control noise,
algorithm success, and resource accounting.

Grid observations are not continuous parameter thresholds.

## QN048: Robust geometry selection

Exact score polynomials and interval enclosures support
certified raw-versus-encoded decisions over specified
parameter regions.

An ambiguous result indicates that opposite decisions
can occur inside the permitted parameter region.

An exhausted computational budget is inconclusive.

The resource model is not a measured hardware cost model.

## QN049: Non-Clifford computation

Exact arithmetic is performed in the field Q(sqrt(2), i).

Protected T, inverse T, CCZ and Toffoli operations are
verified against independent reference actions.

The three-qubit Grover benchmark gives exact ideal success
probabilities of 25/32 and 121/128 for one and two iterations.

Exact density evolution crosschecks the score polynomials.

The extension to non-Clifford operations produces branching
in the classical polynomial representation.

The two-iteration Grover example reaches 56,613 intermediate
terms. No generic efficient classical simulation is claimed.

These checks do not establish physical fault-tolerant
implementations or magic-state resource savings.

## QN050: Hybrid residual-error recovery

For the specified pair model, physical phase-error marginal
probability p and joint probability p*alpha produce the
differential parity probability

    q = 2*p*(1-alpha).

Additional independent phase-error probabilities compose
according to

    a XOR b = a + b - 2*a*b.

Three protected pairs support an outer phase repetition code.

Under independent residual phase errors and ideal syndrome
recovery, its logical phase-error probability is

    q_L = 3*q^2 - 2*q^3.

The same marginal error probability does not uniquely
determine the logical recovery performance.

For marginal q = 1/50:

    Independent residual logical error = 37/31250
    Perfectly correlated triple error = 1/50

The correlated triple flip shares the trivial syndrome
with the zero-error event and acts as a logical error.

The idealized memory model includes a phenomenological
logical phase-error probability associated with each
recovery operation.

Exact dynamic programming maximizes accumulated logical
attenuation over integer recovery schedules for each
allowed recovery-round count.

The modeled resource objective is

    C = physical_qubits * memory_slots
        + recovery_weight * recovery_rounds.

The selected architecture minimizes this cost among the
evaluated raw, pair and hybrid memory alternatives that
satisfy the fidelity target.

If none satisfy the target, the result explicitly requires
fallback rather than asserting successful protection.

The optimization is restricted to the specified memory
model and recovery alternatives.

## Limitations

- No universal quantum-noise immunity is asserted.
- No laboratory hardware measurements are reported.
- No unrestricted quantum recovery optimum is asserted.
- Modeled costs are not measured hardware timings.
- QN050 assumes ideal syndrome extraction with a
  phenomenological recovery-induced logical phase error.
- QN050 does not demonstrate a fault-tolerant universal
  gate set for the concatenated hybrid encoding.
- Computational reproduction does not independently
  establish the novelty of the underlying mathematics.
