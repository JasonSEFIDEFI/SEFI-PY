# Mathematical Audit — QN026–QN030

## QN026: Entangling circuit recovery

For an ideal unitary circuit with Pauli transfer matrix T and
a noisy corrected implementation M, the entanglement
fidelity is Tr(T^T M)/16 in the two-qubit setting.

Rational rotation parameters permit exact evaluation of
the proposed correction schedules.

The correlated phase-error law is a mixture of I, ZI, IZ
and ZZ, with identity probability greater than one half.
The identity correction is locally optimal for the nominal
Pauli channel, as follows from Pauli orthogonality and
the normalization of CPTP recovery Kraus operators.

The circuit-wide schedule is only a feasible witness,
not a certified globally optimal circuit schedule.

Under the stated per-layer probability total-variation
radius delta and local phase chord radius eta, a sufficient
gain certificate is:

    robust gain >= nominal gain - N*(4*delta + 2*eta)

This uses an oracle local baseline correcting the actual
coherent phase and a fixed nominal candidate schedule.

Independent Liouville calculations and a short Kraus-path
calculation check the fidelity evaluations.

## QN027: Nonunital noise

For rational a,b satisfying a^2+b^2=1, amplitude damping
has a Pauli transfer representation consisting of the
diagonal entries 1,a,a,a^2 and a translation b^2 in the
Z direction.

Pauli twirling preserves the diagonal and removes the
translation.

One-layer optimality is certified over product CPTP recovery
operations. The proof bounds the local diagonal Bloch
coefficients and maximizes the resulting bilinear expression
at four corners.

The actual-model schedule and twirled-model schedule are
both evaluated on the actual nonunital model.

For the primary comparison:

    robust gain >= nominal gain
                   - N*(2*delta + 4*epsilon + 2*eta)

For comparison between the two fixed candidate schedules:

    robust gain >= nominal gain
                   - N*(2*delta + 4*epsilon + 4*eta)

Here epsilon is the relaxation-isometry chord radius.

The results compare specific feasible schedules. They do
not establish superiority over every possible twirled-model
optimization method.

## QN028: Structured spatial correlations

Conditional on a binary latent noise sequence, the terminal
channel is a product of single-qubit channels.

Its recovered entanglement fidelity under product recovery
is the expectation of the product of conditional local
fidelities.

For a stationary symmetric binary Markov law, this is
evaluated exactly with a two-dimensional transfer message.

Let f0 be the marginal single-qubit CPTP optimum and fmax
the conditional CPTP optimum. The conditional fidelity
pair satisfies both the individual fmax bound and the
sum bound 2*f0.

Holder's inequality and convexity yield the product-CPTP
upper bound:

    F_product <= (fmax^n + (2*f0 - fmax)^n)/2

The construction assumes the positive parameters and
feasibility conditions checked in the verification code.

This upper bound covers site-dependent product CPTP
recoveries. It does not cover unrestricted joint recovery.

The transfer algorithm requires a linear number of updates;
exact integer bit lengths grow with system size.

Persistence uncertainty is addressed by retaining the
nonnegative contribution from trajectories with no latent
state switches. Conditional damping and phase parameters
are fixed for this robustness certificate.

## QN029: Algorithm-aware recovery

Small oracle families are enumerated explicitly. A single
correction schedule is used across each family.

The objective is the average probability of the appropriate
algorithm output. Deutsch–Jozsa is evaluated under both
uniform-function and class-balanced weighting.

Rational density-matrix evolution provides exact task
scores. Full process fidelities are separate numerical
diagnostics.

For n qubits and L noisy layers, the two fixed schedules
obey the sufficient perturbation certificate:

    robust gain >= nominal gain - 4*n*L*delta

The assumed single-qubit perturbation radii apply to the
relaxation isometry and stochastic phase-error probability.

The optimizer is not globally certified. Correction
operations are idealized; equal available correction slots
do not imply equal physical gate counts or hardware cost.

All oracle instances are included in the optimization
ensemble. These are not out-of-sample learning benchmarks.

Negative controls, inconclusive robustness cases, and
individual-instance regressions are retained.

## QN030: Fixed-certificate audit

The audit directly decodes exact rational correction
schedules and checks unit-circle identities, recomputed
fidelities, and published rational certificate bounds.

QN028 is additionally verified through exact integer
matrix exponentiation.

The other checkpoints reuse their original exact evaluation
functions and relevant numerical cross-checks. QN030 is
therefore a certificate-consistency and reproduction audit,
not an independent mathematical proof of every implementation.

Total cases: 35.

## Scientific status

The results establish constructive mathematical witnesses
and model-specific computational certificates.

Physical deployment, larger interacting noisy circuits,
comparisons against established competing optimization
methods, and a literature-based novelty assessment remain
necessary.
