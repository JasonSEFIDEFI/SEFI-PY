# Mathematical Audit: QN051–QN055

## QN051 — Error-transparent logical gates

The hybrid phase-error encoding uses three protected pairs.

In the outer pair representation, the majority Hamiltonian

    H_X = (X1 + X2 + X3 - X1 X2 X3)/2

implements the intended logical action in every specified
correctable single-phase-error sector.

The direct generator constructions include logical X,
Z, T-projector, ZZ and CZ-projector operations.

The degree-three diagonal Walsh coefficient obstructs
an error-transparent logical X generator restricted to
two-pair locality.

Direct logical Z and T-projector generators require
three-pair locality in the specified representation.

The direct ZZ and CZ-projector generators require
six-pair locality.

These bounds concern direct generators and the stated
encoding. They do not prohibit ancillary constructions,
feedback, or moving-code transformations.

The ordinary logical X negative control has exact
post-recovery fidelity 49/625 in the verified example.

The error-transparent construction restores fidelity 1.

## QN052 — Syndrome-adaptive control

A known and current syndrome permits the intended logical
X action using a signed one-pair control.

The syndrome observables have two-pair support.

Feedback delay introduces a residual logical rotation.

For a single phase error occurring inside a polling
interval, the midpoint compensation strategy minimizes
the worst endpoint rotation error among the considered
integer correction choices.

The minimum-poll theorem applies to the fixed time
resolution, specified controller, ideal measurement
assumptions, and single-residual-error model.

At the specified 64-slot rotation and fidelity target
of 999/1000:

    Ordinary feedback: 32 polls.
    Midpoint compensation: 16 polls.

Additional compensation rotation, measurement duration,
measurement faults, and feedback hardware costs must
be included in subsequent implementation studies.

## QN053 — Moving protected geometry

Let the evolving encoding be V(t) = U(t)V(0).

If U(t) commutes with the relevant phase-error products,
the Knill-Laflamme matrices remain invariant:

    V(t)^dagger E_a^dagger E_b V(t)
    =
    V(0)^dagger E_a^dagger E_b V(0).

The moving outer code may leave the original fixed
subspace while preserving phase-error correctability.

The constructions implement:

    Logical Z:  maximum one-pair diagonal support.
    Logical S:  maximum two-pair diagonal support.
    Logical T:  maximum three-pair diagonal support.
    Logical CZ: maximum two-pair diagonal support.

Logical CZ uses nine commuting diagonal phase controls.

The T target has a nonzero third mixed phase difference
modulo 2*pi. Consequently, a commuting phase function
restricted to degree two cannot implement it on this
encoding while returning to the original code.

This obstruction applies to arbitrary real coefficients
within the specified diagonal-control class.

Removing the necessary degree-three contribution in the
tested T construction produces logical-one fidelity 1/4
and leakage probability 3/4.

Intermediate moving-code correctability is distinct from
fixed-code membership.

## QN054 — Transversal phase geometry

For integer m >= 2, define

    R_m = diag(1, exp(2*pi*i/m)).

The constructed family uses n = m+1 protected pairs.

The two logical eigenstates have support on Hamming
weights:

    Logical zero: 0 and m.
    Logical one:  1 and m+1.

Their squared amplitudes are:

    Logical zero:
      Vacuum weight (m-1)/(2m).
      Each weight-m component has probability 1/(2m).

    Logical one:
      Full-occupation weight (m-1)/(2m).
      Each weight-one component has probability 1/(2m).

The resulting transversal operation implements R_m
on the logical information.

The error Gram matrix for identity and all single-pair
Z errors has eigenvalues:

    1, with multiplicity 1.
    2/m, with multiplicity m.
    m-1, with multiplicity 1.

The two logical codewords have equal Gram matrices and
disjoint support.

The minimum-size argument applies to uniform or
signed-uniform transversal R_m control implementing
logical R_m up to global phase, without additional
systems, and correcting all single-pair phase errors.

For n <= m, at least one relevant Hamming-weight residue
class is empty or a singleton.

Equal first and second moments would force both logical
weight distributions to have zero variance at the same
weight, contradicting their distinct phase eigenvalues.

Thus, within this restricted family:

    n_min = m+1.

The m=8 case provides a nine-pair T encoding with
18 physical qubits and one-pair diagonal T controls.

The enlarged code has worse memory-error performance
than the three-pair code in the tested independent-error
examples under the specified ideal recovery.

The code does not correct arbitrary single-pair Pauli
errors. State preparation and recovery gate costs have
not yet been synthesized.

## QN055 — Flagged geometry conversion

The three-pair and nine-pair codes have error-image
ranks 4 and 10, respectively.

A protected flag pair separates the two geometries.

Exact weighted Gram-Schmidt constructs orthogonal
error frames with logical-independent coefficients.

The smaller error frame is padded to width 10.

Combining both geometries and both logical basis states
gives a transport subspace of dimension 40.

A unitary rotation between corresponding frame vectors
implements geometry transport independently of logical
information.

A single residual phase error during transport leaves
the same joint-frame amplitudes for both logical states.

Consequently, an ideal joint recovery can recover
arbitrary logical states, including states entangled with
an external reference.

The flag-error negative control gives:

    Probability of retaining the source geometry: 576/625.
    Probability of reaching the target geometry:   49/625.

The information remains recoverable in the joint frame,
but recovery restricted to the target geometry is
insufficient.

A direct diagonal-only transformation cannot change
computational-basis probabilities.

The changing physical phase-error Gram matrix also
obstructs a fixed intertwining of the same physical
error images at both endpoints.

The joint recovery construction is certified on the
40-dimensional transport frame, with a CPTP extension.

The transport generator and joint recovery are not yet
decomposed into low-locality hardware operations.

## Related research requiring comparison

Error-transparent evolution:
https://arxiv.org/abs/1210.8007

Permutation-invariant quantum codes with transversal
phase gates:
https://arxiv.org/abs/2310.17652

Recoverable quantum computation:
https://doi.org/10.1116/5.0353214

These are starting points for a formal literature audit,
not assertions of novelty or priority.

## Publication limitations

- No universal noise immunity is asserted.
- No laboratory hardware validation is asserted.
- No fault-tolerance threshold is established.
- No unrestricted minimum-size quantum code is claimed.
- Ideal control and recovery assumptions remain explicit.
- No total quantum computational resource advantage
  has yet been established.
