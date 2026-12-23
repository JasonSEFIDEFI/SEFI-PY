# Mathematical Audit — QN036–QN045

## Evidence classification

The milestone contains computational verification scripts,
exact arithmetic certificates, structural constructions and
numerical crosschecks. Successful reproduction does not
establish physical validation or priority over existing research.

Replay of the original verifier is computational reproduction,
not an independent mathematical proof by a separate implementation.

## QN036–QN038: Control selection

The reported experiments investigate positive and negative
interactions among recovery controls, budget-constrained
selection and certified subcube pruning.

QN038 reports 30 explicit leaf scores versus 768 exhaustive
candidate masks across its tested cases. Interval-node
evaluation costs and the cost of constructing bounds are
additional resources.

The reduction in explicit objective evaluations is not by
itself an end-to-end runtime advantage.

## QN039: Passive sovereignty

For an isometric encoding V and Hermitian disturbance N,
exact scalar action on the code is expressed as

    N V = lambda V.

This condition includes both internal scalar action and
absence of leakage outside the encoded subspace.

The compressed condition V† N V = lambda I alone is
insufficient.

For a CPTP channel with Kraus operators K_a, passive
preservation of the entire encoded operator space is
equivalent to each K_a acting as a scalar on the code.

Negative controls include differential phase, leakage,
nonunitary amplitude damping and invalid channels.

## QN040: Protected-space discovery

Common scalar eigenspaces are discovered for supplied
Hermitian disturbance generators.

Complete exact eigenspace multiplicities certify the
spectrum within the implemented rational arithmetic domain.

Numerical eigenvalues are candidate proposals only.
Unsupported spectral reconstruction returns an inconclusive
result rather than a claim of nonexistence.

## QN041: Protected information capacity

For additive diagonal integer charge generators, the
largest joint charge sector determines maximum passive
subspace dimension.

Under the ideal single collective phase model:

    D_max = binomial(n, floor(n/2))

    k_max = floor(log2(D_max)).

The 512-physical-qubit example has a protected binary
subspace capacity of 507 logical qubits and uses 131841
counting-table entries.

This is a storage-capacity result under a restricted
noise model, not an implemented 507-qubit processor.

The rank/unrank construction provides classical basis-index
maps. Quantum circuit synthesis costs remain open.

The general counting problem can exceed available resources;
the implementation includes a budget stop condition.

## QN042: Protected logical Hamiltonians

Logical action is certified by

    H V = V H_L.

This implies invariance under continuous Hamiltonian evolution.

The tested controls also satisfy global charge commutation.

Exact linear solving identifies valid coefficients or
inconsistency within the supplied static Pauli control space.

Locality obstructions concern that specified space;
they do not exclude arbitrary sequential control synthesis.

Endpoint-only preservation does not establish absence of
leakage along the complete evolution path.

## QN043: Entangling processing

The pair encoding supports exact logical single-qubit
Hamiltonians and a two-body controlled-Z construction.

The CZ operation acting on a logical product state produces
a pure state with reduced subsystem purity 1/2.

Identical channel action is checked on all 16 matrix units
of the two-logical-qubit operator space.

The connected-array construction uses local structural
identities. It does not simulate a full 128-logical-qubit
state or constitute a hardware demonstration.

Ideal logical universality assumes available arbitrary
single-logical rotations and protected entangling controls
under the specified independent collective-phase model.

## QN044: Robustness certificates

For isometric V, write the disturbance action as

    E V = lambda V + V B + L,

where B describes internal traceless action and V† L = 0.

Under the specified bounded Hamiltonian perturbation model,
Duhamel's inequality gives an accumulated harmful amplitude
bound delta.

The worst-case pure-state fidelity lower bound is

    F >= max(0, 1 - delta^2).

The independent leakage probability bound is

    P_leak <= min(1, delta_leak^2).

Corresponding CPTP bounds use exact residual Gram matrices.

The bounds extend to encoded states entangled with reference
systems. Numerical propagations are crosschecks rather than
the basis of the rigorous bounds.

The chosen fidelity and leakage acceptance thresholds are
demonstration criteria, not fault-tolerance thresholds.

## QN045: Moving protected geometries

For a time-dependent encoding V(t), the transport condition
in units with hbar=1 is

    H(t) V(t) - i dV/dt = V(t) H_L(t).

For a known unitary frame U(t), the required transport
Hamiltonian is

    H_transport = i (dU/dt) U†.

The exact rational frame parameterization is certified by
polynomial identities. The numerical ODE propagation
provides an independent trajectory crosscheck.

The two-pair example gives a conservative fidelity lower
bound of 1999/2000 for the specified 1 percent transport
calibration error over unit duration.

Missing-transport and excessive-error controls are rejected.

The construction assumes a known environmental frame path
and available physical controls. It does not establish
independent environmental tracking or cost-free adaptation.

## Outstanding research

- Efficient physical quantum encoding circuits.
- Unknown or drifting environmental frame estimation.
- Broader noncommuting and nonunitary disturbance models.
- Control-cost and hardware-connectivity accounting.
- Protected algorithm benchmarks.
- Independent external review and experimental validation.

No universal solution to quantum noise is claimed.
