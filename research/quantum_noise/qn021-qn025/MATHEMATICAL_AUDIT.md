# Mathematical Audit: QN021-QN025

## QN021: Environment factorization

For a Schur correlation matrix

    Gamma = Z W Z^dagger,

with positive diagonal W, the diagonal-unitary
recovery fidelity is

    F(p) = (Z^dagger p)^dagger W (Z^dagger p) / d^2.

For strictly positive diagonal D, the Schur complement
gives the equivalent dual feasibility conditions

    D - Z W Z^dagger >= 0

and

    W^(-1) - Z^dagger D^(-1) Z >= 0.

Thus certification can be performed in the
environmental factor dimension rather than the full
logical dimension.

The coordinate sweep requires O(dr) arithmetic
operations. Reduced positivity certification requires
O(dr^2 + r^3) arithmetic operations.

These are not exact-rational bit-complexity bounds.

## QN022: Rank-adaptive reconstruction

For a positive semidefinite Schur correlation matrix,
exact pivoted Gram elimination maintains a positive
semidefinite residual.

If the residual diagonal vanishes, the entire residual
vanishes by the positive semidefinite Cauchy-Schwarz
inequality.

If r independent anchors suffice, the required number
of distinct off-diagonal complex coherence entries is

    rd - r(r+1)/2.

The unit diagonal is assumed known.

This result concerns exact entry observations under the
Schur-channel model, not experimental shot complexity.

The reconstructed factor is not claimed to identify a
unique physical environmental basis.

## QN023: Uncertain and incomplete observations

Let the exact unknown channel be decomposed into

    Gamma = H + R,

where H is the projection associated with independent
anchor columns and R is positive semidefinite.

For an approximate projection H_hat, define a certified
normalized entrywise error bound epsilon and an
unresolved residual trace fraction q:

    sum_ij |H_ij - H_hat_ij| / d^2 <= epsilon,
    Tr(R)/d <= q.

For a recovery having nominal optimality gap tau,

    F*_Gamma - F_Gamma(p)
        <= tau + 2 epsilon + q.

The residual contribution is nonnegative for a
positive semidefinite recovery correlation matrix,
and is bounded above by its normalized trace.

The observation-error bound uses a certified positive
anchor spectral margin and exact rational calculations.

The test anchors are selected from prior calibration.
Automatic anchor selection with uncertain measurements
remains an open implementation objective.

This guarantee assumes an underlying consistent physical
Schur channel and the supplied observation-error bounds.
The tested implementation is not a general-purpose
feasibility detector for arbitrary inconsistent inputs.

## QN024: Temporal recovery optimization

For independent identical Schur noise applications,
the accumulated correlation matrix is the entrywise
power Gamma^(circ n).

Diagonal phase corrections commute with Schur channels
and can be consolidated into a terminal correction in
this restricted memory model.

The dual slack certificate

    D - Gamma >= alpha (I - pp^dagger/d)

bounds the distance of competing one-cycle phase
vectors from the reference phase vector p.

If the raw dual gap is tau, any phase vector attaining
at least the reference one-cycle fidelity has a
phase-aligned normalized Euclidean distance bounded by

    sqrt(2d tau / alpha).

The difference in accumulated recovery fidelity after
n repetitions is at most

    2n sqrt(2d tau / alpha).

The verified strict advantages concern repeatedly
applying diagonal unitary corrections from that
one-cycle competitor class.

They do not establish an advantage over every possible
interleaved CPTP recovery strategy.

## QN025: Circuit-aware processing

For unital single-qubit channels, let T be the ideal
Bloch transfer rotation and M the actual transfer matrix.

The entanglement fidelity relative to the intended
operation is

    F_e = (1 + Tr(T^T M))/4.

For local dephasing strength lambda and residual phase
beta, the one-cycle fidelity is

    F_local = (1 + lambda cos(beta))/2.

For positive lambda, the unique optimal residual
rotation is zero modulo 2 pi.

Circuit-wide optimization need not select these
individually optimal residual rotations.

The phase proposal uses cached forward and backward
products and requires O(n) fixed-size matrix operations
per sweep.

Exact rational evaluation certifies improvement over
the locally optimal correction baseline.

For n gates, assume the dephasing factor and the
coherent phase rotation chord distance each drift by
at most eta per gate. Using contraction and telescoping
bounds, the improvement is at least

    Delta F_nominal - (9/4)n eta.

The competing baseline may compensate for the actual
coherent phase drift perfectly.

The nontrivial optimization runs reach the prescribed
sweep budget. The verified result is a strict,
robust advantage over the stated baseline, not global
optimality over all phase schedules.

## Publication boundary

All results concern the specified mathematical models.
No experimental physical validation, universal
computational advantage, or prior-art novelty is claimed.

Full manuscript drafts remain outside this milestone.
