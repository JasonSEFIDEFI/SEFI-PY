# Mathematical Audit: QN011-QN020

## 1. Assumptions

The main recovery model is a finite-dimensional Schur
channel with a positive semidefinite correlation matrix
Gamma having unit diagonal.

The objective is entanglement fidelity for the maximally
mixed input, optimized over system-only CPTP recovery.

These assumptions do not characterize every quantum channel.

## 2. Recovery optimization

The optimal recovery fidelity is represented by the
correlation-matrix optimization

    F* = max Tr(Gamma C) / d^2

subject to

    C positive semidefinite,
    diag(C) = 1.

The diagonal Kraus entries of an arbitrary CPTP recovery
produce a positive semidefinite Gram matrix with diagonal
at most one. Completing the diagonal to one cannot decrease
the objective. Conversely, a feasible correlation matrix
defines a Schur recovery channel.

Consequently,

    F* <= sum_ij |Gamma_ij| / d^2.

## 3. Compatible phase geometry

When the nonzero coherence phases are compatible around
every cycle, a spanning forest determines a diagonal
unitary recovery attaining the preceding upper bound.

The graph traversal requires O(d + E) graph operations,
where E is the number of nonzero coherence edges.

This does not establish rational bit complexity or the
cost of implementing the unitary on quantum hardware.

## 4. Certified near-optimal recovery

QN014 uses the discrepancy between an achieved recovery
fidelity and the universal magnitude upper bound to
certify its optimality gap.

QN015 introduces a tighter sufficient certificate.

For a phase-adjusted coherence matrix H = A + iB,
where A is real symmetric and B real skew-symmetric,
define

    g = d min_(i != j) A_ij - max_i sum_j |B_ij|.

When g > 0, the fidelity gap is bounded by

    ||B 1||^2 / (d^2 g).

The bound follows from the dual correlation-matrix
optimization and the positivity of the shifted
dual slack matrix.

When the sufficient condition fails, the certificate
is inconclusive; this is not a proof of suboptimality.

QN016 uses rational coordinate-phase updates and
the certificate as a stopping condition.

## 5. Exact geometric compression

Suppose logical labels are partitioned into K classes
with identical environmental signatures in a fixed
phase convention.

Let Gamma_K denote the class correlation matrix and
W the diagonal matrix of class multiplicities.

Then the full recovery optimization reduces to

    F* = max Tr(W Gamma_K W C) / d^2

over K-dimensional correlation matrices C.

The reduction follows by averaging recovery Gram
vectors within each class, completing the reduced
diagonal when necessary, and lifting feasible class
vectors back to the original labels.

The reduced matrix has K^2 entries rather than d^2.

This is conditional on the assumed class structure.

## 6. Approximate compression

For original coherence matrix Gamma and approximation
Gamma_tilde, define

    epsilon = sum_ij |Gamma_ij - Gamma_tilde_ij| / d^2.

For every fixed feasible recovery, the absolute
fidelity discrepancy is at most epsilon.

The optimized fidelities differ by at most epsilon
as well.

If the recovery has certified optimality gap tau
for Gamma_tilde, its gap for Gamma is at most

    tau + 2 epsilon.

Direct interval evaluation of the original recovery
fidelity can tighten this bound.

## 7. Automatic class discovery

QN020 employs greedy radius-based clustering of
available weighted unit-phase features without
supplying the original class labels.

If a_i bounds the weighted feature discrepancy between
label i and its selected class representative, then

    epsilon <= 2 sum_i a_i / d.

The implementation uses exact rational arithmetic
and outward rounding for the reported bounds.

Greedy clustering is order-dependent and is not
claimed to minimize the number of classes.

## 8. Computational evidence

The checkpoints verify constructed examples,
exact arithmetic identities, and sufficient
certificate conditions.

QN017 timing comparisons with numerical optimization
are mixed. No universal computational speedup is claimed.

QN018-QN020 show substantial reductions in matrix size
for low-complexity noise families.

The tests are not independent human peer review or
experimental validation.

## 9. Provenance and publication boundary

QN011 was reconstructed after the original source
could not be located.

The full private manuscript is not included in this
research milestone.

Prior-art review and experimental validation remain
separate tasks.
