# Milestone 1 — Mathematical Audit

## Common assumptions

Finite-dimensional quantum information systems.
Specified channels and disturbance laws.
Exact arithmetic unless explicitly identified otherwise.

## QN001 and QN006

For cyclic phase noise with probabilities p_k:

F_opt = max_k p_k.

For accessible classical records Y:

F_opt(Y) = sum_y max_k P(K=k,Y=y).

Proof: For each recovery instrument conditioned on y,
orthogonality of the cyclic phase operators and the
trace-preserving Kraus constraint imply that the sum
of their corrected entanglement fidelities is at most one.

An inverse of the most probable conditional phase
operation attains the corresponding upper bound.
Classical degradation of the record cannot increase
the optimum, by convexity of the maximum function.

## QN002

Diagonal phase transformations preserve edge magnitudes
and closed-cycle products.

Conversely, matching magnitudes permit reconstruction
of relative phases along a spanning forest. Matching
fundamental cycle products ensure compatibility on
remaining edges. Hence these quantities classify
diagonal phase-gauge equivalence.

## QN003

The logical correlation matrix samples the characteristic
function of the disturbance at encoding-label differences.

For the specified six-point phase grid, exact Fourier
measurement ranks are five and six for the original
and extended geometries, respectively.

Full reconstruction is established only for that
specified finite candidate grid.

## QN004

The parity distribution is

P_eta(s) = 2^(-n) [1 + eta*(-1)^sum(s)].

Summation over any missing bit cancels the parity term.
Consequently all proper-subset marginals are independent
of eta, while the complete parity expectation equals eta.

## QN005

Equality of the reduced classical and quantum channels
is checked on the complete matrix-unit operator basis.

The quantum interaction produces a Bell state for the
specified plus-state input. Its partial transpose has
a negative eigenvalue of -1/2.

Environment measurement in the X basis, followed by
conditional phase correction, restores the input.

## QN007

For nonzero Gaussian phase coherence, define

D_ij = -log_2 |Gamma_ij|.

The centered Gram matrix B = -J D J / 2 must be PSD.

Conversely, a PSD centered Gram matrix realizes D
as squared Euclidean distances and therefore admits
a Gaussian phase-kick representation for a suitable
covariance scaling.

Compatible deterministic diagonal phases are required.

## QN008

For every integer zero-sum vector v, Gaussian
compatibility requires

product_(i<j,v_i*v_j>0) m_ij^(v_i*v_j)
 >=
product_(i<j,v_i*v_j<0) m_ij^(-v_i*v_j),

where m_ij is the coherence magnitude.

Upper and lower interval bounds yield exact rejection
certificates without floating-point logarithms.

The example is certified under simultaneous absolute
magnitude uncertainty of 1/400.

## QN009

For specified encoding labels, the normalized covariance
M satisfies D_ij = (x_i-x_j)^T M (x_i-x_j).

The first three CP012 labels determine all entries of M.
The fourth label provides additional consistency tests.

Changing the effective geometry can change Gaussian
representability. The demonstrated alternative geometry
contains coincident labels.

## QN010

Exact positivity testing uses Schur complement elimination.
A zero diagonal pivot requires the corresponding row
and column to vanish for PSD admissibility.

The reference classifier combines positivity, zero
coherence, cycle signs, centered Gram positivity,
and fixed-geometry covariance reconstruction.

Only the specified real rational input class is supported.
A candidate covariance inferred from a subset of labels
is not a valid full reconstruction when the remaining
consistency checks fail.

## Evidence status

Local computational verification is not independent
proof review or physical validation.

All ten checkpoint results were successfully regenerated
and matched against their reference results in an isolated
local replay on December 22, 2026. The evidence manifest
was also verified successfully.

Independent verification, peer review, and literature
novelty assessment remain outstanding.
