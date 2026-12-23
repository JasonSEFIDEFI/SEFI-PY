# Mathematical Audit: QN031–QN035

## 1. Benchmark scope

QN031 compares geometric coordinate optimization against
analytic-gradient L-BFGS under a shared maximum paired-pass
budget and common multistart structure.

Equal maximum budgets do not imply equal realized operation
counts or wall-clock costs. Neither method is established as
universally superior, and global schedule optimality is not
claimed.

QN035 checks the saved arithmetic and budget accounting for
QN031, but does not independently reconstruct its witnesses.

## 2. Streaming transfer geometry

QN032 considers a sequential decomposition of the
Bernstein–Vazirani computation with a freshly prepared data
qubit and retained ancilla.

Let T denote the ensemble-averaged correct-output conditional
transfer and V the unconditional ancilla transfer.

Complete-string success is

    P(n) = Tr[T^n(rho_0)].

Mean individual-bit accuracy is

    A(n) = (1/n) sum_{j=0}^{n-1} Tr[T V^j(rho_0)].

The conditional and unconditional transfers act on the
four-dimensional real vectorization of an ancilla density matrix.

The mean-bit statistic can also be evaluated using an augmented
five-dimensional transfer matrix.

This is a structured streaming model. It assumes access to the
individual oracle components and idealized preparation, readout,
and reuse. It does not establish black-box oracle query savings.

Complete-string success still decreases substantially with
computation length under the modeled noise.

## 3. Noisy correction operations

QN033 introduces depolarization after each nonidentity control.
The baseline receives the same background circuit noise but no
additional correction-induced noise.

For a damping survival amplitude a and dephasing factor lambda,
a sufficient trace-distance contraction upper bound is

    kappa = max(a^2, a lambda).

When kappa < 1 and the per-cycle perturbation is bounded by b,

    D_(j+1) <= kappa D_j + b,

and consequently

    D_n <= b (1-kappa^n)/(1-kappa).

The uniform mean-bit accuracy perturbation bound used in this
model is

    b [1 + 1/(1-kappa)].

For g active corrections per cycle, the per-cycle perturbation
budget is

    b = 12 delta + g epsilon,

where delta bounds each background damping-dilation chord and
dephasing probability perturbation, and epsilon bounds each
additional depolarization probability perturbation.

These are model-specific uncertainty budgets, not measured
hardware calibration results.

## 4. Cost-aware policy selection

QN034 considers the finite library of all binary masks of the
original nonidentity recovery controls.

The objective is

    U = A(n) - c g,

where c is an assigned cost per active correction per bit.

Each candidate receives a certified interval [L_i, U_i].

Recovery is selected only when the chosen candidate's lower
bound exceeds the baseline upper bound. Otherwise, the
uncorrected baseline is selected.

This gives a conservative nonnegative improvement guarantee.

A finite-library regret upper bound is

    max_i U_i - L_selected.

The assigned cost is dimensionless. It is not a measured
energy, runtime, or hardware resource cost.

For long computations, an affine ancilla fixed-point
representation provides conservative finite-horizon accuracy
intervals, with uncertainty tails bounded by

    kappa^n / [n (1-kappa)].

Exact rational selected-policy replay checks these intervals.

## 5. Independent audit

QN035 reconstructs the transfers using a separate exact
Kraus/Pauli implementation.

The independent QN034 reconstruction uses affine density-matrix
coordinates instead of the original Bloch-coordinate
representation.

All saved candidate intervals, recovery decisions, and reported
finite-library regret bounds were independently checked.

## 6. Interpretation

The results support continued investigation of structured,
geometry-aware and cost-aware quantum control.

They do not imply a general solution to quantum error correction,
hardware fault tolerance, or novelty relative to all prior work.

Further literature comparison, larger-scale benchmarking and
experimental validation are required.
