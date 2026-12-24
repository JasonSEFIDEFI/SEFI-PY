# Mathematical audit — QN081–QN090

## 1. Noise equivalence and identifiability (QN081–QN082)

Define c = 1 - 4*pi/3, a = 1 - 16*pg/15, b = 1 - 2*pr, C = c²a,
and B = Cb, where pg, pi, pr denote the modeled gate, idle and readout
fault probabilities. Work in the domain 0 <= B <= C <= c² <= 1. For a
single lane, the joint probability on the data-X increment d and
record-X increment r is

    P(d,r) = [1 + (-1)^d C + (-1)^r B + (-1)^(d XOR r) B]/4.

The relative syndrome is a quotient of three binary lanes by the all-ones
vector. Each nontrivial character of this quotient has physical weight two.
After removal of known virtual updates, observations at separation l >= 1
have character contrast B^4 C^(2(l-1)). The single first-record moment B²
requires clean initialization; differences cancel an unknown initial
geometry independent of future faults. Thus C and B can be identified from
two positive lag contrasts, but the gate-idle split generally cannot.
The equality of transition-observation kernels gives all-horizon equality
of the observation law for causal virtual policies, even though the
hidden Z statistics and recovery fidelities can differ. At B=0 this
inversion fails.

Inserting k extra synchronized idle ticks between successive observations
multiplies their contrast by c^(2k). A single additional tick suffices for
population identification of the positive-contrast family given the
appropriate other observations. Minimality is restricted to the specified
idle-only calibration family; unknown states, different experimental
controls, negative contrasts, correlations or saturation require separate
analysis.

## 2. Finite observations and resource selection (QN083–QN085)

A nonzero difference event has probability 3/4*(1-character contrast).
For independent Bernoulli observations with empirical mean h, a
two-sided Bernstein region is given by

    N (h-p)^2 <= 2 L (p + |h-p|/3).

Each outside tail has probability bounded by exp(-L). The bound uses
variance <= p. Inversion and monotone directed square roots/powers give
outward rational boxes. The positive finite Taylor sum for exp(L)
certifies the chosen tail budget without floating point logarithms.
QN084 searches a finite collection of durations and power-of-two budgets
and accounts separately for readouts and extra idle locations. Sufficiency
is not global minimality. QN085 independently checked the QN081–084
certificates without importing their verifiers. All uncertain or fallback
cases remain separate from proved impossibility.

## 3. Observable-class recovery (QN086)

At fixed C,B,c the full lane law on (d,z,r) is a positive mixture of:
- uniform mass with weight w0 = 1-C,
- a component supported on d=0,r=0 with weight w1 = (C+B)/2,
- a component supported on d=0,r=1 with weight w2 = (C-B)/2.

The latter two have Z sign expectation c. The model's local transfer
decomposes into ordinary probability P and signed Z kernel c*Q. On
three lanes, signed transfer contributes c³. Permutation symmetry
permits orbit aggregation for the selected finite-memory policies.
Combining three groups and final majority decoding yields the exact
all-horizon formula

    F_n(c) = A + U*c^(3n) - V*c^(9n),  0 <= 3V <= U.

The coefficient inequalities follow from nonnegative signed transition
weights and Q <= P: three one-signed contributions dominate three times
the triple-signed contribution. Hence the derivative in t=c^(3n) is
U-3V*t² >=0. For fixed C and B, the worst admissible c is sqrt(C)
and the best is 1. Directed integer fixed-point contraction produces
outward coefficient intervals. This is a model-specific recovery bound,
not a general optimum over all possible quantum recovery maps.

## 4. Target-specific and adaptive confidence (QN087–QN088)

QN087 inverts the monotone fidelity bounds rather than estimating the
entire physical rate tuple: the decision only needs c to be above a
sufficient threshold. The extra-idle contrast supplies a one-statistic
test conditioned on exact C,B. A fixed finite library is compared on the
specified cost model; no adaptive repeated-testing claim is made for
QN087.

QN088 removes the exact-C,B assumption. On look j, starting at zero,
allocate delta/((j+1)*(j+2)); these fractions sum to delta. The two
baseline events plus an optional probe are covered by a three-event
union bound and the per-look conditional Bernstein tails. Independent
fresh batches and sizes/durations chosen before sampling are required.
A common simultaneous confidence event covers all policy evaluations
and permits data-dependent stopping; no independence between statistics
within a batch is needed for the union bound.

For an interval rectangle C in [Cl,Ch], B in [Bl,Bh], form coordinatewise
outward bounds l_i <= w_i <= h_i on the three mixture weights. If
K=sum(h_i), J=sum(l_i), normalize the upper/lower vectors to obtain two
valid reference distributions (lower only if J>0). Pointwise likelihood
comparison over 9n independent primitive lane draws bounds any
nonnegative loss:

    fidelity_actual >= 1 - K^(9n) * (1-F_ref_upper_mixture)
    fidelity_actual <= 1 - J^(9n) * (1-F_ref_lower_mixture).

Here the reference fidelities are evaluated at the lower/upper endpoint
of c, respectively, with the appropriate directed lower/upper numerical
bound on the reference fidelity. Clip to [0,1].
The normalized abstract reference mixture is valid for c in [0,1],
even if it does not itself obey the original physical gate-idle split.
Rejection refers only to the tested finite library.

## 5. Persistent-change observable (QN089)

Choose four records at indices 0,1,k+1,k+2 and a fixed nontrivial
character. Let x=B^4 and y=C². For adjacent selected-record sign
differences a,b,d, the persistent-change event is (a,b,d)=(+1,-1,+1).
Using 1/8*(1+a)*(1-b)*(1+d) and the independent lane transition law,
the expected event probability is

    p = [(1+x)^2 - x*y^(k-1)*(1+y)^2]/8.

In the pure readout-only submodel C=1, p=(1-x)^2/8. This is quadratic
suppression in the observable readout disturbance 1-x, not immunity to
all first-order faults. The dependence on y is monotone for k>=1:
invert y^(k-1)*(1+y)^2=4+(1-x)^2/x-8*p/x using outward bounds. Independent
fresh B and persistence batches plus the optional idle probe share the
same summable confidence budget. All intermediate injection slots and
readout records are counted, including discarded ones.

Five benchmark decisions match QN088 with lower equal-unit readout and
idle-location cost. Example improvements at the rounded expected counts:

| Case | Old cost | New cost |
|---|---:|---:|
| Moderate, n=16 | 2583808 | 774272 |
| Moderate, n=32 | 921922816 | 101011584 |
| Moderate, n=64 (reject) | 14380032 | 1527680 |
| Weak, n=96 | 970681600 | 123031680 |
| Readout-dominated, n=32, high target (reject) | 115043328 | 6115200 |

The strict readout-dominated n=32 target is inconclusive in both
schedules. This comparison is schedule-specific, not a universal
sample-complexity improvement. Absolute calibration costs remain large
in some regimes, and the reported cost excludes state preparation,
physical gate synthesis, base implementation cost and wall-clock time.

## 6. Independent audit (QN090)

QN090 checks source hashes and the scoped PASS evidence, including
the prior independent QN085 audit; it does not claim to independently
repeat all of QN085's computations. For QN086 it constructs separate
ordinary/signed transfer kernels and a 2^44 integer grid with four
base-2048 limbs, checking 216 coefficient-interval overlaps and 216
endpoint-interval overlaps (overlap is not equality of endpoints).
It checks 78 QN087 thresholds, 307 sufficient calibration budgets and
20 finite library resource selections. It independently inverts the
Bernstein quadratic at 79 adaptive looks and checks 85 resulting
confidence regions and their decision arithmetic. It re-certifies
26 terminal policy bounds, including every terminal library rejection
and the selected policy in each terminal acceptance, using the
independently reconstructed transfer. It also replays 16 persistent
character events and checks five resource reductions, with a corrupted
envelope negative control. Nonterminal transfer coefficients are not
all re-evaluated. The complete milestone runner separately reruns
every original program in isolation.

## 7. Remaining mathematical and experimental questions

Reduce absolute measurement budget; handle heterogeneous and temporally
correlated noise; include preparation and decoder errors, physical
control and calibration cost, and hardware-scale validated inference.
Compare against established methods before a claim of scientific novelty
or practical advantage. This GitHub milestone is a computational research
artifact, not a peer-reviewed or experimentally validated result.
