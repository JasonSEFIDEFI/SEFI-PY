# Mathematical scope and verification audit

## QN061: offline retries

The specified resource factorization permits syndrome filtering
before live-data injection. Independent bounded retries increase
availability. Storage/exposure and waiting can erase the advantage.
Counts are pair-level primitives, not full device-level resource
estimates. Resource preparation, recovery, and measurement models
retain the assumptions stated in the verifier.

## QN062: interleaving

Changing the order of the conversion CNOTs suppresses accepted
harmful single modeled phase faults. Serial conversion is a negative
control. This result is specific to the modeled phase faults and
idealized parts of resource preparation/projection.

## QN063: protected initial geometry

Begin with three protected resource pairs, transform into the
transversal-T geometry, then return to the protected geometry.
The exact core audit has 623 single phase-fault cases:
412 safe by majority recovery, 211 harmful but rejected,
and zero harmful accepted. The serial comparator has 48 harmful
accepted cases. An unprotected initial anchor Z fault can produce
a triple resource phase error accepted with certainty.

Under the independent phase-only model and at least three factory
attempts, the second-order injection failure coefficient is
22849/192. The rejection and availability contributions differ
when only two attempts are allowed.

## QN064: explicit syndrome circuits

The preparation and verification circuits are specified at the
encoded-pair gate level. The syndrome support identity implies that
an isolated arbitrary fault confined to either modeled syndrome
segment cannot corrupt an accepted resource when the other
segment and core are ideal. This is not a simultaneous-fault theorem.

The Pauli/readout circuit replay tests 672 individual branches.
The verifier uses integer fixed-point amplitude bounds to enclose
second-order coefficients, and exact rational arithmetic for
conservative finite-probability yield bounds. Approximate
floating-point checks are distinct from those certificates.

For three or more allowed attempts, the second-order coefficient
in the specified model is enclosed approximately between
214.493297 and 215.866890. A single output resource X can escape
the syndrome projection with target fidelity 1/2.

## QN065: static linear checksum and interaction order

The core has 28 distinct propagated nonzero X masks from the
specified single local faults. Two checksum rows (integer masks
256 and 1791 in the verifier) detect all these masks. A single row
would have to include all singleton masks and then misses an
even-weight mask, so at least two rows are required in this
static linear family. Total row incidence is at least eleven
because all singleton masks occur; the construction attains eleven.

The second row's resource controls bracket its syndrome controls.
The ordering ensures that phase back-action including both
resource bits also includes the entire syndrome mask, which has
zero clean overlap. The wrong-order control exhibits accepted
harmful phase faults.

Exact core audits: 1,518 boundary single-pair Pauli tests and
567 gate-Pauli tests. The protected core has no harmful accepted
branches; the unprotected core has 113 harmful accepted gate
branches. By linearity the result also covers a single local
Kraus fault in the modeled core, conditional on the stated
projection and ideal phase-majority decoder.

Cost: two added checksum pairs, eleven compute and eleven
uncompute CNOTs. Factory count increases from 78 to 100 counted
two-pair primitives and from 24 to 28 physical qubits within
the specified pair encoding. This is not full compiled cost.

Arbitrary faults on the checksum coupling gates remain a
failure mode: the accepted-wrong first-order coefficient is
1/3 for the specified uniform gate-Pauli model. In the matched
unprotected core the coefficient is 1369/960. A final output
resource X can still be undetected. Do not claim arbitrary
factory-wide fault tolerance.

Offline and integrated finite-probability bounds use independent
fault-location assumptions and pessimistic higher-order bounds.
The integrated bounds include the specified QN064 syndrome
segments and online residual phase/readout locations; checksum
couplings are phase-only in the zero-first-order certificate.
These bounds do not establish a physical threshold.

## Stop-gates before publication claims

- Independent scientific review and established-literature comparison.
- Complete physical gate compilation and noise characterization.
- Protection or explicit accounting of non-phase checksum faults.
- Resource and latency comparisons at equal target logical error.
- No physical validation, universal fault-tolerance, or generalized
  scalability claim from these computational certificates alone.
