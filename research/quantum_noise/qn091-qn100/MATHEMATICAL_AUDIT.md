# Mathematical audit: QN091-QN100

## Information sufficiency

QN091-QN092 distinguish recovery-relevant information from full
noise identification.

Ordinary records can be identical under models requiring opposite
recovery-library decisions.

QN092 derives information and expected-cost bounds conditional on
known population contrasts and the specified probe model. These
are not universal lower bounds over arbitrary quantum measurements.

## Correlated observations

QN093-QN094 use a conditional binary Markov persistence model.

For persistence rho, the conditional innovation has bounded support
and conditional variance no greater than 1-rho.

Hoeffding and Freedman bounds support finite-library selection
and predetermined sequential decision opportunities.

The persistence upper bound is assumed known.

## Economic selection

QN095 compares certified calibration and recovery policies against
skipping and randomized uncalibrated execution.

Utility weights are illustrative and do not constitute measured
hardware or financial costs.

## Calibration lifetime

QN096 includes bounded noise changes during reuse.

For fixed library candidates, the integer epoch optimization
reduces to minimizing a function of the form

    B*(L+1) + K/L

subject to a certified risk constraint.

QN097 additionally accounts for acquisition drift using a coupling
to the frozen noise model until the first change.

## Workload reliability

QN098 combines conditional epoch risk bounds:

    global risk <= 1 - product(1 - epoch risk)

Independence of epochs is not required when the conditional risk
bounds hold for previous histories.

QN099 uses dynamic programming over a finite scheduling library
and conservatively rounded risk charges.

The resulting objective is optimal within the tested library
and discretized risk constraint.

## QN100 audit boundary

QN100 checks saved geometric witness arithmetic, calibration budgets,
stopping boundaries, utility values and workload schedules.

It does not independently reconstruct the QN092 KL certificates,
rerun every optimizer, independently verify every QN091 result,
or validate any physical device.

Exact reference replay and independent certificate arithmetic
must be distinguished from physical validation and general
mathematical optimality.
