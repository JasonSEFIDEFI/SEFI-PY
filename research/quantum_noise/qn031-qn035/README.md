# QN031–QN035: Certified Cost-Aware Quantum Recovery

Author: Jason Duran Dutton

Date: December 23, 2026

Part of the SEFI geometric quantum noise research program.

## Objective

Develop structured, computationally economical quantum
recovery policies whose usefulness can be established
through mathematical certificates.

## Checkpoints

| Checkpoint | Research objective |
|---|---|
| QN031 | Equal-budget geometric versus gradient optimization benchmark |
| QN032 | Streaming algorithm recovery and depth generalization |
| QN033 | Fixed recovery with noisy controls and uniform robustness |
| QN034 | Certified cost-aware recovery selection |
| QN035 | Independent fixed-certificate milestone audit |

## Independently audited results

- 7 QN031 saved benchmark arithmetic cases.
- 15 QN032 independent exact transfer replays.
- 88 QN033 independent noisy-control replays.
- 88 QN034 recovery decisions.
- 4,224 QN034 candidate certificates.
- 58 recovery selections.
- 30 deliberate recovery omissions.

## Representative result

For the modeled 1,024-bit sequential Bernstein–Vazirani
computation under moderate background noise and an additional
depolarizing probability of 1/4 per active correction:

- No recovery: mean bit accuracy 0.6360817727463446.
- Full recovery: mean bit accuracy 0.5873862576414238.
- Selected recovery: mean bit accuracy 0.6592007985146218.
- Active controls reduced from five to one per bit.
- Certified zero-cost utility improvement lower bound:
  approximately 0.0229484625.

The optimization objective is mean individual-bit accuracy
minus an assigned control cost. It is not complete-string
success probability.

## Reproduction

Python 3.12 is recommended.

Install the recorded dependencies:

    python3 -m pip install -r requirements.txt

Audit the frozen certificates:

    bash run_all.sh

Optional fresh computational replay:

    bash run_all.sh --regenerate

The default replay preserves the original witnesses and checks
them through independent exact channel reconstruction.

Fresh optimization can produce different schedules and results
across numerical environments. Such differences are reported
rather than silently treated as exact reference reproduction.

Earlier checkpoints, including QN029, are available in the
preceding milestone directories.

## Scope and limitations

These are mathematical and computational demonstrations for
specified channel models and sequential circuit architectures.

The work does not establish:

- Hardware-level quantum fault tolerance.
- Arbitrary quantum algorithm scalability.
- Unrestricted global recovery optimality.
- Universal superiority over gradient optimization.
- Physical gate costs or experimentally measured noise thresholds.
- Independent optimizer-witness replay for QN031.

QN034 optimality-gap bounds apply to the finite library of
on/off subsets of the saved recovery schedule.

The subset search is exhaustive over a small library and has
not yet been generalized to arbitrarily many control parameters.
