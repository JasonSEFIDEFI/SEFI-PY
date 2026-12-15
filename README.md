> **Start here — SEFI research programme:** [Purpose, research map, evidence and publication status](https://github.com/JasonSEFIDEFI/Research/blob/main/RESEARCH_PROGRAMME.md). This repository is one part of the wider independent programme; its specific claims and limitations are documented below.

# SEFI-PY | Scientific Engineering and Field Integration

**Jason Duran Dutton · Mathematical physics · Reproducible scientific computing**

## Current mathematical frontier — December 2, 2026

Can geometry, distinguishable entities and interactions emerge from a minimally constrained mathematical structure? The current investigation tests a specific constrained worldline Hamiltonian, rather than assuming the answer.

| Result | Status |
| --- | --- |
| Conditional canonical reconstruction and Lorentz covariance | Published computational milestone; formal proof review remains |
| Higher-order compatibility obstruction | Exact local development certificate |
| Reflection-fixed elimination | 25 rational slices excluded; 20 positive-N candidates require negative gamma |
| Continuous recovered branch | gamma = −K, inadmissible for K > 0; completeness open |

[Published December 1 milestone](https://github.com/JasonSEFIDEFI/SEFI-PY/blob/0f573a96e0842ef78ec21064ded28ec2c9f3242f/research/foundational_audit/CP098/CHECKPOINT_R29FB_2026-12-01.md) · [Foundational audit](https://github.com/JasonSEFIDEFI/SEFI-PY/tree/research/emergent-consciousness-math/research/foundational_audit/CP098)

### Geometry and compatibility

$$
S=\begin{pmatrix}\gamma&b\\b&d\end{pmatrix},\qquad R=\gamma d-b^2.
$$

Realizability requires gamma and d nonnegative and R = 0. The reduced compatibility defect C controls geometry and energy:

$$
R'=(6\alpha+4\lambda)R-\gamma C,\qquad E'=-NC.
$$

The local development audit through R29FQ recovered and independently checked the branch

$$
\gamma=-K,\qquad F(K,N,w)=0,
$$

$$
\begin{aligned}
F={}&12544K^2N^2-1906624K^3Nw+645792KNw\\
&+14776336K^2w^4+62799428K^2w^2+8311689w^2.
\end{aligned}
$$

The exact decomposition of each restricted generator is

$$
P_i=(\gamma+K)Q_i+FR_i.
$$

This certifies branch containment, not exhaustion of all solutions. The development evidence through FQ is awaiting consolidated publication and isolated reproduction. FR is in progress: separate gamma = 0 from gamma > 0 with d = 0, retaining exceptional coefficients through division-free elimination.

### Where we have been and where we are going

Early geometric hypotheses led to classical field simulations, stability analysis, exact constrained Hamiltonian reduction, Gram realizability and higher-order obstruction certificates. The next objective is a complete admissible-state classification and a rigorous persistent-existence or nonexistence result. The stabilization upper bound remains open. The current model assumes a Minkowski background; emergence of spacetime itself and physical particle identification are not established.

## Research videos and interactive experiments

[![Narrated photonics abstract](https://raw.githubusercontent.com/JasonSEFIDEFI/SEFI-Manuscripts/main/media/video-abstracts/photonics_poster.png)](https://youtu.be/ICITJzIhq30)

- [Photonic quantum error correction](https://youtu.be/ICITJzIhq30)
- [Single Entity Field Interpretation](https://youtu.be/OifuoTEW7PI)
- [Unified geometric field research](https://youtu.be/j3l01r9OOj8)
- [Graphical abstract archive](https://github.com/JasonSEFIDEFI/SEFI-Manuscripts/tree/main/media/video-abstracts)
- [Interactive photonics workbench](https://sefi-photonics-workbench.jasondurandutton.chatgpt.site/)

These videos describe research proposals and models, not experimental confirmations. Matched photonic controls have not established a curvature advantage.

## Earlier results, software and reproducibility


**SEFI Research — Scientific Engineering and Field Integration**

Broad scientific and engineering research spanning computational physics, photonics, quantum information, scientific software, and applied engineering. The original Single Entity Field Interpretation is a specific research hypothesis within this broader program; its historical terminology and mathematical definitions are retained.

**Geometric foundations · Mathematical analysis · Reproducible computational research**

**Researcher:** Jason Duran Dutton  
**Status:** Active mathematical and computational research. Proposed physical interpretations remain unvalidated.

## Central research question

> Can a minimally constrained mathematical structure produce geometry, distinguishable physical entities, and their interactions as emergent properties, rather than requiring those structures to be specified beforehand?

The SEFI Research Program examines this question through mathematical derivation, reproducible computation, and critical comparison with established physics. The purpose is to discover what follows from the assumptions—not to presume a particular physical conclusion.

## Frameworks under investigation

| Framework | Research direction |
| --- | --- |
| **GWFM — Geometric Worldline Foundations Model** | Worldline-based geometric foundations |
| **Original SEFI hypothesis — Single Entity Field Interpretation** | Proposed mathematical interpretation of physical entities |
| **DEFI — Dynamic Entity Field Integration** | Coupled dynamics and interacting structures |
| **Warp geometry** | Exploratory geometric transformations and constraints |

These are developing research proposals, **not established physical theories**.

## Research standards

- State assumptions and dependencies explicitly; use exact derivations wherever feasible.
- Distinguish mathematical proofs, model-dependent calculations, numerical experiments, physical measurements, and hypotheses.
- Stop at unresolved mathematical dependencies rather than inventing missing structure.
- Retain unsuccessful experiments, counterexamples, and historical records.
- Compare results with established literature before claiming novelty.
- Do not treat passing software tests as evidence of experimental physical validation.

## Verified mathematical result: robust stability

A completed research checkpoint establishes an **exact stability threshold for one specified uncertain switched linear system**:

```text
x[k+1] = M[k] x[k]

M[k] in {B + E, C + E : |E[i,j]| <= epsilon}

B = [[4/5, -2],      C = [[2/5, 6/5],
     [0,   3/10]]         [0,   7/10]]
```

For arbitrary switching, the family is uniformly exponentially stable **if and only if**

```text
0 <= epsilon < 7/145
```

The proof employs an exact rational common quadratic Lyapunov certificate, verifies the 32 vertices of the critical uncertainty boxes, and identifies a boundary matrix with eigenvalue 1. The threshold is a mathematical result for **this model**, not a validation of SEFI or a general robust-control algorithm. Novelty relative to existing literature has not been established.

- [Exact theorem and certificate](https://github.com/JasonSEFIDEFI/SEFI-PY/blob/research/emergent-consciousness-math/research/emergent_consciousness/math/README.md)
- [Verification scripts](https://github.com/JasonSEFIDEFI/SEFI-PY/tree/research/emergent-consciousness-math/research/emergent_consciousness/math)

**Earlier research question:** Exact characterization of the full admissible boundary-metric family; see the current frontier above.

## Repository navigation

| Area | Scope |
| --- | --- |
| [Current mathematical investigations](https://github.com/JasonSEFIDEFI/SEFI-PY/tree/research/emergent-consciousness-math/research/emergent_consciousness/math) | Stability proofs, symbolic verification, and research checkpoints (research branch) |
| [October 18 research](research/2026-10-18/) | Dated dynamics, coupling, and visualization investigations |
| [October 19 research](research/2026-10-19/) | Dated vortex investigations |
| [SEFI-PY Evolution](SEFI-PY%20Evolution/) | Earlier simulations, educational demonstrations, and engineering prototypes |
| [SEFI-PY implementation](SEFI-PY/) | Software and benchmarks |
| [QEC Stack](SEFI%20QEC%20Stack/) | Quantum information and error-correction software investigations |

These folders represent different stages of development. Their inclusion does not mean that all earlier models, claims, or experimental interpretations remain endorsed. Project-level documentation is undergoing review.

## Reproducibility and limitations

Use each project's own instructions, inputs, and verification criteria. For the exact stability checkpoint, activate a Python environment with SymPy and run from the research branch:

```bash
python research/emergent_consciousness/math/verify_exact_threshold_theorem.py
```

A verified property of a selected mathematical model does not establish that the model describes nature. Numerical simulations, software unit tests, and physical experiments have different evidentiary roles.

## Manuscripts and academic work

The wider program includes manuscripts submitted for scholarly evaluation. **Submission, peer review, acceptance, and publication are different stages.** This README makes no claim of journal acceptance or experimental confirmation. The suitability and novelty of the exact stability result remain subjects for literature review.

Jason Duran Dutton is pursuing Information Technology studies at American InterContinental University, with the goal of graduate study in physics and a doctorate by publication. An intended degree is not represented as awarded. His professional background includes industrial electrical maintenance, controls, troubleshooting, and safety-regulated technical work.

## Related repositories

- [SEFI Manuscripts](https://github.com/JasonSEFIDEFI/SEFI-Manuscripts)
- [SEFI QEC Stack](https://github.com/JasonSEFIDEFI/SEFI_QEC_Stack)
- [Doctoral research portfolio](https://github.com/JasonSEFIDEFI/PhD)
- [Professional portfolio](https://github.com/JasonSEFIDEFI/CV-)

---

**Research principle:** Mathematical results determine which conclusions are justified. Where assumptions, derivations, or validation remain incomplete, the research remains open.
