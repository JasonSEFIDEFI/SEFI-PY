# SEFI-PY | Mathematics and scientific computing

**The principal research and reproducibility repository · Jason Duran Dutton**

The objective is to understand what constrained mathematical models actually permit: viable geometry, persistent structures and the preservation and recovery of information. The work spans precise derivations, symbolic certificates, numerical experiments and educational software. Each investigation has its own assumptions.

[Programme overview](https://github.com/JasonSEFIDEFI/Research) · [Evidence register](https://github.com/JasonSEFIDEFI/Research/blob/main/EVIDENCE_REGISTER.md) · [Publication status](https://github.com/JasonSEFIDEFI/Research/blob/main/PUBLICATION_REGISTER.md)

## Choose an investigation

| Research track | Question | Start here |
|---|---|---|
| Quantum recovery | When can a logical unitary attain optimal recovery? | [Frozen model, figures and checks](https://github.com/JasonSEFIDEFI/SEFI-PY/tree/f437656f92f06d8948e1241a0b41bb075361ceab/research/quantum_recovery) · [Reproduction instructions](https://github.com/JasonSEFIDEFI/Research/blob/main/QUANTUM-RECOVERY.md) |
| Worldline foundations | Which trajectories can be compatible and geometrically realizable? | [Frozen December 1 checkpoint](https://github.com/JasonSEFIDEFI/SEFI-PY/blob/0f573a96e0842ef78ec21064ded28ec2c9f3242f/research/foundational_audit/CP098/CHECKPOINT_R29FB_2026-12-01.md) · [Research branch](https://github.com/JasonSEFIDEFI/SEFI-PY/tree/research/emergent-consciousness-math/research/foundational_audit/CP098) |
| Stability of switched systems | What uncertainty is compatible with stability for a specific model? | [Exact threshold certificate](https://github.com/JasonSEFIDEFI/SEFI-PY/blob/0f573a96e0842ef78ec21064ded28ec2c9f3242f/research/emergent_consciousness/math/README.md) |
| Localized fields | Which structures survive finite-domain tests, and where do obstructions arise? | [Vortex studies](research/2026-10-19/) · [Vortex Research Console](https://github.com/JasonSEFIDEFI/SEFI-PY/tree/main/SEFI-PY%20Evolution/sim/vortex_console) |
| Scientific software and education | How can others examine and reproduce the models? | [Double Slit Explorer](https://github.com/JasonSEFIDEFI/SEFI-PY/tree/main/SEFI-PY%20Evolution/sim/double_slit_explorer) · [Calibration workbench](https://github.com/JasonSEFIDEFI/SEFI-PY/tree/main/SEFI-PY%20Evolution/research/calibration_workbench) |

## Quantum recovery

<p align="center"><img src="https://raw.githubusercontent.com/JasonSEFIDEFI/Research/54994877645af3b1de3e001b54b78e431ac64ea3/assets/geometry-aware-qec/qec-displacement-surfaces.webp" alt="Conditional force labels on the prescribed displacement surfaces" width="800"></p>

*Model-based mathematical surfaces from the newest perspective; the saddle describes prescribed displacements, not a newly established physical field.*


<p align="center"><img src="https://raw.githubusercontent.com/JasonSEFIDEFI/SEFI-PY/f437656f92f06d8948e1241a0b41bb075361ceab/research/quantum_recovery/figures/manuscript/FIG02_residual_channel.png" alt="Residual quantum channel in conditional oscillator dynamics" width="800"></p>


*Conditional oscillator dynamics generates a specific residual channel. The separate quantum-recovery branch holds the exact certificates and numerical convergence checks.*

For a constructed four-dimensional example, general recovery achieves entanglement fidelity 9/32; every logical unitary is strictly below 1799/6400. The gap exceeds 1/6400. The result is model-specific, not a high-fidelity memory or hardware advantage. [Verification guide](https://github.com/JasonSEFIDEFI/Research/blob/main/QUANTUM-RECOVERY.md).

<p align="center"><img src="https://upload.wikimedia.org/wikipedia/commons/4/45/Wigner_function_of_simple_harmonic_oscillator.png" alt="Wigner functions of harmonic oscillator number states n=0,1,2,5,10,20" width="780"></p>

*Background illustration: harmonic-oscillator number-state Wigner functions, by [Cosmia Nebula](https://commons.wikimedia.org/wiki/File:Wigner_function_of_simple_harmonic_oscillator.png), [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), unmodified. Not a SEFI result.*

The oscillator's phase-space structure motivates one part of the current study; the background illustration does not verify the new result.

## Current mathematical frontier — December 2, 2026

Can geometry, distinguishable entities and interactions emerge from a minimally constrained mathematical structure? The current investigation tests a specific constrained worldline Hamiltonian, rather than assuming the answer.

| Result | Status |
| --- | --- |
| Conditional canonical reconstruction and Lorentz covariance | Public computational milestone; formal proof review remains |
| Higher-order compatibility obstruction | Exact local development certificate |
| Reflection-fixed elimination | 25 rational slices excluded; 20 positive-N candidates require negative gamma |
| Continuous recovered branch | gamma = −K, inadmissible for K > 0; completeness open |

[Public December 1 milestone](https://github.com/JasonSEFIDEFI/SEFI-PY/blob/0f573a96e0842ef78ec21064ded28ec2c9f3242f/research/foundational_audit/CP098/CHECKPOINT_R29FB_2026-12-01.md) · [Foundational audit](https://github.com/JasonSEFIDEFI/SEFI-PY/tree/research/emergent-consciousness-math/research/foundational_audit/CP098)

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

This certifies branch containment, not exhaustion of all solutions. The development evidence through FQ is awaiting consolidated public deposit and isolated reproduction. FR is in progress: separate gamma = 0 from gamma > 0 with d = 0, retaining exceptional coefficients through division-free elimination.

### Where we have been and where we are going

Early geometric hypotheses led to classical field simulations, stability analysis, exact constrained Hamiltonian reduction, Gram realizability and higher-order obstruction certificates. The next objective is a complete admissible-state classification and a rigorous persistent-existence or nonexistence result. The stabilization upper bound remains open. The current model assumes a Minkowski background; emergence of spacetime itself and physical particle identification are not established.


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


## Earlier computational and educational projects

<p align="center"><img src="https://raw.githubusercontent.com/JasonSEFIDEFI/SEFI-PY/7049c598b657405b3530e1eb14c1abd05f7aa232/research/2026-10-19/vortex-comparison/dispersion-comparison.png" alt="Dispersion comparison for two specified scalar field backgrounds" width="700"></p>

*Calculated background response in a restricted scalar-field model; not evidence of universal geometry.*

- [Evolution directory](SEFI-PY%20Evolution/) — apps and exploratory projects, including local run guides.
- [Python implementation](SEFI-PY/) — historical modeling engine and benchmarks.
- [October 18 research](research/2026-10-18/) — earlier coupling and dynamics.
- [Archived nested QEC notes](SEFI%20QEC%20Stack/) — prefer the [standalone QEC repository](https://github.com/JasonSEFIDEFI/SEFI_QEC_Stack) for reference code.
- [Graphical abstracts](https://github.com/JasonSEFIDEFI/SEFI-Manuscripts/tree/main/media/video-abstracts).

Use a fresh isolated Python environment and the instructions for the precise project and revision. An older platform-specific virtual environment is tracked in the repository; it is not a portable environment. The frozen quantum recovery ZIP and portable guide offer the most direct first reproduction. Software verification and mathematical proof are different from experimental validation.

---
[Previous README (Git history)](https://github.com/JasonSEFIDEFI/SEFI-PY/blob/7049c598b657405b3530e1eb14c1abd05f7aa232/README.md) · [Research programme](https://github.com/JasonSEFIDEFI/Research)

## Rights and attribution

See the existing [research license](LICENSE); commercial use requires prior written permission. Linked images and dependencies retain their specific terms. [Rights, image credits and licensing](https://github.com/JasonSEFIDEFI/Research/blob/main/RIGHTS_AND_LICENSING.md).

<!-- RESEARCH-STATUS-BEGIN -->

## Current Research Direction

**Updated: December 25, 2026**

### Central Research Objective

Develop a mathematical framework that determines what quantum
noise information is necessary for recovery, how to obtain that
information economically, and how to use it to achieve a specified
computational reliability at minimum cost.

### Scientific Programme

The research investigates the relationships between:

- Underlying field dynamics and observable quantum noise.
- Geometry, information, and quantum coherence.
- Noise characterization and recovery-relevant information.
- Geometry-aware quantum information protection.
- Computational reliability and resource optimization.

The programme seeks to understand the structures and interactions
that produce noise before attempting to correct their effects.

### Research Status

Checkpoints QN001–QN100 constitute the current public research archive.

Subsequent mathematical investigations are undergoing private
manuscript preparation and internal verification.

Exact mathematical results, model-dependent conclusions,
physical hypotheses, and experimental validation are distinguished
throughout the research programme.

### Quantum Information Technology (QIT)

The associated educational initiative emphasizes geometric
reasoning, mathematical foundations, information, and rigorous
computational verification.

**Teach a way of thinking, not a theory to believe.**

<!-- RESEARCH-STATUS-END -->
