from pathlib import Path
from itertools import product, combinations
import subprocess
import sys
import re

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent.parent / "figures/manuscript"
OUT.mkdir(parents=True, exist_ok=True)

BLUE = "#356D9B"
GREEN = "#238579"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 600,
    "figure.facecolor": "white"
})

def save(fig, name):
    for ext in ["pdf", "svg", "png"]:
        fig.savefig(
            OUT / f"{name}.{ext}",
            bbox_inches="tight"
        )
    plt.close(fig)
    print("Generated:", name)

# Figure 3: geometric symmetry

rect = np.array([
    [0,0], [1,0], [0,1], [1,1]
])

asym = np.array([
    [0,0], [1,0], [0,1], [2,2]
])

fig, axes = plt.subplots(
    1, 2, figsize=(7.2,3.4),
    constrained_layout=True
)

for ax, pts, color, title in zip(
    axes,
    [rect, asym],
    [GREEN, BLUE],
    ["(a) Rectangular labels",
     "(b) Asymmetric labels"]
):
    ax.scatter(
        pts[:,0], pts[:,1],
        s=65, color=color, zorder=3
    )

    for j,(x,y) in enumerate(pts):
        ax.annotate(
            str(j), (x,y),
            xytext=(7,7),
            textcoords="offset points"
        )

    for b,c in [(0,3),(1,2)]:
        pair = pts[[b,c]]
        ax.plot(
            pair[:,0], pair[:,1],
            "--", color=color, alpha=.7
        )

        midpoint = pair.mean(axis=0)
        ax.scatter(
            *midpoint, marker="x",
            color="black", s=35
        )

    ax.set(
        xlabel=r"$n_1$",
        ylabel=r"$n_2$",
        title=title,
        xlim=(-.25,2.3),
        ylim=(-.25,2.3),
        aspect="equal"
    )
    ax.set_xticks([0,1,2])
    ax.set_yticks([0,1,2])
    ax.grid(alpha=.15)

save(fig, "FIG03_geometry_symmetry")

# Figure 4: exact witness probability distribution

B = np.array([
    [1,0], [0,1],
    [1,1], [1,1j]
], dtype=complex)

B[2:] /= np.sqrt(2)

P = B @ np.linalg.inv(B.conj().T @ B) @ B.conj().T
G = np.eye(4) + .25*(P-np.diag(np.diag(P)))

W = np.zeros((8,8))
reconstructed = np.zeros((4,4),complex)

for k in product(range(8),repeat=2):
    u = np.exp(
        2j*np.pi*(asym @ np.array(k))/8
    )

    w = (
        1+2*sum(
            (G[b,c]*u[b].conjugate()*u[c]).real
            for b,c in combinations(range(4),2)
        )
    )/64

    W[k] = w
    reconstructed += w*np.outer(u,u.conj())

assert np.all(W > 0)
assert abs(W.sum()-1) < 1e-12
assert np.max(abs(reconstructed-G)) < 1e-12

fig, axes = plt.subplots(
    1,3,figsize=(9.2,3.2),
    constrained_layout=True
)

im = axes[0].imshow(
    W.T, origin="lower", cmap="viridis"
)
axes[0].set(
    title="(a) Momentum probabilities",
    xlabel=r"$k_1$", ylabel=r"$k_2$"
)
fig.colorbar(im,ax=axes[0],shrink=.75)

for ax, matrix, title in [
    (axes[1],G.real,"(b) Real residual matrix"),
    (axes[2],G.imag,"(c) Imaginary residual matrix")
]:
    im = ax.imshow(
        matrix, cmap="RdBu_r",
        vmin=-1,vmax=1
    )

    for b,c in product(range(4),repeat=2):
        val = matrix[b,c]
        ax.text(
            c,b,f"{val:.3f}",
            ha="center",va="center",
            fontsize=8,
            color="white" if abs(val)>.6 else "black"
        )

    ax.set(
        title=title,
        xlabel="Logical label",
        ylabel="Logical label"
    )
    ax.set_xticks(range(4))
    ax.set_yticks(range(4))

fig.colorbar(im,ax=axes[1:],shrink=.75)

save(fig, "FIG04_momentum_synthesis")

# Figure 5: rerun the verified oscillator experiment
# rather than manually transcribing numerical data.

script = Path(__file__).with_name("verify_oscillator.py")

output = subprocess.check_output(
    [sys.executable,str(script)],
    text=True
)

assert "AQS-010D: PASS" in output

pattern = (
    r"Cutoff=\s*(\d+)\s+"
    r"Gram error=([\d.eE+-]+)\s+"
    r"Fidelity=([\d.eE+-]+)\s+"
    r"Fidelity error=([\d.eE+-]+)"
)

rows = np.array([
    [float(v) for v in row]
    for row in re.findall(pattern,output)
])

assert rows.shape == (6,4)

fig, ax = plt.subplots(
    figsize=(5.5,3.7),
    constrained_layout=True
)

ax.semilogy(
    rows[:,0],rows[:,1],
    "o-",color=BLUE,
    label="Maximum Gram error"
)

ax.semilogy(
    rows[:,0],rows[:,3],
    "s-",color=GREEN,
    label="Entanglement fidelity error"
)

ax.axhline(
    1e-8,color="gray",
    linestyle="--",
    label="Acceptance tolerance"
)

ax.set(
    xlabel="Fock cutoff per mode",
    ylabel="Absolute numerical error"
)

ax.set_xticks(rows[:,0])
ax.grid(alpha=.2)
ax.legend(frameon=False)

save(fig,"FIG05_oscillator_convergence")

np.savetxt(
    OUT/"oscillator_convergence.csv",
    rows,delimiter=",",
    header="cutoff,gram_error,fidelity,fidelity_error",
    comments=""
)

np.savetxt(
    OUT/"momentum_probabilities.csv",
    W,delimiter=","
)

print("AQS-011A: PASS")
