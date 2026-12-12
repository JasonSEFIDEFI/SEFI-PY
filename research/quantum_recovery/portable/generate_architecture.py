from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

OUT = Path("figures/manuscript")
OUT.mkdir(parents=True, exist_ok=True)

BLUE = "#356D9B"
GREEN = "#238579"
GRAY = "#64748B"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 600
})

def save(fig, name):
    for ext in ("pdf", "svg", "png"):
        fig.savefig(
            OUT / f"{name}.{ext}",
            bbox_inches="tight",
            facecolor="white"
        )
    plt.close(fig)
    print("Generated:", name)

# FIGURE 1
# Dimensionless model:
# h_Z = x^2-y^2
# h_B = -2*sqrt(2)*J0-x^2-y^2

J0 = 0.1

x = np.linspace(-1.5,1.5,100)
y = np.linspace(-1.5,1.5,100)
X,Y = np.meshgrid(x,y)

Z = X**2-Y**2
H = -2*np.sqrt(2)*J0-X**2-Y**2

labels = np.sqrt(np.array([
    [0,0], [1,0], [0,1], [2,2]
],dtype=float))

lx,ly = labels.T

fig = plt.figure(figsize=(10,4.5))

for i, surface, values, color, title, zlabel in [
    (1,Z,lx**2-ly**2,BLUE,
     "(a) Saddle displacement",r"$h_Z$"),
    (2,H,-2*np.sqrt(2)*J0-lx**2-ly**2,GREEN,
     "(b) Companion displacement",r"$h_B$")
]:
    ax = fig.add_subplot(1,2,i,projection="3d")

    ax.plot_surface(
        X,Y,surface,
        color=color,alpha=.35,
        linewidth=0
    )

    ax.plot_wireframe(
        X,Y,surface,
        rstride=10,cstride=10,
        color=color,alpha=.45,
        linewidth=.5
    )

    ax.scatter(
        lx,ly,values,
        color="black",s=30,
        depthshade=False
    )

    for j,(a,b,c) in enumerate(
        zip(lx,ly,values)
    ):
        ax.text(a,b,c+.15,str(j),fontsize=9)

    ax.set(
        xlabel=r"$x$",
        ylabel=r"$y$",
        zlabel=zlabel,
        title=title
    )

    ax.view_init(elev=26,azim=-55)
    ax.set_box_aspect((1,1,.8))

fig.subplots_adjust(wspace=.15)

save(fig,"FIG01_geometric_architecture")

# FIGURE 2
# Quantum channel construction

fig,ax = plt.subplots(figsize=(10,5))
ax.set_xlim(0,10)
ax.set_ylim(0,5)
ax.axis("off")

def box(x,y,w,h,title,formula,color):
    patch = FancyBboxPatch(
        (x,y),w,h,
        boxstyle="round,pad=0.04",
        facecolor=color,
        edgecolor=color,
        alpha=.12
    )
    ax.add_patch(patch)

    ax.text(
        x+w/2,y+h*.68,title,
        ha="center",va="center",
        fontsize=10,fontweight="bold"
    )
    ax.text(
        x+w/2,y+h*.29,formula,
        ha="center",va="center",
        fontsize=11
    )

def arrow(x1,y1,x2,y2):
    ax.annotate(
        "",xy=(x2,y2),xytext=(x1,y1),
        arrowprops=dict(
            arrowstyle="->",
            color=GRAY,lw=1.5
        )
    )

box(.2,3.5,1.65,1,
    "Input",r"$\rho\otimes|g\rangle\langle g|$",GRAY)

box(2.2,3.5,1.65,1,
    "Encoding",r"$E$",BLUE)

box(4.2,3.5,1.65,1,
    "Disturbance",r"$W_k$",GRAY)

box(6.2,3.5,1.65,1,
    "Inverse evolution",r"$E^\dagger$",BLUE)

box(8.2,3.5,1.65,1,
    "Auxiliary trace",r"$\mathrm{Tr}_A$",GRAY)

for a,b in [
    (1.85,2.2),(3.85,4.2),
    (5.85,6.2),(7.85,8.2)
]:
    arrow(a,4,b,4)

box(1.0,1.75,3.5,1,
    "Conditional residual states",
    r"$|\chi_{b,k}\rangle=E_b^\dagger W_kE_b|g\rangle$",
    BLUE)

box(5.5,1.75,3.5,1,
    "Residual correlation matrix",
    r"$\Gamma_{bc}=\sum_k w_k"
    r"\langle\chi_{c,k}|\chi_{b,k}\rangle$",
    GREEN)

arrow(7.025,3.5,2.75,2.75)
arrow(4.5,2.25,5.5,2.25)

box(3.1,.2,3.8,.95,
    "Logical recovery",
    r"$\mathcal{R}(\rho\circ\Gamma)$",
    GREEN)

arrow(9.025,3.5,7.25,2.75)
arrow(7.25,1.75,5,1.15)

ax.text(
    5,4.85,
    "Geometry-dependent quantum information recovery",
    ha="center",fontsize=13,fontweight="bold"
)

save(fig,"FIG02_residual_channel")

print("AQS-011B: PASS")
