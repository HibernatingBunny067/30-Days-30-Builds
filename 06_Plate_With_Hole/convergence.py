"""Day 06: mesh convergence plot and Richardson estimate.

Reads results/06_results_table.csv (one row per Fusion study: d/W, mesh level,
element count, peak Normal XX at the hole edge) and plots peak sigma_xx against
element count for each d/W, with the Peterson target and, where there are three
or more meshes, a Richardson estimate of the converged value.

Writes figures/06_convergence.png.

"""

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path

here = Path(__file__).parent

w = 100 #mm
t = 10 #mm
sigma_gross = 40 #MPa
P = sigma_gross*w*t #N, full plate
r = 2 #refinement ratio: hole-face element size halves each level (4 -> 2 -> 1 mm)

def k_t_peterson(d_w):
    return 3.000 - 3.140*d_w + 3.6667*d_w**2 - 1.527*d_w**3

def richardson(s1, s2, s3, r):
    '''Observed order p and extrapolated value from three meshes, coarse -> fine.'''
    p = np.log((s2 - s1)/(s3 - s2))/np.log(r)
    return p, s3 + (s3 - s2)/(r**p - 1)

data = pd.read_csv(here / "results" / "06_results_table.csv").sort_values(["dW", "elements"])
colors = {0.2: "#2a78d6", 0.4: "#eb6834", 0.6: "#1a9e77"}

fig, ax = plt.subplots(figsize=(8, 5.5))
for d_w, g in data.groupby("dW"):
    c = colors.get(d_w, "#333333")
    s_net = P/(t*(w - w*d_w))
    target = k_t_peterson(d_w)*s_net

    ax.plot(g.elements, g.peak_sxx_MPa, "o-", color=c, lw=2, label=f"FEA, d/W = {d_w}")
    for _, row in g.iterrows():
        ax.annotate(f"{row.peak_sxx_MPa:.1f}", (row.elements, row.peak_sxx_MPa), textcoords="offset points",
                    xytext=(0, -16), ha="center", fontsize=9, color=c)
    ax.axhline(target, color=c, lw=1, ls="--")
    ax.axhspan(0.97*target, 1.03*target, color=c, alpha=0.08, lw=0) #pass band: within 3% of Peterson
    ax.annotate(f"Peterson fit {target:.1f} MPa", (g.elements.min(), target), textcoords="offset points",
                xytext=(0, 5), fontsize=9, color=c)

    print(f"d/W = {d_w}: Peterson sigma_max = {target:.2f} MPa (Kt_net = {k_t_peterson(d_w):.3f})")
    for _, row in g.iterrows():
        print(f"  {row.level:>7s} {row.elements:6d} elements  sigma_xx = {row.peak_sxx_MPa:7.3f} MPa"
              f"  Kt_net = {row.peak_sxx_MPa/s_net:.3f}  vs Peterson {100*(row.peak_sxx_MPa/target - 1):+.2f}%")

    if len(g) >= 3:
        s1, s2, s3 = g.peak_sxx_MPa.iloc[-3:]
        p, s_inf = richardson(s1, s2, s3, r)
        ax.axhline(s_inf, color=c, lw=1, ls=":")
        ax.annotate(f"Richardson {s_inf:.1f} MPa (p = {p:.1f})", (g.elements.max(), s_inf), textcoords="offset points",
                    xytext=(0, 8), ha="right", fontsize=9, color=c)
        print(f"  Richardson: p = {p:.2f}, sigma_inf = {s_inf:.3f} MPa, Kt_net = {s_inf/s_net:.3f}"
              f", last step changed {100*(s3/s2 - 1):+.2f}%")

ax.plot([], [], color="#888888", lw=1, ls="--", label="Peterson fit (shaded: ±3% pass band)")
ax.plot([], [], color="#888888", lw=1, ls=":", label="Richardson estimate")
ax.set_xscale("log")
ax.margins(x=0.08, y=0.25)
ax.set_xlabel("Elements (Fusion solid tetrahedra, 1/8 model)")
ax.set_ylabel(r"Peak $\sigma_{xx}$ at the hole edge (MPa)")
ax.set_title("Mesh convergence: peak stress rises and settles as the hole mesh is refined")
ax.legend(frameon=False, loc="lower right", fontsize=9)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
(here / "figures").mkdir(exist_ok=True)
fig.savefig(here / "figures" / "06_convergence.png", dpi=200)
