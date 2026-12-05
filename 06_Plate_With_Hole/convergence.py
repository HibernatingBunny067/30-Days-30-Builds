"""Day 06: mesh convergence, Richardson estimates and the FEA vs Peterson comparison.

Reads results/06_results_table.csv (one row per Fusion study: d/W, mesh level,
element count, peak Normal XX at the hole edge).

For each d/W: the change between meshes, a Richardson estimate of the converged
peak (three meshes, refinement ratio 2 on the hole face), and K_t on both the
net and gross sections against the Peterson curve fit.

Writes
    results/06_kt_summary.csv     one row per d/W (fine mesh + Richardson)
    figures/06_convergence.png    peak sigma_xx / Peterson against element count
    figures/06_kt_vs_dW.png       FEA K_t against the Peterson curve, both definitions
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
r = 2 #refinement ratio: hole-face element size halves each level (r/5 -> r/10 -> r/20)
tolerance = {0.2: 3.0, 0.4: 3.0, 0.6: 5.0} #% pass band against Peterson, from the Day 06 plan

def k_t_peterson(d_w):
    return 3.000 - 3.140*d_w + 3.6667*d_w**2 - 1.527*d_w**3

def richardson(s1, s2, s3, r):
    '''Observed order p and extrapolated value from three meshes, coarse -> fine.'''
    p = np.log((s2 - s1)/(s3 - s2))/np.log(r)
    return p, s3 + (s3 - s2)/(r**p - 1)

data = pd.read_csv(here / "results" / "06_results_table.csv").sort_values(["dW", "elements"])
colors = {0.2: "#2a78d6", 0.4: "#eb6834", 0.6: "#1a9e77"}

## CONVERGENCE

summary = []
fig, ax = plt.subplots(figsize=(8, 5.5))
ax.axhspan(0.95, 1.05, color="#888888", alpha=0.07, lw=0)
ax.axhspan(0.97, 1.03, color="#888888", alpha=0.10, lw=0)
ax.axhline(1.0, color="#888888", lw=1, ls="--")
ax.annotate("Peterson fit", (1, 1.0), xycoords=("axes fraction", "data"), textcoords="offset points",
            xytext=(-4, 4), ha="right", fontsize=9, color="#888888")

for d_w, g in data.groupby("dW"):
    c = colors.get(d_w, "#333333")
    s_net = P/(t*(w - w*d_w))
    target = k_t_peterson(d_w)*s_net
    s = g.peak_sxx_MPa.to_numpy()

    ax.plot(g.elements, s/target, "o-", color=c, lw=2, label=f"d/W = {d_w}  (t/d = {t/(w*d_w):.2f})")
    for n, v in zip(g.elements, s):
        ax.annotate(f"{v:.1f}", (n, v/target), textcoords="offset points", xytext=(0, -15),
                    ha="center", fontsize=8, color=c)

    print(f"d/W = {d_w}: sigma_net = {s_net:.2f} MPa, Peterson sigma_max = {target:.2f} MPa (Kt_net = {k_t_peterson(d_w):.3f})")
    prev = None
    for row in g.itertuples():
        change = "" if prev is None else f"  change {100*(row.peak_sxx_MPa/prev - 1):+.2f}%"
        print(f"  {row.level:>7s} {row.elements:6d} elements  sigma_xx = {row.peak_sxx_MPa:7.3f} MPa"
              f"  Kt_net = {row.peak_sxx_MPa/s_net:.3f}  vs Peterson {100*(row.peak_sxx_MPa/target - 1):+.2f}%{change}")
        prev = row.peak_sxx_MPa

    p, s_inf = (np.nan, np.nan)
    if len(s) >= 3:
        p, s_inf = richardson(*s[-3:], r)
        ax.hlines(s_inf/target, g.elements.min(), g.elements.max(), color=c, lw=1, ls=":")
        print(f"  Richardson: p = {p:.2f}, sigma_inf = {s_inf:.3f} MPa ({100*(s_inf/s[-1] - 1):+.2f}% from the fine mesh)")

    gap = 100*(s[-1]/target - 1)
    summary.append({
        "dW": d_w,
        "t_over_d": t/(w*d_w),
        "elements_fine": g.elements.iloc[-1],
        "last_change_pct": 100*(s[-1]/s[-2] - 1),
        "sigma_net_MPa": s_net,
        "sigma_max_peterson_MPa": target,
        "sigma_max_fea_MPa": s[-1],
        "sigma_richardson_MPa": s_inf,
        "richardson_p": p,
        "Kt_net_peterson": k_t_peterson(d_w),
        "Kt_net_fea": s[-1]/s_net,
        "Kt_gross_peterson": k_t_peterson(d_w)/(1 - d_w),
        "Kt_gross_fea": s[-1]/sigma_gross,
        "fea_vs_peterson_pct": gap,
        "tolerance_pct": tolerance.get(d_w, 3.0),
        "pass": abs(gap) <= tolerance.get(d_w, 3.0),
    })

ax.plot([], [], color="#888888", lw=1, ls=":", label="Richardson estimate")
ax.annotate("±3%", (0, 1.03), xycoords=("axes fraction", "data"), textcoords="offset points",
            xytext=(4, -11), fontsize=8, color="#888888")
ax.annotate("±5%", (0, 1.05), xycoords=("axes fraction", "data"), textcoords="offset points",
            xytext=(4, -11), fontsize=8, color="#888888")
ax.set_xscale("log")
ax.set_ylim(0.94, 1.07)
ax.set_xlabel("Elements (Fusion solid tetrahedra, 1/8 model)")
ax.set_ylabel(r"Peak $\sigma_{xx}$ / Peterson $\sigma_{max}$")
ax.set_title("Peak stress settles within 0.5% by the finest mesh (labels: peak σxx in MPa)")
ax.legend(frameon=False, loc="lower right", fontsize=9)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
(here / "figures").mkdir(exist_ok=True)
fig.savefig(here / "figures" / "06_convergence.png", dpi=200)

summary = pd.DataFrame(summary)
print()
print(summary[["dW", "t_over_d", "last_change_pct", "sigma_max_peterson_MPa", "sigma_max_fea_MPa",
               "Kt_net_peterson", "Kt_net_fea", "Kt_gross_fea", "fea_vs_peterson_pct", "pass"]]
      .to_string(index=False, float_format=lambda v: f"{v:.3f}"))
summary.round(4).to_csv(here / "results" / "06_kt_summary.csv", index=False)

## CHECKS

assert (data.groupby("dW").peak_sxx_MPa.apply(lambda s: s.is_monotonic_increasing)).all() #converges from below
assert (summary.last_change_pct.abs() < 2).all() #convergence criterion from the Day 06 plan
assert np.allclose(summary.Kt_gross_fea, summary.Kt_net_fea/(1 - summary.dW)) #two K_t, one peak stress
print("\nchecks passed")

## K_t AGAINST d/W

x = np.linspace(0, 0.7, 200)
fig, ax = plt.subplots(figsize=(8, 5.5))
ax.plot(x, k_t_peterson(x), color="#2a78d6", lw=2, label=r"Peterson fit, $K_{t,n} = \sigma_{max}/\sigma_{net}$")
ax.plot(x, k_t_peterson(x)/(1 - x), color="#eb6834", lw=2, label=r"Peterson fit, $K_{t,g} = \sigma_{max}/\sigma_{gross}$")
ax.plot(summary.dW, summary.Kt_net_fea, "o", mfc="white", mec="#2a78d6", mew=2, ms=8, label="FEA, fine mesh")
ax.plot(summary.dW, summary.Kt_gross_fea, "o", mfc="white", mec="#eb6834", mew=2, ms=8)
ax.axhline(3, color="#888888", lw=1, ls="--")
ax.annotate(r"Kirsch, infinite plate: $K_t$ = 3", (0.69, 3.08), ha="right", fontsize=9, color="#888888")
for row in summary.itertuples():
    ax.annotate(f"{row.Kt_net_fea:.2f} ({row.fea_vs_peterson_pct:+.1f}%)", (row.dW, row.Kt_net_fea),
                textcoords="offset points", xytext=(0, -18), ha="center", fontsize=9, color="#2a78d6")
    ax.annotate(f"{row.Kt_gross_fea:.2f}", (row.dW, row.Kt_gross_fea), textcoords="offset points",
                xytext=(0, 9), ha="center", fontsize=9, color="#eb6834")
ax.set_xlim(0, 0.7)
ax.set_ylim(1, 7.5)
ax.set_xlabel("d/W")
ax.set_ylabel(r"$K_t$")
ax.set_title(r"FEA against Peterson: same peak stress, two $K_t$")
ax.legend(frameon=False, loc="upper left", fontsize=9)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(here / "figures" / "06_kt_vs_dW.png", dpi=200)
