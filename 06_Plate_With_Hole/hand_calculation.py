"""Day 06: hand calc for a finite-width plate with a central hole in tension.

Peterson curve fit (net-section basis) for d/W = 0.2, 0.4, 0.6, both K_t
definitions, and the peak stress the FEA should converge to.

Writes results/06_hand_calc.csv and figures/06_kt_hand_calc.png.

Functions down to sigma_max(): written by hand. Table, checks, CSV and plot
below them: written with AI assistance (Claude).
"""

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path

here = Path(__file__).parent
results = here / "results"

w = 100 #mm
t = 10 #mm
sigma_gross = 40 #MPa

d_w_ratios = [0.2,0.4,0.6]

def k_t_Peterson(d_w_ratio):
    '''
    Matches Finite Element results across 0.05 ≤ d/W ≤ 0.7 with 1.0% accuracy
    '''
    return 3.000 - 3.140*d_w_ratio + 3.6667*d_w_ratio**2 - 1.527*d_w_ratio**3

def k_t_gross(d_w_ratio):
    '''
    Gross stress concentration factor
    '''
    return k_t_Peterson(d_w_ratio)/(1-d_w_ratio)

def sigma_net(P,W,d,t):
    return P/(t*(W-d))

def sigma_max(P,W,d,t):
    d_w_ratio = d/W
    return sigma_net(P,W,d,t)*k_t_Peterson(d_w_ratio)


# ---- written with AI assistance (Claude) from here down ----

S_y = 250 #MPa, structural steel: the peak must stay below this for a linear model

# Peterson chart readings, net-section basis. Fill these in from the chart.
# Leave as None until read; the table and plot pick them up once filled.
kt_chart = {0.2: None, 0.4: None, 0.6: None}

P = sigma_gross*w*t #N, full plate
P_model = P/4 #N, on the 1/8 model (half the width x half the thickness)

## TABLE

rows = []
for d_w in d_w_ratios:
    d = w*d_w
    chart = np.nan if kt_chart[d_w] is None else kt_chart[d_w]
    rows.append({
        "d_W": d_w,
        "d_mm": d,
        "sigma_gross_MPa": sigma_gross,
        "sigma_net_MPa": sigma_net(P, w, d, t),
        "Kt_net_fit": k_t_Peterson(d_w),
        "Kt_gross_fit": k_t_gross(d_w),
        "sigma_max_MPa": sigma_max(P, w, d, t),
        "Kt_net_chart": chart,
        "fit_vs_chart_pct": 100*(k_t_Peterson(d_w) - chart)/chart,
    })
table = pd.DataFrame(rows)

print(f"P = {P/1e3:.0f} kN on the full plate, {P_model/1e3:.0f} kN on the 1/8 model")
print("Kt_net = sigma_max/sigma_net (Peterson basis), Kt_gross = sigma_max/sigma_gross\n")
print(table.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

## CHECKS

assert np.isclose(k_t_Peterson(0), 3.0) #Kirsch limit: infinite plate
assert np.allclose(table.Kt_gross_fit, table.sigma_max_MPa/sigma_gross) #two K_t, one peak stress
assert (table.sigma_max_MPa < S_y).all() #below yield, so linear elastic FEA is valid
assert np.allclose(table.sigma_max_MPa, [125.3, 148.9, 210.6], atol=0.1) #targets in the Day 06 plan
print("\nchecks passed")

## SAVING

results.mkdir(exist_ok=True)
(here / "figures").mkdir(exist_ok=True)
table.round(4).to_csv(results / "06_hand_calc.csv", index=False)

x = np.linspace(0, 0.7, 200)
fig, ax = plt.subplots(figsize=(8, 5.5))
ax.plot(x, k_t_Peterson(x), color="#2a78d6", lw=2, label=r"$K_{t,n} = \sigma_{max}/\sigma_{net}$  (Peterson fit)")
ax.plot(x, k_t_gross(x), color="#eb6834", lw=2, label=r"$K_{t,g} = \sigma_{max}/\sigma_{gross}$")
ax.axhline(3, color="#888888", lw=1, ls="--")
ax.annotate(r"Kirsch, infinite plate: $K_t$ = 3", (0.69, 3.08), ha="right", fontsize=9, color="#888888")

ax.vlines(table.d_W, table.Kt_net_fit, table.Kt_gross_fit, color="#888888", lw=1, ls=":")
ax.plot(table.d_W, table.Kt_net_fit, "o", color="#2a78d6")
ax.plot(table.d_W, table.Kt_gross_fit, "o", color="#eb6834")
for _, r in table.iterrows():
    ax.annotate(f"{r.Kt_net_fit:.2f}", (r.d_W, r.Kt_net_fit), textcoords="offset points",
                xytext=(0, -16), ha="center", fontsize=9, color="#2a78d6")
    ax.annotate(f"{r.Kt_gross_fit:.2f}", (r.d_W, r.Kt_gross_fit), textcoords="offset points",
                xytext=(0, 8), ha="center", fontsize=9, color="#eb6834")
    ax.annotate(rf"$\sigma_{{max}}$ = {r.sigma_max_MPa:.0f} MPa", (r.d_W, r.Kt_net_fit), textcoords="offset points",
                xytext=(0, -30), ha="center", fontsize=9, color="#333333")

chart = table.dropna(subset=["Kt_net_chart"])
if len(chart):
    ax.plot(chart.d_W, chart.Kt_net_chart, "s", mfc="none", mec="#333333", ms=8, label="Peterson chart reading")

ax.set_xlim(0, 0.7)
ax.set_ylim(1, 7.5)
ax.set_xlabel("d/W")
ax.set_ylabel(r"$K_t$")
ax.set_title(r"One peak stress, two $K_t$: always say which nominal stress you divided by")
ax.legend(frameon=False, loc="upper left", fontsize=9)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(here / "figures" / "06_kt_hand_calc.png", dpi=200)
