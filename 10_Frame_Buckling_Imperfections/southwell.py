"""Southwell plot: recover P_cr from load-deflection data that never reaches it."""
import numpy as np
import matplotlib.pyplot as plt
from imperfect_column import run_three


def southwell_fit(P, delta):
    """Fit delta/P = delta/P_cr + e0/P_cr. Returns (P_cr, e0)."""
    slope, intercept = np.polyfit(delta, delta/P, 1)
    return 1/slope, intercept/slope


if __name__ == "__main__":
    cols = run_three()
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    rows = []
    for ax, c in zip(axes, cols):
        col = c["col"]
        P = np.linspace(0.5, 0.9, 9)*col.P_cr              # a "test" stopped at 0.9 P_cr
        delta = np.array([col.tip_extra(p) for p in P])     # ADDITIONAL deflection, not total
        Pcr_sw, e0_sw = southwell_fit(P, delta)
        # the common mistake: using total deflection keeps the slope but shifts the intercept
        Pcr_tot, e0_tot = southwell_fit(P, delta + col.e0)
        rows.append((c["L"], col.P_cr, Pcr_sw, e0_sw, col.e0, e0_tot))
        print(f"L = {c['L']*1e3:.0f} mm: Southwell P_cr = {Pcr_sw/1e3:.3f} kN (eigenvalue {col.P_cr/1e3:.3f} kN), "
              f"e0 = {e0_sw*1e3:.3f} mm (true {col.e0*1e3:.3f}); with total deflection: "
              f"P_cr {Pcr_tot/1e3:.3f} kN, e0 {e0_tot*1e3:.3f} mm")
        assert abs(Pcr_sw/col.P_cr - 1) < 2e-3 and abs(e0_sw/col.e0 - 1) < 1e-2

        d_line = np.linspace(-e0_sw, delta.max()*1.05, 50)
        ax.plot(delta*1e3, delta/P*1e6, "o", label="code, 0.5–0.9 $P_{cr}$")
        ax.plot(d_line*1e3, (d_line + e0_sw)/Pcr_sw*1e6, "k-", lw=1,
                label=f"fit: $P_{{cr}}$ = {Pcr_sw/1e3:.2f} kN")
        ax.plot(-e0_sw*1e3, 0, "kx", ms=9, label=f"x-intercept: $e_0$ = {e0_sw*1e3:.2f} mm")
        ax.axhline(0, color="0.6", lw=0.8)
        ax.axvline(0, color="0.6", lw=0.8)
        ax.set_xlabel("additional tip deflection δ (mm)")
        ax.set_ylabel("δ / P (mm per kN)")
        ax.set_title(f"L = {c['L']*1e3:.0f} mm  (eigenvalue {col.P_cr/1e3:.2f} kN)", fontsize=10)
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    fig.suptitle("Southwell plot: slope = 1/$P_{cr}$, x-intercept = −$e_0$")
    fig.tight_layout()
    fig.savefig("figures/10_southwell.png", dpi=160)
    np.savetxt("results/10_southwell.csv", np.array(rows), delimiter=",",
               header="L_m,Pcr_eigen_N,Pcr_southwell_N,e0_southwell_m,e0_true_m,e0_from_total_deflection_m",
               comments="")
    print("wrote figures/10_southwell.png, results/10_southwell.csv\nAll Southwell checks passed.")
