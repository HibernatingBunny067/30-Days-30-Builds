"""Crooked fixed-free columns: second-order load-deflection, base stress and first-yield load."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from beamcol2d import second_order
from column_convergence import column_pcr
from hand_calc import (A_COL, I_COL, C_OUT, R_GYR, SY, LENGTHS, K_FIXED_FREE, IMPERF_RATIO,
                       euler, perry_robertson, amplification)

N_EL = 16


class CrookedColumn:
    """Fixed-free column of length L with an initial bow w0(x) = e0 (1 - cos(pi x / 2L))."""

    def __init__(self, L, e0, n=N_EL):
        self.L, self.e0 = L, e0
        lam, modes, (nodes, elems, K, KG1, fixed, top) = column_pcr(L, n, "fixed-free")
        self.P_cr = lam[0]                       # FE buckling load (KG1 is for a 1 N load)
        self.K, self.KG1, self.fixed, self.top = K, KG1, fixed, top
        x = np.array([p[0] for p in nodes])
        k = np.pi/(2*L)
        self.w0 = np.zeros(K.shape[0])
        self.w0[1::3] = e0*(1 - np.cos(k*x))    # sideways offset at each node
        self.w0[2::3] = e0*k*np.sin(k*x)         # its slope (the rotation DOF)

    def tip_extra(self, P):
        """Additional tip deflection delta under load P (on top of the initial e0)."""
        if P == 0:
            return 0.0
        w = second_order(self.K, self.KG1, P, self.w0, self.fixed)
        return w[3*self.top + 1]

    def base_stress(self, P):
        """Peak compressive stress at the base: P/A + M c / I with M = P * (total tip offset)."""
        M = P*(self.e0 + self.tip_extra(P))
        return P/A_COL + M*C_OUT/I_COL

    def first_yield(self):
        return brentq(lambda P: self.base_stress(P) - SY, 1.0, 0.999*self.P_cr, xtol=1e-6)


def run_three():
    out = []
    for L in LENGTHS:
        Le = K_FIXED_FREE*L
        col = CrookedColumn(L, IMPERF_RATIO*Le)
        Py_fe = col.first_yield()
        out.append(dict(L=L, Le=Le, slender=Le/R_GYR, e0=col.e0, P_cr=col.P_cr, PE=euler(Le),
                        P_yield=Py_fe, P_PR=perry_robertson(Le, col.e0), col=col))
    return out


if __name__ == "__main__":
    cols = run_three()
    print(f"{'L mm':>5} {'Le/r':>5} {'e0 mm':>6} {'Pcr FE kN':>10} {'first yield FE':>15} {'Perry-Robertson':>16} {'gap %':>7} {'P/PE':>6}")
    for c in cols:
        gap = 100*(c["P_yield"] - c["P_PR"])/c["P_PR"]
        print(f"{c['L']*1e3:5.0f} {c['slender']:5.0f} {c['e0']*1e3:6.2f} {c['P_cr']/1e3:10.2f} "
              f"{c['P_yield']/1e3:15.2f} {c['P_PR']/1e3:16.2f} {gap:7.3f} {c['P_yield']/c['PE']:6.3f}")
        assert abs(gap) < 0.1                      # code and Perry-Robertson are the same theory

    # amplification check on the 500 mm column: total tip = e0 / (1 - P/PE)
    c = cols[2]["col"]
    for frac in [0.25, 0.5, 0.8, 0.95]:
        P = frac*c.P_cr
        tot = c.e0 + c.tip_extra(P)
        assert abs(tot/(c.e0*amplification(P, c.P_cr)) - 1) < 1e-3, (frac, tot)
    # base moment from the reaction (fixed rotation DOF) equals P * total tip offset
    P = 0.6*c.P_cr
    w = second_order(c.K, c.KG1, P, c.w0, c.fixed)
    R = (c.K - P*c.KG1) @ w - P*(c.KG1 @ c.w0)
    assert abs(abs(R[2]) - P*(c.e0 + w[3*c.top + 1]))/(P*c.e0) < 2e-3
    print("amplification 1/(1 - P/PE) and base-moment equilibrium checks passed")

    # sensitivity: Le/r = 100 column with three bow sizes
    print("\nSensitivity, L = 250 mm (Le/r = 100):")
    sens = []
    for ratio in [1/2000, 1/1000, 1/500]:
        Le = K_FIXED_FREE*0.250
        col = CrookedColumn(0.250, ratio*Le)
        Pf = col.first_yield()
        sens.append((ratio, col.e0, Pf, perry_robertson(Le, col.e0)))
        print(f"  e0 = Le/{1/ratio:.0f} = {col.e0*1e3:.2f} mm: first yield {Pf/1e3:.2f} kN "
              f"({100*Pf/euler(Le):.0f}% of Euler)")

    # CSVs
    with open("results/10_imperfect_columns.csv", "w", newline="") as f:
        w_ = csv.writer(f)
        w_.writerow(["L_m", "Le_over_r", "e0_m", "Pcr_FE_N", "Euler_N", "first_yield_FE_N", "Perry_Robertson_N"])
        for c_ in cols:
            w_.writerow([c_["L"], c_["slender"], c_["e0"], c_["P_cr"], c_["PE"], c_["P_yield"], c_["P_PR"]])
    with open("results/10_sensitivity.csv", "w", newline="") as f:
        w_ = csv.writer(f)
        w_.writerow(["e0_over_Le", "e0_m", "first_yield_FE_N", "Perry_Robertson_N"])
        w_.writerows(sens)

    # load-deflection and base stress plots
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6))
    r = np.linspace(0, 0.95, 200)
    for i, c_ in enumerate(cols):
        col = c_["col"]
        Ps = np.linspace(0, 0.95, 39)*col.P_cr
        tot = np.array([col.e0 + col.tip_extra(P) for P in Ps])
        lab = f"L = {c_['L']*1e3:.0f} mm, $e_0$ = {col.e0*1e3:.2f} mm"
        ax1.plot(tot*1e3, Ps/col.P_cr, f"C{i}o", ms=4, label=lab + " (code)")
        ax1.plot(col.e0*1e3/(1 - r), r, f"C{i}-", lw=1)
        sig = np.array([col.base_stress(P) for P in Ps])/1e6
        ax2.plot(Ps/col.P_cr, sig, f"C{i}-", lw=2, label=f"L = {c_['L']*1e3:.0f} mm (Le/r = {c_['slender']:.0f})")
        ax2.plot(c_["P_yield"]/col.P_cr, SY/1e6, f"C{i}*", ms=14, mec="k")
    ax1.plot([], [], "k-", lw=1, label="theory $e_0/(1-P/P_{cr})$")
    ax1.set_xscale("log")
    ax1.set_xlabel("total tip offset (mm)")
    ax1.set_ylabel("$P / P_{cr}$")
    ax1.set_title("A tiny bow grows without limit near $P_{cr}$")
    ax1.legend(fontsize=8, loc="lower right")
    ax1.grid(alpha=0.3, which="both")
    ax2.axhline(SY/1e6, color="k", ls="--", lw=1)
    ax2.text(0.02, SY/1e6 + 10, "yield 250 MPa", fontsize=9)
    ax2.set_xlabel("$P / P_{cr}$")
    ax2.set_ylabel("peak stress at the base (MPa)")
    ax2.set_ylim(0, 600)
    ax2.set_xlim(0, 1)
    ax2.set_title("First yield (★): stocky columns yield long before $P_{cr}$")
    ax2.legend(fontsize=8, loc="upper left")
    ax2.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig("figures/10_load_deflection.png", dpi=160)
    print("\nwrote figures/10_load_deflection.png, results/10_imperfect_columns.csv, results/10_sensitivity.csv")
    print("All imperfect-column checks passed.")
