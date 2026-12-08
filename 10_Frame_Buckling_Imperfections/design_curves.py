"""Design curves: P/Py against slenderness Le/r for Euler, Johnson and Perry-Robertson, with code markers."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from imperfect_column import CrookedColumn, run_three
from hand_calc import (A_COL, R_GYR, PY_COL, K_FIXED_FREE, IMPERF_RATIO, euler, johnson,
                       perry_robertson, transition_slenderness)

if __name__ == "__main__":
    lam_t = transition_slenderness()
    lam = np.linspace(1, 250, 500)
    Le = lam*R_GYR
    eul = euler(Le)/PY_COL
    joh = np.where(lam < lam_t, johnson(Le)/PY_COL, eul)
    pr = np.array([perry_robertson(l, IMPERF_RATIO*l) for l in Le])/PY_COL

    # code: crooked fixed-free columns over a range of slenderness, first-yield load
    lam_code = np.array([20, 35, 50, 75, 100, 125, 150, 200, 250])
    code_yield, code_eig = [], []
    for lr in lam_code:
        L = lr*R_GYR/K_FIXED_FREE
        col = CrookedColumn(L, IMPERF_RATIO*K_FIXED_FREE*L, n=8)
        code_yield.append(col.first_yield()/PY_COL)
        code_eig.append(col.P_cr/PY_COL)
        assert abs(col.first_yield()/perry_robertson(K_FIXED_FREE*L, col.e0) - 1) < 1e-3
    code_yield, code_eig = np.array(code_yield), np.array(code_eig)

    fig, ax = plt.subplots(figsize=(8, 5.2))
    ax.plot(lam, np.where(eul < 1.6, eul, np.nan), "C0-", lw=2, label="Euler (perfect, elastic)")
    ax.plot(lam, joh, "C1-", lw=2, label="Johnson (perfect, yields)")
    ax.plot(lam, pr, "C3-", lw=2, label="Perry–Robertson, bow $L_e/1000$ (first yield)")
    keep = code_eig < 1.6
    ax.plot(lam_code[keep], code_eig[keep], "C0o", mfc="white", ms=8, label="my code: eigenvalue")
    ax.plot(lam_code, code_yield, "C3s", ms=7, label="my code: crooked column, first yield")
    ax.axhline(1, color="k", lw=0.8, ls=":")
    ax.axvline(lam_t, color="0.5", lw=0.8, ls="--")
    ax.text(lam_t + 3, 0.85, f"Le/r = {lam_t:.0f}\n(Johnson meets Euler)", fontsize=8, color="0.3")
    ax.text(3, 1.02, "squash load $P_y = S_yA$", fontsize=8)
    for lr in (50, 100, 200):
        i = list(lam_code).index(lr)
        ax.annotate(f"{100*code_yield[i]:.0f}% of $P_y$", (lr, code_yield[i]), textcoords="offset points",
                    xytext=(6, -14), fontsize=9, color="C3")
    ax.set_xlim(0, 250)
    ax.set_ylim(0, 1.6)
    ax.set_xlabel("slenderness $L_e / r$")
    ax.set_ylabel("$P / P_y$")
    ax.set_title("Ø20 mm steel bar: how much load a real (slightly bent) column takes")
    ax.legend(fontsize=9, loc="upper right")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig("figures/10_design_curves.png", dpi=160)

    # the summary table: code vs hand for every headline number
    import column_convergence as cc
    import portal as pf
    from hand_calc import k_sway, k_nonsway, G_TOP
    rows = []
    for L in (0.250, 0.500):
        P = cc.column_pcr(L, 4, "fixed-free")[0][0]
        rows.append([f"fixed-free column L={L*1e3:.0f} mm, 4 el: P_cr (kN)", P/1e3, euler(2*L)/1e3])
    for base, GA in (("fixed", 0.0), ("pinned", np.inf)):
        r = pf.portal_buckling(8, base)
        rows.append([f"portal {base} bases, sway: K", pf.k_factor(r["lam"][0]), k_sway(GA, G_TOP)])
        rows.append([f"portal {base} bases, non-sway: K", pf.k_factor(r["lam"][1]), k_nonsway(GA, G_TOP)])
    for c in run_three():
        rows.append([f"crooked column Le/r={c['slender']:.0f}, e0=Le/1000: first yield (kN)",
                     c["P_yield"]/1e3, c["P_PR"]/1e3])
    with open("results/10_results_table.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "code", "hand", "gap_pct"])
        for name, code, hand in rows:
            w.writerow([name, f"{code:.4f}", f"{hand:.4f}", f"{100*(code - hand)/hand:.3f}"])
            print(f"{name:62s} code {code:9.3f}  hand {hand:9.3f}  gap {100*(code - hand)/hand:7.3f}%")
    print("wrote figures/10_design_curves.png, results/10_results_table.csv")
