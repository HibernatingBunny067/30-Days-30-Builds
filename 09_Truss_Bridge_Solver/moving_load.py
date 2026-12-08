"""Load case B: a 100 kN truck rolls across the deck. Influence lines and force envelopes.

Every truck position is solved with the FE code and checked against the hand calc.
"""
import csv
import os

import numpy as np

from bridge import FIG, NAMES, P_TRUCK, RES, SPAN, Lx, solve_bridge, truck_loads
from hand_calc import hand_forces

XS = np.linspace(0, SPAN, 97)     # 0.25 m steps


def sweep(xs=XS):
    """Solve every truck position. Returns displacements (nx, ndof) and member forces (nx, m)."""
    U, N = [], []
    for x in xs:
        u, R, n = solve_bridge(truck_loads(x))
        assert np.isclose(R[1] + R[13], P_TRUCK)
        U.append(u)
        N.append(n)
    return np.array(U), np.array(N)


if __name__ == "__main__":
    import matplotlib.pyplot as plt
    U, N = sweep()

    # FE vs hand at every position
    Nh = np.array([[hand_forces(truck_loads(x))[n] for n in NAMES] for x in XS])
    err = np.abs(N - Nh).max()/np.abs(N).max()
    print(f"FE vs hand over {len(XS)} truck positions: largest difference {err:.1e} (relative)")
    assert err < 1e-9

    iA, iB = NAMES.index("U2L3"), NAMES.index("U4L3")
    k_min, k_max = np.argmin(N[:, iA]), np.argmax(N[:, iA])
    # Zero crossing between the two extremes (linear interpolation; exact answer 9.6 m)
    seg = slice(k_min, k_max + 1)
    x0 = np.interp(0.0, N[seg, iA], XS[seg])
    print(f"U2L3: most compression {N[k_min, iA]/1e3:.2f} kN with the truck at x = {XS[k_min]:.2f} m")
    print(f"U2L3: most tension     {N[k_max, iA]/1e3:.2f} kN with the truck at x = {XS[k_max]:.2f} m")
    print(f"U2L3: zero force with the truck at x = {x0:.3f} m (hand: x/24 = (x-8)/4 -> 9.6 m)")
    assert abs(x0 - 9.6) < 1e-9
    vmid = -U[:, 2*Lx(3) + 1]
    print(f"L3 deflection: max {vmid.max()*1e3:.3f} mm with the truck at x = {XS[np.argmax(vmid)]:.2f} m")

    print("\nEnvelope over all truck positions (kN):")
    print("member     min       max    reverses?")
    rev = []
    for k, n in enumerate(NAMES):
        lo, hi = N[:, k].min(), N[:, k].max()
        flips = lo < -1e-6*P_TRUCK and hi > 1e-6*P_TRUCK
        if flips:
            rev.append(n)
        print(f"{n:7s} {lo/1e3:8.2f}  {hi/1e3:8.2f}   {'YES' if flips else ''}")
    print("Members that see both tension and compression:", ", ".join(rev))

    with open(os.path.join(RES, "09_moving_load.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["x_m", "v_L3_mm"] + [f"N_{n}_kN" for n in NAMES])
        for x, v, row in zip(XS, vmid, N):
            w.writerow([f"{x:.2f}", f"{v*1e3:.4f}"] + [f"{r/1e3:.4f}" for r in row])
    with open(os.path.join(RES, "09_envelope.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["member", "min_kN", "max_kN", "reverses"])
        for k, n in enumerate(NAMES):
            w.writerow([n, f"{N[:, k].min()/1e3:.3f}", f"{N[:, k].max()/1e3:.3f}", n in rev])

    # Influence-line figure: FE dots over the hand-calc lines
    xs_hand = np.linspace(0, SPAN, 481)
    hA = np.array([hand_forces(truck_loads(x))["U2L3"] for x in xs_hand])
    hB = np.array([hand_forces(truck_loads(x))["U4L3"] for x in xs_hand])
    fig, axs = plt.subplots(2, 1, figsize=(9, 7), sharex=True, gridspec_kw=dict(height_ratios=[3, 2]))
    ax = axs[0]
    ax.axhline(0, color="0.5", lw=0.8)
    ax.fill_between(xs_hand, hA/1e3, 0, where=hA > 0, color="#d6604d", alpha=0.15, lw=0)
    ax.fill_between(xs_hand, hA/1e3, 0, where=hA < 0, color="#4393c3", alpha=0.15, lw=0)
    ax.plot(xs_hand, hA/1e3, color="k", lw=1.5, label="U2L3, hand (section cut)")
    ax.plot(xs_hand, hB/1e3, color="0.55", lw=1.2, ls="--", label="U4L3, hand (mirror image)")
    ax.plot(XS[::2], N[::2, iA]/1e3, "o", ms=4, color="crimson", label="U2L3, FE solver")
    ax.plot(XS[::2], N[::2, iB]/1e3, "s", ms=3, color="0.4", mfc="none", label="U4L3, FE solver")
    ax.annotate(f"{N[k_min, iA]/1e3:.1f} kN\n(squeezed)", (XS[k_min], N[k_min, iA]/1e3), (2.0, -40),
                arrowprops=dict(arrowstyle="->"), fontsize=9)
    ax.annotate(f"+{N[k_max, iA]/1e3:.1f} kN\n(stretched)", (XS[k_max], N[k_max, iA]/1e3), (15.5, 62),
                arrowprops=dict(arrowstyle="->"), fontsize=9)
    ax.axvspan(8, 12, color="0.9", zorder=0)
    ax.text(10, -30, "panel 3", ha="center", fontsize=8, color="0.4")
    ax.set_ylabel("force in diagonal (kN), tension +")
    ax.set_title("Influence line: force in the middle diagonals as a 100 kN truck crosses")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.3)
    ax = axs[1]
    ax.plot(XS, vmid*1e3, color="k")
    ax.set_ylabel("L3 deflection (mm)")
    ax.set_xlabel("truck position x (m)")
    ax.invert_yaxis()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "09_influence_lines.png"), dpi=150)
    print("\nwrote figures/09_influence_lines.png, results/09_moving_load.csv, results/09_envelope.csv")
