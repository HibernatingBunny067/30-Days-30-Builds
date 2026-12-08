"""The 24 m Pratt truss bridge: geometry, load cases, the deck-load solve and the rank check.

Bottom nodes L0..L6 at (4i, 0), top nodes U1..U5 at (4i, 4). Pin at L0, roller at L6.
"""
import csv
import os

import numpy as np

from truss2d import assemble, member_forces, solve, zero_modes

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
RES = os.path.join(HERE, "results")

E = 200e9          # Pa
A = 3000e-6        # m^2, every member
PANEL = 4.0        # m
H = 4.0            # m
SPAN = 6*PANEL     # 24 m
P_DECK = 100e3     # N at each of L1..L5 (load case A)
P_TRUCK = 100e3    # N, moving load (load case B)

# Node indices: L0..L6 -> 0..6, U1..U5 -> 7..11
NODES = np.array([[PANEL*i, 0.0] for i in range(7)] + [[PANEL*i, H] for i in range(1, 6)])
NODE_NAMES = [f"L{i}" for i in range(7)] + [f"U{i}" for i in range(1, 6)]
Lx = lambda i: i
Ux = lambda i: 6 + i

MEMBERS = (
    [(Lx(i), Lx(i + 1)) for i in range(6)]                      # bottom chord
    + [(Ux(i), Ux(i + 1)) for i in range(1, 5)]                 # top chord
    + [(Lx(0), Ux(1)), (Lx(6), Ux(5))]                          # end posts
    + [(Lx(i), Ux(i)) for i in range(1, 6)]                     # verticals
    + [(Ux(1), Lx(2)), (Ux(2), Lx(3)), (Ux(4), Lx(3)), (Ux(5), Lx(4))]  # diagonals
)
NAMES = [NODE_NAMES[a] + NODE_NAMES[b] for a, b in MEMBERS]
FIXED = [2*Lx(0), 2*Lx(0) + 1, 2*Lx(6) + 1]     # pin: u, v at L0; roller: v at L6
BROKEN = NAMES.index("U2L3")                     # the diagonal we delete later


def deck_loads():
    """Load case A: 100 kN down at L1..L5. Returns vertical loads (N, down positive) at L0..L6."""
    p = np.zeros(7)
    p[1:6] = P_DECK
    return p


def truck_loads(x, P=P_TRUCK):
    """Load case B: one load at x on the deck, shared linearly by the two nearest bottom nodes."""
    p = np.zeros(7)
    i = min(int(x // PANEL), 5)
    t = x/PANEL - i
    p[i] += (1 - t)*P
    p[i + 1] += t*P
    return p


def force_vector(bottom_loads):
    F = np.zeros(2*len(NODES))
    F[2*np.arange(7) + 1] = -bottom_loads     # down is -y
    return F


def solve_bridge(bottom_loads, members=MEMBERS):
    K = assemble(NODES, members, E, A)
    u, R = solve(K, force_vector(bottom_loads), FIXED)
    return u, R, member_forces(NODES, members, u, E, A)


def free_dofs():
    return np.setdiff1d(np.arange(2*len(NODES)), FIXED)


def draw_truss(ax, u=None, scale=0.0, N=None, members=MEMBERS, vmax=None, cmap="RdBu_r", lw=4, ghost=True):
    """Draw members (optionally on the deflected shape, coloured by force). Returns the colour norm."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    X = NODES if u is None else NODES + scale*u.reshape(-1, 2)
    norm = Normalize(-vmax, vmax) if vmax else None
    cm = plt.get_cmap(cmap)
    if ghost and u is not None:
        for a, b in members:
            ax.plot(*NODES[[a, b]].T, color="0.85", lw=1.5, zorder=1)
    for k, (a, b) in enumerate(members):
        color = "0.3" if N is None else cm(norm(N[k]))
        ax.plot(*X[[a, b]].T, color=color, lw=lw, solid_capstyle="round", zorder=2)
    ax.plot(*X.T, "o", color="k", ms=4, zorder=3)
    ax.set_aspect("equal")
    ax.axis("off")
    return norm


def supports(ax, y=0.0):
    ax.plot([0], [y - 0.35], marker="^", color="k", ms=12)
    ax.plot([SPAN], [y - 0.35], marker="o", color="k", ms=10, mfc="w")


if __name__ == "__main__":
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    os.makedirs(FIG, exist_ok=True)
    os.makedirs(RES, exist_ok=True)

    j, m, r = len(NODES), len(MEMBERS), len(FIXED)
    print(f"Maxwell: m + r = {m} + {r} = {m + r},  2j = {2*j}")
    assert m + r == 2*j

    # ---- Load case A: deck load ----
    pA = deck_loads()
    u, R, N = solve_bridge(pA)
    v_mid = -u[2*Lx(3) + 1]
    print(f"\nCase A: reactions L0 = {R[1]/1e3:.2f} kN, L6 = {R[2*6 + 1]/1e3:.2f} kN, horizontal = {R[0]/1e3:.2e} kN")
    print(f"Mid-span deflection at L3: {v_mid*1e3:.3f} mm  (span/{SPAN/v_mid:.0f})")
    k = np.argmax(np.abs(N))
    print(f"Largest stress: {N[k]/A/1e6:.1f} MPa in {NAMES[k]}")
    print("\nMember    N (kN)   stress (MPa)")
    for name, n in zip(NAMES, N):
        print(f"{name:7s} {n/1e3:9.2f}   {n/A/1e6:8.1f}")
    assert np.isclose(R[1] + R[13], pA.sum())
    assert abs(R[0]) < 1e-6*pA.sum()
    assert np.allclose(N[:6], N[:6][::-1]), "bottom chord should be symmetric"

    with open(os.path.join(RES, "09_case_A_forces.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["member", "N_kN", "stress_MPa"])
        for name, n in zip(NAMES, N):
            w.writerow([name, f"{n/1e3:.4f}", f"{n/A/1e6:.3f}"])

    # ---- Rank check: full bridge vs U2L3 deleted ----
    free = free_dofs()
    broken = [mb for k, mb in enumerate(MEMBERS) if k != BROKEN]
    rows = []
    for label, mems in [("full bridge (21 members)", MEMBERS), ("U2L3 deleted (20 members)", broken)]:
        K = assemble(NODES, mems, E, A)
        nz, w, _ = zero_modes(K)
        nzf, wf, Vf = zero_modes(K[np.ix_(free, free)])
        cond = wf.max()/abs(wf.min())
        rows.append((label, nz, K.shape[0] - nz, nzf, cond))
        print(f"\n{label}: free K nullity {nz}, rank {K.shape[0] - nz};  supported K_ff nullity {nzf}, cond {cond:.2e}")
    assert rows[0][1] == 3 and rows[0][3] == 0
    assert rows[1][1] == 4 and rows[1][3] == 1

    # What np.linalg.solve does with the broken bridge: no error, nonsense answer
    try:
        ub, _, Nb = solve_bridge(pA, broken)
        print(f"Broken bridge 'solved' anyway: L3 deflection {-ub[7]*1e3:.3e} mm (garbage)")
        broken_msg = f"{-ub[7]:.1e} m"
    except np.linalg.LinAlgError as e:
        print("Broken bridge: LinAlgError", e)
        broken_msg = "LinAlgError"

    with open(os.path.join(RES, "09_rank_check.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["model", "free_K_nullity", "free_K_rank", "Kff_nullity", "Kff_condition_number"])
        for row in rows:
            w.writerow([row[0], row[1], row[2], row[3], f"{row[4]:.3e}"])

    # ---- Figure: case A ----
    fig, ax = plt.subplots(figsize=(11, 4.6))
    vmax = np.abs(N).max()
    norm = draw_truss(ax, u, scale=50, N=N, vmax=vmax)
    supports(ax)
    for k, (a, b) in enumerate(MEMBERS):
        mid = (NODES[a] + NODES[b])/2 + 50*(u.reshape(-1, 2)[a] + u.reshape(-1, 2)[b])/2
        ax.text(*mid, f"{N[k]/1e3:+.0f}", ha="center", va="center", fontsize=8,
                bbox=dict(boxstyle="round,pad=0.15", fc="w", ec="none", alpha=0.85), zorder=4)
    for i in range(1, 6):
        y0 = 50*u[2*i + 1]
        ax.annotate("", xy=(PANEL*i, y0 - 1.5), xytext=(PANEL*i, y0 - 0.2),
                    arrowprops=dict(arrowstyle="->", color="k", lw=1.2))
    ax.text(SPAN/2, -3.5, "100 kN hanging from each of L1–L5", ha="center", fontsize=9)
    ax.set_ylim(-3.8, 5.0)
    cb = fig.colorbar(ScalarMappable(norm, "RdBu_r"), ax=ax, shrink=0.7, pad=0.01)
    cb.ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v/1e3:.0f}"))
    cb.set_label("member force (kN), tension +")
    ax.set_title(f"Deck load: member forces in kN, deflection ×50 (mid-span {v_mid*1e3:.1f} mm)", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "09_case_A.png"), dpi=150)
    plt.close(fig)

    # ---- Figure: the mechanism ----
    K = assemble(NODES, broken, E, A)
    _, wf, Vf = zero_modes(K[np.ix_(free, free)])
    mode = np.zeros(2*len(NODES))
    mode[free] = Vf[:, 0]
    mode /= np.abs(mode).max()
    if mode[2*Lx(3) + 1] > 0:
        mode = -mode
    fig, axs = plt.subplots(2, 1, figsize=(10, 7.2))
    draw_truss(axs[0])
    supports(axs[0])
    axs[0].set_title("Full bridge: 21 members, K (supported) has no zero eigenvalue", fontsize=11)
    draw_truss(axs[1], mode, scale=0.9, members=broken)
    a, b = MEMBERS[BROKEN]
    axs[1].plot(*NODES[[a, b]].T, color="crimson", lw=2, ls="--")
    axs[1].text(*(NODES[a] + NODES[b])/2 + [0.5, 0.4], "U2L3\ndeleted", color="crimson", fontsize=9)
    supports(axs[1])
    axs[1].set_title(f"U2L3 deleted: one zero eigenvalue (λ_min/λ_max ≈ {abs(wf[0])/wf.max():.0e}).\n"
                     "Its eigenvector is the way the bridge folds without stretching any bar", fontsize=11)
    for ax in axs:
        ax.set_ylim(-1.6, 5.6)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "09_mechanism.png"), dpi=150)
    plt.close(fig)
    print("\nwrote figures/09_case_A.png, figures/09_mechanism.png, results/09_case_A_forces.csv, results/09_rank_check.csv")
