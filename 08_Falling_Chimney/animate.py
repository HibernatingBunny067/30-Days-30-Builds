import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.collections import PolyCollection
from matplotlib.patches import Polygon
from pathlib import Path
from chimney_break import Chimney_Model
from simulate import Broken_Chimney, SIGMA_T, FPS

here = Path(__file__).parent
(here / "figures").mkdir(exist_ok=True)

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID, SHADE = "#191919", "#666666", "#e6e6e6", "#f3f3f3"
CMAP = plt.get_cmap("YlOrRd")

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.titlelocation": "left",
    "axes.edgecolor": MUTED,
    "axes.labelcolor": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})

N_SEG = 80


def quads_(s0, s1, theta, base, width, n):
    s = np.linspace(s0, s1, n + 1)
    e = np.array([np.sin(theta), np.cos(theta)])
    nrm = np.array([np.cos(theta), -np.sin(theta)])*width/2
    pts = base + (s - s0)[:, None]*e
    return [[pts[i] - nrm, pts[i + 1] - nrm, pts[i + 1] + nrm, pts[i] + nrm] for i in range(n)], 0.5*(s[:-1] + s[1:])


def outline_(theta, length, base, width):
    e = np.array([np.sin(theta), np.cos(theta)])
    nrm = np.array([np.cos(theta), -np.sin(theta)])*width/2
    tip = base + length*e
    return [base - nrm, tip - nrm, tip + nrm, base + nrm]


def tension_vs_height(model, bc):
    s = model.s
    fig, ax = plt.subplots(figsize=(7, 5.5))
    for theta, col in [(5, AQUA), (10, BLUE), (bc.theta_b, ORANGE)]:
        sig = model.sigma_tension_(s, theta)/1e6
        lw = 2.5 if theta == bc.theta_b else 1.6
        ax.plot(sig, s, color=col, lw=lw, label=f"tilt {theta:.1f}°" + ("  (breaks)" if theta == bc.theta_b else ""))
        i = sig.argmax()
        if sig[i] > 1e-6:
            ax.plot(sig[i], s[i], "o", color=col, ms=7, mfc="white", mew=2)
    bend = np.abs(model.M_(s, bc.theta_b))*model.c/model.I/1e6
    ax.plot(bend, s, color=ORANGE, lw=1.2, ls=":", label=f"bending only at {bc.theta_b:.1f}°")
    ax.axvline(SIGMA_T/1e6, color=INK, lw=1, ls="--")
    ax.annotate(f"masonry tensile\nstrength {SIGMA_T/1e6:.1f} MPa", (SIGMA_T/1e6, model.L*0.93), xytext=(6, 0),
                textcoords="offset points", fontsize=9, color=INK)
    ax.axhline(model.L/3, color=MUTED, lw=1, ls="--")
    ax.annotate("L/3: bending moment peak", (ax.get_xlim()[0], model.L/3), xytext=(4, 4), textcoords="offset points",
                fontsize=9, color=MUTED)
    ax.annotate(f"break: {bc.s_b:.1f} m = {bc.s_b/model.L:.2f} L", (SIGMA_T/1e6, bc.s_b), xytext=(-150, 14),
                textcoords="offset points", fontsize=9, color=ORANGE)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_ylim(0, model.L)
    ax.set_xlabel("Net tension on the underside (MPa)   ← compression | tension →")
    ax.set_ylabel("Height up the chimney (m)")
    ax.set_title("The weight squeezes the bottom, so the break sits above L/3")
    ax.legend(frameon=False, loc="lower right", fontsize=9)
    fig.savefig(here / "figures" / "08_tension_vs_height.png")
    plt.close(fig)


def break_sweep(model):
    sig_t = np.linspace(0.05, 0.8, 31)
    res = np.array([model.break_(st*1e6, d_theta=0.05) for st in sig_t])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.8))
    a1.plot(sig_t, res[:, 0], color=BLUE, lw=2)
    a1.set_xlabel("Masonry tensile strength (MPa)")
    a1.set_ylabel("Tilt at the break (°)")
    a1.set_title("Weaker mortar breaks sooner")
    a2.plot(sig_t, res[:, 1]/model.L, color=ORANGE, lw=2)
    a2.axhline(1/3, color=MUTED, lw=1, ls="--")
    a2.annotate("L/3", (sig_t[-1], 1/3), xytext=(-4, 4), textcoords="offset points", ha="right", fontsize=9, color=MUTED)
    a2.set_xlabel("Masonry tensile strength (MPa)")
    a2.set_ylabel("Break height / L")
    a2.set_title("…and higher up")
    fig.tight_layout()
    fig.savefig(here / "figures" / "08_break_sweep.png")
    plt.close(fig)


def chimney_gif(model, bc):
    traj = bc.trajectory_()
    W = model.D0
    fig, ax = plt.subplots(figsize=(6.4, 6))
    ax.set_xlim(-6, 46)
    ax.set_ylim(-2, 44)
    ax.set_aspect("equal")
    ax.grid(False)
    ax.axhline(0, color=INK, lw=1.5)
    ax.fill_between([-6, 46], -2, 0, color=SHADE, zorder=0)
    ax.plot(0, 0, marker="^", color=INK, ms=9, zorder=5)
    ax.set_xlabel("m")
    ax.set_ylabel("m")

    ghost = Polygon(outline_(0, model.L, np.zeros(2), W), closed=True, fill=False, ec=MUTED, ls="--", lw=1, zorder=1)
    ax.add_patch(ghost)
    ax.annotate("if it didn't break", (0, 0), xytext=(0, 0), color=MUTED, fontsize=8)
    ghost_label = ax.texts[-1]
    low = PolyCollection([], cmap=CMAP, clim=(0, 1), ec="none", zorder=3)
    up = PolyCollection([], cmap=CMAP, clim=(0, 1), ec="none", zorder=4)
    ax.add_collection(low)
    ax.add_collection(up)
    crack, = ax.plot([], [], "o", color=ORANGE, ms=6, zorder=6)
    low_edge = Polygon(outline_(0, 1, np.zeros(2), W), closed=True, fill=False, ec=INK, lw=0.8, zorder=5)
    up_edge = Polygon(outline_(0, 1, np.zeros(2), W), closed=True, fill=False, ec=INK, lw=0.8, zorder=5)
    ax.add_patch(low_edge)
    ax.add_patch(up_edge)
    info = ax.text(0.98, 0.97, "", transform=ax.transAxes, ha="right", va="top", fontsize=10, color=INK)
    title = ax.set_title("")
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0, 1), cmap=CMAP), ax=ax, fraction=0.035, pad=0.02)
    cb.set_label("Tension on the underside / masonry strength")

    def frame(i):
        row = traj.iloc[i]
        ghost.set_xy(outline_(row.theta_rigid, model.L, np.zeros(2), W))
        gt = model.L*np.array([np.sin(row.theta_rigid), np.cos(row.theta_rigid)])
        ghost_label.set_position((gt[0] + 1.5, gt[1] + 0.5))
        ghost_label.set_visible(bool(row.broken))
        ghost.set_visible(bool(row.broken))
        theta_deg = np.rad2deg(row.theta_low)
        if not row.broken:
            q, s_mid = quads_(0, model.L, row.theta_low, np.zeros(2), W, N_SEG)
            ratio = np.clip(model.sigma_tension_(s_mid, theta_deg)/SIGMA_T, 0, 1)
            low.set_verts(q)
            low.set_array(ratio)
            up.set_verts([])
            crack.set_data([], [])
            info.set_text(f"t = {row.t:.2f} s\ntilt {theta_deg:.1f}°\npeak tension {ratio.max()*100:.0f}% of strength")
            title.set_text("A 40 m brick chimney, toppling")
        else:
            nl = max(int(N_SEG*bc.s_b/model.L), 1)
            joint, _ = bc.ends_(row.theta_low, row.theta_up)
            ql, _ = quads_(0, bc.s_b, row.theta_low, np.zeros(2), W, nl)
            qu, _ = quads_(0, bc.L2, row.theta_up, joint, W, N_SEG - nl)
            low.set_verts(ql)
            low.set_array(np.full(len(ql), 0.08))
            up.set_verts(qu)
            up.set_array(np.full(len(qu), 0.08))
            low_edge.set_xy(outline_(row.theta_low, bc.s_b, np.zeros(2), W))
            up_edge.set_xy(outline_(row.theta_up, bc.L2, joint, W))
            crack.set_data([joint[0]], [joint[1]])
            info.set_text(f"t = {row.t:.2f} s\nsnapped at {bc.theta_b:.1f}°\n{bc.s_b:.1f} m up ({bc.s_b/model.L:.2f} L)")
            title.set_text("…and it snaps in mid-air")
        low_edge.set_visible(bool(row.broken))
        up_edge.set_visible(bool(row.broken))
        return low, up, ghost, crack, info

    anim = FuncAnimation(fig, frame, frames=len(traj), blit=False)
    anim.save(here / "figures" / "08_chimney_fall.gif", writer=PillowWriter(fps=FPS), dpi=90)
    plt.close(fig)


if __name__ == "__main__":
    model = Chimney_Model()
    bc = Broken_Chimney(model)
    tension_vs_height(model, bc)
    print("wrote figures/08_tension_vs_height.png")
    break_sweep(model)
    print("wrote figures/08_break_sweep.png")
    chimney_gif(model, bc)
    print("wrote figures/08_chimney_fall.gif")
