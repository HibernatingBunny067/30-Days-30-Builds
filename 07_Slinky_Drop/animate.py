"""Day 07: figures and the slow-motion GIF from the discrete slinky model.

Writes
    figures/07_waterfall.png        every coil's position against time, with the hand-calc collapse front
    figures/07_top_bottom_com.png   top, centre of mass and bottom (upper) and top speed (lower): model vs hand calc
    figures/07_slinky_drop.gif      slinky drawn as a helix vs a ball dropped from the top, 10x slow motion

Written with AI assistance (Claude).
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

from slinky_model import make_slinky, N, X_b, g
from hand_calculation import t_c, top_trajectory, com, front, hanging_position, v_top_start

here = Path(__file__).parent
(here / "figures").mkdir(exist_ok=True)

# palette: categorical slots 1-3, text inks, recessive grid
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID, SHADE = "#191919", "#666666", "#e6e6e6", "#f3f3f3"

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

N_MASSES = N       # one mass per turn of Slinky A
T_END = 0.40       # s: simulate past the collapse
T_PLOT = 0.30      # s: plots stop soon after t_c, where the hand calc stops applying
LINES_SHOWN = N_MASSES   # turns drawn in the waterfall
TURNS_DRAWN = N_MASSES - 1   # helix turns in the GIF


def simulate():
    model = make_slinky(N_MASSES, T_END)
    model._release(save_interval=1e-3)
    return model.times_, model.data_[:, :, 0], model.data_[:, :, 1]


def flip(ax, x_max):
    '''Down is positive in the model: flip the axis so the slinky hangs.'''
    ax.set_ylim(x_max, -0.03)


def waterfall(t, x):
    keep = t <= T_PLOT
    t, x = t[keep], x[keep]
    coils = np.linspace(0, x.shape[1] - 1, LINES_SHOWN).astype(int)

    fig, ax = plt.subplots(figsize=(7.5, 5))
    ax.axvspan(t_c, T_PLOT, color=SHADE, lw=0, zorder=0)
    for i in coils:
        ax.plot(t, x[:, i], color=BLUE, lw=0.9, alpha=0.75)

    tf = np.linspace(0, t_c, 300)
    ax.plot(tf, hanging_position(front(tf)), color=ORANGE, lw=2, ls="--")
    ax.annotate("collapse front\n(hand calc)", xy=(0.15, hanging_position(front(0.15))[0]),
                xytext=(0.165, 0.45), color=INK, fontsize=9,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    ax.annotate("these turns haven't\nheard the news yet", xy=(0.06, 0.85), color=INK, fontsize=9)

    ax.axvline(t_c, color=INK, lw=1)
    ax.text(t_c + 0.003, 0.02, f"bottom moves\nt_c = √(M n₁³/3K) = {t_c:.3f} s", color=INK, fontsize=9, va="top")

    flip(ax, x.max() + 0.03)
    ax.set_xlim(0, T_PLOT)
    ax.set_xlabel("Time after release (s)")
    ax.set_ylabel("Position below the release point (m)")
    ax.set_title(f"Every turn of a dropped metal slinky ({N_MASSES} turns)")
    fig.savefig(here / "figures" / "07_waterfall.png")
    plt.close(fig)


def top_bottom_com(t, x, v):
    keep = t <= T_PLOT
    t, x, v = t[keep], x[keep], v[keep]
    ta = np.linspace(0, t_c, 300)
    x_top, v_top = top_trajectory(ta)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.5, 7), sharex=True,
                                   gridspec_kw=dict(height_ratios=[3, 2], hspace=0.12))
    for ax in (ax1, ax2):
        ax.axvspan(t_c, T_PLOT, color=SHADE, lw=0, zorder=0)
        ax.axvline(t_c, color=INK, lw=1)

    # positions, labelled at the line ends instead of a legend
    series = [(x[:, 0], BLUE, "top"), (x.mean(axis=1), AQUA, "centre of mass"), (x[:, -1], ORANGE, "bottom")]
    for y, colour, name in series:
        ax1.plot(t, y, color=colour, lw=2)
    ax1.plot(ta, x_top, color=INK, ls="--", lw=1.1)
    ax1.plot(t, com(t), color=INK, ls="--", lw=1.1)
    ax1.plot([0, t_c], [X_b, X_b], color=INK, ls="--", lw=1.1)
    ax1.text(0.035, 0.12, "top", color=INK, fontsize=10)
    ax1.text(0.035, 0.84, "centre of mass", color=INK, fontsize=10)
    ax1.text(0.035, 1.22, "bottom", color=INK, fontsize=10)
    ax1.text(0.2, 0.08, "solid: model\ndashed: hand calc", color=MUTED, fontsize=9)
    flip(ax1, x.max() + 0.03)
    ax1.set_ylabel("Position below release (m)")
    ax1.set_title("The top falls, the bottom waits, the centre of mass free-falls")

    # top speed: starts fast, slows down while falling
    ax2.plot(t, v[:, 0], color=BLUE, lw=2)
    ax2.plot(ta, v_top, color=INK, ls="--", lw=1.1)
    ax2.plot(t, g*t, color=MUTED, lw=1, ls=":")
    ax2.text(0.03, v_top_start + 0.4, f"top: {v_top_start:.1f} m/s the instant you let go", color=INK, fontsize=9)
    ax2.text(0.205, g*0.205 - 0.55, "a dropped ball", color=MUTED, fontsize=9)
    ax2.text(t_c + 0.003, 0.4, "after\ncollapse", color=MUTED, fontsize=9)
    ax2.set_ylim(0, 6.0)
    ax2.set_xlim(0, T_PLOT)
    ax2.set_xlabel("Time after release (s)")
    ax2.set_ylabel("Top speed (m/s)")
    fig.savefig(here / "figures" / "07_top_bottom_com.png")
    plt.close(fig)


def helix(y_turns, radius=0.3, samples=16):
    '''Side view of a helix through the given turn heights: front half and back half as separate lines.'''
    xs, ys = [], []
    for y0, y1 in zip(y_turns[:-1], y_turns[1:]):
        theta = np.linspace(0, 2*np.pi, samples, endpoint=False)
        xs.append(radius*np.cos(theta))
        ys.append(y0 + (y1 - y0)*theta/(2*np.pi))
    xs, ys = np.concatenate(xs), np.concatenate(ys)
    theta = np.tile(np.linspace(0, 2*np.pi, samples, endpoint=False), len(y_turns) - 1)
    back = np.sin(theta) < 0
    front_x, front_y = np.where(back, np.nan, xs), np.where(back, np.nan, ys)
    back_x, back_y = np.where(~back, np.nan, xs), np.where(~back, np.nan, ys)
    return (front_x, front_y), (back_x, back_y)


def gif(t, x, slow_motion=10, fps=25, hold_s=0.8):
    '''Helix slinky next to a ball dropped from the top at the same instant.'''
    frame_dt = 1/(fps*slow_motion)
    frames = np.arange(0, T_END, frame_dt)
    hold = int(hold_s*fps)
    frames = np.concatenate([np.zeros(hold), frames, np.full(hold, frames[-1])])  # pause at start and end
    rows = np.searchsorted(t, frames).clip(0, len(t) - 1)
    turns = np.linspace(0, x.shape[1] - 1, TURNS_DRAWN + 1).astype(int)

    fig, ax = plt.subplots(figsize=(4.2, 6.4), dpi=110)
    fig.subplots_adjust(0, 0, 1, 1)
    y_max = x.max() + 0.12
    ax.set_xlim(-0.9, 2.0)
    ax.set_ylim(y_max, -0.2)
    ax.axis("off")

    ax.plot([-0.5, 0.5], [-0.035, -0.035], color=MUTED, lw=4, solid_capstyle="round")
    ax.text(0, -0.11, "slinky", ha="center", color=INK, fontsize=11)
    ax.text(1.45, -0.11, "ball", ha="center", color=INK, fontsize=11)
    ax.axhline(x[0, -1], color=MUTED, lw=0.8, ls=":", xmin=0.05, xmax=0.95)
    ax.text(1.95, x[0, -1] - 0.015, "where the bottom started", ha="right", color=MUTED, fontsize=8)

    back_line, = ax.plot([], [], color=BLUE, lw=0.9, alpha=0.35)
    front_line, = ax.plot([], [], color=BLUE, lw=1.4)
    com_dot, = ax.plot([], [], "o", color=AQUA, ms=6)
    ball, = ax.plot([1.45], [0], "o", color=ORANGE, ms=14)
    clock = ax.text(1.95, y_max - 0.13, "", ha="right", color=INK, fontsize=12, family="monospace")
    status = ax.text(1.95, y_max - 0.05, "", ha="right", color=MUTED, fontsize=10)
    ax.text(-0.85, y_max - 0.05, "10× slow motion", color=MUTED, fontsize=8)

    def draw(i):
        row, tf = rows[i], frames[i]
        (fx, fy), (bx, by) = helix(x[row, turns])
        front_line.set_data(fx, fy)
        back_line.set_data(bx, by)
        com_dot.set_data([0.0], [x[row].mean()])
        ball.set_data([1.45], [0.5*g*tf**2])
        clock.set_text(f"t = {tf:.3f} s")
        status.set_text("bottom hasn't moved" if tf < t_c else "bottom falling")
        return back_line, front_line, com_dot, ball, clock, status

    anim = FuncAnimation(fig, draw, frames=len(frames), blit=False)
    anim.save(here / "figures" / "07_slinky_drop.gif", writer=PillowWriter(fps=fps))
    plt.close(fig)


if __name__ == "__main__":
    t, x, v = simulate()
    waterfall(t, x)
    top_bottom_com(t, x, v)
    gif(t, x)
    size = (here / "figures" / "07_slinky_drop.gif").stat().st_size/1e6
    print(f"Wrote figures/07_waterfall.png, 07_top_bottom_com.png, 07_slinky_drop.gif ({size:.1f} MB)")
