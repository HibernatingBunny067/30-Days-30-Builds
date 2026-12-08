"""GIF of a 100 kN truck crossing the bridge: deflected shape (exaggerated), members coloured
by force, and the U2L3 influence line traced in an inset.  # AI-assisted plotting, reviewed
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle

from bridge import FIG, MEMBERS, NAMES, NODES, SPAN, supports
from moving_load import XS, sweep

SCALE = 150          # deflection exaggeration
U, N = sweep()
iA = NAMES.index("U2L3")
vmax = np.abs(N).max()
norm = Normalize(-vmax, vmax)
cmap = plt.get_cmap("RdBu_r")

fig = plt.figure(figsize=(10, 6.2))
ax = fig.add_axes([0.03, 0.30, 0.86, 0.62])
cax = fig.add_axes([0.91, 0.38, 0.015, 0.46])
ins = fig.add_axes([0.12, 0.08, 0.76, 0.2])

cb = fig.colorbar(ScalarMappable(norm, cmap), cax=cax)
cb.ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v/1e3:.0f}"))
cb.set_label("member force (kN)\nred = stretched, blue = squeezed", fontsize=8)

for a, b in MEMBERS:
    ax.plot(*NODES[[a, b]].T, color="0.88", lw=1.5, zorder=1)
lines = [ax.plot([], [], lw=4.5, solid_capstyle="round", zorder=2)[0] for _ in MEMBERS]
dots, = ax.plot([], [], "o", color="k", ms=4, zorder=3)
supports(ax)
truck = Rectangle((0, 0), 1.6, 0.55, fc="#444", ec="k", zorder=5)
cab = Rectangle((0, 0), 0.6, 0.45, fc="#666", ec="k", zorder=5)
ax.add_patch(truck)
ax.add_patch(cab)
wheels, = ax.plot([], [], "o", color="k", ms=6, zorder=6)
label = ax.text(0, 0, "", fontsize=11, fontweight="bold", ha="left", zorder=7,
                bbox=dict(boxstyle="round,pad=0.25", fc="w", ec="0.6"))
ax.set_xlim(-1.5, SPAN + 1.5)
ax.set_ylim(-1.6, 5.0)
ax.set_aspect("equal")
ax.axis("off")
ax.set_title(f"A 100 kN truck crosses a 24 m truss bridge  (deflection ×{SCALE})", fontsize=12)

ins.axhline(0, color="0.6", lw=0.8)
ins.plot(XS, N[:, iA]/1e3, color="0.75", lw=1.5)
trace, = ins.plot([], [], color="crimson", lw=2)
dot, = ins.plot([], [], "o", color="crimson", ms=6)
ins.set_xlim(0, SPAN)
ins.set_ylim(-62, 88)
ins.set_xlabel("truck position (m)", fontsize=9)
ins.set_ylabel("U2L3 (kN)", fontsize=9)
ins.tick_params(labelsize=8)
ins.grid(alpha=0.3)

frames = [0]*8 + list(range(len(XS))) + [len(XS) - 1]*12


def update(f):
    x = XS[f]
    X = NODES + SCALE*U[f].reshape(-1, 2)
    for k, (a, b) in enumerate(MEMBERS):
        lines[k].set_data(*X[[a, b]].T)
        lines[k].set_color(cmap(norm(N[f, k])))
    lines[iA].set_linewidth(7)
    dots.set_data(*X.T)
    # where the truck sits on the deflected bottom chord (both x and y are exaggerated)
    xd = np.interp(x, NODES[:7, 0], X[:7, 0])
    y = np.interp(x, NODES[:7, 0], X[:7, 1])
    truck.set_xy((xd - 1.1, y + 0.12))
    cab.set_xy((xd + 0.5, y + 0.12))
    wheels.set_data([xd - 0.8, xd + 0.2, xd + 0.8], [y + 0.12]*3)
    n = N[f, iA]
    word = "stretched" if n > 1e2 else "squeezed" if n < -1e2 else ""
    mid = (X[MEMBERS[iA][0]] + X[MEMBERS[iA][1]])/2
    label.set_position((mid[0] + 0.6, mid[1] + 0.3))
    label.set_text(f"U2L3: {n/1e3:+.0f} kN {word}")
    label.set_color("#b2182b" if n > 0 else "#2166ac")
    trace.set_data(XS[:f + 1], N[:f + 1, iA]/1e3)
    dot.set_data([x], [n/1e3])
    return lines + [dots, truck, cab, wheels, label, trace, dot]


anim = FuncAnimation(fig, update, frames=frames, blit=False)
out = os.path.join(FIG, "09_truck_crossing.gif")
anim.save(out, writer=PillowWriter(fps=15), dpi=90)
update(XS.searchsorted(8.0))
fig.savefig(os.path.join(FIG, "09_truck_frame_x8.png"), dpi=130)
update(XS.searchsorted(12.0))
fig.savefig(os.path.join(FIG, "09_truck_frame_x12.png"), dpi=130)
print("wrote", out, "and two still frames")
