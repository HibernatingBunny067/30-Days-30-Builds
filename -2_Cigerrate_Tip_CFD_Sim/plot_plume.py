"""Figures and numbers for the cigarette plume case.

Claude (Claude Code) wrote this script. It reads the binary OpenFOAM fields
directly, so it needs no ParaView. Run it from this folder after the case has
run and the cell centres have been written:

    ./run.sh "postProcess -func writeCellCentres -latestTime"
    python plot_plume.py

Writes figures/plume_check.png, figures/plume_snapshots.png,
figures/plume.gif and figures/plume.mp4 (the last two need ffmpeg).
"""
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
CASE = HERE / "case"
FIG = HERE / "figures"

T_AIR, T_TIP = 300.0, 800.0
D = 0.007            # cigarette width [m]
TIP_TOP = 0.080      # height of the top of the tip [m]
G = 9.81
SETTLED = 3.0        # average over t >= 3 s, once the start-up cap has left

BLUE, ORANGE, GREY = "#257de0", "#f47230", "#666666"
INK, INK2 = "#191919", "#666666"

HEADER = re.compile(rb"internalField\s+nonuniform\s+List<(scalar|vector)>\s*\n?(\d+)\s*\n?\(")


def read_field(path):
    """internalField of a binary OpenFOAM volScalarField or volVectorField."""
    raw = path.read_bytes()
    m = HEADER.search(raw)
    kind, n = m.group(1), int(m.group(2))
    k = 3 if kind == b"vector" else 1
    data = np.frombuffer(raw[m.end():m.end() + n * k * 8], dtype="<f8")
    return data.reshape(n, 3) if k == 3 else data


def time_dirs():
    dirs = [d for d in CASE.iterdir() if re.fullmatch(r"\d+(\.\d+)?", d.name) and d.name != "0"]
    return sorted(dirs, key=lambda d: float(d.name))


def load():
    dirs = time_dirs()
    with_c = [d for d in dirs if (d / "C").exists()]
    if not with_c:
        raise SystemExit('No cell centres. Run: ./run.sh "postProcess -func writeCellCentres -latestTime"')
    C = read_field(with_c[-1] / "C")
    t = np.array([float(d.name) for d in dirs])
    U = np.array([read_field(d / "U")[:, :2] for d in dirs])
    T = np.array([read_field(d / "T") for d in dirs])
    return C[:, 0], C[:, 1], t, U, T


def centreline(x, y, t, U, T):
    """Time-mean and spread on the centreline (the two cell columns either side of x = 0)."""
    late = t >= SETTLED
    on = np.abs(x) < 0.0004
    heights = np.unique(np.round(y[on], 6))
    rows = []
    for h in heights:
        m = on & (np.abs(y - h) < 1e-6)
        uy = U[late][:, m, 1]
        ux = U[late][:, m, 0]
        rows.append((h, uy.mean(), uy.std(), ux.std(), T[late][:, m].mean()))
    return np.array(rows)


def report(x, y, t, U, T, cl):
    front = np.array([y[Ti > T_AIR + 10].max() for Ti in T])
    top = t[np.argmax(front >= 0.495)]
    rising = (front > 0.12) & (front < 0.45) & (t < 3)
    front_speed = np.polyfit(t[rising], front[rising], 1)[0]

    z = cl[:, 0] - TIP_TOP
    lam = (z > 0.02) & (z < 0.17)
    pu = np.polyfit(np.log(z[lam]), np.log(cl[lam, 1]), 1)
    pt = np.polyfit(np.log(z[lam]), np.log(cl[lam, 4] - T_AIR), 1)
    sway = z[np.argmax((cl[:, 0] > 0.1) & (cl[:, 3] / cl[:, 1] > 0.01))]

    est = np.sqrt(G * D * (1 - T_AIR / T_TIP))
    near = cl[np.argmin(np.abs(z - D)), 1]
    peak = np.linalg.norm(U[t >= SETTLED], axis=2).max()

    print(f"hand estimate sqrt(g D (1 - Tair/Ttip)) : {est:.3f} m/s")
    print(f"centreline speed one width above the tip: {near:.3f} m/s ({(near / est - 1) * 100:+.0f} %)")
    print(f"fastest centreline mean speed           : {cl[:, 1].max():.3f} m/s at {(cl[np.argmax(cl[:, 1]), 0] - TIP_TOP) * 1e3:.0f} mm above the tip")
    print(f"fastest air anywhere (t >= {SETTLED:.0f} s)          : {peak:.3f} m/s")
    print(f"laminar part, 20-170 mm above the tip   : speed ~ z^{pu[0]:.2f} (theory 0.20), "
          f"temperature rise ~ z^{pt[0]:.2f} (theory -0.60)")
    print(f"column starts to sway                   : {sway * 1e3:.0f} mm above the tip")
    print(f"front reaches the top (500 mm) at       : {top:.1f} s, rising at {front_speed:.2f} m/s")
    return dict(front=front, est=est, fit=pu, sway=sway, top=top, front_speed=front_speed)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#bbbbbb")
    ax.tick_params(colors=INK2, labelsize=11)
    ax.grid(color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)


def plot_check(t, cl, r):
    z = (cl[:, 0] - TIP_TOP) * 1e3
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 6), gridspec_kw=dict(wspace=0.3))

    a.fill_betweenx(z, cl[:, 1] - cl[:, 2], cl[:, 1] + cl[:, 2], color=BLUE, alpha=0.15, linewidth=0)
    a.plot(cl[:, 1], z, color=BLUE, linewidth=2)
    zz = np.linspace(4, 260, 200)
    a.plot(np.exp(r["fit"][1]) * (zz / 1e3) ** r["fit"][0], zz, "--", color=GREY, linewidth=1.5)
    a.plot([r["est"]], [D * 1e3], "o", color=ORANGE, markersize=9, markeredgecolor="white", markeredgewidth=2)
    a.axhline(r["sway"] * 1e3, color=GREY, linestyle=":", linewidth=1.2)
    a.text(0.03, 28, f"hand estimate {r['est']:.2f} m/s\n(7 mm above the tip)", color=INK, fontsize=11)
    a.text(0.04, 120, "simulation\n(centreline, 3–10 s mean)", color=INK, fontsize=11)
    a.text(0.58, 62, "laminar plume\ntheory, speed ∝ z$^{1/5}$", color=INK2, fontsize=10.5)
    a.text(0.02, r["sway"] * 1e3 + 6, "column starts to sway", color=INK2, fontsize=10.5)
    a.text(0.5, 392, "shaded: ±1 std\n(eddies)", color=INK2, fontsize=10.5)
    a.set_xlim(0, 0.9)
    a.set_ylim(0, 420)
    a.set_xlabel("upward air speed (m/s)", fontsize=12, color=INK)
    a.set_ylabel("height above the tip (mm)", fontsize=12, color=INK)
    a.set_title("The plume keeps speeding up as it rises", fontsize=13, color=INK, loc="left")
    style(a)

    early = t <= 2.0
    b.plot(t[early], r["front"][early] * 1e3, "o-", color=BLUE, linewidth=2, markersize=8,
           markeredgecolor="white", markeredgewidth=2)
    b.text(r["top"] - 0.4, 470, f"reaches the top\nat {r['top']:.1f} s", color=INK, fontsize=11, ha="right")
    b.text(0.85, 170, f"front rises at about\n{r['front_speed']:.2f} m/s, slower than\nthe air behind it",
           color=INK2, fontsize=10.5)
    b.set_xlim(0, 2.0)
    b.set_ylim(0, 520)
    b.set_xlabel("time (s)", fontsize=12, color=INK)
    b.set_ylabel("height of the hot front (mm above floor)", fontsize=12, color=INK)
    b.set_title("Start-up: the first puff climbs the box", fontsize=13, color=INK, loc="left")
    style(b)

    fig.savefig(FIG / "plume_check.png", dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def triangulation(x, y):
    tri = mtri.Triangulation(x * 1e3, y * 1e3)
    cx = x[tri.triangles].mean(axis=1)
    cy = y[tri.triangles].mean(axis=1)
    tri.set_mask((np.abs(cx) < D / 2) & (cy < TIP_TOP))
    return tri


def draw_cigarette(ax):
    ax.add_patch(Rectangle((-3.5, 0), 7, 73, color="#e8e2d0", zorder=3))
    ax.add_patch(Rectangle((-3.5, 73), 7, 7, color=ORANGE, zorder=3))


def smoke(ax, tri, Ti):
    rise = np.clip(Ti - T_AIR, 0, 100)
    ax.tripcolor(tri, rise, shading="gouraud", cmap="Greys_r", vmin=0, vmax=100, rasterized=True)
    draw_cigarette(ax)
    ax.set_xlim(-50, 50)
    ax.set_ylim(0, 500)
    ax.set_aspect("equal")
    ax.axis("off")


def plot_snapshots(x, y, t, T, tri):
    picks = [0.4, 0.8, 1.2, 1.6, 5.0, 8.0]
    fig, axes = plt.subplots(1, len(picks), figsize=(12, 9.4), facecolor="black")
    for ax, tp in zip(axes, picks):
        smoke(ax, tri, T[np.argmin(np.abs(t - tp))])
        ax.set_title(f"{tp:.1f} s", color="white", fontsize=14)
    fig.text(0.5, 0.06, "Shade: how much hotter than the room the air is, 0 (black) to 100 K or more (white). "
             "Smoke goes where the hot air goes.", color="#bbbbbb", ha="center", fontsize=11)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.08, wspace=0.05)
    fig.savefig(FIG / "plume_snapshots.png", dpi=130, facecolor="black")
    plt.close(fig)


def animate(t, T, tri):
    if shutil.which("ffmpeg") is None:
        print("ffmpeg not found: skipping plume.gif and plume.mp4")
        return
    with tempfile.TemporaryDirectory() as tmp:
        fig, ax = plt.subplots(figsize=(4.5, 8), facecolor="black")
        fig.subplots_adjust(left=0, right=1, top=0.92, bottom=0.02)
        for i, Ti in enumerate(T):
            ax.clear()
            smoke(ax, tri, Ti)
            ax.set_title(f"t = {t[i]:4.1f} s", color="white", fontsize=15, family="monospace")
            fig.savefig(f"{tmp}/f_{i:04d}.png", dpi=160, facecolor="black")
        plt.close(fig)
        frames = ["-framerate", "10", "-i", f"{tmp}/f_%04d.png"]
        # mp4 plays in real time (one saved step = 0.1 s); 720 x 1280 portrait for phones
        subprocess.run(["ffmpeg", "-v", "error", "-y", *frames, "-vf", "scale=720:1280:flags=lanczos",
                        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", str(FIG / "plume.mp4")], check=True)
        subprocess.run(["ffmpeg", "-v", "error", "-y", *frames, "-vf",
                        "crop=iw*0.62:ih:iw*0.19:0,scale=240:-2:flags=lanczos,split[a][b];"
                        "[a]palettegen=max_colors=64[p];[b][p]paletteuse",
                        str(FIG / "plume.gif")], check=True)


def main():
    FIG.mkdir(exist_ok=True)
    x, y, t, U, T = load()
    cl = centreline(x, y, t, U, T)
    r = report(x, y, t, U, T, cl)
    tri = triangulation(x, y)
    plot_check(t, cl, r)
    plot_snapshots(x, y, t, T, tri)
    animate(t, T, tri)
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
