import csv
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

here = Path(__file__).parent
(here / "figures").mkdir(exist_ok=True)

P = 6000.0 #N
e = 250.0 #mm, load sits at x = -e
px, py = 80.0, 120.0 #mm
t = 10.0 #mm plate

S_p, S_y = 580.0, 640.0 #MPa, ISO 8.8 <= M16
S_sy = 0.577 * S_y
mu, mu_low = 0.3, 0.2
K = 0.2
n_shear_target, n_slip_target = 2.0, 1.5

bolts = {"M10": (10.0, 58.0), "M12": (12.0, 84.3)} #d mm, A_t mm^2

def cross2(a, b):
    return a[..., 0]*b[..., 1] - a[..., 1]*b[..., 0]

xy = np.array([[-px/2,  py/2], [-px/2, -py/2], [ px/2,  py/2], [ px/2, -py/2]])
names = ["near top", "near bottom", "far top", "far bottom"]

## BOLT GROUP

n = len(xy)
c = xy.mean(axis=0)
r_vec = xy - c
r = np.hypot(r_vec[:, 0], r_vec[:, 1])
sum_r2 = (r**2).sum()

load_at = np.array([-e, 0.0])
F_load = np.array([0.0, -P])
M = cross2(load_at - c, F_load) #N-mm, +ve counter-clockwise

F1 = np.tile(-F_load/n, (n, 1))
F2 = -M/sum_r2 * np.column_stack([-r_vec[:, 1], r_vec[:, 0]])
F = F1 + F2
F_mag = np.hypot(F[:, 0], F[:, 1])
worst = F_mag.argmax()

print(f"r = {r[0]:.1f} mm, sum r^2 = {sum_r2:.0f} mm^2, M = {M/1e3:.0f} N-m")
print(f"F' = {np.hypot(*F1[0]):.0f} N, F'' = {np.hypot(*F2[0]):.0f} N")
for name, f in zip(names, F_mag):
    print(f"  {name:12s} {f:7.0f} N")

## BOLT SIZE

rows = []
F_max = F_mag[worst]
for size, (d, A_t) in bolts.items():
    A_shank = np.pi*d**2/4
    n_shank = S_sy / (F_max/A_shank)
    n_thread = S_sy / (F_max/A_t)
    sig_b = F_max/(d*t)
    F_i = 0.75*A_t*S_p
    n_slip = mu*F_i/F_max
    n_slip_low = mu_low*F_i/F_max
    T = K*F_i*d/1000 #N-m
    ok = n_shank >= n_shear_target and n_slip >= n_slip_target
    rows.append([size, round(F_max), round(n_shank, 2), round(n_thread, 2), round(sig_b, 1),
                 round(F_i/1000, 1), round(n_slip, 2), round(n_slip_low, 2), round(T, 1), ok])

print(f"\n{'size':>5s}{'n_shank':>9s}{'n_thread':>9s}{'sig_b':>7s}{'F_i kN':>8s}{'n_slip':>8s}{'@0.2':>6s}{'T N-m':>7s}  ok")
for row in rows:
    print(f"{row[0]:>5s}{row[2]:9.2f}{row[3]:9.2f}{row[4]:7.1f}{row[5]:8.1f}{row[6]:8.2f}{row[7]:6.2f}{row[8]:7.1f}  {'yes' if row[9] else 'no'}")

## CHECKING

assert np.allclose(F2.sum(axis=0), 0)
assert np.isclose(cross2(r_vec, F2).sum(), -M)
assert np.allclose(F.sum(axis=0), -F_load)
assert worst in (0, 1)
assert not rows[0][9] and rows[1][9]
print("checks passed")

## SAVING

header = ["size", "F_max_N", "n_shank", "n_thread", "sigma_bearing_MPa", "F_i_kN", "n_slip_mu0.3", "n_slip_mu0.2", "T_Nm", "ok"]
with open(here / "results.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(header)
    w.writerows(rows)

fig, ax = plt.subplots(figsize=(8, 5.5))
ax.add_patch(plt.Rectangle((-px/2 - 20, -py/2 - 20), px + 40, py + 40, fill=False, color="#888888", lw=1))
scale = 11/1000 #mm of arrow per N
for (x, y), f1, f2, f in zip(xy, F1, F2, F):
    ax.add_patch(plt.Circle((x, y), 6.75, fill=False, color="#333333", lw=1.5))
    ax.arrow(x, y, *(f1*scale), color="#888888", width=1.2, length_includes_head=True)
    ax.arrow(x, y, *(f2*scale), color="#eb6834", width=1.2, length_includes_head=True)
    ax.arrow(x, y, *(f*scale), color="#2a78d6", width=1.8, length_includes_head=True)
for i, (x, y) in enumerate(xy):
    ax.annotate(f"{F_mag[i]/1000:.2f} kN", (x, y), textcoords="offset points",
                xytext=(-62 if x < 0 else 12, -20 if y < 0 else 12), fontsize=10, color="#333333")
ax.arrow(-150, 30, 0, -60, color="#333333", width=1.5, length_includes_head=True)
ax.annotate(f"P = {P/1000:.0f} kN\nat x = -{e:.0f} mm\n(off the plot)", (-145, 32), fontsize=9, color="#333333")
ax.plot([], [], color="#888888", lw=2, label="primary P/4")
ax.plot([], [], color="#eb6834", lw=2, label="secondary Mr/Σr²")
ax.plot([], [], color="#2a78d6", lw=3, label="resultant")
ax.legend(frameon=False, loc="lower right", fontsize=9)
ax.set_aspect("equal")
ax.set_xlim(-160, 160)
ax.set_ylim(-145, 145)
ax.set_xlabel("x (mm)")
ax.set_ylabel("y (mm)")
ax.set_title("Bolt forces on the plate: the two bolts nearest the load carry the most")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(here / "figures" / "04_bolt_forces.png", dpi=200)

labels = ["Bolt", "F max (N)", "n shank", "n threads", "σ bearing (MPa)", "F_i (kN)", "n slip μ=0.3", "n slip μ=0.2", "T (N·m)"]
fig, ax = plt.subplots(figsize=(12, 1.6))
ax.axis("off")
tbl = ax.table(cellText=[row[:9] for row in rows], colLabels=labels, loc="center", cellLoc="center")
tbl.auto_set_font_size(False)
tbl.set_fontsize(10)
tbl.scale(1, 1.7)
for j in range(len(labels)):
    tbl[0, j].set_facecolor("#dddddd")
    tbl[2, j].set_facecolor("#c8ecc8")
tbl[1, 6].set_facecolor("#ffc8c8")
ax.set_title("ISO 8.8, worst bolt, targets n shear ≥ 2 and n slip ≥ 1.5")
fig.tight_layout()
fig.savefig(here / "figures" / "04_bolt_table.png", dpi=200)
