import csv
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

here = Path(__file__).parent
(here / "figures").mkdir(exist_ok=True)

P = 3000.0 #W
n1 = 1440 #rpm
Np, Ng = 20, 64
i = Ng / Np
phi = np.deg2rad(20)

HB = 300
S_t = 0.533*HB + 88.3 #MPa
S_c = 2.22*HB + 200 #MPa
Cp = 191.0 #sqrt(MPa)
SF_target, SH_target = 1.5, 1.2

Yp = 0.322
Yg = 0.422 + (Ng - 60)/(75 - 60)*(0.435 - 0.422)

Tp = P / (2*np.pi*n1/60) * 1000 #N-mm
Tg = Tp * i

def pair(m):
    F = 10*m
    dp, dg = m*Np, m*Ng
    V = np.pi*dp/1000*n1/60
    Kv = (6.1 + V)/6.1
    Wt = 2*Tp/dp
    sig_p = Kv*Wt/(F*m*Yp)
    sig_g = Kv*Wt/(F*m*Yg)
    r1, r2 = dp*np.sin(phi)/2, dg*np.sin(phi)/2
    sig_c = Cp*np.sqrt(Kv*Wt/(F*np.cos(phi))*(1/r1 + 1/r2))
    return dict(m=m, F=F, dp=dp, dg=dg, V=V, Kv=Kv, Wt=Wt, sig_p=sig_p, sig_g=sig_g,
                sig_c=sig_c, SF=S_t/sig_p, SH=S_c/sig_c, r1=r1, r2=r2)

## TRADE STUDY

rows = [pair(m) for m in (2.0, 2.5, 3.0)]
print(f"S_t = {S_t:.0f} MPa, S_c = {S_c:.0f} MPa, Tp = {Tp/1000:.2f} N-m, Tg = {Tg/1000:.2f} N-m\n")
print(f"{'m':>5s}{'F':>5s}{'V':>7s}{'Kv':>6s}{'Wt':>7s}{'sig_p':>8s}{'sig_c':>8s}{'S_F':>7s}{'S_H':>7s}{'S_H^2':>7s}  ok")
for r in rows:
    ok = r["SF"] >= SF_target and r["SH"] >= SH_target
    print(f"{r['m']:5.1f}{r['F']:5.0f}{r['V']:7.2f}{r['Kv']:6.2f}{r['Wt']:7.1f}{r['sig_p']:8.1f}{r['sig_c']:8.1f}"
          f"{r['SF']:7.2f}{r['SH']:7.2f}{r['SH']**2:7.2f}  {'yes' if ok else 'no'}")

d = pair(2.5)
m, F = d["m"], d["F"]

## CHECKS

C = (d["dp"] + d["dg"])/2
rap, rag = d["dp"]/2 + m, d["dg"]/2 + m
rbp, rbg = d["dp"]/2*np.cos(phi), d["dg"]/2*np.cos(phi)
mc = (np.sqrt(rap**2 - rbp**2) + np.sqrt(rag**2 - rbg**2) - C*np.sin(phi)) / (np.pi*m*np.cos(phi))

s2 = np.sin(phi)**2
Np_min = 2/((1 + 2*i)*s2) * (i + np.sqrt(i**2 + (1 + 2*i)*s2))

ht = 2.25*m
def rim(d_pitch, bore, t2):
    root = d_pitch/2 - 1.25*m
    return (root - (bore/2 + t2)) / ht

mB_p = rim(d["dp"], 25, 3.3)
mB_g = rim(d["dg"], 38, 3.3)

print(f"\nm = 2.5: C = {C:.1f} mm, contact ratio = {mc:.2f}")
print(f"min pinion teeth (no interference) = {Np_min:.1f} -> {int(np.ceil(Np_min))}, have {Np}")
print(f"rim backup ratio: pinion {mB_p:.2f}, gear {mB_g:.2f} (want >= 1.2)")

## TORQUE LIMITS

Wt_c = (S_c/(SH_target*Cp))**2 * F*np.cos(phi) / (d["Kv"]*(1/d["r1"] + 1/d["r2"]))
Wt_b = S_t/SF_target * F*m*Yp / d["Kv"]
Wt_allow = min(Wt_c, Wt_b)
mode = "contact" if Wt_c < Wt_b else "bending"
T_out = Wt_allow*d["dg"]/2/1000
T_in = T_out/i
print(f"\nallowable Wt: contact {Wt_c:.0f} N, bending {Wt_b:.0f} N -> {mode} governs")
print(f"T_out,max = {T_out:.1f} N-m, T_in,max = {T_in:.1f} N-m (running at {Tg/1000:.1f} N-m)")

## CHECKING

assert abs(2*Tg/d["dg"] - d["Wt"]) < 1e-9
assert 1 < mc < 2
assert Np >= Np_min
print("checks passed")

## SAVING

with open(here / "results.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["m_mm", "F_mm", "V_mps", "Kv", "Wt_N", "sigma_pinion_MPa", "sigma_c_MPa", "S_F", "S_H", "S_H2"])
    for r in rows:
        w.writerow([r["m"], r["F"], round(r["V"], 2), round(r["Kv"], 3), round(r["Wt"], 1),
                    round(r["sig_p"], 1), round(r["sig_c"], 1), round(r["SF"], 2), round(r["SH"], 2), round(r["SH"]**2, 2)])

labels = ["m (mm)", "F (mm)", "Kv", "Wt (N)", "σ bend (MPa)", "σ contact (MPa)", "S_F", "S_H", "S_H²"]
cells = [[r["m"], r["F"], f"{r['Kv']:.2f}", f"{r['Wt']:.0f}", f"{r['sig_p']:.0f}", f"{r['sig_c']:.0f}",
          f"{r['SF']:.2f}", f"{r['SH']:.2f}", f"{r['SH']**2:.2f}"] for r in rows]
fig, ax = plt.subplots(figsize=(10, 2.2))
ax.axis("off")
tbl = ax.table(cellText=cells, colLabels=labels, loc="center", cellLoc="center")
tbl.auto_set_font_size(False)
tbl.set_fontsize(11)
tbl.scale(1, 1.7)
for j in range(len(labels)):
    tbl[0, j].set_facecolor("#dddddd")
    tbl[2, j].set_facecolor("#c8ecc8")
for j in (7, 8):
    tbl[1, j].set_facecolor("#ffc8c8")
ax.set_title("20:64 spur pair, 3 kW at 1440 rpm, AISI 4140 300 HB (targets S_F ≥ 1.5, S_H ≥ 1.2)")
fig.tight_layout()
fig.savefig(here / "figures" / "02_sf_table.png", dpi=200)
