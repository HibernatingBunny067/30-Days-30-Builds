"""Day 05: hand estimate of mass and axial inertia for the rotating parts.

Every part is treated as a stack of solid or hollow cylinders:
    m = rho * pi/4 * (D^2 - d^2) * L
    J = m/8 * (D^2 + d^2)          (about the shaft axis)

Simplifications (each one is a reason the Fusion numbers will differ):
- keyseats, fillets and chamfers are ignored
- gears are discs at the pitch diameter (teeth are about half solid
  between root and tip, so the pitch circle is a fair equivalent)
- bearings are the solid rings used in the CAD model, not real bearings
- sleeves, keys, pulley and coupling are not modelled yet

Writes mass_inertia.csv with empty Fusion columns to fill from
Inspect -> Properties.

Written with AI assistance (Claude), checked against the CAD sketches.
"""

import csv
import math
from pathlib import Path

RHO_STEEL = 7850.0  # kg/m^3
RATIO = 64 / 20     # gear ratio i = N_G / N_P = 3.2

# (length mm, outer diameter mm) from x = 0 at the bearing A end.
OUTPUT_SHAFT = [
    (16.0, 30.0),   # bearing A seat (6206)
    (22.0, 36.0),
    (12.5, 46.0),   # collar
    (25.0, 38.0),   # gear seat
    (64.5, 36.0),   # sleeve section
    (16.0, 30.0),   # bearing B seat (6206)
    (49.5, 28.0),   # seal journal
    (25.0, 25.0),   # pulley seat
]

INPUT_SHAFT = [
    (16.0, 25.0),   # bearing A seat (6005)
    (22.0, 30.0),   # bearing shoulder
    (12.5, 34.0),   # collar
    (105.5, 25.0),  # pinion seat, sleeve section and bearing B seat (6005)
    (49.5, 22.0),   # seal journal
    (25.0, 20.0),   # coupling end
]


def ring(D_mm, d_mm, L_mm, rho=RHO_STEEL):
    """Mass (kg) and axial inertia (kg m^2) of a hollow cylinder."""
    D, d, L = D_mm / 1e3, d_mm / 1e3, L_mm / 1e3
    m = rho * math.pi / 4 * (D**2 - d**2) * L
    J = m / 8 * (D**2 + d**2)
    return m, J


def stepped_shaft(segments):
    m = J = 0.0
    for L, D in segments:
        mi, Ji = ring(D, 0.0, L)
        m += mi
        J += Ji
    return m, J


parts = [
    # name, qty, group, (m, J) per part
    ("Output shaft", 1, "out", stepped_shaft(OUTPUT_SHAFT)),
    ("Gear 64T (m 2.5, F 25, bore 38)", 1, "out", ring(160.0, 38.0, 25.0)),
    ("Input shaft", 1, "in", stepped_shaft(INPUT_SHAFT)),
    ("Pinion 20T (m 2.5, F 25, bore 25)", 1, "in", ring(50.0, 25.0, 25.0)),
    ("Bearing 6206 (solid ring)", 2, "-", ring(62.0, 30.0, 16.0)),
    ("Bearing 6005 (solid ring)", 2, "-", ring(47.0, 25.0, 12.0)),
]

J_in = sum(J * q for _, q, g, (m, J) in parts if g == "in")
J_out = sum(J * q for _, q, g, (m, J) in parts if g == "out")
J_eq = J_in + J_out / RATIO**2
m_total = sum(m * q for _, q, _, (m, _) in parts)

print(f"{'Part':36s} {'qty':>3s} {'m (kg)':>8s} {'J (kg m^2)':>12s}")
for name, q, _, (m, J) in parts:
    print(f"{name:36s} {q:3d} {m:8.3f} {J:12.3e}")
print(f"\nRotating parts + bearings, total mass: {m_total:.2f} kg")
print(f"J_in  (input shaft + pinion):  {J_in:.3e} kg m^2")
print(f"J_out (output shaft + gear):   {J_out:.3e} kg m^2")
print(f"J_out / i^2 (seen at motor):   {J_out / RATIO**2:.3e} kg m^2")
print(f"J_eq at the input shaft:       {J_eq:.3e} kg m^2")

out = Path(__file__).with_name("mass_inertia.csv")
with out.open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["part", "qty", "m_hand_kg", "J_hand_kgm2", "m_fusion_kg", "J_fusion_kgm2"])
    for name, q, _, (m, J) in parts:
        w.writerow([name, q, f"{m:.4f}", f"{J:.4e}", "", ""])
    w.writerow(["J_in", "", "", f"{J_in:.4e}", "", ""])
    w.writerow(["J_out", "", "", f"{J_out:.4e}", "", ""])
    w.writerow(["J_eq_input", "", "", f"{J_eq:.4e}", "", ""])
print(f"\nWrote {out.name}")
