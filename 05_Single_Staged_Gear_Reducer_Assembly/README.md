# Day 05: Single-Stage Gear Reducer Assembly ⭐

![Assembly orbit](figures/05_orbit.gif)

Block 1 closer. The parts from Days 1–3 (output shaft, spur gear pair, bearings, housing) go into one Fusion assembly that turns at 3.2 : 1.

> **Short version today.** The assembly, the new input shaft and the hand mass/inertia estimate are here. Interference check, Fusion mass comparison, sleeves, keys, pulley, cover, end caps, exploded view, GA drawing and BOM are still to come and will be added to this folder.

## Problem

| Quantity | Value |
|---|---|
| Ratio | 3.2 (20T : 64T), $m$ = 2.5, $F$ = 25 mm |
| Centre distance | 105 mm |
| Speeds | 1440 rpm in, 450 rpm out |
| Torques | 19.9 N·m in, 63.7 N·m out (nominal) |
| Bearings | 2 × 6206 on the output shaft, 2 × 6005 on the input shaft (Day 3) |

## 1. What is in the assembly

| Component | Qty | From |
|---|---|---|
| Output shaft | 1 | Day 1 |
| Input shaft | 1 | **New today** (below) |
| Pinion 20T, gear 64T | 1 + 1 | Day 2 |
| Bearing 6206, simplified solid ring | 2 | Day 3 |
| Bearing 6005, simplified solid ring | 2 | Day 3 |
| Housing base | 1 | Day 3 |

Joints: housing grounded; gears and bearings rigid to their shafts; one as-built revolute per shaft to the housing; Motion Link between the two revolutes (360° on the input against 112.5° on the output, reversed). Dragging the gear turns the pinion.

## 2. The input shaft

Day 1 only designed the output shaft. The input shaft uses the same axial layout, so the pinion lines up with the gear and the bearing shoulders line up with the housing walls, with smaller diameters for the lower torque (19.9 N·m vs 63.7 N·m):

| x (mm) | Output shaft | Input shaft | Role |
|---|---|---|---|
| 0–16 | Ø30 | Ø25 | Bearing A seat |
| 16–38 | Ø36 | Ø30 | Bearing shoulder |
| 38–50.5 | Ø46 | Ø34 | Collar, locates the gear / pinion |
| 50.5–75.5 | Ø38 | Ø25 | Gear / pinion seat |
| 75.5–140 | Ø36 | Ø25 | Sleeve section |
| 140–156 | Ø30 | Ø25 | Bearing B seat |
| 156–205.5 | Ø28 | Ø22 | Seal journal |
| 205.5–230.5 | Ø25 | Ø20 | Pulley / coupling end |

On the input shaft, x = 50.5 to 156 is one plain Ø25 section, so the pinion, sleeve and bearing B can all slide on from the coupling end.

Things I only found out by assembling:

- **Shoulder fillets are set by the bearing, not by fatigue.** The shaft fillet has to be smaller than the bearing's corner chamfer, or the bearing sits on the fillet instead of the shoulder. Day 1 used r = 1.0 at the 6206 shoulders, which matches its 1.0 mm chamfer; the 6005 only allows about 0.6 mm.
- **The pinion is close to needing to be cut into the shaft.** Root diameter 43.75 mm, Ø25 bore, 8 × 7 key: about 6.1 mm of steel between the keyway and the tooth roots, about 2.4 $m$. The usual rule of thumb is about 2.5 $m$; below that the pinion is made integral with the shaft.
- **Each gear needs something on its open side.** The key stops the gear turning on the shaft, not sliding along it. The collar holds one side; the other side needs a spacer sleeve back to bearing B (a circlip groove would add a stress raiser the Day 1 fatigue check never saw).

## 3. Hand estimate of mass and inertia (`mass_estimate.py`)

Each part is a stack of cylinders, $m = \rho\,\tfrac{\pi}{4}(D^2-d^2)L$ and $J = \tfrac{m}{8}(D^2+d^2)$, steel at 7850 kg/m³. Gears are discs at the pitch diameter; keyseats and fillets are ignored.

| Part | Qty | Mass (kg) | $J$ about own axis (kg·m²) |
|---|---|---|---|
| Output shaft | 1 | 1.59 | 2.46 × 10⁻⁴ |
| Gear 64T | 1 | 3.72 | 1.26 × 10⁻² |
| Input shaft | 1 | 0.89 | 7.5 × 10⁻⁵ |
| Pinion 20T | 1 | 0.29 | 1.13 × 10⁻⁴ |
| Bearing 6206 (solid ring) | 2 | 0.29 each | |
| Bearing 6005 (solid ring) | 2 | 0.12 each | |

| Rotating group | $J$ (kg·m²) |
|---|---|
| $J_{in}$ = input shaft + pinion | 1.88 × 10⁻⁴ |
| $J_{out}$ = output shaft + gear | 1.28 × 10⁻² |
| $J_{out}/i^2$, seen from the motor | 1.25 × 10⁻³ |
| $J_{eq} = J_{in} + J_{out}/i^2$ | 1.44 × 10⁻³ |

**Takeaway:** dividing by $i^2$ = 10.24 cuts the output side's inertia by 10×, but it still ends up **6.7× bigger** than the input side's own inertia, because the Ø160 gear is 3.7 kg and its inertia goes with $D^2$. The motor mostly feels the big gear, not its own shaft. Day 24 (torsional vibration) and Day 30 (control) start from these numbers.

The solid bearing rings are heavier than real bearings (no gaps between balls), and the pulley and sleeves are not in yet, so $J_{out}$ will grow.

## 4. Still to do

- [ ] Inspect → Interference at 2–3 shaft positions
- [ ] Materials on every component, Fusion mass and $J$ vs the hand estimate (target ±10 % mass, ±15 % $J$)
- [ ] Drive Joints check: 360° on the input gives exactly 112.5° on the output
- [ ] Spacer sleeves, keys, pulley
- [ ] Cover, end caps, flange bolts, dowels
- [ ] Exploded view (Animation workspace), GA drawing with a section through both shafts, BOM

## Run

```bash
python mass_estimate.py
```

Prints the table above and writes `mass_inertia.csv` (Fusion columns left empty until filled in).

## AI use

`mass_estimate.py` was written by Claude (AI).

## References

- Budynas & Nisbett, *Shigley's Mechanical Engineering Design* (shafts, keys, gear trains, bearing mounting).
- SKF deep groove ball bearing catalogue (6206, 6005 dimensions and mounting).
- Autodesk Fusion documentation (joints, Motion Link, Interference).
