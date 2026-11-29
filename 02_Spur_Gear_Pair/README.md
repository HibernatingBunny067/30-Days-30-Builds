# Day 02: Spur Gear Pair

Size the 20 : 64 spur pair that drives the Day 1 output shaft (3 kW, 1440 → 450 rpm), using Lewis bending and AGMA contact stress, then check contact ratio and interference and mesh the pair in Fusion.

**Result:** module 2.5 mm, face width 25 mm. Bending is never close to the limit ($S_F$ = 3.88); **contact stress (pitting) sets the module**. Module 2 fails contact ($S_H$ = 1.16 < 1.2).

## Problem

| Quantity | Value |
|---|---|
| Power, input speed | 3 kW, 1440 rpm |
| Teeth | 20 / 64 (ratio 3.2), 20° full depth |
| Material | AISI 4140 Q&T, 300 HB: $S_t$ = 248 MPa, $S_c$ = 866 MPa |
| Velocity factor | $K_v = (6.1 + V)/6.1$ (cut profile) |
| Face width | $F = 10m$ |
| Targets | $S_F \ge 1.5$, $S_H \ge 1.2$ |

## 1. Module trade study (`gears.py`)

Lewis: $\sigma = K_v W_t / (F m Y)$. Contact: $\sigma_c = C_p \sqrt{\dfrac{K_v W_t}{F\cos\phi}\left(\dfrac{1}{r_1} + \dfrac{1}{r_2}\right)}$.

![Module trade study](figures/02_sf_table.png)

| m (mm) | F (mm) | Wt (N) | σ bend (MPa) | σ contact (MPa) | S_F | S_H | S_H² |
|---|---|---|---|---|---|---|---|
| 2.0 | 20 | 995 | 115 | 744 | 2.15 | **1.16** | 1.35 |
| **2.5** | **25** | **796** | **64** | **554** | **3.88** | **1.56** | **2.44** |
| 3.0 | 30 | 663 | 40 | 437 | 6.23 | 1.98 | 3.92 |

Contact stress goes as $\sqrt{W_t}$, so $S_H^2$ is the number to compare with $S_F$. At m = 2.5 it is 2.44 against 3.88: pitting comes first.

## 2. Checks (m = 2.5)

| Check | Value | Result |
|---|---|---|
| Centre distance | 105 mm | |
| Contact ratio | 1.68 | pass (≥ 1.2) |
| Minimum pinion teeth, no interference | 15.1 → 16 | pass (20) |
| Rim backup ratio, pinion (Ø25 bore, 8 × 7 key) | 1.08 | **below 1.2**: AGMA rim factor would raise bending stress; bending margin is large, so acceptable, but a pinion-shaft (integral) would be better |
| Rim backup ratio, gear | 9.7 | pass |

## Limits

| | Value |
|---|---|
| Allowable $W_t$ from contact ($S_H$ = 1.2) | 1350 N |
| Allowable $W_t$ from bending ($S_F$ = 1.5) | 2058 N |
| **$T_{out,max}$** | **108.0 N·m** (contact governs) |
| **$T_{in,max}$** | **33.8 N·m** |
| Running output torque | 63.7 N·m |

Day 30 checks its motion profile against these.

## 3. Fusion

SpurGear add-in: module 2.5, 20° pressure angle, 20 T (bore Ø25) and 64 T (bore Ø38), 25 mm thick. Revolute joints 105 mm apart, Motion Link 360° : 112.5°, interference check.

![Gear pair meshing in Fusion](figures/02_mesh.gif)

[Full-quality video (MP4)](figures/02_mesh.mp4)

## Takeaway

For through-hardened steel at this size, pitting, not tooth breakage, sets the module. The pair has about 70 % torque headroom on contact (108 vs 63.7 N·m).

This matches the conventional wisdom of gear designing taught in standard university courses, *pitting* usually is the gear failure culprit

**Limitations:** simplified Lewis and AGMA forms (no geometry factors J and I, no overload, size, load distribution, life or reliability factors). A full AGMA rating is the next step.

## Run

```bash
python gears.py
```

## AI use

`gears.py` and this README were written with Claude (AI) from the method in my plan; I checked the numbers against my hand calculation.

## References

- Budynas & Nisbett, *Shigley's Mechanical Engineering Design* (spur gears).
- ANSI/AGMA 2001, for the full rating method.
