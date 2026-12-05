# Day 06: Plate with a Hole, Mesh Convergence

![Normal XX stress, fine mesh, d/W = 0.4](figures/d40_fine_mesh.png)

A steel plate 100 mm wide and 10 mm thick, with a central hole, is pulled at 40 MPa. This is Block 2's first FEA build, and the questions are:

1. What is the peak stress at the edge of the hole, and how does it compare with Peterson's chart?
2. How fine does the mesh have to be before the FEA number can be trusted?

**Result:** for all three hole sizes, the peak stress changes by less than 0.5% between the last two meshes. FEA sits **above** Peterson's curve every time:

| d/W | Peterson $K_{t,n}$ | FEA $K_{t,n}$ | Difference | Target | Verdict |
|---|---|---|---|---|---|
| 0.2 | 2.507 | 2.609 | **+4.1%** | ±3% | **Fails** |
| 0.4 | 2.233 | 2.282 | +2.2% | ±3% | Passes |
| 0.6 | 2.106 | 2.150 | +2.1% | ±5% | Passes |

The gap is largest for the smallest hole, where the plate is thickest relative to the hole (t/d = 0.5). That fits a 3D effect that Peterson's 2D chart leaves out, but it isn't confirmed yet (see section 4).

## Problem

| Quantity | Value |
|---|---|
| Plate | W = 100 mm, L = 400 mm, t = 10 mm |
| Holes | d = 20, 40, 60 mm (d/W = 0.2, 0.4, 0.6) |
| Load | uniform tension, $\sigma_{gross}$ = 40 MPa on the end face (P = 40 kN on the full plate) |
| Material | steel, linear elastic ($K_t$ does not depend on E) |
| Model | 1/8 of the plate: a quarter in plane, half the thickness |
| Convergence target | peak stress changes < 2% between the last two meshes |

## 1. Hand calc (`hand_calculation.py`)

Peterson's chart for a finite-width plate uses the **net-section** stress. The same peak stress gives a different $K_t$ depending on which nominal stress you divide by:

$$\sigma_{net} = \frac{P}{(W-d)\,t}, \qquad K_{t,n} = \frac{\sigma_{max}}{\sigma_{net}}, \qquad K_{t,g} = \frac{\sigma_{max}}{\sigma_{gross}} = \frac{K_{t,n}}{1-d/W}$$

with the curve fit to Peterson's chart

$$K_{t,n} \approx 3.000 - 3.140\left(\tfrac{d}{W}\right) + 3.667\left(\tfrac{d}{W}\right)^2 - 1.527\left(\tfrac{d}{W}\right)^3$$

| d/W | $\sigma_{net}$ (MPa) | $K_{t,n}$ | $K_{t,g}$ | $\sigma_{max}$ target (MPa) |
|---|---|---|---|---|
| 0.2 | 50.0 | 2.51 | 3.13 | 125.3 |
| 0.4 | 66.7 | 2.23 | 3.72 | 148.9 |
| 0.6 | 100.0 | 2.11 | 5.27 | 210.6 |

Every peak is below yield (250 MPa), so a linear model is valid.

![K_t against d/W, both definitions](figures/06_kt_hand_calc.png)

## 2. FEA set-up (Fusion, Static Stress)

The plate is symmetric about three planes, so only 1/8 of it is modelled: 200 × 50 mm with a quarter hole, extruded 5 mm. The hole diameter is a user parameter, `hole_d`, with one design file per hole size.

| Face | Constraint | What it represents |
|---|---|---|
| x = 0 (ligament next to the hole) | Frictionless ($u_x$ = 0) | symmetry plane across the load |
| y = 0 (along the load axis) | Frictionless ($u_y$ = 0) | symmetry plane along the load |
| z = 0 | Frictionless ($u_z$ = 0) | mid-thickness plane of the real plate |
| x = 200 mm (end face) | 40 MPa tension (10 kN) | the applied load |

Each cut face is a symmetry plane: material there can slide along the plane but not move through it. A **fixed** constraint would also stop the plate thinning under load (the Poisson contraction) and give a different problem. Without the z = 0 cut, nothing stops the model sliding through its thickness, so the solver has no unique solution.

The mesh uses Fusion solid tetrahedral elements. The global size is the average element size as a % of model size (10%, 5%, 3%), plus a local mesh control on the hole face at r/5, r/10 and r/20 (r is the hole radius).

## 3. Mesh convergence

Peak **Normal XX** at the hole edge on the ligament (x = 0, y = d/2), read from the max probe in each screenshot. Full data: `results/06_results_table.csv`.

### d/W = 0.2 (d = 20 mm, $\sigma_{net}$ = 50.0 MPa, Peterson $\sigma_{max}$ = 125.3 MPa)

| Mesh | Global | Hole face | Nodes | Elements | Peak σxx (MPa) | $K_{t,n}$ | $K_{t,g}$ | Change in σxx |
|---|---|---|---|---|---|---|---|---|
| Coarse | 10% | 2 mm | 1 555 | 828 | 127.462 | 2.549 | 3.187 | n/a |
| Medium | 5% | 1 mm | 9 735 | 6 120 | 130.336 | 2.607 | 3.258 | +2.25% |
| Fine | 3% | 0.5 mm | 49 980 | 33 990 | **130.456** | **2.609** | **3.261** | **+0.09%** |

### d/W = 0.4 (d = 40 mm, $\sigma_{net}$ = 66.7 MPa, Peterson $\sigma_{max}$ = 148.9 MPa)

| Mesh | Global | Hole face | Nodes | Elements | Peak σxx (MPa) | $K_{t,n}$ | $K_{t,g}$ | Change in σxx |
|---|---|---|---|---|---|---|---|---|
| Coarse | 10% | 4 mm | 747 | 324 | 146.429 | 2.196 | 3.661 | n/a |
| Medium | 5% | 2 mm | 3 785 | 2 076 | 151.683 | 2.275 | 3.792 | +3.59% |
| Fine | 3% | 1 mm | 18 447 | 11 880 | **152.117** | **2.282** | **3.803** | **+0.29%** |

### d/W = 0.6 (d = 60 mm, $\sigma_{net}$ = 100.0 MPa, Peterson $\sigma_{max}$ = 210.6 MPa)

| Mesh | Global | Hole face | Nodes | Elements | Peak σxx (MPa) | $K_{t,n}$ | $K_{t,g}$ | Change in σxx |
|---|---|---|---|---|---|---|---|---|
| Coarse | 10% | 6 mm | 918 | 405 | 211.025 | 2.110 | 5.276 | n/a |
| Medium | 5% | 3 mm | 4 715 | 2 616 | 214.099 | 2.141 | 5.352 | +1.46% |
| Fine | 3% | 1.5 mm | 12 159 | 7 344 | **214.969** | **2.150** | **5.374** | **+0.41%** |

![Peak σxx / Peterson against element count](figures/06_convergence.png)

In every case the peak rises as the mesh is refined, and each step changes it less. The hole-face size halves at each step, so a Richardson estimate with $r$ = 2 gives:

| d/W | Observed order $p$ | $\sigma_\infty$ (MPa) | Above the fine mesh by |
|---|---|---|---|
| 0.2 | 4.6 | 130.46 | 0.00% |
| 0.4 | 3.6 | 152.16 | 0.03% |
| 0.6 | 1.8 | 215.31 | 0.16% |

The fine meshes are effectively converged. Treat these as a cross-check rather than exact values: the global size didn't halve at each step, so $r$ = 2 is only approximate.

Every peak sits at the hole edge on the ligament, as theory says. Where the label is readable on the fine meshes, the peak is at z = 0, which is mid-thickness of the real plate.

| d/W | Coarse | Medium | Fine |
|---|---|---|---|
| 0.2 | ![](figures/d20_bad_mesh.png) | ![](figures/d20_medium_mesh.png) | ![](figures/d20_fine_mesh.png) |
| 0.4 | ![](figures/d40_bad_mesh.png) | ![](figures/d40_medium_mesh.png) | ![](figures/d40_fine_mesh.png) |
| 0.6 | ![](figures/d60_bad_mesh.png) | ![](figures/d60_medium_mesh.png) | ![](figures/d60_fine_mesh.png) |

**The 117 MPa run.** An earlier d/W = 0.4 screenshot showed a von Mises peak of 117.1 MPa, 21% below the hand calc. It cannot come from the same solution as these results. The hole surface is traction-free, so one principal stress there is zero, which forces von Mises to be at least $\tfrac{\sqrt{3}}{2}\sigma_{xx}$ ≈ 127 MPa at the coarse-mesh peak. It most likely came from an earlier set-up, so it is left out of the study.

## 4. Comparison with Peterson

| d/W | t/d | Peterson $K_{t,n}$ | FEA $K_{t,n}$ | Difference | Peterson $\sigma_{max}$ (MPa) | FEA $\sigma_{max}$ (MPa) | Peterson $K_{t,g}$ | FEA $K_{t,g}$ |
|---|---|---|---|---|---|---|---|---|
| 0.2 | 0.50 | 2.507 | 2.609 | **+4.1%** | 125.3 | 130.5 | 3.133 | 3.261 |
| 0.4 | 0.25 | 2.233 | 2.282 | +2.2% | 148.9 | 152.1 | 3.722 | 3.803 |
| 0.6 | 0.17 | 2.106 | 2.150 | +2.1% | 210.6 | 215.0 | 5.265 | 5.374 |

![FEA K_t against the Peterson curve](figures/06_kt_vs_dW.png)

The FEA sits **above** the chart for every hole, and the mesh can't explain that: all three are converged to within 0.5%. Two causes remain:

1. **3D thickness effect (most likely).** Peterson's curve is a 2D (plane stress) result. In a real plate, the hole-edge stress is higher at mid-thickness than at the free surfaces, and mid-thickness is where these peaks sit. The effect should grow as the plate gets thicker relative to the hole, and it does: +4.1% at t/d = 0.5 against about +2% at t/d = 0.25 and 0.17.
2. **The curve fit itself.** It's a polynomial fit to the chart, not the chart. The Peterson chart readings aren't filled in yet, so how far the fit is from the chart is still unknown.

d/W = 0.2 fails the ±3% target by 1.1 percentage points. I'm reporting that as a result, not hiding it. The check that would settle it: probe σxx on the free surface (z = 5 mm) of the d/W = 0.2 fine mesh. If the 3D effect is the cause, the surface value should land closer to Peterson than the mid-plane peak does.

## Takeaway

- **Say which nominal stress.** At d/W = 0.6, the same 215 MPa peak is $K_t$ = 2.15 on the net section and 5.37 on the gross section.
- **Refine where the gradient is.** With a local mesh control on the hole at r/10, the peak was within 0.1–0.4% of the r/20 mesh for all three holes. For Days 7 and 8: start with a local size of about a tenth of the fillet or hole radius, then refine once to confirm.
- **A converged answer can still disagree with the chart.** Once the mesh is ruled out, the gap is physics or the reference. Here it grows with t/d, which points at the 2D assumption behind the chart.

## Still to do

- [ ] Probe σxx at the free surface (z = 5 mm) on the d/W = 0.2 fine mesh, to test the thickness explanation.
- [ ] Fill in the Peterson chart readings in `kt_chart` in `hand_calculation.py`.
- [ ] Screenshots of the set-up, with constraints visible, in `cad/`.

## Run

```bash
python hand_calculation.py
python convergence.py
```

- `hand_calculation.py` writes `results/06_hand_calc.csv` and `figures/06_kt_hand_calc.png`.
- `convergence.py` reads the Fusion results in `results/06_results_table.csv`. It prints the convergence and Richardson estimates for each d/W, and writes `results/06_kt_summary.csv`, `figures/06_convergence.png` and `figures/06_kt_vs_dW.png`.

To add a run, append a row to the CSV and rerun. The FEA was run in Autodesk Fusion (Static Stress).

## AI use

In `hand_calculation.py`, the functions down to `sigma_max()` are my own; the table, checks, CSV and plot were written by Claude (AI). `convergence.py` was written by Claude from my Fusion results. Claude also helped me check the Fusion set-up and drafted this README from my results and screenshots.

## References

- W. D. Pilkey and D. F. Pilkey, *Peterson's Stress Concentration Factors*, Wiley.
- R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*, McGraw-Hill (stress concentration charts, Appendix A-15).
- W. C. Young and R. G. Budynas, *Roark's Formulas for Stress and Strain*, McGraw-Hill.
