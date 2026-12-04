# Day 06: Plate with a Hole, Mesh Convergence

![Normal XX stress, fine mesh, d/W = 0.4](figures/d40_fine_mesh.png)

A steel plate 100 mm wide and 10 mm thick, with a central hole, is pulled at 40 MPa. This is Block 2's first FEA build, and the questions are:

1. What is the peak stress at the edge of the hole, and how does it compare with Peterson's chart?
2. How fine does the mesh have to be before the FEA number can be trusted?

**Result so far (d/W = 0.4):** the converged peak σxx is **152.1 MPa**, which gives $K_{t,n}$ = **2.28** against Peterson's 2.23 (**+2.2%**, inside the ±3% target). The last two meshes differ by **0.29%**, and a Richardson estimate puts the limit at 152.16 MPa. d/W = 0.2 and 0.6 are still to run.

## Problem

| Quantity | Value |
|---|---|
| Plate | W = 100 mm, L = 400 mm, t = 10 mm |
| Hole | d = 40 mm (d/W = 0.4); 20 and 60 mm still to run |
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

The plate is symmetric about three planes, so only 1/8 of it is modelled: 200 × 50 mm with a quarter hole, extruded 5 mm. The hole diameter is a user parameter, `hole_d`.

| Face | Constraint | What it represents |
|---|---|---|
| x = 0 (ligament next to the hole) | Frictionless ($u_x$ = 0) | symmetry plane across the load |
| y = 0 (along the load axis) | Frictionless ($u_y$ = 0) | symmetry plane along the load |
| z = 0 | Frictionless ($u_z$ = 0) | mid-thickness plane of the real plate |
| x = 200 mm (end face) | 40 MPa tension (10 kN) | the applied load |

Each cut face is a symmetry plane: material there can slide along the plane but not move through it. A **fixed** constraint would also stop the plate thinning under load (the Poisson contraction) and give a different problem. Without the z = 0 cut, nothing stops the model sliding through its thickness, so the solver has no unique solution.

## 3. Mesh convergence (d/W = 0.4)

Fusion solid tetrahedral elements. The global size is the average element size as a % of model size, plus a local mesh control on the hole face.

| Mesh | Global | Hole face | Nodes | Elements | Peak σxx (MPa) | $K_{t,n}$ | $K_{t,g}$ | Change in σxx |
|---|---|---|---|---|---|---|---|---|
| Coarse | 10% | 4 mm | 747 | 324 | 146.429 | 2.196 | 3.661 | n/a |
| Medium | 5% | 2 mm | 3 785 | 2 076 | 151.683 | 2.275 | 3.792 | +3.59% |
| Fine | 3% | 1 mm | 18 447 | 11 880 | **152.117** | **2.282** | **3.803** | **+0.29%** |

All values come from the max probe in each screenshot. $K_{t,n}$ uses $\sigma_{net}$ = 66.67 MPa and $K_{t,g}$ uses $\sigma_{gross}$ = 40 MPa. Data: `results/06_results_table.csv`.

The peak rises as the mesh is refined, and each step changes it less. The hole-face size halves each time (4 → 2 → 1 mm), so a Richardson estimate with $r$ = 2 gives an observed order $p \approx$ 3.6 and a limit $\sigma_\infty \approx$ **152.16 MPa**. That's only 0.03% above the fine mesh. Treat it as a cross-check, not an exact value: the global size didn't halve each step, so $r$ = 2 is only approximate.

![Peak σxx against element count](figures/06_convergence.png)

On the fine mesh, the peak sits exactly where theory puts it: the hole edge on the ligament (x = 0, y = 20 mm), at z = 0, which is mid-thickness of the real plate.

| Coarse (Normal XX) | Medium (Normal XX) |
|---|---|
| ![Coarse mesh](figures/d40_bad_mesh.png) | ![Medium mesh](figures/d40_medium_mesh.png) |

Even the coarse mesh, with only 324 elements, gets σxx within 3.7% of the fine mesh. That's because the 4 mm local control on the hole face puts small elements where the stress changes fastest.

An earlier screenshot showed a von Mises peak of 117.1 MPa, 21% below the hand calc. It cannot come from the same solution as these results. The hole surface is traction-free, so one principal stress there is zero, which forces von Mises to be at least $\tfrac{\sqrt{3}}{2}\sigma_{xx}$ ≈ 127 MPa at the coarse-mesh peak. It most likely came from an earlier set-up, so it is left out of the study.

## 4. Comparison with Peterson (d/W = 0.4)

| Quantity | Hand calc (Peterson fit) | FEA (fine mesh) | Difference |
|---|---|---|---|
| $\sigma_{max}$ | 148.9 MPa | 152.1 MPa | +2.2% |
| $K_{t,n}$ (net section) | 2.233 | 2.282 | +2.2% |
| $K_{t,g}$ (gross section) | 3.722 | 3.803 | +2.2% |

The FEA sits a little **above** the chart. Peterson's curve is a 2D (plane stress) result. In a real 10 mm plate, the hole-edge stress is a few percent higher at mid-thickness than at the free surfaces, and mid-thickness is where the FEA peak sits. The curve fit also carries its own small error relative to the chart.

## Takeaway

- **Say which nominal stress.** The same 152 MPa peak is $K_t$ = 2.28 on the net section and 3.80 on the gross section.
- **Refine where the gradient is.** With a local mesh control on the hole, 324 elements came within 3.7% of the converged peak. The 21% miss came from reading a result whose set-up I couldn't account for, not from the mesh.
- **A guide for Days 7 and 8:** at this hole, a 2 mm local mesh (about a tenth of the hole radius) was already within 0.3% of the 1 mm mesh. That's one hole size so far, so treat it as a starting point and still run the convergence check.

## Still to do

- [ ] d/W = 0.2 and 0.6: the same three-level convergence study.
- [x] Read Normal XX on the coarse d/W = 0.4 study.
- [ ] Fill in the Peterson chart readings in `kt_chart` in `hand_calculation.py`.
- [x] `results/06_results_table.csv` started (d/W = 0.4).
- [x] Convergence plot (peak σxx against element count): `convergence.py`.
- [ ] Screenshots of the set-up, with constraints visible, in `cad/`.

## Run

```bash
python hand_calculation.py
python convergence.py
```

`hand_calculation.py` writes `results/06_hand_calc.csv` and `figures/06_kt_hand_calc.png`. `convergence.py` reads the Fusion results in `results/06_results_table.csv` and writes `figures/06_convergence.png`. To add a run, append a row to the CSV and run it again. The FEA was run in Autodesk Fusion (Static Stress).

## AI use

In `hand_calculation.py`, the functions down to `sigma_max()` are my own; the table, checks, CSV and plot were written by Claude (AI). `convergence.py` was written by Claude from my Fusion results. Claude also helped me check the Fusion set-up and drafted this README from my results and screenshots.

## References

- W. D. Pilkey and D. F. Pilkey, *Peterson's Stress Concentration Factors*, Wiley.
- R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*, McGraw-Hill (stress concentration charts, Appendix A-15).
- W. C. Young and R. G. Budynas, *Roark's Formulas for Stress and Strain*, McGraw-Hill.
