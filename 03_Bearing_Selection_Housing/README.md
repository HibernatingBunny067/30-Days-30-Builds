# Day 03: Bearing Selection and Housing

Select deep-groove ball bearings for the Day 1 output shaft and the Day 2 input shaft for an L10 life of 20 000 h, then build a parametric housing in Fusion that holds them at the 105 mm centre distance.

**Result:** output shaft **6206**, input shaft **6005**. The smaller 6006 passes the 20 000 h target on the output shaft, but only by 4 % on load rating. The 6206 has the same Ø30 bore and gives 72 000 h.

## Problem

| Quantity | Value |
|---|---|
| Output shaft | 450 rpm, bearing loads from Day 1: A = 813 N, B = 1355 N (radial only, spur gears) |
| Input shaft | 1440 rpm, pinion load 847 N split over a 140 mm span: A = 514 N, B = 333 N |
| Target life | L10 = 20 000 h, 90 % reliability |
| Application factor | $a_f$ = 1.2 |
| Bores | Ø30 output (Day 1 seats), Ø25 input |
| Catalogue | SKF, ratings in `bearing_spec_SKF/specification_schema.csv` |

## 1. Required rating (`bearings.ipynb`)

$$L_D = \frac{60\,n\,L_h}{10^6}, \qquad C_{req} = a_f\,F\,L_D^{1/3}$$

| Shaft | Bearing | F (N) | L_D (Mrev) | C_req (kN) |
|---|---|---|---|---|
| Output | A | 813 | 540 | 7.94 |
| Output | **B** | **1355** | 540 | **13.24** |
| Input | **A** | **514** | 1728 | **7.40** |
| Input | B | 333 | 1728 | 4.80 |

Both bearings on a shaft are the same type, so the heavier one on each shaft sets the size. The input bearing carries 37 % less load than output A but needs almost the same rating, because it turns 3.2 times more often.

## 2. Candidates and choice

$$L_{10,h} = \left(\frac{C}{a_f F}\right)^3 \frac{10^6}{60\,n}$$

| Shaft | Bearing | C (kN) | C / C_req | L10 (h) | Choice |
|---|---|---|---|---|---|
| Output | 6006 | 13.8 | 1.04 | 22 600 | passes, but too close |
| Output | **6206** | **20.3** | **1.53** | **72 000** | **chosen** |
| Input | **6005** | **11.9** | **1.61** | **83 000** | **chosen** |
| Input | 6205 | 14.8 | 2.00 | 160 000 | |

Every candidate passes 20 000 h, so I added a rule: **C must exceed C_req by 25 %**. Because life goes as C³, that is about 2× the target life (39 000 h), which covers uncertainty in belt tension and the rough application factor. The smallest bearing that meets it is chosen. All limiting speeds (≥ 15 000 rpm) are far above the running speeds.

![Bearing life vs rating](figures/03_life_vs_size.png)

## 3. Housing (Fusion)

Parametric box around the gear pair: cavity 235 × 185 mm (10 mm clearance to the Ø165 gear and Ø55 pinion tips), 10 mm side walls, 16 mm end walls holding the bearings 140 mm apart, bores Ø62 (6206) and Ø47 (6005) at 105 mm centres, split through the shaft axes into base and cover.

![Housing base with the cover hidden, gear pair and output shaft in place](figures/03_housing_render.png)

## Takeaway

Bearing life goes with the cube of C/P. The 6206 has only 1.47× the rating of the 6006 but 3.2× the life, for the same bore and 7 mm more outside diameter. The other way round: a 4 % margin on rating is only 13 % on life, and a 4 % error in the load would use it all up.

**Limitations:** basic L10 only (no $a_{ISO}$ life modification for lubrication or contamination); radial loads only; simple supports from Day 1. The housing has no bolt flanges, dowels, end caps or seals yet.

## Run

Open `bearings.ipynb` and run all cells. It writes `loads.csv`, `results.csv` and `figures/03_life_vs_size.png`.

## AI use

The calculations in `bearings.ipynb` are my own, REAMDE written with guidance from Claude (AI). The plotting cell and this README were written with Claude from my notebook results, and I checked the numbers against my hand calculation.

## References

- Budynas & Nisbett, *Shigley's Mechanical Engineering Design* (rolling-contact bearings).
- SKF online catalogue, deep groove ball bearings.
