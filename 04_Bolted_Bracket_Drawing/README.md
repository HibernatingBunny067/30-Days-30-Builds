# Day 04: Bolted Bracket and Engineering Drawing
A 10 mm steel plate is bolted flat to a column with 4 bolts on an $80 \times 120$ mm rectangle. A $6 \text{kN}$ force load hangs $250$ mm out to the side.

The questions we try to answer broadly are:
1. How much force does the worst bolt carry ?
2. What bolts to use under standard metric bolts ? $M10$ or $M12$ ?

We investigate the various failure modes of the joints and propose a bolt and test it, first analytically (for now) later in sim (Fusion 360 simulation bench).

## Problem 

| Quantity | Value |
|---|---|
| Load | 6 kN vertical, 250 mm from the bolt-group centroid |
| Bolt pattern | 4 bolts, 80 × 120 mm, ISO 8.8 coarse |
| Plate | 10 mm S275 steel, Ø13.5 clearance holes |
| Preload | $F_i = 0.75\,A_t S_p$, $S_p$ = 580 MPa |
| Slip coefficient | μ = 0.3 (0.2 as a sensitivity check) |
| Targets | shear $n \ge 2$, slip $n \ge 1.5$ |

## 1. Bolt forces (`bolt_group.py`)

Primary shear $F' = P/4$ = 1.5 kN; secondary shear from $M = Pe$ = 1500 N·m, $F'' = M r / \sum r^2$ = 5.2 kN, perpendicular to each bolt's radius. Added as vectors, the two bolts nearest the load carry **6.16 kN**, the far two 4.54 kN.

![Bolt forces](figures/04_bolt_forces.png)

## 2. M10 or M12

![M10 vs M12](figures/04_bolt_table.png)

Both sizes pass in shear (M10: n = 4.7). But the joint should hold by friction from preload, not by bolts bearing on the hole walls. Slip: M10 gives 1.23 (fails 1.5), **M12 gives 1.79**. Choice: **M12 class 8.8, tightened to 88 N·m**. At μ = 0.2 (painted or oily faces) even M12 drops to 1.19, so the faying surfaces must be kept clean.

## 3. Drawing (Fusion)

![Drawing](figures/04_Drawing.png)

[Full drawing (PDF)](figures/Day_04_Bracket_Drawing.pdf)

Datums: A = mating face, B = bottom edge, C = right edge. Bolt holes: position Ø1.5 at MMC to A|B|C, which is the hole-minus-bolt clearance (13.5 − 12) for a floating fastener. Pin hole: Ø20 H7, position Ø0.1.

Drawing available [here](figures/Day_04_Bracket_Drawing.pdf)

**To fix:** hole-position dimensions should be basic (boxed); general tolerance note and title block to complete.

## Run

```bash
python bolt_group.py
```

## AI use

`bolt_group.py` was written by Claude (AI) from my problem set-up. Claude also explained the GD&T and drafted sections of this README.

## References

- Budynas & Nisbett, *Shigley's Mechanical Engineering Design* (bolted joints, eccentric shear).
- ISO 898-1, ISO 273, ISO 1101.
