# Day 09: My Own Truss Bridge Solver, and the Diagonal That Flips Sign

![A 100 kN truck crossing a 24 m Pratt truss bridge, members coloured by force; the middle diagonal U2L3 goes from squeezed to stretched](figures/09_truck_crossing.gif)

A truss bridge is a beam made of straight bars joined by pins. Each bar is either pulled (tension) or pushed (compression). This build writes a small finite element solver for 2D trusses, checks it against hand statics, and uses it to answer two questions:

1. When one truck rolls across, does each bar keep the same job the whole time?
2. What does the stiffness matrix "say" when a bridge is missing a bar?

**Result:** no. The middle diagonal $U_2L_3$ is **squeezed with 47.1 kN** when the truck is at 8 m, carries nothing at 9.6 m, and is **stretched with 70.7 kN** at 12 m. Every diagonal in the bridge changes sign as the truck passes. Delete one diagonal and the stiffness matrix gets a zero eigenvalue, whose eigenvector is the shape the bridge folds into. `np.linalg.solve` still returns an answer: a mid-span deflection of 4 × 10¹² m.

| Check | FE solver | Hand calc |
|---|---|---|
| Two-bar test, force in each bar | −7.0711 kN | $-P/\sqrt2$ = −7.0711 kN |
| Deck load, all 21 member forces | see table below | agree to 3 × 10⁻¹⁵ (relative) |
| Deck load, mid-span deflection | 31.8186 mm | 31.8186 mm (unit load) |
| Truck at 97 positions, all member forces | | agree to 3 × 10⁻¹⁵ |
| $U_2L_3$ force is zero when the truck is at | 9.600 m | 9.6 m |

A truss FE model has no mesh error: each bar really is a spring. So the solver and the hand calc should agree to round-off, and they do.

## Problem

A 6-panel Pratt truss: bottom nodes $L_0 \dots L_6$ at $(4i, 0)$ m, top nodes $U_1 \dots U_5$ at $(4i, 4)$ m. The diagonals slope down towards mid-span.

```
          U1 ── U2 ── U3 ── U4 ── U5
        ╱ │ ╲   │ ╲   │   ╱ │   ╱ │ ╲
      ╱   │   ╲ │   ╲ │ ╱   │ ╱   │   ╲
    L0 ── L1 ── L2 ── L3 ── L4 ── L5 ── L6
    ▲ pin                              ○ roller
```

| Quantity | Value | Note |
|---|---|---|
| Span × height | 24 m × 4 m | 6 panels of 4 m, diagonals at 45° |
| Members | 21 | 6 bottom chord, 4 top chord, 2 end posts, 5 verticals, 4 diagonals |
| Material | Steel, $E$ = 200 GPa | |
| Area | $A$ = 3000 mm², every member | |
| Supports | Pin at $L_0$, roller at $L_6$ | 3 reactions |
| Deck load (case A) | 100 kN down at each of $L_1 \dots L_5$ | 500 kN total |
| Truck (case B) | One 100 kN load at $x$ = 0 → 24 m | Shared linearly by the two nearest bottom nodes |
| Broken bridge | Case A with $U_2L_3$ deleted | 20 members |

**Maxwell's rule:** $m + r = 21 + 3 = 24 = 2j$ (12 joints), so the bridge is just rigid and statically determinate.

## 1. The solver (`truss2d.py`)

Each bar only stretches along its own axis, like a spring of stiffness $EA/L$. With $c = \cos\theta$, $s = \sin\theta$ taken from the node coordinates, its stiffness in global $x, y$ is

$$\mathbf{k}_e = \frac{EA}{L}\,\mathbf{g}\mathbf{g}^{\mathsf T},\qquad \mathbf{g} = \begin{bmatrix}-c & -s & c & s\end{bmatrix}^{\mathsf T}$$

$\mathbf g^{\mathsf T}\mathbf u_e$ is how much the bar gets longer, so the force in it afterwards is $N = \frac{EA}{L}\mathbf g^{\mathsf T}\mathbf u_e$ (tension positive).

The rest is bookkeeping:

1. **Assemble.** Node $i$ owns DOFs $2i$ and $2i+1$. Add each $4\times4$ $\mathbf k_e$ into the $24\times24$ $\mathbf K$ at its four DOFs.
2. **Supports.** Keep only the free rows and columns and solve $\mathbf K_{ff}\mathbf u_f = \mathbf F_f$.
3. **Recover.** Reactions $\mathbf R = \mathbf K\mathbf u - \mathbf F$; member forces from $N = \frac{EA}{L}\mathbf g^{\mathsf T}\mathbf u_e$.

The whole solver is about 40 lines. Its self-test is two bars at ±45° meeting at a loaded apex: each carries $-P/\sqrt2$, matched to 10⁻¹².

## 2. Deck load (`bridge.py`, `hand_calc.py`)

![Deck load: member forces and the deflected shape](figures/09_case_A.png)

| Member | $N$ (kN) | | Member | $N$ (kN) |
|---|---|---|---|---|
| $L_0L_1$, $L_1L_2$ | +250.0 | | $L_0U_1$ (end post) | −353.6 |
| $L_2L_3$ | +400.0 | | $L_1U_1$ | +100.0 |
| $U_1U_2$ | −400.0 | | $L_2U_2$ | −50.0 |
| $U_2U_3$ | −450.0 | | $L_3U_3$ | 0.0 |
| $U_1L_2$ | +212.1 | | $U_2L_3$ | +70.7 |

(The right half mirrors the left.) Reactions are 250 kN each. The mid-span deflection is **31.82 mm** (span/754). The largest stress is 150 MPa, in the top chord at mid-span.

**Hand calc.** `hand_calc.py` uses only statics, no matrices:
- **Chords from moments.** Cut through a panel and take moments about the joint where the other two cut bars meet. Bottom chord = $M/h$, top chord = $-M/h$, where $M$ is the bending moment of the bridge treated as a beam. Panel 3: $M(8)$ = 1600 kN·m gives $L_2L_3$ = 400 kN, and $M(12)$ = 1800 kN·m gives $U_2U_3$ = −450 kN.
- **Diagonals from shear.** The only cut bar that can carry vertical force is the diagonal, so $N = \pm\sqrt2\,V$. Panel 3: $V$ = 250 − 100 − 100 = 50 kN gives $U_2L_3$ = +70.7 kN.
- **Verticals from joints.** Vertical equilibrium of each top joint. Joint $U_3$ has only the two horizontal chords and the vertical, so $L_3U_3$ is **always** zero for loads on the deck.
- **Deflection by unit load.** $\delta = \sum N n L/EA$, with $n$ the forces from 1 N at $L_3$. The chords give 23.0 of the 31.8 mm, the end posts 4.7 mm and the web 4.1 mm.

## 3. The truck (`moving_load.py`)

![Influence lines of the middle diagonals and mid-span deflection](figures/09_influence_lines.png)

The truck is solved at 97 positions, 0.25 m apart. At each one every member force matches the hand calc.

**Why the middle diagonal flips.** $U_2L_3$ carries the shear in panel 3 (between $x$ = 8 and 12 m).
- Truck **beyond** the panel ($x \ge 12$): the left part of the bridge only feels the left reaction, $V = P(1 - x/24)$, pushing up. The diagonal is stretched; most at $x$ = 12 m, **+70.7 kN**.
- Truck **before** the panel ($x \le 8$): the truck is on the left part, $V = R_L - P = -Px/24$. The diagonal is squeezed; most at $x$ = 8 m, **−47.1 kN**.
- Inside the panel the deck shares the load between $L_2$ and $L_3$ and the force passes through zero at $x$ = **9.6 m**.

| Member | Min (kN) | Max (kN) | Changes sign? |
|---|---|---|---|
| $U_1L_2$, $U_5L_4$ | −23.6 | +94.3 | yes |
| $U_2L_3$, $U_4L_3$ | −47.1 | +70.7 | yes |
| $L_2U_2$, $L_4U_4$ | −50.0 | +33.3 | yes |
| Chords, end posts, $L_1U_1$, $L_5U_5$ | | | no |
| $L_3U_3$ | 0 | 0 | always zero |

The largest mid-span deflection under the truck is 9.50 mm, with the truck at mid-span.

**Why this matters.** A Pratt truss is laid out so the diagonals are in tension under the dead load, so 19th-century builders made them from thin iron rods and eyebars. A thin rod can't take compression: it buckles. That's why many old Pratt bridges have a second, crossing "counter" diagonal in the middle panels: whichever way the shear goes, one of the pair is in tension.

## 4. The broken bridge: what the matrix knows (`bridge.py`)

![Full bridge vs the bridge with U2L3 deleted, and its zero-energy mode](figures/09_mechanism.png)

| Model | Free $\mathbf K$: zero eigenvalues / rank | Supported $\mathbf K_{ff}$: zero eigenvalues | Condition number of $\mathbf K_{ff}$ |
|---|---|---|---|
| Full bridge (21 members) | 3 / 21 | 0 | 3.9 × 10² |
| $U_2L_3$ deleted (20 members) | 4 / 20 | **1** | 2.1 × 10¹⁶ |

- **Free bridge, 3 zero eigenvalues.** Before supports, sliding the bridge sideways, sliding it up, or spinning it stretches no bar, so $\mathbf K\mathbf u = \mathbf 0$ for those three motions. That is the kernel of $\mathbf K$, and rank = 24 − 3 = 21. The pin and the roller remove exactly those three.
- **Delete one diagonal.** Panel 3 becomes a square of four pins with nothing stopping it from leaning into a parallelogram. That's a fourth motion that stretches no bar (to first order), and the supports can't stop it. Its eigenvector, drawn above, is the collapse mechanism.
- **Linear algebra says it must happen.** Stack each bar's $\mathbf g^{\mathsf T}$ as a row of a matrix $\mathbf B$ (20 × 24). Then $\mathbf K = \mathbf B^{\mathsf T}\mathbf C\mathbf B$ with $\mathbf C$ = diag($EA/L$), so rank $\mathbf K \le$ number of bars = 20. There are 21 free DOFs, so $\mathbf K_{ff}$ cannot be invertible.
- **The solver doesn't complain.** Rounding makes the zero eigenvalue 10⁻¹⁶ instead of exactly 0, so `np.linalg.solve` returns a mid-span deflection of 4 × 10¹⁵ mm without raising an error. Count the zero eigenvalues before trusting a solve.

## 5. Verification

| Check | Result |
|---|---|
| Two-bar truss vs $-P/\sqrt2$ | agree to 10⁻¹² |
| $\mathbf K$ symmetric; translation and rotation give zero force | yes |
| Deck load: all 21 forces vs method of sections and joints | agree to 2.7 × 10⁻¹⁵ |
| Deck load: mid-span deflection vs unit-load method | 31.8186 vs 31.8186 mm (1.7 × 10⁻¹⁵) |
| Truck: all forces at 97 positions vs hand calc | agree to 3.1 × 10⁻¹⁵ |
| Vertical reactions = applied load | every case |
| Symmetric load → symmetric forces | yes |
| Free $\mathbf K$ nullity | 3 (full), 4 (one diagonal deleted) |

## Takeaway

- **A truss solver is short, and exact.** One 4 × 4 matrix per bar, added into one big matrix. With no mesh error, any mismatch with the hand calc is a bug.
- **Moving loads change a bar's job.** The middle diagonal swings from −47 kN to +71 kN as one truck passes. A bar sized only for the dead load (tension) could buckle under traffic.
- **A singular stiffness matrix is information, not just an error.** Its zero eigenvalues are the ways the structure can move for free: three rigid motions before supports, plus one mechanism per missing bar.

## Limits

- Pin joints: no bending in any bar. Real riveted or welded joints carry some moment; it's usually small for slender bars.
- Small deflections, linear elastic steel. No yielding and no buckling checks (that's [Day 10](../10_Frame_Buckling_Imperfections/)).
- One bar size for everything, no self-weight, a single 100 kN point load for the truck (a real vehicle has several axles).
- The mechanism mode is drawn from linear theory, so at the exaggerated scale the "rigid" parts appear to stretch a little.

## Run

```bash
python truss2d.py
python bridge.py
python hand_calc.py
python moving_load.py
python animate.py
```

- `truss2d.py`: element stiffness, assembly, solve, member forces, zero-eigenvalue count. Running it does the two-bar test.
- `bridge.py`: geometry, load cases, deck-load solve, rank check. Writes `figures/09_case_A.png`, `figures/09_mechanism.png`, `results/09_case_A_forces.csv`, `results/09_rank_check.csv`.
- `hand_calc.py`: method of sections and joints for any deck loads, the unit-load deflection table, and the FE comparison.
- `moving_load.py`: the truck sweep, envelopes, FE vs hand at every position. Writes `figures/09_influence_lines.png`, `results/09_moving_load.csv`, `results/09_envelope.csv`.
- `animate.py`: writes `figures/09_truck_crossing.gif` and two still frames (about 10 s).

## References

- R. C. Hibbeler, *Structural Analysis*, Pearson (method of joints and sections, influence lines for trusses, virtual work).
- R. D. Cook, D. S. Malkus, M. E. Plesha and R. J. Witt, *Concepts and Applications of Finite Element Analysis*, Wiley (bar element, assembly, supports).
- G. Strang, *Introduction to Applied Mathematics*, Wellesley-Cambridge Press (trusses, $A^{\mathsf T}CA$, mechanisms).
- G. Strang, *Introduction to Linear Algebra*, Wellesley-Cambridge Press (kernel, rank–nullity).
