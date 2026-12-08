# Day 10: Frame Buckling and Imperfection Sensitivity

![Load a steel bar can carry against slenderness: Euler, Johnson, Perry–Robertson and my code](figures/10_design_curves.png)

Euler's formula tells you the load at which a perfectly straight column buckles. Real columns are never perfectly straight. This build answers two questions:

1. Can a small beam-column FE code find buckling loads of columns and frames correctly?
2. How far below Euler's load does a slightly crooked steel column actually start to yield?

**Result:** the code matches Euler to **0.003%** with 4 elements and the frame alignment-chart equations to within **0.03%**. But a 250 mm steel bar with a 0.5 mm bow (length/1000) starts to yield at **45.2 kN**, only **73%** of its Euler load of 62.0 kN. For the stockiest bar it's **28%**. The eigenvalue is a ceiling, not a capacity.

| Ø20 mm bar, fixed–free, bow $L_e/1000$ | $L$ = 125 mm | 250 mm | 500 mm |
|---|---|---|---|
| Slenderness $L_e/r$ | 50 | 100 | 200 |
| Euler $P_E$ (code, 16 el) | 248.1 kN | 62.0 kN | 15.5 kN |
| Johnson (straight, inelastic) | 72.3 kN | 53.7 kN | (Euler governs) |
| **First yield, crooked (code)** | **69.0 kN** | **45.2 kN** | **14.1 kN** |
| First yield as % of Euler | 28% | 73% | 91% |

## Problem

**Column**

| Quantity | Value | Note |
|---|---|---|
| Section | Solid round bar $d$ = 20 mm | $A$ = 314.2 mm², $I$ = 7854 mm⁴, $r$ = 5 mm, $c$ = 10 mm |
| Material | Steel, $E$ = 200 GPa, $S_y$ = 250 MPa | Squash load $P_y = S_yA$ = 78.5 kN |
| Supports | Fixed base, free top: $L_e = 2L$ | Pinned–pinned as a check |
| Lengths | $L$ = 125, 250, 500 mm | $L_e/r$ = 50, 100, 200 |
| Initial bow | $w_0(x) = e_0\left(1-\cos\tfrac{\pi x}{2L}\right)$, $e_0 = L_e/1000$ | 0.25, 0.5, 1.0 mm at the tip |

**Portal frame**

| Quantity | Value |
|---|---|
| Geometry | Columns $H$ = 4 m, beam 6 m; A (0,0), B (0,4), C (6,4), D (6,0) |
| Section (all members) | $A$ = 2.0 × 10⁻³ m², $I$ = 8.0 × 10⁻⁶ m⁴ |
| Load | Equal vertical $P$ at B and C |
| Bases | Fixed, or pinned |

## 1. Theory

### 1.1 Beam-column element

Each node has three DOFs: $u$, $v$, $\theta$. The elastic stiffness is a bar ($EA/\ell$) plus an Euler–Bernoulli beam ($EI/\ell^3$ terms), rotated into global axes exactly like the Day 9 truss element.

An axial compression $N$ makes the element easier to bend sideways. That softening is the **geometric stiffness**, from the work $N$ does as the element bends, $\tfrac12\int N (w')^2 dx$, with the same cubic shape functions:

$$\mathbf{k}_G = \frac{N}{30\ell}\begin{bmatrix} 36 & 3\ell & -36 & 3\ell\\ 3\ell & 4\ell^2 & -3\ell & -\ell^2\\ -36 & -3\ell & 36 & -3\ell\\ 3\ell & -\ell^2 & -3\ell & 4\ell^2\end{bmatrix}\quad (v_1, \theta_1, v_2, \theta_2;\ N > 0 \text{ in compression})$$

### 1.2 Linear buckling

Apply a 1 N reference load, solve for each element's axial force, build $\mathbf K_G$ from those forces, then on the free DOFs:

$$\left(\mathbf K - \lambda\,\mathbf K_G\right)\boldsymbol\phi = \mathbf 0, \qquad P_{cr} = \lambda_1 \times 1\ \text{N}$$

$\mathbf K_G$ isn't positive definite, so the code solves the swapped problem $\mathbf K_G\boldsymbol\phi = \mu\mathbf K\boldsymbol\phi$ with `scipy.linalg.eigh` and takes $\lambda = 1/\mu$.

### 1.3 Crooked column

A stress-free initial bow $\mathbf w_0$ in the first-mode shape. The extra deflection $\mathbf w$ under load $P$ comes from one linear solve per load:

$$\left(\mathbf K - P\,\mathbf K_G^{(1)}\right)\mathbf w = P\,\mathbf K_G^{(1)}\mathbf w_0$$

Theory says the total tip offset grows as $e_0/(1 - P/P_E)$. The base moment is $P$ times the total tip offset, so the peak stress is

$$\sigma_{max} = \frac{P}{A}\left[1 + \frac{\eta}{1 - P/P_E}\right], \qquad \eta = \frac{e_0 c}{r^2}$$

Setting $\sigma_{max} = S_y$ gives the **Perry–Robertson** first-yield load (a quadratic in $P$). **Johnson's** parabola, $\sigma_{cr} = S_y - \frac1E\left(\frac{S_y}{2\pi}\frac{L_e}{r}\right)^2$, is the classic inelastic formula for a straight column, valid below $L_e/r$ = 125.7.

## 2. Code

| File | What it does |
|---|---|
| `beamcol2d.py` | Element $\mathbf k$, $\mathbf k_G$, rotation, assembly, linear static, axial forces, `buckling`, `second_order`, nullity, Hermite shape for plots |
| `hand_calc.py` | Euler, Johnson, Perry–Robertson, alignment-chart $K$ factors (root-finding) |
| `column_convergence.py` | $P_{cr}$ with 1–16 elements, fixed–free and pinned–pinned |
| `portal.py` | Portal frame, both bases, first two modes, $K$ factors, rank check |
| `imperfect_column.py` | Crooked columns: load–deflection, base stress, first yield, bow-size sensitivity |
| `southwell.py` | Southwell plot from the code's load–deflection data |
| `design_curves.py` | $P/P_y$ vs $L_e/r$ and the summary table |

## 3. Straight column: convergence

| Elements | Fixed–free error | Pinned–pinned error |
|---|---|---|
| 1 | +0.752% | +21.59% |
| 2 | +0.051% | +0.752% |
| 4 | +0.0033% | +0.051% |
| 8 | +0.0002% | +0.0033% |

![Error in P_cr against number of elements](figures/10_convergence.png)

- The FE answer is always **above** Euler: a few cubic elements are stiffer than the real curve.
- Observed order 3.88 → 3.97 → 3.99: error ∝ $h^4$.
- Pinned–pinned with $2n$ elements gives exactly the fixed–free error with $n$. What matters is **elements per half-wave**: the fixed–free mode is a quarter-wave, so one element already gets it within 0.75%.

## 4. Portal frame

![Sway and non-sway buckling modes of the portal frame](figures/10_portal_modes.png)

| 8 el/member | $P_{cr}$ per column | $K$ (code) | $K$ (alignment-chart equation) | Gap |
|---|---|---|---|---|
| Fixed bases, sway | 660 kN | 1.223 | 1.222 | +0.03% |
| Fixed bases, non-sway | 2376 kN | 0.644 | 0.644 | 0.00% |
| Pinned bases, sway | 160 kN | 2.485 | 2.484 | +0.03% |
| Pinned bases, non-sway | 1207 kN | 0.904 | 0.904 | 0.00% |

- The unsupported frame's $\mathbf K$ has nullity 3 (two slides, one spin), as on Day 9.
- The first mode is always **sway** (the top moves sideways) and is 3.6–7.5 times weaker than the non-sway mode. Bracing a frame against sway is worth a lot.
- Pinning the bases drops the sway load from 660 to 160 kN.
- The fixed-base sway load (660 kN) is **above** the 500 kN squash load: that frame yields before it buckles elastically.
- The small gap to the chart equations is axial shortening of the columns, which the chart ignores.

## 5. Crooked columns

![Load against tip deflection, and base stress against load](figures/10_load_deflection.png)

- Tip offset follows $e_0/(1 - P/P_E)$ to within 0.1% at every load checked, up to 0.95 $P_E$.
- First yield from the code matches Perry–Robertson to 0.000%. They're the same theory, so this checks the code, not the theory.
- Stocky bars suffer most. At $L_e/r$ = 50 the bow only reaches 28% of Euler, because Euler's load (248 kN) is far above anything the steel can carry anyway. At $L_e/r$ = 200 it reaches 91%.

**Bow-size sensitivity** ($L$ = 250 mm, $L_e/r$ = 100, Euler 62.0 kN):

| Bow $e_0$ | First yield | % of Euler |
|---|---|---|
| $L_e/2000$ = 0.25 mm | 50.7 kN | 82% |
| $L_e/1000$ = 0.5 mm | 45.2 kN | 73% |
| $L_e/500$ = 1.0 mm | 38.3 kN | 62% |

A quarter of a millimetre of extra crookedness on a 250 mm bar costs about 6 kN.

### 5.1 Southwell plot

Plot (additional deflection ÷ load) against additional deflection. For a column bowed in its buckling shape that's a straight line with slope $1/P_{cr}$ and x-intercept $-e_0$. So you can find $P_{cr}$ from a test you stop at 0.9 $P_{cr}$, before anything breaks.

![Southwell plots for the three columns](figures/10_southwell.png)

| $L$ | Eigenvalue | Southwell (0.5–0.9 $P_{cr}$) | $e_0$ recovered |
|---|---|---|---|
| 125 mm | 248.05 kN | 248.05 kN | 0.250 mm |
| 250 mm | 62.01 kN | 62.01 kN | 0.500 mm |
| 500 mm | 15.50 kN | 15.50 kN | 1.000 mm |

It's exact here because the bow is exactly the mode shape. **Use the additional deflection, not the total.** With total deflection the points aren't on a straight line, and over 0.5–0.9 $P_{cr}$ the fit overestimates $P_{cr}$ by 10.6% and doubles $e_0$. (The day plan said the slope stays right and only the intercept moves. That's wrong: total $= e_0/(1-P/P_{cr})$ gives $\text{total}/P = \text{total}^2/[P_{cr}(\text{total} - e_0)]$, which isn't linear.)

## 6. Design rule

For a steel compression member, take the **lower** of Johnson/Euler and a Perry–Robertson check with a realistic bow ($L_e/1000$ or worse). In the middle range ($L_e/r$ ≈ 60–150) the bow matters most: at $L_e/r$ = 100 it takes 16% off Johnson and 27% off Euler. Real design codes (EC3 buckling curves, AISC) are Perry–Robertson-type curves calibrated on tests, which is why they sit below Euler everywhere.

## 7. Verification

| Check | Result |
|---|---|
| Fixed–free, 4 elements vs Euler | +0.0033% (target < 0.1%) |
| $P_{cr} \propto 1/L^2$ (250 vs 500 mm) | ratio 4.000000 |
| Pinned–pinned with $2n$ elements = fixed–free with $n$ | equal to 1e-6 |
| Portal $K$ vs alignment-chart equations | within 0.03% (target 0.5%) |
| Portal pre-buckling forces | columns 1.000 N per 1 N, beam 3e-18 N |
| Free $\mathbf K$ nullity (portal) | 3 |
| Tip offset vs $e_0/(1-P/P_E)$ | within 0.1%, 0.25–0.95 $P_E$ |
| Base moment from the fixed-DOF reaction vs $P \times$ total tip offset | equal to 1e-11 |
| First yield vs Perry–Robertson | within 0.0002% (three columns + sweep $L_e/r$ = 20–250, 8 elements) |
| Southwell $P_{cr}$ vs eigenvalue | within 0.2% |
| Hand targets (Euler, Johnson, P–R, chart $K$) vs the day plan | all within rounding |

Everything is in `results/10_results_table.csv`.

## Takeaway

- **An eigenvalue is an upper bound.** A 0.5 mm bow on a 250 mm bar brings first yield down to 73% of Euler. Real columns are crooked and yield, so they never reach the eigenvalue.
- **The middle slenderness range is where crookedness hurts most.** Stocky bars are limited by yield and slender ones by Euler; the bow eats into both near $L_e/r$ ≈ 100.
- **Frames buckle sideways first.** The sway mode is the weak one, and pinned bases make it 4× weaker.
- **Southwell finds $P_{cr}$ without reaching it,** as long as you plot the *additional* deflection.

## Limits

- **Fusion check not done.** The plan had a Fusion Structural Buckling and Nonlinear Static study as an independent check. I didn't run them, so every number here is code vs hand theory only.
- Linear second-order theory: small deflections, no large rotations, no post-buckling.
- "Capacity" here is **first yield** at the outer fibre. The real collapse load with plasticity spreading is a bit higher; that needs a nonlinear material model.
- The bow is exactly the first-mode shape. Other shapes (a straight lean, a kink) would behave slightly differently and the Southwell line would curve at low loads.
- No residual stresses, which real rolled sections have and which design codes include.
- Portal: in-plane only, no lateral-torsional buckling, no load on the beam.

## Run

```bash
python hand_calc.py
python column_convergence.py
python portal.py
python imperfect_column.py
python southwell.py
python design_curves.py
```

Each script prints its numbers, asserts its checks and writes its figure to `figures/` and CSV to `results/`. All six run in about 6 s.

## References

- S. P. Timoshenko and J. M. Gere, *Theory of Elastic Stability*, McGraw-Hill (Euler, imperfect columns, Southwell plot).
- R. D. Cook, D. S. Malkus, M. E. Plesha and R. J. Witt, *Concepts and Applications of Finite Element Analysis*, Wiley (geometric stiffness, linearised buckling).
- R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*, McGraw-Hill (Euler and Johnson columns).
- N. S. Trahair, M. A. Bradford, D. A. Nethercot and L. Gardner, *The Behaviour and Design of Steel Structures to EC3*, CRC Press (Perry–Robertson, effective lengths).
- AISC, *Specification for Structural Steel Buildings*, Commentary (effective length and alignment charts).
