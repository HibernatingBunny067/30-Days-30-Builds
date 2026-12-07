# Day 08: Why Falling Chimneys Snap in Mid-Air

![A 40 m brick chimney toppling, snapping partway up and folding at the crack](figures/08_chimney_fall.gif)

Cut the base of a tall brick chimney and it topples. You'd expect it to crack at the base, where a standing chimney's bending moment is largest. It doesn't: it snaps partway up, while still in the air, and folds at the crack. This build answers two questions:

1. Why does a falling chimney break in mid-air, and where?
2. Why is the break above the one-third point that the bending moment alone predicts?

**Result:** the 40 m chimney breaks at **17.4°** of tilt, **16.5 m up (0.41 L)**. The bending moment peaks at L/3, but the chimney's own weight squeezes the lower part and pushes the break higher.

| 40 m chimney, $\sigma_t$ = 0.3 MPa | Model | Hand calc |
|---|---|---|
| Break angle | 17.35° | 17.4° |
| Break height | 0.411 L (16.45 m) | 0.411 L |
| Peak bending moment | 0.333 L | L/3 |

## Problem

| Quantity | Value | Note |
|---|---|---|
| Height $L$ | 40 m | |
| Section | Hollow circle, $D_o$ = 2.5 m, $D_i$ = 1.7 m | Constant along the height |
| Masonry density $\rho$ | 1800 kg/m³ | |
| Masonry tensile strength $\sigma_t$ | 0.3 MPa (swept 0.05–0.8) | Set by the mortar bond |
| Start | 1° from vertical, at rest | Base cut |
| Base | Ideal hinge: rotates, doesn't slide or lift | |

| Section property | Formula | Value |
|---|---|---|
| Area | $A = \frac{\pi}{4}(D_o^2 - D_i^2)$ | 2.639 m² |
| Second moment of area | $I = \frac{\pi}{64}(D_o^4 - D_i^4)$ | 1.507 m⁴ |
| Mass per length | $\lambda = \rho A$ | 4750 kg/m |
| Mass | $m = \lambda L$ | 190.0 t |

## 1. Derivation

### 1.1 Rotation

A uniform rod hinged at its base, tilted by $\theta$ from vertical, with $I_0 = \tfrac13 mL^2$ about the hinge. Gravity acts at $L/2$:

$$\tfrac13 mL^2\,\ddot\theta = mg\,\tfrac L2\sin\theta \quad\Rightarrow\quad \alpha = \frac{3g}{2L}\sin\theta$$

The hinge does no work, so the centre's drop becomes rotational energy:

$$\tfrac16 mL^2\omega^2 = mg\,\tfrac L2(\cos\theta_0 - \cos\theta) \quad\Rightarrow\quad \omega^2 = \frac{3g}{L}(\cos\theta_0 - \cos\theta)$$

<img src="figures/derivations/Page_01.jpeg" alt="Hand derivation, page 1: model, section and rotation" width="520">

### 1.2 Loads on a falling slice

A slice at height $u$, mass $dm = \lambda\,du$, accelerates sideways at $\alpha u$ and towards the hinge at $\omega^2 u$. Gravity minus the inertia load ($dm$ times that acceleration, d'Alembert) is the net load per unit length that the slice puts on the rest of the rod:

$$q(u) = \lambda\,(g\sin\theta - \alpha u) = \lambda g\sin\theta\left(1 - \frac{3u}{2L}\right) \quad\text{(across the rod)}$$

$$p(u) = \lambda\,(g\cos\theta - \omega^2 u) \quad\text{(along the rod)}$$

Below $u = 2L/3$ gravity gives more sideways acceleration than rigid rotation needs, so $q > 0$. Above it, gravity gives less, $q < 0$, and the masonry below has to drag the top along.

<img src="figures/derivations/Page_02.jpeg" alt="Hand derivation, page 2: loads on a slice" width="520">

### 1.3 Shear force and bending moment

Cut at height $s$ and add up the loads on the part above:

$$V(s) = \int_s^L q\,du = \lambda g\sin\theta\left[(L-s) - \frac{3}{4L}(L^2 - s^2)\right]$$

$$M(s) = \int_s^L q\,(u-s)\,du$$

With $\int_s^L (u-s)\,du = \tfrac12(L-s)^2$ and $\int_s^L u(u-s)\,du = \tfrac{L^3}{3} - \tfrac{sL^2}{2} + \tfrac{s^3}{6}$, the terms collapse to

$$M(s) = -\frac{mg\sin\theta}{4L^2}\,s\,(L-s)^2$$

- $M = 0$ at the hinge and at the top.
- $\frac{d}{ds}\left[s(L-s)^2\right] = (L-s)(L-3s) = 0$ puts the peak at $s = L/3$ for every angle, with $|M|_{max} = \dfrac{mgL\sin\theta}{27}$.
- The minus sign means the top **lags**: the underside, facing the direction of fall, is in tension.
- $V(0) = \tfrac14 mg\sin\theta$, the sideways force at the hinge, which also follows from $F = ma$ on the whole rod.

<img src="figures/derivations/Page_03.jpeg" alt="Hand derivation, page 3: axial load, shear and moment" width="520">

### 1.4 Axial force

The weight above the cut presses down along the rod; the rotation pulls it outward:

$$N(s) = \int_s^L p\,du = \lambda(L-s)\,g\cos\theta - \lambda\,\omega^2\,\frac{L^2 - s^2}{2} \quad (\text{compression} > 0)$$

Standing upright, the base carries $N(0) = mg$, i.e. $mg/A$ = 0.71 MPa.

### 1.5 Break criterion

Bending gives $\pm Mc/I$ across the section ($c = D_o/2$); the axial force adds a uniform $-N/A$. Brick and mortar are weak in tension, so the chimney cracks when the net tension on the underside reaches the tensile strength:

$$\sigma_{tension}(s,\theta) = \frac{|M|\,c}{I} - \frac{N}{A} \;\ge\; \sigma_t$$

### 1.6 Hand-calc targets (`hand_calc.py`)

| Quantity | Target | `hand_calc.py` |
|---|---|---|
| Standing base compression $mg/A$ | 0.71 MPa | 0.706 MPa |
| $\lvert M\rvert_{max}$ at 30° | 1.38 MN·m at L/3 | 1.381 MN·m |
| Fall time, 1° → 90° (unbroken) | 8.65 s | 8.650 s |
| Tip speed at impact, $\sqrt{3gL}$ | 34.3 m/s | 34.31 m/s |
| Tip falls faster than $g$ beyond | 36.4° | 36.42° |

The last line: the tip's downward acceleration is $\tfrac32 g\sin^2\theta + 3g(1-\cos\theta)\cos\theta$. Past 36.4° the top of an unbroken chimney falls faster than a dropped stone, reaching $1.5g$ at impact. Only the masonry pulling it down can do that, and that pull is the bending load that breaks it.

## 2. Where it breaks (`chimney_break.py`)

Step $\theta$ up from 1°. At each angle, compute $\sigma_{tension}$ on 4001 points up the height. The first angle where its maximum reaches $\sigma_t$ (refined with a root-finder) gives the break angle, and the location of that maximum gives the break height.

![Net tension on the underside against height, at several tilt angles](figures/08_tension_vs_height.png)

**Why the break is above L/3.** At the moment of breaking (17.4°), bending alone puts 0.68 MPa of tension at L/3. But the weight of the 27 m of chimney above that point squeezes it with 0.41 MPa, leaving 0.28 MPa net. Higher up there is less chimney pressing down: at 16.5 m the bending is slightly lower (0.66 MPa) but the compression drops further (0.36 MPa), so the net tension is larger, and that's where it reaches 0.30 MPa first.

| $\sigma_t$ (MPa) | Break angle | Target | Break height $s_b/L$ | Target |
|---|---|---|---|---|
| 0.1 | 12.60° | 12.6° | 0.454 | 0.454 |
| 0.3 | 17.35° | 17.4° | 0.411 | 0.411 |
| 0.5 | 21.87° | 21.9° | 0.390 | 0.390 |

![Break angle and height against masonry tensile strength](figures/08_break_sweep.png)

Weaker mortar cracks earlier, at a small tilt, where the bending is still small next to the compression, so the compression moves the break a long way up. Across 0.05–0.8 MPa the break moves from 0.47 L down to 0.37 L, always above L/3.

## 3. After the break (`simulate.py`)

The crack opens on the underside while the back edges keep pressing together, so the two pieces stay joined like a hinge. After the break the model is a **double pendulum**: the lower piece (length $L_1 = s_b$, mass $m_1$) on the base hinge, the upper piece ($L_2 = L - s_b$, $m_2$) on a frictionless pin at the crack, both starting with the angle and spin of the chimney at the break. From the Lagrangian:

```math 
$\begin{bmatrix} \tfrac13 m_1 L_1^2 + m_2 L_1^2 & \tfrac12 m_2 L_1 L_2\cos(\theta_1-\theta_2) \\ \tfrac12 m_2 L_1 L_2\cos(\theta_1-\theta_2) & \tfrac13 m_2 L_2^2 \end{bmatrix}
\begin{bmatrix}\ddot\theta_1 \\ \ddot\theta_2\end{bmatrix} =
\begin{bmatrix} -\tfrac12 m_2 L_1 L_2 \sin(\theta_1-\theta_2)\,\dot\theta_2^2 + (\tfrac12 m_1 + m_2)\,g L_1 \sin\theta_1 \\ \tfrac12 m_2 L_1 L_2 \sin(\theta_1-\theta_2)\,\dot\theta_1^2 + \tfrac12 m_2 g L_2 \sin\theta_2 \end{bmatrix}$
```

Right after the break, the lower piece's angular acceleration is higher than the whole chimney's was, and the upper piece's is lower. The lower piece rotates away and the chimney jackknifes at the crack.

| After the break | Value |
|---|---|
| Time from release to break | 5.85 s |
| Time from break to first ground contact | 2.18 s (the lower piece lands first) |
| Lower piece lands at | 8.03 s, vs 8.65 s for an unbroken chimney |
| Kink at the crack when the lower piece lands | 55.6° |
| Upper piece at that moment | 34.4° from vertical, top at (29.7 m, 19.4 m) |

Letting the upper piece fly free instead (gravity only) sends its base straight through the lower piece, because nothing stops it. The pin is the simplest model of the two pieces pushing on each other.

## 4. Verification

| Check | Result |
|---|---|
| $M(s)$ and $N(s)$: closed form vs numerical integration | agree to < 1e-6 (10°, 30°, 60°; s = 0.1, 1/3, 0.7 L) |
| $M$ at the hinge and the top | 0, 0 |
| Peak of $\lvert M\rvert$ | at L/3 (to the grid spacing) at every angle tested |
| Sideways force at the hinge vs $\tfrac14 mg\sin\theta$ | equal |
| Energy, rigid topple | conserved to < 1e-8 of $mgL/2$ |
| Energy, double pendulum | continuous through the break, conserved to < 1e-8 |
| Double pendulum with a vanishing upper piece | reduces to the single rod, $\alpha = \frac{3g}{2L}\sin\theta$ |
| Break sweep vs hand-calc targets | within 0.2° and 0.005 L |

## Takeaway

- **A falling chimney isn't loaded like a standing one.** Rigid rotation needs more sideways acceleration at the top than gravity gives, so the masonry drags the top along. The moment is zero at the base and peaks at L/3.
- **The weight moves the break up.** Compression from the chimney's own weight cancels part of the bending tension low down. The break lands at 0.41 L for 0.3 MPa mortar, and between 0.37 L and 0.47 L across the whole range, matching the third-to-half seen in real collapses.
- **After the break it jackknifes.** The shorter lower piece speeds up and the upper piece lags. The lower piece hits the ground 0.6 s sooner than an unbroken chimney would, with the chimney bent 56° at the crack.

## Limits

- Rigid until the break: no elastic bending or waves before cracking.
- Ideal hinge at the base: no sliding and no lift-off (not checked).
- Constant section; real chimneys taper.
- After the break: a frictionless pin at the centre of the crack. No sliding or separation at the crack, crack width ignored, pin force not checked against the masonry. The simulation stops at the first ground contact.
- No air drag.
- Masonry tensile strength varies a lot with mortar and age, hence the sweep.

## Run

```bash
python hand_calc.py
python chimney_break.py
python simulate.py
python animate.py
```

- `hand_calc.py`: section properties, rotation, moment peak, fall time, tip speed and the 36.4° angle, with checks.
- `chimney_break.py`: $M$, $N$, $\sigma_{tension}$, the break search and the $\sigma_t$ sweep, with checks. Writes `results/08_results_table.csv`.
- `simulate.py`: the rigid topple, then the double pendulum after the break, with checks. Writes `results/08_after_break.csv` and `results/08_trajectory.csv`.
- `animate.py`: writes `figures/08_chimney_fall.gif`, `figures/08_tension_vs_height.png` and `figures/08_break_sweep.png` (about 15 s).

Derivations, hand calc and break model are mine; animation and plot formatting were AI-assisted.

## References

- G. Varieschi and K. Kamiya, "Toy models for the falling chimney", *American Journal of Physics* 71, 1025 (2003).
- R. G. Budynas and J. K. Nisbett, *Shigley's Mechanical Engineering Design*, McGraw-Hill (combined axial and bending stress).
- A. W. Hendry, *Structural Masonry*, Macmillan (masonry tensile strength).
