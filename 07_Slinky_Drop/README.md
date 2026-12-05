# Day 07: The Floating Slinky

![A dropped metal slinky next to a dropped ball, 10x slow motion](figures/07_slinky_drop.gif)

Hang a slinky from its top and let go. The bottom doesn't fall: it hangs in mid-air until the collapsing top crashes into it. This build answers two questions:

1. How long does the bottom wait, and why?
2. Can a mass–spring model built from scratch reproduce a real slinky?

**Result:** for a real metal slinky (Slinky A in Cross & Wheatland, 2012), the model matches the measurements:

| Slinky A | Model (86 masses, one per turn) | Hand calc | Measured |
|---|---|---|---|
| Hanging length | 1.258 m | 1.260 m | 1.26 m |
| Closed turns at the bottom while hanging | **10** | 9.8 | **10** |
| Bottom starts moving | **0.273 s** | 0.269 s | **0.27 s** |

The bottom can't move until the news of the release reaches it, and that news travels down the spring as a collapse front.

## Problem

| Quantity | Value | Source |
|---|---|---|
| Mass $M$ | 0.2155 kg | Cross & Wheatland, Table I |
| Turns $N$ | 86 | Table I |
| Collapsed length $\ell_1$ | 58 mm | Table I |
| Hanging length $X_B$ | 1.26 m | Table I |
| Spring constant $K$ | 0.69 N/m | Table II (fitted) |
| Release | top let go at t = 0, from rest | |

A slinky is a **tension spring**: its turns touch when unloaded, and a minimum tension $f_1$ is needed to open them. Only the top mass fraction $n_1$ is stretched. The bottom part, where the weight below is less than $f_1$, hangs closed.

## 1. Hand calc (`hand_calculation.py`)

Label each point of the spring by $\xi$, the fraction of the mass above it. Hanging, the stretched part follows

$$X(\xi) = \ell_1\xi + \frac{Mg}{K}\left(n_1\xi - \frac{\xi^2}{2}\right), \qquad X_B = \ell_1 + \frac{Mg}{2K}n_1^2$$

so $n_1$ = 0.886 and $f_1 = Mg(1-n_1)$ = 0.241 N.

After release, the turns above a front $\xi_f(t)$ have collapsed into a stack, and everything below it is still at rest. Only gravity acts on the whole slinky, so the stack carries all the momentum, $M\xi_f v = Mgt$. Integrating gives the front:

$$\frac{M}{K}\left(\frac{n_1\xi_f^2}{2} - \frac{\xi_f^3}{3}\right) = \frac{t^2}{2}, \qquad t_c = \sqrt{\frac{M n_1^3}{3K}} = 0.269\ \text{s}$$

| | Ideal zero-length spring (1 m, 0.25 kg) | Slinky A |
|---|---|---|
| Stretched mass fraction $n_1$ | 1 | 0.886 |
| Centre of mass below the top | 0.667 m | 0.876 m |
| Bottom stays still for $t_c$ | 0.261 s | 0.269 s |
| Top speed just after release | 4.43 m/s | 5.16 m/s |
| Top speed at collapse | 2.56 m/s | 2.98 m/s |

The top **slows down** while it falls: it keeps scooping up turns that are at rest. For the ideal spring, $t_c = \sqrt{2L/3g}$ is exactly the time its centre of mass takes to free-fall down to the bottom.

## 2. Model (`slinky_model.py`)

- **Masses:** $N$ point masses $m = M/N$, joined by $N-1$ springs of stiffness $k_s = K(N-1)$ (springs in series).
- **Spring law:**
  - A gap wider than $d = \ell_1/(N-1)$ (the turns are apart) pulls with $f_1 + k_s(\text{gap} - d)$.
  - A narrower gap means the turns touch. A stiff contact spring ($2000\,k_s$) with critical damping makes the collisions inelastic.
- **Starting state:** the exact discrete equilibrium. Each gap carries the weight below it. If that weight is less than $f_1$, the turns stay closed.
- **Time stepping:** velocity Verlet, with $\Delta t = 0.2/\sqrt{k_c/m}$. The stiff contact sets the step, not the soft spring.

The first version of the model was the ideal zero-length spring ($\ell_1$ = 0, $f_1$ = 0). The real-slinky version reduces to it exactly: it gives identical positions when $\ell_1$ = 0.

## 3. Verification

| Check | Result |
|---|---|
| Hold test: top held for 0.5 s | nothing moves (0.0 m) |
| Centre of mass vs free fall | error ≤ 3e-15 m |
| Total momentum vs $Mgt$ | error ≤ 3e-15 N·s |
| Ideal spring, N = 100, vs its own hand calc | 0.2629 s vs 0.2607 s (+0.85%) |
| Slinky A, N = 86, vs the hand calc | 0.2726 s vs 0.2690 s (+1.3%) |
| Slinky A vs measurement | 0.2726 s vs 0.27 s |
| Closed turns while hanging | 10 vs 10 observed |

![Every turn of the slinky against time, with the hand-calc collapse front](figures/07_waterfall.png)

![Top, centre of mass and bottom, and the top's speed: model vs hand calc](figures/07_top_bottom_com.png)

**Convergence.** With more masses than turns, the release time settles about **1% above** the hand calc rather than reaching it:

![Release-time error against number of masses](figures/07_convergence.png)

The remaining 1% comes from the contact, not from N. When the stack hits the closed bottom section, the impact has to cross those touching turns, and a contact spring 2000× stiffer than the slinky still takes about a millisecond to do it. With a contact 20,000× stiffer, the gap at N = 210 drops from 1.1% to 0.5%.

The top speed in the lower plot is jagged because each of the 86 turns hits the stack separately. The hand calc treats the collapse as smooth, so it runs through the middle of the steps.

## Takeaway

- **The bottom waits because nothing has told it to move.** Below the collapse front, the tension hasn't changed.
- **The centre-of-mass check catches force bugs that other checks miss.** Internal forces cancel in pairs, so the centre of mass must free-fall to round-off. A sign or indexing bug in the forces shows up there immediately.
- **The pass checks don't test every part of the model.** A contact that was too soft (the soft spring stiffness used by mistake) still passed the centre-of-mass and momentum checks, while the turns sank 9 mm into each other. It only showed up in the overlap and the release time.

## Limits

- The contact law is a penalty spring and damper, not real wire-on-wire contact. It sets the last 1% of the release time.
- The paper fits about 4 turns collapsing at once for Slinky A. My crude count gives 2 at mid-fall. The count's thresholds (1% and 95% closed) are arbitrary, so I don't treat this as a result yet.
- After the collapse (t > 0.27 s) the stack partly re-opens in the model. The hand calc says nothing about that phase, so the plots shade it grey.
- The top turns of the real slinky were tied together to hang it, which the model ignores (the paper notes the same limitation for its own model).

## Run

```bash
python hand_calculation.py
python slinky_model.py
python animate.py
```

- `hand_calculation.py` prints the targets for the ideal spring and Slinky A, and checks itself.
- `slinky_model.py` runs the hold test, the ideal-spring regression, the Slinky A comparison and the convergence study. It writes `results/07_results_table.csv` and `figures/07_convergence.png`.
- `animate.py` writes `figures/07_waterfall.png`, `figures/07_top_bottom_com.png` and `figures/07_slinky_drop.gif` (about 15 s to run).

## References

- R. C. Cross and M. S. Wheatland, "Modeling a falling slinky", *American Journal of Physics* 80, 1051 (2012). Slinky A data (Tables I–III) and the tension-spring hanging and collapse model.
- M. G. Calkin, "Motion of a falling spring", *American Journal of Physics* 61, 261 (1993).
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*, Springer (velocity Verlet).
