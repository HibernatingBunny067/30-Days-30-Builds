# Newton–Raphson Root Finder

A warm-up: Newton's method for solving $f(x) = 0$ in about 15 lines of Python, tested on $x^2 - 2 = 0$ (so the root is $\sqrt2$).

**Result in one line:** starting from $x_0 = 1$, it reaches $\sqrt2$ to 12 digits after 4 steps. Each step roughly doubles the number of correct digits.

## The method

Near a guess $x_n$, replace the curve $f$ by its tangent line and jump to where that line crosses zero:

$$x_{n+1} = x_n - \frac{f(x_n)}{f'(x_n)}$$

Repeat until $|f(x_n)|$ is below a tolerance.

**Why it's fast.** Close to a simple root, the error after a step is proportional to the *square* of the error before it:

$$e_{n+1} \approx \frac{f''(r)}{2f'(r)}\,e_n^2$$

An error of $10^{-3}$ becomes about $10^{-6}$, then $10^{-12}$. This is **quadratic convergence**. Bisection, by comparison, only halves the error each step.

## The example: $\sqrt2$

$f(x) = x^2 - 2$, $f'(x) = 2x$, so each step is $x_{n+1} = x_n - \dfrac{x_n^2 - 2}{2x_n}$. That is the "average $x$ and $2/x$" rule the Babylonians used.

| Step $n$ | $x_n$ | Error $\lvert x_n - \sqrt2\rvert$ | $\lvert f(x_n)\rvert$ |
|---|---|---|---|
| 0 | 1 | 4.1 × 10⁻¹ | 1.0 |
| 1 | 1.5 | 8.6 × 10⁻² | 2.5 × 10⁻¹ |
| 2 | 1.416 666 666 666 7 | 2.5 × 10⁻³ | 6.9 × 10⁻³ |
| 3 | 1.414 215 686 274 5 | 2.1 × 10⁻⁶ | 6.0 × 10⁻⁶ |
| 4 | 1.414 213 562 374 7 | 1.6 × 10⁻¹² | 4.5 × 10⁻¹² |

Steps 2 → 3 → 4 show the squaring: 10⁻³ → 10⁻⁶ → 10⁻¹².

`main.py` uses `tol = 1e-6` on $|f(x)|$. Step 3 just misses it (6.0 × 10⁻⁶), so the loop takes one more step. Step 4 lands far inside the tolerance, and the answer comes out accurate to 1.6 × 10⁻¹².

## Code

`main.py` has one function:

```python
NR_(f, f_, x0, n_iters=100, tol=1e-10)
```

| Argument | Meaning |
|---|---|
| `f` | The function whose root you want |
| `f_` | Its derivative, written out by hand |
| `x0` | Starting guess |
| `n_iters` | Maximum number of loop passes |
| `tol` | Stop when $\lvert f(x)\rvert$ < `tol` |

It returns the last $x$ and prints the number of loop passes. The check runs at the top of each pass, so "Converged in 5" means 4 Newton steps followed by a 5th pass that sees $|f| <$ `tol` and stops.

## Run

```bash
python main.py
```

Output:

```
Converged in 5
1.4142135623746899
```

To solve something else, pass your own `f` and `f_`. For example, the root of $\cos x = x$:

```python
import numpy as np
from main import NR_
NR_(lambda x: np.cos(x) - x, lambda x: -np.sin(x) - 1, 1.0)   # 0.7390851332...
```

## Limits

- **It always prints "Converged".** If `n_iters` runs out first, the message is the same. Check `abs(f(root))` yourself.
- **No guard for $f'(x) = 0$.** A flat tangent never crosses zero. For example, $x_0 = 0$ on $x^2 - 2$ divides by zero.
- **The derivative must be supplied.** There's no finite-difference or secant fallback.
- **The starting guess matters.** Newton converges fast near a root but can jump away or cycle from a poor start. Near a repeated root (where $f'(r) = 0$ too) it slows down to linear convergence.
- `matplotlib` is imported but not used yet.

## Where it shows up later

The same step, with a Jacobian matrix in place of $f'$, is how nonlinear FE solvers find equilibrium: solve $\mathbf{K}_T\,\Delta\mathbf{u} = \mathbf{R}$, update, repeat. It appears in the [Day 10](../10_Frame_Buckling_Imperfections/) stretch goal, a co-rotational beam with Newton–Raphson. It also sits inside implicit time steppers, and inside `scipy.optimize.newton` and `fsolve`.

## References

- R. L. Burden and J. D. Faires, *Numerical Analysis*, Cengage (Newton's method and its convergence).
- W. H. Press, S. A. Teukolsky, W. T. Vetterling and B. P. Flannery, *Numerical Recipes*, Cambridge University Press (root finding, safeguarded Newton).
