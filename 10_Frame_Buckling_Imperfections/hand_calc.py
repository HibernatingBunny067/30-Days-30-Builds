"""Hand-calc targets for Day 10: Euler, Johnson, Perry-Robertson and the alignment-chart K factors."""
import numpy as np
from scipy.optimize import brentq

# ---- column: solid round steel bar
E = 200e9            # Pa
SY = 250e6           # Pa
D = 0.020            # m
A_COL = np.pi*D**2/4
I_COL = np.pi*D**4/64
R_GYR = np.sqrt(I_COL/A_COL)     # radius of gyration = D/4
C_OUT = D/2                       # distance to the outer fibre
PY_COL = SY*A_COL                 # squash load
LENGTHS = [0.125, 0.250, 0.500]   # fixed-free, so Le = 2L
K_FIXED_FREE = 2.0
IMPERF_RATIO = 1/1000             # e0 = Le/1000

# ---- portal frame
H = 4.0              # column height, m
LB = 6.0             # beam span, m
A_FR = 2.0e-3        # m^2
I_FR = 8.0e-6        # m^4
PY_FR = SY*A_FR      # squash load per column


def euler(L_e, I=I_COL):
    return np.pi**2*E*I/L_e**2


def johnson(L_e, A=A_COL, r=R_GYR):
    """Johnson parabola (inelastic). Valid for Le/r below the transition slenderness."""
    lam = L_e/r
    return A*(SY - (SY*lam/(2*np.pi))**2/E)


def transition_slenderness():
    """Le/r where Johnson meets Euler (sigma = Sy/2)."""
    return np.sqrt(2*np.pi**2*E/SY)


def perry_robertson(L_e, e0, A=A_COL, I=I_COL, c=C_OUT):
    """First-yield load: P/A * [1 + eta/(1 - P/PE)] = Sy, eta = e0*c/r^2. Smaller root of a quadratic."""
    r2 = I/A
    eta = e0*c/r2
    sE = euler(L_e, I)/A        # Euler stress
    # (Sy - s)(sE - s) = eta*s*sE  ->  s^2 - (Sy + (1+eta) sE) s + Sy sE = 0
    b = SY + (1 + eta)*sE
    s = (b - np.sqrt(b**2 - 4*SY*sE))/2
    return s*A


def amplification(P, PE):
    """How much a small initial bow grows: 1/(1 - P/PE)."""
    return 1/(1 - P/PE)


def k_sway(GA, GB):
    """Alignment-chart equation, sway (unbraced) frame. GA = 0 fixed base, GA = inf pinned base."""
    if np.isinf(GA):
        f = lambda x: GB*x**2/6 - x/np.tan(x)            # limit GA -> inf
    else:
        f = lambda x: (GA*GB*x**2 - 36)/(6*(GA + GB)) - x/np.tan(x)
    x = brentq(f, 1e-6, np.pi - 1e-6)                   # x = pi/K, sway K > 1
    return np.pi/x


def k_nonsway(GA, GB):
    """Alignment-chart equation, non-sway (braced) frame."""
    if np.isinf(GA):
        f = lambda x: GB*x**2/4 + (1 - x/np.tan(x))/2   # limit GA -> inf
        bracket = (np.pi*1.0001, np.pi*1.49)            # pinned base, braced: 0.7 < K < 1
    else:
        f = lambda x: GA*GB*x**2/4 + (GA + GB)/2*(1 - x/np.tan(x)) + 2*np.tan(x/2)/x - 1
        bracket = (np.pi*1.0001, 2*np.pi*0.9999)        # braced K between 0.5 and 1
    x = brentq(f, *bracket)
    return np.pi/x


G_TOP = (I_FR/H)/(I_FR/LB)       # = 1.5 (one column, one beam meet at B)


if __name__ == "__main__":
    print(f"Column: A = {A_COL*1e6:.1f} mm^2, I = {I_COL*1e12:.0f} mm^4, r = {R_GYR*1e3:.2f} mm, "
          f"Py = {PY_COL/1e3:.1f} kN")
    lam_t = transition_slenderness()
    print(f"Johnson-Euler transition Le/r = {lam_t:.1f}\n")
    print(f"{'L mm':>6} {'Le/r':>6} {'Euler kN':>9} {'Johnson kN':>11} {'P-R kN':>8} {'e0 mm':>6}")
    rows = []
    for L in LENGTHS:
        Le = K_FIXED_FREE*L
        lam = Le/R_GYR
        PE = euler(Le)
        PJ = johnson(Le) if lam < lam_t else np.nan
        e0 = IMPERF_RATIO*Le
        PPR = perry_robertson(Le, e0)
        rows.append((L, lam, PE, PJ, PPR))
        print(f"{L*1e3:6.0f} {lam:6.0f} {PE/1e3:9.2f} {PJ/1e3:11.2f} {PPR/1e3:8.2f} {e0*1e3:6.2f}")

    # checks against the day plan's table
    assert abs(rows[2][2]/1e3 - 15.50) < 0.01 and abs(rows[1][2]/1e3 - 62.01) < 0.01
    assert abs(rows[0][3]/1e3 - 72.3) < 0.1 and abs(rows[1][3]/1e3 - 53.7) < 0.1
    for (_, _, _, _, ppr), target in zip(rows, [69.0, 45.2, 14.1]):
        assert abs(ppr/1e3 - target) < 0.1, ppr
    # Perry-Robertson tends to Euler as e0 -> 0 (slender) and to Py (stocky)
    assert abs(perry_robertson(1.0, 1e-12) - euler(1.0)) < 1e-3*euler(1.0)

    print(f"\nPortal: G at top = {G_TOP:.2f}")
    ks = {"fixed sway": k_sway(0.0, G_TOP), "fixed non-sway": k_nonsway(0.0, G_TOP),
          "pinned sway": k_sway(np.inf, G_TOP), "pinned non-sway": k_nonsway(np.inf, G_TOP)}
    for name, k in ks.items():
        P = euler(k*H, I_FR)
        print(f"  {name:16s} K = {k:.3f}  ->  P_cr = {P/1e3:7.0f} kN per column  (squash {PY_FR/1e3:.0f} kN)")
    assert abs(ks["fixed sway"] - 1.222) < 2e-3 and abs(ks["pinned sway"] - 2.485) < 2e-3
    assert abs(ks["fixed non-sway"] - 0.644) < 2e-3
    print("\nAll hand-calc checks passed.")
