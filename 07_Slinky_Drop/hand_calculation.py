"""Day 07: hand calc for the falling slinky (continuum model, Calkin 1993 / Cross & Wheatland 2012).

A real slinky is a tension spring: its turns touch when unloaded (collapsed length l1),
and a minimum tension f1 is needed to open them, so the bottom part of a hanging
slinky stays closed. Only the top mass fraction n1 is stretched.

    hanging shape   X(xi) = l1 xi + (Mg/K)(n1 xi - xi^2/2)    for xi <= n1
                    X(xi) = l1 xi + (Mg/2K) n1^2              for xi >= n1
    hanging length  X_b   = l1 + (Mg/2K) n1^2
    front           (M/K)(n1 xi^2/2 - xi^3/3) = t^2/2
    collapse time   t_c   = sqrt(M n1^3 / 3K)

The ideal zero-length spring of THEORY_NOTES.md, Part 8, is the special case
l1 = 0, n1 = 1.

The other scripts import the module-level names, which describe Slinky A.
Run it to print the targets for both slinkies.

Written with AI assistance (Claude), from the derivation in THEORY_NOTES.md, Part 8.
"""

import numpy as np

g = 9.81  # m/s^2


class Slinky:
    '''Continuum hand calc for one slinky, from its mass, spring constant, hanging and collapsed lengths.'''

    def __init__(self, M, K, X_b, l1=0.0):
        self.M, self.K, self.X_b, self.l1 = M, K, X_b, l1
        self.n1 = min(np.sqrt((X_b - l1)*2*K/(M*g)), 1.0)  # stretched mass fraction
        self.f1 = M*g*(1 - self.n1)                          # minimum tension
        self.t_c = np.sqrt(M*self.n1**3/(3*K))               # bottom starts moving
        self.x_cm0 = l1/2 + (M*g/(2*K))*self.n1**2*(1 - self.n1/3)
        self.v_top_start = g*np.sqrt(M*self.n1/K)            # top speed just after release
        self.v_top_end = g*self.t_c/self.n1                  # top speed when the front reaches the closed part

    def hanging_position(self, xi):
        '''Position below the top of the point with mass fraction xi above it.'''
        xi = np.asarray(xi, dtype=float)
        stretched = self.l1*xi + (self.M*g/self.K)*(self.n1*xi - xi**2/2)
        closed = self.l1*xi + (self.M*g/(2*self.K))*self.n1**2
        return np.where(xi <= self.n1, stretched, closed)

    def front(self, t):
        '''Mass fraction xi_f collapsed by time t: smallest root of the front cubic in [0, n1].'''
        t = np.atleast_1d(np.asarray(t, dtype=float))
        xi = np.full_like(t, self.n1)
        a = self.M/self.K
        for i, ti in enumerate(t):
            if ti < self.t_c:
                roots = np.roots([-a/3, a*self.n1/2, 0.0, -ti**2/2])
                real = roots[np.abs(roots.imag) < 1e-12].real
                xi[i] = real[(real >= 0) & (real <= self.n1 + 1e-12)].min()
        return xi

    def top_trajectory(self, t):
        '''Top position (m below the release point) and speed (m/s), valid for 0 < t <= t_c.'''
        xi = self.front(t)
        x_top = self.hanging_position(xi) - self.l1*xi  # the collapsed stack has length l1*xi above the front
        with np.errstate(divide="ignore", invalid="ignore"):
            v_top = np.where(xi > 0, g*np.atleast_1d(t)/xi, self.v_top_start)  # momentum: M xi v = M g t
        return x_top, v_top

    def com(self, t):
        '''Centre of mass: free fall from its hanging position, valid for all t.'''
        return self.x_cm0 + 0.5*g*np.asarray(t)**2


IDEAL = Slinky(M=0.25, K=0.25*g/2, X_b=1.0)                  # zero-length spring, THEORY_NOTES.md
SLINKY_A = Slinky(M=0.2155, K=0.69, X_b=1.26, l1=0.058)      # metal slinky, Cross & Wheatland Tables I-II
MEASURED_T_C_A = 0.27                                         # s, Cross & Wheatland Table II
OBSERVED_CLOSED_TURNS_A = 10                                  # Cross & Wheatland Table III

# the slinky the other scripts use
t_c = SLINKY_A.t_c
v_top_start = SLINKY_A.v_top_start
hanging_position = SLINKY_A.hanging_position
front = SLINKY_A.front
top_trajectory = SLINKY_A.top_trajectory
com = SLINKY_A.com


if __name__ == "__main__":
    for name, s in [("Ideal (zero-length spring)", IDEAL), ("Slinky A (metal)", SLINKY_A)]:
        print(name)
        rows = [
            ("Stretched mass fraction n1", f"{s.n1:.3f}"),
            ("Minimum tension f1", f"{s.f1:.3f} N"),
            ("Centre of mass below top", f"{s.x_cm0:.3f} m"),
            ("Bottom stays still for t_c", f"{s.t_c:.4f} s"),
            ("Top speed at release", f"{s.v_top_start:.2f} m/s"),
            ("Top speed at collapse", f"{s.v_top_end:.2f} m/s"),
        ]
        for label, value in rows:
            print(f"  {label:<32}{value:>12}")
    print(f"\nSlinky A measured collapse time: {MEASURED_T_C_A} s  (hand calc {SLINKY_A.t_c:.3f} s)")
    print(f"Slinky A closed turns while hanging: model (1 - n1) N = {(1 - SLINKY_A.n1)*86:.1f}, "
          f"observed {OBSERVED_CLOSED_TURNS_A}")

    # self-checks
    assert np.isclose(IDEAL.t_c, np.sqrt(2*1.0/(3*g)))         # reduces to the ideal formula
    assert np.isclose(IDEAL.v_top_start, np.sqrt(2*g*1.0))
    for s in (IDEAL, SLINKY_A):
        assert np.isclose(s.hanging_position(1.0), s.X_b)       # hanging length
        assert np.isclose(s.front(s.t_c)[0], s.n1)              # front reaches the closed part at t_c
        t_mid = 0.5*s.t_c                                       # stack momentum = M g t
        _, v_mid = s.top_trajectory(t_mid)
        assert np.isclose(s.front(t_mid)[0]*v_mid[0], g*t_mid)
    print("checks passed")
