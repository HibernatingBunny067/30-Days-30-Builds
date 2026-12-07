import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import pandas as pd
from pathlib import Path
from dataclasses import dataclass
from hand_calc import D0, Di, RHO, L, THETA0

here = Path(__file__).parent


@dataclass
class ChimneyParams:
    D0: float = D0
    Di: float = Di
    RHO: float = RHO
    L: float = L
    THETA0: float = THETA0
    g: float = 9.81


class Chimney_Model:
    def __init__(self, params: ChimneyParams = ChimneyParams(), n_s=4001):
        self.D0 = params.D0
        self.Di = params.Di
        self.RHO = params.RHO
        self.L = params.L
        self.THETA0 = params.THETA0
        self.g = params.g
        self.s = np.linspace(0, self.L, n_s)

        self.compute_chimney_props_()

    def compute_chimney_props_(self):
        self.A = np.pi*(self.D0**2 - self.Di**2)/4
        self.I = np.pi*(self.D0**4 - self.Di**4)/64
        self.c = self.D0/2
        self.LAMBDA = self.RHO*self.A
        self.M = self.LAMBDA*self.L
        self.I_hinge = self.M*self.L**2/3

    def alpha_(self, theta):
        return 1.5*self.g*np.sin(np.deg2rad(theta))/self.L

    def omega_(self, theta):
        return np.sqrt(np.maximum(3*self.g*(np.cos(np.deg2rad(self.THETA0)) - np.cos(np.deg2rad(theta)))/self.L, 0))

    def q_(self, u, theta):
        return self.LAMBDA*(self.g*np.sin(np.deg2rad(theta)) - self.alpha_(theta)*u)

    def p_(self, u, theta):
        return self.LAMBDA*(self.g*np.cos(np.deg2rad(theta)) - self.omega_(theta)**2*u)

    def V_(self, s, theta):
        return self.LAMBDA*self.g*np.sin(np.deg2rad(theta))*((self.L - s) - 3*(self.L**2 - s**2)/(4*self.L))

    def M_(self, s, theta):
        return -self.M*self.g*np.sin(np.deg2rad(theta))*s*(self.L - s)**2/(4*self.L**2)

    def N_(self, s, theta):
        return self.LAMBDA*(self.L - s)*self.g*np.cos(np.deg2rad(theta)) - 0.5*self.LAMBDA*(self.L**2 - s**2)*self.omega_(theta)**2

    def sigma_tension_(self, s, theta):
        return np.abs(self.M_(s, theta))*self.c/self.I - self.N_(s, theta)/self.A

    def M_numerical_(self, s, theta, n=20001):
        u = np.linspace(s, self.L, n)
        return np.trapezoid(self.q_(u, theta)*(u - s), u)

    def N_numerical_(self, s, theta, n=20001):
        u = np.linspace(s, self.L, n)
        return np.trapezoid(self.p_(u, theta), u)

    def peak_tension_(self, theta):
        sig = self.sigma_tension_(self.s, theta)
        return sig.max(), self.s[sig.argmax()]

    def break_(self, sigma_t, d_theta=0.01):
        prev = self.THETA0
        for theta in np.arange(self.THETA0, 90, d_theta):
            if self.peak_tension_(theta)[0] >= sigma_t:
                theta_b = theta if theta == prev else brentq(lambda t: self.peak_tension_(t)[0] - sigma_t, prev, theta, xtol=1e-8)
                return theta_b, self.peak_tension_(theta_b)[1]
            prev = theta
        return np.nan, np.nan

    def fall_(self, theta_end=90.0, **kw):
        ground = lambda t, y: y[0] - np.deg2rad(theta_end)
        ground.terminal = True
        return solve_ivp(lambda t, y: [y[1], 1.5*self.g/self.L*np.sin(y[0])], [0, 100],
                         [np.deg2rad(self.THETA0), 0], events=ground, rtol=1e-10, atol=1e-12, **kw)

    def time_to_(self, theta):
        return self.fall_(theta).t_events[0][0]


def run_checks(model):
    for theta in [10, 30, 60]:
        for s in [0.1*model.L, model.L/3, 0.7*model.L]:
            assert abs(model.M_numerical_(s, theta)/model.M_(s, theta) - 1) < 1e-6
            assert abs(model.N_numerical_(s, theta)/model.N_(s, theta) - 1) < 1e-6
        assert abs(model.M_(0, theta)) < 1e-9 and abs(model.M_(model.L, theta)) < 1e-9
        assert abs(model.s[np.abs(model.M_(model.s, theta)).argmax()] - model.L/3) <= model.s[1]
        assert abs(model.V_(0, theta) - 0.25*model.M*model.g*np.sin(np.deg2rad(theta))) < 1e-6
    sol = model.fall_(dense_output=True)
    t = np.linspace(0, sol.t[-1], 200)
    th, om = sol.sol(t)
    ke = 0.5*model.I_hinge*om**2
    pe_lost = model.M*model.g*model.L/2*(np.cos(np.deg2rad(model.THETA0)) - np.cos(th))
    assert np.max(np.abs(ke - pe_lost))/(model.M*model.g*model.L/2) < 1e-8
    assert np.allclose(om, model.omega_(np.rad2deg(th)), rtol=1e-6, atol=1e-9)


if __name__ == "__main__":
    model = Chimney_Model()
    run_checks(model)
    print("checks passed: M and N vs numerical integration, M = 0 at the ends, peak at L/3, hinge reaction, energy\n")

    targets = {0.1: (12.6, 0.454), 0.3: (17.4, 0.411), 0.5: (21.9, 0.390)}
    rows = []
    for sigma_t, (theta_ref, s_ref) in targets.items():
        theta_b, s_b = model.break_(sigma_t*1e6)
        rows.append({
            "sigma_t_MPa": sigma_t,
            "theta_b_deg": theta_b,
            "s_b_over_L": s_b/model.L,
            "s_b_m": s_b,
            "M_at_break_MNm": abs(model.M_(s_b, theta_b))/1e6,
            "N_at_break_kN": model.N_(s_b, theta_b)/1e3,
            "t_break_s": model.time_to_(theta_b),
        })
        assert abs(theta_b - theta_ref) < 0.2 and abs(s_b/model.L - s_ref) < 0.005

    results = pd.DataFrame(rows)
    print(results.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    (here / "results").mkdir(exist_ok=True)
    results.round(4).to_csv(here / "results" / "08_results_table.csv", index=False)
    print("\nbreak sweep matches the targets; wrote results/08_results_table.csv")
