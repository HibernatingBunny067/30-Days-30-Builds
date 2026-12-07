import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from pathlib import Path
from chimney_break import Chimney_Model

here = Path(__file__).parent

SIGMA_T = 0.3e6
FPS = 25
THETA_START = 3.0
HOLD = 1.0


class Broken_Chimney:
    def __init__(self, model: Chimney_Model, sigma_t=SIGMA_T):
        self.model = model
        self.g = model.g
        self.L = model.L
        self.theta_b, self.s_b = model.break_(sigma_t)
        self.t_b = model.time_to_(self.theta_b)
        self.th_b = np.deg2rad(self.theta_b)
        self.om_b = model.omega_(self.theta_b)
        self.L1, self.L2 = self.s_b, self.L - self.s_b
        self.m1, self.m2 = model.LAMBDA*self.L1, model.LAMBDA*self.L2

        self.rigid = model.fall_(dense_output=True)
        self.t_ground_rigid = self.rigid.t_events[0][0]
        self.jackknife_()

    def rhs_(self, t, y):
        th1, th2, w1, w2 = y
        L1, L2, m1, m2, g = self.L1, self.L2, self.m1, self.m2, self.g
        d = th1 - th2
        M11 = m1*L1**2/3 + m2*L1**2
        M12 = 0.5*m2*L1*L2*np.cos(d)
        M22 = m2*L2**2/3
        f1 = -0.5*m2*L1*L2*np.sin(d)*w2**2 + (0.5*m1 + m2)*g*L1*np.sin(th1)
        f2 = 0.5*m2*L1*L2*np.sin(d)*w1**2 + 0.5*m2*g*L2*np.sin(th2)
        a1, a2 = np.linalg.solve([[M11, M12], [M12, M22]], [f1, f2])
        return [w1, w2, a1, a2]

    def ends_(self, th1, th2):
        joint = self.L1*np.array([np.sin(th1), np.cos(th1)])
        top = joint + self.L2*np.array([np.sin(th2), np.cos(th2)])
        return joint, top

    def energy_(self, y):
        th1, th2, w1, w2 = y
        L1, L2, m1, m2, g = self.L1, self.L2, self.m1, self.m2, self.g
        T = 0.5*(m1*L1**2/3)*w1**2 + 0.5*m2*((L1*w1)**2 + (0.5*L2*w2)**2 + L1*L2*w1*w2*np.cos(th1 - th2)) + 0.5*(m2*L2**2/12)*w2**2
        V = m1*g*0.5*L1*np.cos(th1) + m2*g*(L1*np.cos(th1) + 0.5*L2*np.cos(th2))
        return T + V

    def jackknife_(self):
        lower_down = lambda t, y: y[0] - np.pi/2
        lower_down.terminal = True
        upper_down = lambda t, y: min(self.ends_(y[0], y[1])[0][1], self.ends_(y[0], y[1])[1][1])
        upper_down.terminal = True
        upper_down.direction = -1
        self.sol = solve_ivp(self.rhs_, [0, 30], [self.th_b, self.th_b, self.om_b, self.om_b],
                             events=[lower_down, upper_down], dense_output=True, rtol=1e-10, atol=1e-12)
        self.t_ground = self.sol.t[-1]
        self.first_contact = "lower piece" if len(self.sol.t_events[0]) else "upper piece"

    def theta_rigid_(self, t):
        return np.pi/2 if t >= self.t_ground_rigid else self.rigid.sol(t)[0]

    def state_(self, t):
        th_rigid = self.theta_rigid_(t)
        if t < self.t_b:
            return {"t": t, "broken": False, "theta_rigid": th_rigid, "theta_low": th_rigid, "theta_up": th_rigid}
        th1, th2, _, _ = self.sol.sol(min(t - self.t_b, self.t_ground))
        return {"t": t, "broken": True, "theta_rigid": th_rigid, "theta_low": th1, "theta_up": th2}

    def trajectory_(self, fps=FPS, theta_start=THETA_START, hold=HOLD):
        t0 = brentq(lambda t: self.rigid.sol(t)[0] - np.deg2rad(theta_start), 0, self.t_b)
        return pd.DataFrame([self.state_(t) for t in np.arange(t0, self.t_b + self.t_ground + hold, 1/fps)])

    def summary_(self):
        tau = np.linspace(0, self.t_ground, 2000)
        th1, th2, _, _ = self.sol.sol(tau)
        _, top = self.ends_(th1[-1], th2[-1])
        return {
            "sigma_t_MPa": SIGMA_T/1e6,
            "theta_b_deg": self.theta_b,
            "s_b_m": self.s_b,
            "t_break_s": self.t_b,
            "t_break_to_ground_s": self.t_ground,
            "first_contact": self.first_contact,
            "lower_angle_at_contact_deg": np.rad2deg(th1[-1]),
            "upper_angle_at_contact_deg": np.rad2deg(th2[-1]),
            "kink_at_contact_deg": np.rad2deg(th1[-1] - th2[-1]),
            "top_at_contact_x_m": top[0],
            "top_at_contact_y_m": top[1],
            "unbroken_fall_time_s": self.t_ground_rigid,
        }


def run_checks(bc: Broken_Chimney):
    y0 = [bc.th_b, bc.th_b, bc.om_b, bc.om_b]
    e_rigid = 0.5*bc.model.I_hinge*bc.om_b**2 + bc.model.M*bc.g*0.5*bc.L*np.cos(bc.th_b)
    assert abs(bc.energy_(y0)/e_rigid - 1) < 1e-12
    tau = np.linspace(0, bc.t_ground, 400)
    e = np.array([bc.energy_(bc.sol.sol(t)) for t in tau])
    assert np.ptp(e)/abs(e[0]) < 1e-8
    a1, a2 = bc.rhs_(0, y0)[2:]
    assert a1 > bc.model.alpha_(bc.theta_b) > a2
    th1, th2, _, _ = bc.sol.sol(tau[1:])
    assert np.all(th1 > th2)
    one = Broken_Chimney.__new__(Broken_Chimney)
    one.L1, one.L2, one.g = bc.L, 1e-6, bc.g
    one.m1, one.m2 = bc.model.LAMBDA*one.L1, bc.model.LAMBDA*one.L2
    assert np.isclose(one.rhs_(0, [0.3, 0.3, 0, 0])[2], 1.5*bc.g/bc.L*np.sin(0.3), rtol=1e-6)


if __name__ == "__main__":
    bc = Broken_Chimney(Chimney_Model())
    run_checks(bc)
    print("checks passed: energy continuous at the break and conserved after it, lower piece speeds up and the upper lags, one-rod limit\n")

    summary = bc.summary_()
    for k, v in summary.items():
        print(f"{k:30s} {v:.3f}" if isinstance(v, float) else f"{k:30s} {v}")

    (here / "results").mkdir(exist_ok=True)
    pd.DataFrame([summary]).round(4).to_csv(here / "results" / "08_after_break.csv", index=False)
    traj = bc.trajectory_()
    traj.round(6).to_csv(here / "results" / "08_trajectory.csv", index=False)
    print(f"\nwrote results/08_after_break.csv and results/08_trajectory.csv ({len(traj)} frames at {FPS} fps)")
