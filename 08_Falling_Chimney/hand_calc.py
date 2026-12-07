import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

g = 9.81
D0 = 2.5
Di = 1.7
RHO = 1800
L = 40
THETA0 = 1.0

A = np.pi*(D0**2 - Di**2)/4
I = np.pi*(D0**4 - Di**4)/64
c = D0/2
LAMBDA = RHO*A
M = LAMBDA*L
I_hinge = M*L**2/3


def alpha_(theta):
    return 1.5*g*np.sin(np.deg2rad(theta))/L


def omega_(theta, theta0=THETA0):
    return np.sqrt(np.maximum(3*g*(np.cos(np.deg2rad(theta0)) - np.cos(np.deg2rad(theta)))/L, 0))


def M_max_(theta):
    return M*g*L*np.sin(np.deg2rad(theta))/27


def fall_time_(theta0=THETA0):
    ground = lambda t, y: y[0] - np.pi/2
    ground.terminal = True
    sol = solve_ivp(lambda t, y: [y[1], 1.5*g/L*np.sin(y[0])], [0, 100], [np.deg2rad(theta0), 0],
                    events=ground, rtol=1e-10, atol=1e-12)
    return sol.t_events[0][0]


def tip_down_accel_(theta):
    t = np.deg2rad(theta)
    return 1.5*g*np.sin(t)**2 + 3*g*(1 - np.cos(t))*np.cos(t)


if __name__ == "__main__":
    base_stress = M*g/A
    t_fall = fall_time_()
    v_tip = np.sqrt(3*g*L)
    theta_g = np.rad2deg(brentq(lambda t: tip_down_accel_(np.rad2deg(t)) - g, 0.1, 1.5))

    rows = [
        ("A (m^2)", A, 2.64),
        ("I (m^4)", I, 1.51),
        ("lambda (kg/m)", LAMBDA, 4750),
        ("mass (t)", M/1e3, 190),
        ("standing base compression (MPa)", base_stress/1e6, 0.71),
        ("|M|max at 30 deg (MN m)", M_max_(30)/1e6, 1.38),
        ("fall time 1 -> 90 deg (s)", t_fall, 8.65),
        ("tip speed at impact (m/s)", v_tip, 34.3),
        ("tip falls faster than g beyond (deg)", theta_g, 36.4),
    ]
    for name, val, target in rows:
        print(f"{name:40s} {val:10.3f}   target {target}")

    assert abs(A - 2.639) < 1e-3 and abs(I - 1.507) < 1e-3
    assert abs(base_stress/1e6 - 0.706) < 1e-3
    assert abs(M_max_(30)/1e6 - 1.381) < 1e-3
    assert abs(t_fall - 8.650) < 1e-2
    assert abs(theta_g - 36.42) < 1e-2
    assert abs(tip_down_accel_(90)/g - 1.5) < 1e-12
    print("\nchecks passed")
