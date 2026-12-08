"""Hand calc for the Pratt bridge: method of sections and joints, and unit-load deflection.

Only statics here, no stiffness matrix. It works for any set of vertical loads on the
bottom nodes, so the same function checks the deck load and every truck position.

Signs: tension positive. Loads p[i] at L_i are positive downward.
"""
import numpy as np

from bridge import A, E, H, MEMBERS, NAMES, NODES, PANEL, SPAN, deck_loads, solve_bridge

R2 = np.sqrt(2.0)
X = PANEL*np.arange(7)   # x of L0..L6


def reactions(p):
    """Left and right reactions from moments about each support."""
    RR = np.sum(p*X)/SPAN
    return p.sum() - RR, RR


def moment(p, x):
    """Bending moment of the bridge (as a simply supported beam) at x, sagging positive."""
    RL, _ = reactions(p)
    return RL*x - np.sum(p[X < x]*(x - X[X < x]))


def shear(p, panel):
    """Shear in panel k (1..6, between L_{k-1} and L_k): left reaction minus loads left of the cut."""
    RL, _ = reactions(p)
    return RL - p[:panel].sum()


def hand_forces(p):
    """Every member force by hand. Returns a dict name -> N (N)."""
    RL, RR = reactions(p)
    M = lambda i: moment(p, X[i])
    N = {}
    # Bottom chord: cut the panel, take moments about the top node where the diagonal starts
    # (for the end panels, about U1 / U5). Bottom chord force x height = moment there.
    for k, i_top in zip(range(6), [1, 1, 2, 4, 5, 5]):
        N[f"L{k}L{k+1}"] = M(i_top)/H
    # Top chord: moments about the bottom node where the diagonal ends. Compression.
    for k, i_bot in zip(range(1, 5), [2, 3, 3, 4]):
        N[f"U{k}U{k+1}"] = -M(i_bot)/H
    # End posts: vertical equilibrium of joints L0 and L6. A load sitting right on a
    # support node goes straight into the support, so only (reaction - that load) climbs the post.
    N["L0U1"] = -R2*(RL - p[0])
    N["L6U5"] = -R2*(RR - p[6])
    # Diagonals carry the panel shear. Left half they lean one way, right half the other.
    N["U1L2"] = R2*shear(p, 2)
    N["U2L3"] = R2*shear(p, 3)
    N["U4L3"] = -R2*shear(p, 4)
    N["U5L4"] = -R2*shear(p, 5)
    # Verticals: vertical equilibrium of the top joints (nothing is loaded at the top)
    N["L1U1"] = -(N["L0U1"] + N["U1L2"])/R2      # = load at L1
    N["L2U2"] = -N["U2L3"]/R2
    N["L3U3"] = 0.0                               # joint U3 has only horizontal chords: always zero
    N["L4U4"] = -N["U4L3"]/R2
    N["L5U5"] = -(N["L6U5"] + N["U5L4"])/R2
    return N


def unit_load_deflection(p, node=3):
    """Virtual work: delta = sum N n L / (E A), n = forces from 1 N down at L_node."""
    unit = np.zeros(7)
    unit[node] = 1.0
    Nr, nu = hand_forces(p), hand_forces(unit)
    total, rows = 0.0, []
    for name, (a, b) in zip(NAMES, MEMBERS):
        L = np.hypot(*(NODES[b] - NODES[a]))
        term = Nr[name]*nu[name]*L/(E*A) + 0.0
        rows.append((name, Nr[name] + 0.0, nu[name] + 0.0, L, term))
        total += term
    return total, rows


if __name__ == "__main__":
    p = deck_loads()
    RL, RR = reactions(p)
    print(f"Reactions: {RL/1e3:.1f} kN, {RR/1e3:.1f} kN")
    print("Section cut through panel 3 (x = 8 to 12 m):")
    print(f"  M at x = 8 m  = {moment(p, 8)/1e3:.0f} kN·m -> L2L3 = M/h = {moment(p, 8)/H/1e3:.1f} kN")
    print(f"  M at x = 12 m = {moment(p, 12)/1e3:.0f} kN·m -> U2U3 = -M/h = {-moment(p, 12)/H/1e3:.1f} kN")
    print(f"  shear V = {shear(p, 3)/1e3:.0f} kN -> U2L3 = sqrt(2) V = {R2*shear(p, 3)/1e3:.2f} kN")

    delta, rows = unit_load_deflection(p)
    print("\nUnit-load table (1 N down at L3)")
    print("member      N (kN)     n (N/N)    L (m)   N n L/EA (mm)")
    for name, N, n, L, term in rows:
        print(f"{name:7s} {N/1e3:10.2f} {n:10.4f} {L:8.3f} {term*1e3:12.4f}")
    print(f"Mid-span deflection by virtual work: {delta*1e3:.4f} mm")

    # Compare with the FE solver
    u, R, N_fe = solve_bridge(p)
    Nh = hand_forces(p)
    err = max(abs(N_fe[k] - Nh[n]) for k, n in enumerate(NAMES))/max(abs(N_fe))
    derr = abs(-u[7] - delta)/delta
    print(f"\nFE vs hand: largest member-force difference {err:.1e} (relative to the largest force)")
    print(f"FE vs hand: mid-span deflection {-u[7]*1e3:.4f} mm vs {delta*1e3:.4f} mm, relative difference {derr:.1e}")
    assert err < 1e-9 and derr < 1e-9
    print("hand calc and FE agree to round-off")
