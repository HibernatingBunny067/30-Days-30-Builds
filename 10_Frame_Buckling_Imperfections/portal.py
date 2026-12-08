"""Portal frame buckling: fixed and pinned bases, sway and non-sway modes, effective length factors."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from beamcol2d import (assemble_K, assemble_KG, linear_static, axial_forces, buckling,
                       line_mesh, hermite_shape, nullity)
from hand_calc import E, H, LB, A_FR, I_FR, PY_FR, G_TOP, k_sway, k_nonsway

N_PER_MEMBER = [1, 2, 4, 8]


def portal_model(n):
    """Nodes A(0,0), B(0,H), C(LB,H), D(LB,0); n elements per member."""
    nodes = []
    e1, B = line_mesh((0, 0), (0, H), n, nodes)            # column AB (node 0 is A)
    e2, C = line_mesh((0, H), (LB, H), n, nodes, start_node=B)   # beam BC
    e3, D = line_mesh((LB, H), (LB, 0), n, nodes, start_node=C)  # column CD
    return nodes, e1 + e2 + e3, 0, B, C, D


def portal_buckling(n, base):
    nodes, elems, A, B, C, D = portal_model(n)
    if base == "fixed":
        fixed = [3*A, 3*A + 1, 3*A + 2, 3*D, 3*D + 1, 3*D + 2]
    else:
        fixed = [3*A, 3*A + 1, 3*D, 3*D + 1]
    K = assemble_K(nodes, elems, E, A_FR, I_FR)
    F = np.zeros(K.shape[0])
    F[3*B + 1] = F[3*C + 1] = -1.0                        # 1 N down at B and C
    u, R = linear_static(K, F, fixed)
    N = axial_forces(nodes, elems, u, E, A_FR, I_FR)
    KG = assemble_KG(nodes, elems, N)
    lam, modes = buckling(K, KG, fixed, n_modes=2)
    kinds = []
    for phi in modes:                                     # sway: B and C move sideways together
        kinds.append("sway" if abs(phi[3*B] + phi[3*C]) > 1e-3*np.max(np.abs(phi)) else "non-sway")
    return dict(lam=lam, modes=modes, kinds=kinds, nodes=nodes, elems=elems, K=K, N=N, R=R, fixed=fixed)


def k_factor(P):
    return np.sqrt(np.pi**2*E*I_FR/(P*H**2))


if __name__ == "__main__":
    chart = {("fixed", "sway"): k_sway(0.0, G_TOP), ("fixed", "non-sway"): k_nonsway(0.0, G_TOP),
             ("pinned", "sway"): k_sway(np.inf, G_TOP), ("pinned", "non-sway"): k_nonsway(np.inf, G_TOP)}

    # rank check (Day 9 habit): unsupported frame has 3 rigid-body modes
    res = portal_buckling(4, "fixed")
    nul = nullity(res["K"])
    print(f"free K: {res['K'].shape[0]} DOFs, nullity {nul}, rank {res['K'].shape[0] - nul}")
    assert nul == 3
    print(f"pre-buckling axial force: columns {res['N'][0]:.4f} N, beam {res['N'][len(res['N'])//2]:.2e} N (per 1 N at B and C)")
    assert abs(res["N"][0] - 1) < 1e-9 and abs(res["N"][len(res["N"])//2]) < 1e-9

    print(f"\n{'base':7s} {'n':>2} {'mode':9s} {'P_cr kN':>9} {'K FE':>7} {'K chart':>8} {'gap %':>7}")
    rows, final = [], {}
    for base in ["fixed", "pinned"]:
        for n in N_PER_MEMBER:
            r = portal_buckling(n, base)
            for lam, kind in zip(r["lam"], r["kinds"]):
                Kfe, Kch = k_factor(lam), chart[(base, kind)]
                gap = 100*(Kfe - Kch)/Kch
                print(f"{base:7s} {n:2d} {kind:9s} {lam/1e3:9.1f} {Kfe:7.3f} {Kch:8.3f} {gap:7.3f}")
                rows.append([base, n, kind, lam, Kfe, Kch, gap])
            if n == N_PER_MEMBER[-1]:
                final[base] = r

    for base in ["fixed", "pinned"]:
        r = final[base]
        assert r["kinds"] == ["sway", "non-sway"], r["kinds"]
        for lam, kind in zip(r["lam"], r["kinds"]):
            assert abs(k_factor(lam) - chart[(base, kind)])/chart[(base, kind)] < 5e-3
    assert final["fixed"]["lam"][0] > PY_FR      # fixed-base sway load above the squash load: yields first

    with open("results/10_portal.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["base", "elements_per_member", "mode", "Pcr_per_column_N", "K_FE", "K_chart", "gap_pct"])
        w.writerows(rows)

    # mode shape plot, Hermite-interpolated
    fig, axes = plt.subplots(2, 2, figsize=(9, 7))
    for i, base in enumerate(["fixed", "pinned"]):
        r = final[base]
        for j in range(2):
            ax = axes[i, j]
            for a, b in r["elems"]:
                ax.plot([r["nodes"][a][0], r["nodes"][b][0]], [r["nodes"][a][1], r["nodes"][b][1]],
                        color="0.75", lw=1.5, ls="--")
            for x, y in hermite_shape(r["nodes"], r["elems"], r["modes"][j], scale=1.2):
                ax.plot(x, y, color="C0" if j == 0 else "C3", lw=2.5)
            for xb in (0, LB):
                ax.plot(xb, -0.15, marker="^" if base == "pinned" else "s", color="k", ms=10)
            Kfe = k_factor(r["lam"][j])
            ax.set_title(f"{base} bases, {r['kinds'][j]}: $P_{{cr}}$ = {r['lam'][j]/1e3:.0f} kN/column, "
                         f"K = {Kfe:.3f}", fontsize=10)
            ax.set_aspect("equal")
            ax.set_xlim(-1.8, LB + 1.8)
            ax.set_ylim(-0.6, H + 1.7)
            ax.axis("off")
    fig.suptitle(f"Portal frame buckling modes (squash load {PY_FR/1e3:.0f} kN per column)")
    fig.tight_layout()
    fig.savefig("figures/10_portal_modes.png", dpi=160)
    print("\nwrote figures/10_portal_modes.png, results/10_portal.csv\nAll portal checks passed.")
