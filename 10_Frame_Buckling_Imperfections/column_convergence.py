"""Buckling load of a straight column with 1-16 elements, fixed-free and pinned-pinned, vs Euler."""
import numpy as np
import matplotlib.pyplot as plt
from beamcol2d import assemble_K, assemble_KG, linear_static, axial_forces, buckling, line_mesh
from hand_calc import E, A_COL, I_COL, euler

N_ELEMS = [1, 2, 4, 8, 16]


def column_model(L, n, supports):
    """Column along x from 0 to L, unit compressive load at the top (x = L)."""
    nodes = []
    elems, top = line_mesh((0, 0), (L, 0), n, nodes)
    if supports == "fixed-free":
        fixed = [0, 1, 2]                       # base: u, v, theta
    elif supports == "pinned-pinned":
        fixed = [0, 1, 3*top + 1]               # base: u, v; top: v only (top still slides axially)
    else:
        raise ValueError(supports)
    return nodes, elems, top, fixed


def column_pcr(L, n, supports, n_modes=1):
    nodes, elems, top, fixed = column_model(L, n, supports)
    K = assemble_K(nodes, elems, E, A_COL, I_COL)
    # 1) linear static under a 1 N reference load -> axial force in every element
    F = np.zeros(K.shape[0])
    F[3*top] = -1.0
    u, _ = linear_static(K, F, fixed)
    N = axial_forces(nodes, elems, u, E, A_COL, I_COL)
    # 2) geometric stiffness for that force, then the eigenproblem
    KG = assemble_KG(nodes, elems, N)
    lam, modes = buckling(K, KG, fixed, n_modes)
    return lam, modes, (nodes, elems, K, KG, fixed, top)


def run(L=0.500):
    rows = []
    for supports, Le in [("fixed-free", 2*L), ("pinned-pinned", L)]:
        PE = euler(Le)
        for n in N_ELEMS:
            P = column_pcr(L, n, supports)[0][0]
            rows.append((supports, n, P, PE, (P - PE)/PE))
    return rows


if __name__ == "__main__":
    rows = run()
    print(f"{'supports':14s} {'n':>3} {'P_cr kN':>10} {'Euler kN':>10} {'error %':>10}")
    for s, n, P, PE, err in rows:
        print(f"{s:14s} {n:3d} {P/1e3:10.4f} {PE/1e3:10.4f} {100*err:10.4f}")

    ff = {n: e for s, n, _, _, e in rows if s == "fixed-free"}
    pp = {n: e for s, n, _, _, e in rows if s == "pinned-pinned"}
    # FE is stiffer than reality -> it always over-predicts P_cr
    assert all(e > -1e-9 for e in ff.values()) and all(e > -1e-9 for e in pp.values())
    assert abs(100*ff[1] - 0.75) < 0.01 and abs(100*ff[2] - 0.051) < 0.002 and abs(100*ff[4] - 0.003) < 0.001
    assert abs(100*pp[1] - 21.6) < 0.1 and abs(100*pp[2] - 0.75) < 0.01
    assert ff[4] < 1e-3                                      # within 0.1% of Euler at 4 elements
    # pinned-pinned with 2n elements = fixed-free with n (half-wave = 2 quarter-waves)
    for n in [1, 2, 4, 8]:
        assert abs(pp[2*n] - ff[n]) < 1e-6
    orders = [np.log2(ff[n]/ff[2*n]) for n in [1, 2, 4]]
    print("observed order (fixed-free, 1->2->4->8):", ", ".join(f"{p:.2f}" for p in orders))

    # P_cr scales as 1/L^2: 250 mm column has 4x the load of the 500 mm one
    P250 = column_pcr(0.250, 8, "fixed-free")[0][0]
    P500 = column_pcr(0.500, 8, "fixed-free")[0][0]
    assert abs(P250/P500 - 4) < 1e-6
    # lambda scales with the reference load, so P_cr itself does not depend on it (checked by construction: 1 N)

    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    for s, mk, lab in [("fixed-free", "o-", "fixed–free (quarter-wave mode)"),
                       ("pinned-pinned", "s-", "pinned–pinned (half-wave mode)")]:
        ns = [n for ss, n, *_ in rows if ss == s]
        es = [100*e for ss, n, _, _, e in rows if ss == s]
        ns_plot = [n for n, e in zip(ns, es) if e > 1e-7]
        es_plot = [e for e in es if e > 1e-7]
        ax.loglog(ns_plot, es_plot, mk, label=lab)
    n_ref = np.array([2, 8])
    ax.loglog(n_ref, 0.05*(n_ref/2.0)**-4, "k--", lw=1, label="slope −4")
    ax.set_xlabel("elements in the column")
    ax.set_ylabel("error in $P_{cr}$ vs Euler (%)")
    ax.set_title("Buckling load converges fast: error ∝ $h^4$")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig("figures/10_convergence.png", dpi=160)
    print("wrote figures/10_convergence.png\nAll column checks passed.")
