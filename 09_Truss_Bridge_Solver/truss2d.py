"""A small 2D truss finite element solver.

Every member is a pin-ended bar: it only stretches or shortens along its own axis.
Node i owns two DOFs: 2*i (horizontal u) and 2*i+1 (vertical v).
SI units throughout (N, m, Pa).
"""
import numpy as np


def direction_(xa, xb):
    """Length and unit-vector components (c, s) of the bar from xa to xb."""
    d = np.asarray(xb, float) - np.asarray(xa, float)
    L = np.hypot(d[0], d[1])
    return L, d[0]/L, d[1]/L


def element_k(xa, xb, E, A):
    """4x4 bar stiffness in global axes, DOFs [ua, va, ub, vb].

    k = EA/L * g g^T with g = [-c, -s, c, s]: g^T u_e is how much the bar stretches.
    """
    L, c, s = direction_(xa, xb)
    g = np.array([-c, -s, c, s])
    return E*A/L*np.outer(g, g)


def member_dofs(a, b):
    return [2*a, 2*a + 1, 2*b, 2*b + 1]


def assemble(nodes, members, E, A):
    """Global stiffness matrix: add each 4x4 element block at its DOFs."""
    n = 2*len(nodes)
    K = np.zeros((n, n))
    for a, b in members:
        dof = member_dofs(a, b)
        K[np.ix_(dof, dof)] += element_k(nodes[a], nodes[b], E, A)
    return K


def solve(K, F, fixed):
    """Solve K u = F with the DOFs in `fixed` held at zero.

    Returns displacements u (all DOFs) and reactions R = K u - F (non-zero only at fixed DOFs).
    """
    free = np.setdiff1d(np.arange(len(F)), fixed)
    u = np.zeros(len(F))
    u[free] = np.linalg.solve(K[np.ix_(free, free)], F[free])
    return u, K @ u - F


def member_forces(nodes, members, u, E, A):
    """Axial force in each member, tension positive: N = EA/L * g^T u_e."""
    N = np.zeros(len(members))
    for k, (a, b) in enumerate(members):
        L, c, s = direction_(nodes[a], nodes[b])
        N[k] = E*A/L*np.array([-c, -s, c, s]) @ u[member_dofs(a, b)]
    return N


def zero_modes(K, rtol=1e-9):
    """Eigenvalues/vectors of a symmetric K and how many are (relatively) zero."""
    w, V = np.linalg.eigh(K)
    nzero = int(np.sum(w < rtol*w.max()))
    return nzero, w, V


if __name__ == "__main__":
    # Two-bar test: bars at +/-45 deg meeting at an apex loaded by P downwards.
    # By hand each bar carries N = -P/(2 sin45) = -P/sqrt(2) (compression).
    E, A, P = 200e9, 1e-3, 10e3
    nodes = np.array([[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]])
    members = [(0, 1), (1, 2)]
    K = assemble(nodes, members, E, A)
    F = np.zeros(6)
    F[3] = -P
    u, R = solve(K, F, fixed=[0, 1, 4, 5])
    N = member_forces(nodes, members, u, E, A)
    print("two-bar forces (kN):", N/1e3, " hand:", -P/np.sqrt(2)/1e3)
    assert np.allclose(N, -P/np.sqrt(2), rtol=1e-12)
    assert np.isclose(R[[1, 5]].sum(), P)
    assert np.allclose(K, K.T)

    # Rigid motions give no force: translation and a small rotation about the origin
    for rigid in (np.tile([1.0, 0.0], 3), np.tile([0.0, 1.0], 3), np.column_stack([-nodes[:, 1], nodes[:, 0]]).ravel()):
        assert np.allclose(K @ rigid, 0, atol=1e-6*np.abs(K).max())
    print("two-bar test passed; K symmetric; rigid motions give zero force")
