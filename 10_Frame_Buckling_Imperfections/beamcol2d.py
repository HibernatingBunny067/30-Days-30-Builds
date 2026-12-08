"""2D beam-column (frame) elements: elastic stiffness K, geometric stiffness KG,
linear static solve, linear buckling and the second-order (imperfect) solve.

Every node has 3 DOFs: u (x), v (y), theta (rotation). Node i owns DOFs 3i, 3i+1, 3i+2.
Axial force convention: COMPRESSION POSITIVE, so the buckling problem is (K - lambda*KG) phi = 0.
SI units throughout (N, m, Pa).
"""
import numpy as np
from scipy.linalg import eigh


# ---------------------------------------------------------------- element level

def element_geometry(xa, xb):
    """Length and direction cosines of the element from node a to node b."""
    d = np.asarray(xb, float) - np.asarray(xa, float)
    L = np.hypot(*d)
    return L, d[0]/L, d[1]/L


def rotation_T(c, s):
    """6x6 matrix taking global DOFs (u, v, th) at both ends to local (along, across, th)."""
    R = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    T = np.zeros((6, 6))
    T[:3, :3] = R
    T[3:, 3:] = R
    return T


def k_local(E, A, I, L):
    """Elastic stiffness in local DOFs [u1, v1, th1, u2, v2, th2]: a bar (EA/L) plus an Euler-Bernoulli beam."""
    a = E*A/L
    b = E*I/L**3
    return np.array([
        [ a,     0,        0,      -a,     0,        0      ],
        [ 0,  12*b,     6*L*b,      0, -12*b,     6*L*b     ],
        [ 0,  6*L*b,  4*L**2*b,     0, -6*L*b,  2*L**2*b    ],
        [-a,     0,        0,       a,     0,        0      ],
        [ 0, -12*b,    -6*L*b,      0,  12*b,    -6*L*b     ],
        [ 0,  6*L*b,  2*L**2*b,     0, -6*L*b,  4*L**2*b    ]])


def kG_local(N, L):
    """Consistent geometric stiffness for a constant axial force N (compression positive).

    It comes from the work the axial force does as the element bends: 0.5*N*integral(w'^2) dx,
    with the same cubic (Hermite) shape functions as the beam. Only the bending DOFs
    (v1, th1, v2, th2) are involved; the axial rows stay zero.
    """
    g = N/(30*L)*np.array([
        [ 36,    3*L,   -36,    3*L  ],
        [ 3*L, 4*L**2, -3*L,  -L**2  ],
        [-36,   -3*L,    36,   -3*L  ],
        [ 3*L,  -L**2, -3*L,  4*L**2 ]])
    kg = np.zeros((6, 6))
    idx = [1, 2, 4, 5]
    kg[np.ix_(idx, idx)] = g
    return kg


def element_dofs(a, b):
    return [3*a, 3*a + 1, 3*a + 2, 3*b, 3*b + 1, 3*b + 2]


# ---------------------------------------------------------------- global level

def assemble_K(nodes, elems, E, A, I):
    """Global elastic stiffness: the Day 9 truss loop, with 3 DOFs per node instead of 2."""
    n = 3*len(nodes)
    K = np.zeros((n, n))
    for a, b in elems:
        L, c, s = element_geometry(nodes[a], nodes[b])
        T = rotation_T(c, s)
        dof = element_dofs(a, b)
        K[np.ix_(dof, dof)] += T.T @ k_local(E, A, I, L) @ T
    return K


def assemble_KG(nodes, elems, N_comp):
    """Global geometric stiffness for element axial forces N_comp (compression positive)."""
    n = 3*len(nodes)
    KG = np.zeros((n, n))
    for (a, b), N in zip(elems, N_comp):
        L, c, s = element_geometry(nodes[a], nodes[b])
        T = rotation_T(c, s)
        dof = element_dofs(a, b)
        KG[np.ix_(dof, dof)] += T.T @ kG_local(N, L) @ T
    return KG


def free_dofs(n_nodes, fixed):
    fixed = set(fixed)
    return np.array([i for i in range(3*n_nodes) if i not in fixed])


def linear_static(K, F, fixed):
    """Solve K_ff u_f = F_f. Returns the full displacement vector and the reactions K u - F."""
    free = free_dofs(K.shape[0]//3, fixed)
    u = np.zeros(K.shape[0])
    u[free] = np.linalg.solve(K[np.ix_(free, free)], F[free])
    return u, K @ u - F


def axial_forces(nodes, elems, u, E, A, I):
    """Axial force in each element from a linear static solution, compression positive."""
    N = []
    for a, b in elems:
        L, c, s = element_geometry(nodes[a], nodes[b])
        d_local = rotation_T(c, s) @ u[element_dofs(a, b)]
        f_local = k_local(E, A, I, L) @ d_local
        N.append(f_local[0])           # force on node a along the element: + when the bar is squeezed
    return np.array(N)


def buckling(K, KG, fixed, n_modes=2):
    """Linear buckling on the free DOFs: (K - lam*KG) phi = 0.

    KG is not positive definite, so solve the swapped problem KG phi = mu K phi
    (K is positive definite once supported), then lam = 1/mu for the positive mu.
    Returns load factors (smallest first) and full-length mode vectors.
    """
    free = free_dofs(K.shape[0]//3, fixed)
    Kff = K[np.ix_(free, free)]
    KGff = KG[np.ix_(free, free)]
    mu, vecs = eigh(KGff, Kff)
    order = np.argsort(mu)[::-1]                      # largest mu = smallest lambda
    lams, modes = [], []
    for i in order[:n_modes]:
        if mu[i] <= 0:
            break
        phi = np.zeros(K.shape[0])
        phi[free] = vecs[:, i]
        phi /= np.max(np.abs(phi))
        lams.append(1/mu[i])
        modes.append(phi)
    return np.array(lams), modes


def second_order(K, KG1, P, w0, fixed):
    """Additional deflection w of a crooked member under load factor P.

    KG1 is the geometric stiffness for a unit load. The initial crookedness w0 is stress-free,
    so the axial force only acts on it through KG: (K - P*KG1) w = P*KG1 w0.
    """
    free = free_dofs(K.shape[0]//3, fixed)
    A_ = K[np.ix_(free, free)] - P*KG1[np.ix_(free, free)]
    rhs = P*(KG1 @ w0)[free]
    w = np.zeros(K.shape[0])
    w[free] = np.linalg.solve(A_, rhs)
    return w


def nullity(M, rel_tol=1e-9):
    """Number of (relatively) zero eigenvalues of a symmetric matrix."""
    lam = np.linalg.eigvalsh(M)
    return int(np.sum(np.abs(lam) < rel_tol*np.max(np.abs(lam))))


# ---------------------------------------------------------------- meshing and plotting helpers

def line_mesh(p0, p1, n, nodes, start_node=None):
    """Append n elements from p0 to p1. Reuses start_node if given. Returns the element list and end node."""
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    if start_node is None:
        nodes.append(p0)
        start_node = len(nodes) - 1
    elems, prev = [], start_node
    for k in range(1, n + 1):
        nodes.append(p0 + (p1 - p0)*k/n)
        elems.append((prev, len(nodes) - 1))
        prev = len(nodes) - 1
    return elems, prev


def hermite_shape(nodes, elems, u, scale=1.0, n_pts=11):
    """Deformed shape of each element, using the cubic Hermite functions for the sideways deflection.

    Returns a list of (x, y) arrays, one per element.
    """
    xi = np.linspace(0, 1, n_pts)
    N1 = 1 - 3*xi**2 + 2*xi**3
    N2 = xi - 2*xi**2 + xi**3
    N3 = 3*xi**2 - 2*xi**3
    N4 = -xi**2 + xi**3
    out = []
    for a, b in elems:
        L, c, s = element_geometry(nodes[a], nodes[b])
        d = rotation_T(c, s) @ u[element_dofs(a, b)]
        along = (1 - xi)*d[0] + xi*d[3]
        across = N1*d[1] + L*N2*d[2] + N3*d[4] + L*N4*d[5]
        x = nodes[a][0] + xi*L*c + scale*(along*c - across*s)
        y = nodes[a][1] + xi*L*s + scale*(along*s + across*c)
        out.append((x, y))
    return out
