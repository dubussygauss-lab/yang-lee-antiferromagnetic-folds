import numpy as np, itertools, sympy as sp
from sympy import symbols, Poly, Rational, Integer

a, z, w, t = symbols('a z w t')

def cylinder(L, N):
    """C_N x P_L: vertices (i,j), i in Z_N (ring), j in 0..L-1 (layer). Returns vertex list, edge list."""
    V = [(i, j) for j in range(L) for i in range(N)]
    idx = {v: k for k, v in enumerate(V)}
    E = []
    for j in range(L):
        for i in range(N):
            E.append((idx[(i, j)], idx[((i + 1) % N, j)]))      # ring edge
            if j < L - 1:
                E.append((idx[(i, j)], idx[(i, j + 1)]))        # rung edge
    return V, E, idx

def coeff_table(L, N):
    """c[A][m] = number of spin configs with A agreeing edges and m up spins."""
    V, E, idx = cylinder(L, N)
    n = len(V); m_E = len(E)
    confs = ((np.arange(2 ** n)[:, None] >> np.arange(n)) & 1).astype(np.int8)  # 0/1 spins
    m = confs.sum(1)
    A = np.zeros(2 ** n, dtype=np.int64)
    for (u, v) in E:
        A += (confs[:, u] == confs[:, v])
    tab = np.zeros((m_E + 1, n + 1), dtype=object)
    for Ai, mi in zip(A, m):
        tab[Ai, mi] += 1
    return tab, n, m_E

def F_poly(L, N):
    tab, n, mE = coeff_table(L, N)
    F = sum(Integer(int(tab[A_, m_])) * a ** A_ * z ** m_ for A_ in range(mE + 1) for m_ in range(n + 1) if tab[A_, m_])
    return sp.expand(F), n, mE

def G_poly(F, n):
    """F = z^n G(z+1/z). Uses c_m = c_{2n-m}."""
    P = Poly(F, z)
    c = {mono[0]: coef for mono, coef in zip(P.monoms(), P.coeffs())}
    # V_k(w) = z^k + z^-k
    Vk = [Integer(2), w]
    for k in range(2, n + 1):
        Vk.append(sp.expand(w * Vk[-1] - Vk[-2]))
    G = c.get(n, 0) + sum(c.get(n + k, 0) * Vk[k] for k in range(1, n + 1))
    return sp.expand(G)
