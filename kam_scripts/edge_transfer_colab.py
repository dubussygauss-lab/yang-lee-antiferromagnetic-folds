"""
Edge transfer matrix for the a -> 0 limit of the antiferromagnetic Ising
partition-function zeros on an L x N cylinder (free transverse, periodic long.).

Ztilde(a,z) = sum_sigma a^{A(sigma)} z^{m(sigma)},  A = #aligned bonds, m = #up spins.
Newton edge of slope s:  substitute z = u a^s and let a -> 0.
Result:  E_N(u) = tr M(u)^N   with M(u) a SMALL matrix (2-8 states, not 2^L).

Verified against exact brute force / DP for L = 2,3,4 and N up to 20.

CLOSED FORMS (verified L = 2..9):
    min-mean cycle value  =  3L/2   for slope 3
                          =  2L-1   for slope 4
so Karp's O(2^{3L}) step is unnecessary.

Cost: one S x S array with S = 2^L  (memory ~ 4^L).  L<=12 fits in RAM;
GPU (torch) helps from L ~ 13 upward for the min-plus potential iteration.
"""
import itertools
import numpy as np
from fractions import Fraction

try:
    import torch
    HAVE_TORCH = torch.cuda.is_available()
except Exception:
    HAVE_TORCH = False


def pieces(L):
    C = np.array(list(itertools.product([1, -1], repeat=L)), dtype=np.int8)
    intra = np.array([sum(1 for j in range(L - 1) if c[j] == c[j + 1]) for c in C])
    up = (C == 1).sum(1)
    inter = (C[:, None, :] == C[None, :, :]).sum(2)
    return C, intra, up, inter


def min_mean(L, slope):
    if slope == 3:
        return Fraction(3 * L, 2)
    if slope == 4:
        return Fraction(2 * L - 1)
    raise ValueError("closed form only checked for slope 3 and 4; use Karp otherwise")


def potential(W, iters=3000, use_gpu=HAVE_TORCH):
    """fixed point of  h(c) = min_d [ W(c,d) + h(d) ]"""
    if use_gpu:
        Wt = torch.as_tensor(W, device="cuda", dtype=torch.float32)
        h = torch.zeros(Wt.shape[0], device="cuda", dtype=torch.float32)
        for _ in range(iters):
            h = torch.min(Wt + h[None, :], dim=1).values
            h = h - h.min()
        return h.cpu().numpy().astype(np.float64)
    h = np.zeros(W.shape[0])
    for _ in range(iters):
        h = np.min(W + h[None, :], axis=1)
        h -= h.min()
    return h


def edge_matrix(L, slope, tol=1e-6):
    """returns (states kept, up-exponent per kept transition) defining M(u)."""
    C, intra, up, inter = pieces(L)
    S = len(C)
    E = (intra[None, :] + inter + slope * up[None, :]).astype(np.float64)
    mm = min_mean(L, slope)
    if mm.denominator != 1:
        raise NotImplementedError(
            "min-mean is half-integral (optimal cycle has period 2); "
            "use the two-column min-plus square, as in edgeTM2.py"
        )
    W = E - float(mm)
    h = potential(W)
    R = W + h[None, :] - h[:, None]
    Z = np.abs(R) < tol
    keep = np.arange(S)
    while True:
        sub = Z[np.ix_(keep, keep)]
        k2 = keep[sub.any(1) & sub.any(0)]
        if len(k2) == len(keep):
            break
        keep = k2
    return keep, Z[np.ix_(keep, keep)], up[keep]


def charpoly(L, slope):
    import sympy as sp
    u, lam = sp.symbols("u lambda")
    keep, Zk, upk = edge_matrix(L, slope)
    n = len(keep)
    M = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            if Zk[i, j]:
                M[i, j] = u ** int(upk[j])
    return M, sp.factor(sp.expand(M.charpoly(lam).as_expr()))


def equimodular_gap(cp_coeffs, z):
    """log|lambda_1 / lambda_2| ; the N->infinity zero locus is where this vanishes."""
    r = np.roots(np.array([complex(c) for c in cp_coeffs]))
    m = np.sort(np.abs(r))[::-1]
    return np.log(m[0] / m[1]) if m[1] > 0 else np.inf


if __name__ == "__main__":
    import sympy as sp
    u = sp.Symbol("u")
    for L in [2, 4, 6, 8]:
        for s in [4]:
            M, cp = charpoly(L, s)
            print(f"L={L} slope={s}: {M.shape[0]} states")
            print("   char poly:", cp)
