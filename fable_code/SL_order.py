"""
Symplectic matrix S_L of the one-step transfer Clifford U = D.M on the open path P_L,
its characteristic polynomial over F_2, and the element order ord(S_L).

Tableau conventions (column vector (x_1..x_L, z_1..z_L) over F_2, v' = S v):
  sqrt(X) layer      : x_j <- x_j + z_j            (all j)
  CZ chain           : z_j <- z_j + x_{j+1}, z_{j+1} <- z_{j+1} + x_j   (j = 1..L-1)
  S on interior sites: z_j <- z_j + x_j            (j = 2..L-1 only)
The endpoint S gates cancel: i^{intra} = prod_edges CZ_{j,j+1} S^dag_j S^dag_{j+1} (up to phase),
so the net S-power on site j is 1 - deg(j): 0 at the ends, -1 in the interior.

Results (verified by this script):
  p_L(x) := charpoly(S_L) = minpoly(S_L) for 2 <= L <= 40.
  p_{L+1} = (x^2+x+1) p_L + x^2 p_{L-1},  p_0 = 0, p_1 = x^2+x+1.
  p_L(x) = Phi_3(x) x^{L-1} F_L(x + 1/x + 1),  F_L = Fibonacci polynomial (Dickson E_{L-1}) mod 2.
  p_{2m}(x) = p_m(x)^2  ==>  ord(S_{2m}) = 2 ord(S_m).
  L odd: p_L = Phi_3 g_L^2,  g_{L+2} = (x^2+x+1) g_L + x^2 g_{L-2},  g_1 = 1, g_3 = (x+1)^2,
         g_L = x^{(L-1)/2} sum_k C(L-1-k, k) (x+1/x+1)^{(L-1)/2-k}  (mod 2),
         Phi_3 never divides g_L (F_L(0) = 1), so ord(S_L) = 2 lcm(3, ord g_L).
"""
import sys, numpy as np, sympy as sp
from sympy import Poly, symbols, factor_list, binomial
x = symbols('x')
Phi3 = Poly(x**2 + x + 1, x, modulus=2)

def S_L(L):
    n = 2*L
    A = np.eye(n, dtype=np.int64)
    for j in range(L): A[j, L+j] = 1
    B = np.eye(n, dtype=np.int64)
    for j in range(L-1): B[L+j, j+1] = 1; B[L+j+1, j] = 1
    C = np.eye(n, dtype=np.int64)
    for j in range(1, L-1): C[L+j, j] = 1
    return (C @ B @ A) % 2

def brute_order(M, maxk=10**5):
    I = np.eye(M.shape[0], dtype=np.int64); P = M.copy()
    for k in range(1, maxk):
        if np.array_equal(P, I): return k
        P = (P @ M) % 2

# ---- GF(2)[x] arithmetic on ints for element orders ----
def p2i(p): return sum(int(c) % 2 << i for i, c in enumerate(reversed(Poly(p, x, modulus=2).all_coeffs())))
def deg(a): return a.bit_length() - 1
def mulmod(a, b, f):
    r = 0; df = deg(f)
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if deg(a) == df: a ^= f
    return r
def powmod(k, f):
    r, base = 1, 2
    while k:
        if k & 1: r = mulmod(r, base, f)
        base = mulmod(base, base, f); k >>= 1
    return r
def irr_order(f):
    N = 2**deg(f) - 1; k = N
    for q in sp.factorint(N):
        while k % q == 0 and powmod(k // q, f) == 1: k //= q
    return k
def poly_order(p):
    fl = factor_list(Poly(p, x, modulus=2).as_expr(), modulus=2)[1]
    ords, emax = [1], 1
    for f, e in fl:
        fi = p2i(f)
        if deg(fi) > 0: ords.append(irr_order(fi)); emax = max(emax, e)
    t = 0
    while 2**t < emax: t += 1
    return sp.ilcm(*ords) * 2**t, fl

def p_rec(Lmax):
    p0, p1 = Poly(0, x, modulus=2), Phi3; out = {1: p1}
    for L in range(2, Lmax+1):
        p0, p1 = p1, Phi3*p1 + Poly(x**2, x, modulus=2)*p0; out[L] = p1
    return out

def minpoly_gf2(M):
    n = M.shape[0]; mp = Poly(1, x, modulus=2)
    for i in range(n):
        v = np.zeros(n, dtype=np.int64); v[i] = 1
        basis, K = [], [v.copy()]
        while True:
            w = K[-1].copy(); combo = np.zeros(len(K), dtype=np.int64); combo[-1] = 1
            for piv, row, cmb in basis:
                if w[piv]: w = (w + row) % 2; combo = (combo + np.pad(cmb, (0, len(K)-len(cmb)))) % 2
            nz = np.nonzero(w)[0]
            if len(nz) == 0:
                mp = mp.lcm(Poly(sum(int(combo[k])*x**k for k in range(len(K))), x, modulus=2)); break
            basis.append((nz[0], w, combo)); K.append((M @ K[-1]) % 2)
        if mp.degree() == n: break
    return mp

if __name__ == "__main__":
    Lmax = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    P = p_rec(Lmax)
    print(f"{'L':>3} {'ord(S_L)':>9}  brute  minpoly=charpoly  factorisation of p_L over F_2")
    for L in range(2, Lmax+1):
        M = S_L(L)
        mp = minpoly_gf2(M)
        assert mp == P[L], f"L={L}: minpoly != recurrence polynomial"
        o, fl = poly_order(mp)
        bo = brute_order(M) if L <= 12 else "-"
        fs = " ".join(f"({sp.factor(f, modulus=2)})^{e}" if e > 1 else f"({sp.factor(f, modulus=2)})" for f, e in fl)
        print(f"{L:3d} {o:9d}  {bo!s:>5}  {str(mp.degree()==2*L):>5}   {fs}")
