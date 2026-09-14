"""
Ising on the cylinder C_N x P_L.  F(a,z) = sum_sigma a^{#agreeing edges} z^{#up spins}.
At a = z = i every weight is an eighth root of unity.  We locate the pairs (L,N) for which
F(i,i) = 0 and, where it vanishes, the multiplicity of z = i as a root of F(i, .).

Arithmetic: modulo p = 65537 = 2^16 + 1, so 2^16 = -1 and 256 is a square root of -1.
256 therefore plays the role of i and everything is exact integer arithmetic.

Exactness on the GPU: entries are < 65537 < 2^17, products < 2^34, and a sum of 2^L of them
is < 2^(L+34).  float64 holds integers exactly up to 2^53, so plain float64 matmul is exact
for L <= 19.  No splitting tricks are needed.  Memory is the real limit:
one 2^L x 2^L float64 array is 8 * 4^L bytes, so L=12 is 134 MB, L=14 is 2.1 GB,
L=15 is 8.6 GB.  Three arrays are live at once during exponentiation.

Known result to reproduce (CPU scan, 2<=L<=10, 3<=N<=16): F(i,i) = 0 exactly at
(3,4), (3,12), (9,4), (9,12), (6,8).  Multiplicity 2 at (3,4), 3 at (6,8).
(6,16) is non-zero.  The open question is whether L = 12 vanishes and at which N.
"""

import itertools
import numpy as np

P = 65537
IUNIT = 256  # 256^2 = 65536 = -1 mod P

try:
    import torch
    GPU = torch.cuda.is_available()
except Exception:
    torch = None
    GPU = False


# ---------------------------------------------------------------- transfer matrix

def columns(L):
    C = np.array(list(itertools.product([1, -1], repeat=L)), dtype=np.int8)
    intra = np.array([sum(1 for j in range(L - 1) if c[j] == c[j + 1]) for c in C])
    up = (C == 1).sum(1)
    inter = (C[:, None, :] == C[None, :, :]).sum(2)
    return intra.astype(np.int64), up.astype(np.int64), inter.astype(np.int64)


def build_T(L, a, z):
    """T[c,d] = a^{intra(d) + inter(c,d)} z^{up(d)}  mod P."""
    intra, up, inter = columns(L)
    ea = inter + intra[None, :]
    pa = np.array([pow(int(a), k, P) for k in range(int(ea.max()) + 1)], dtype=np.int64)
    pz = np.array([pow(int(z), k, P) for k in range(int(up.max()) + 1)], dtype=np.int64)
    return (pa[ea] * pz[up][None, :]) % P


# ---------------------------------------------------------------- matmul mod P

def _mm(A, B):
    if GPU:
        return torch.remainder(torch.matmul(A, B), float(P))
    return (A @ B) % P


def _to(A):
    if GPU:
        return torch.as_tensor(A.astype(np.float64), device="cuda", dtype=torch.float64)
    return A.astype(np.int64)


def _trace(A):
    if GPU:
        return int(torch.remainder(torch.diagonal(A).sum(), float(P)).item())
    return int(np.trace(A) % P)


def trace_pow(T, N):
    """tr(T^N) mod P by binary exponentiation."""
    B = _to(T)
    R = None
    e = N
    while e:
        if e & 1:
            R = B.clone() if (R is None and GPU) else (B.copy() if R is None else _mm(R, B))
        e >>= 1
        if e:
            B = _mm(B, B)
    return _trace(R)


# ---------------------------------------------------------------- multiplicity

def trace_pow_eps(T_eps, N, K):
    """T_eps is a list of K arrays, the coefficients of a matrix over Z/P[eps]/(eps^K).
    Returns the K coefficients of tr(T_eps^N)."""
    B = [_to(X) for X in T_eps]
    R = None
    e = N

    def mul(A, C):
        out = []
        for k in range(K):
            acc = None
            for j in range(k + 1):
                t = _mm(A[j], C[k - j])
                acc = t if acc is None else (torch.remainder(acc + t, float(P)) if GPU else (acc + t) % P)
            out.append(acc)
        return out

    while e:
        if e & 1:
            R = [x.clone() for x in B] if (R is None and GPU) else ([x.copy() for x in B] if R is None else mul(R, B))
        e >>= 1
        if e:
            B = mul(B, B)
    return [_trace(x) for x in R]


def multiplicity(L, N, K=6):
    """multiplicity of z = i as a root of F(i, .), computed over Z/P[eps]/(eps^K)
    by setting z = IUNIT + eps."""
    intra, up, inter = columns(L)
    ea = inter + intra[None, :]
    pa = np.array([pow(IUNIT, k, P) for k in range(int(ea.max()) + 1)], dtype=np.int64)
    A = pa[ea]
    umax = int(up.max())
    # (IUNIT + eps)^u  truncated at eps^K
    binom = np.zeros((umax + 1, K), dtype=np.int64)
    for u in range(umax + 1):
        for k in range(min(K, u + 1)):
            c = 1
            for t in range(k):
                c = c * (u - t) // (t + 1)
            binom[u, k] = (c % P) * pow(IUNIT, u - k, P) % P
    T_eps = [(A * binom[up, k][None, :]) % P for k in range(K)]
    co = trace_pow_eps(T_eps, N, K)
    for k, v in enumerate(co):
        if v != 0:
            return k
    return K  # at least K


# ---------------------------------------------------------------- checks and scan

def sanity(Lmax=8):
    ok = True
    for L in range(2, Lmax + 1):
        for N in [3, 4, 5]:
            got = trace_pow(build_T(L, 1, 1), N)
            want = pow(2, L * N, P)
            if got != want:
                print(f"   FAIL  L={L} N={N}: {got} vs 2^{L*N} = {want}")
                ok = False
    print("   sanity tr(T^N)|_{a=z=1} = 2^(LN):", "OK" if ok else "FAILED")
    known = {(3, 4): 0, (3, 12): 0, (9, 4): 0, (9, 12): 0, (6, 8): 0, (6, 16): None, (2, 4): None}
    for (L, N), want in known.items():
        v = trace_pow(build_T(L, IUNIT, IUNIT), N)
        tag = "zero" if v == 0 else f"{v}"
        flag = "OK" if ((want == 0) == (v == 0)) else "MISMATCH"
        print(f"   F(i,i) at (L,N)=({L},{N}): {tag}   {flag}")
    print("   multiplicity check (3,4) should be 2:", multiplicity(3, 4))
    print("   multiplicity check (6,8) should be 3:", multiplicity(6, 8))


def scan(Lrange=range(2, 16), Nrange=range(3, 25), mem_cap_gb=30):
    print("\n=== F(i,i) mod 65537 ;  Z marks a zero ===")
    print("   L\\N " + " ".join(f"{n:>7d}" for n in Nrange))
    zeros = []
    for L in Lrange:
        n = 1 << L
        if 8 * n * n * 3 > mem_cap_gb * 1e9:
            print(f"   {L:2d}   skipped, needs ~{8*n*n*3/1e9:.1f} GB")
            continue
        T = build_T(L, IUNIT, IUNIT)
        row = []
        for N in Nrange:
            v = trace_pow(T, N)
            if v == 0:
                zeros.append((L, N))
                row.append("      Z")
            else:
                row.append(f"{v:>7d}")
        print(f"   {L:2d}  " + " ".join(row), flush=True)
    print("\n   zeros:", zeros)
    print("\n   multiplicities:")
    for (L, N) in zeros:
        print(f"      (L,N)=({L},{N}): mult = {multiplicity(L, N)}", flush=True)
    return zeros


if __name__ == "__main__":
    print("GPU:", GPU)
    print("=== sanity ===")
    sanity()
    scan()
