import numpy as np
np.set_printoptions(precision=6, suppress=False)

def ZN_coeffs(N, a):
    """Z_N(z) as a polynomial in z, by brute force over 2^N configs (small N)."""
    import itertools
    K = 0.5*np.log(a+0j)
    coeff = {}
    for cfg in itertools.product([1,-1], repeat=N):
        E = sum(cfg[i]*cfg[(i+1)%N] for i in range(N))   # sum s_i s_{i+1}
        M = sum(cfg)                                      # sum s_i
        # weight = exp(K*E) * z^{M/2}   since exp(B*M) = z^{M/2}
        key = M
        coeff[key] = coeff.get(key,0) + np.exp(K*E)
    ks = sorted(coeff)                                    # M runs over -N..N step 2
    # write as z^{-N/2} * poly(z) with powers (M+N)/2
    pw = {(m+N)//2: coeff[m] for m in ks}
    deg = max(pw)
    return np.array([pw.get(j,0) for j in range(deg,-1,-1)])

def zeros_bruteforce(N, a):
    return np.roots(ZN_coeffs(N,a))

def zeros_closedform(N, a):
    out=[]
    for k in range(1,N+1):
        c2 = np.cos((2*k-1)*np.pi/(2*N))**2
        R  = 4*c2*(1-1/a**2) - 2                 # z + 1/z = R
        d  = np.sqrt(R**2-4+0j)
        out += [(R+d)/2, (R-d)/2]
    return np.array(out)

for (N,a,tag) in [(6,3.0,"FERRO  a=e^{2K}=3"), (6,1/3,"ANTIFERRO a=1/3"),
                  (8,5.0,"FERRO  a=5"),        (8,0.2,"ANTIFERRO a=0.2")]:
    zb = np.sort_complex(zeros_bruteforce(N,a))
    zc = np.sort_complex(zeros_closedform(N,a))
    # match sets
    err = max(min(abs(x-y) for y in zc) for x in zb)
    print(f"{tag:26s} N={N}  max mismatch bruteforce vs closed form = {err:.2e}")
    print("    |z| range: %.4f .. %.4f    max|Im z| = %.2e"%(abs(zb).min(),abs(zb).max(),abs(zb.imag).max()))
