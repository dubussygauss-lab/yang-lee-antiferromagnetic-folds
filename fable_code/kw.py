from core import *
import numpy as np, cmath, math

def embedding(L, N, r0=1.0, dr=1.0):
    V, E, idx = cylinder(L, N)
    pos = {}
    for (i, j) in V:
        r = r0 + dr * j
        pos[idx[(i, j)]] = (r * math.cos(2 * math.pi * i / N), r * math.sin(2 * math.pi * i / N))
    return V, E, idx, pos

def kac_ward(L, N, tweights):
    """Kac-Ward matrix Lambda on directed edges, Lambda_{e,f} = exp(i alpha(e,f)/2) t_f for f following e, f != reverse(e).
    tweights: dict edge-index -> weight."""
    V, E, idx, pos = embedding(L, N)
    D = []  # directed edges (u,v,edge index)
    for k, (u, v) in enumerate(E):
        D.append((u, v, k)); D.append((v, u, k))
    nD = len(D)
    ang = [math.atan2(pos[v][1] - pos[u][1], pos[v][0] - pos[u][0]) for (u, v, k) in D]
    Lam = np.zeros((nD, nD), dtype=complex)
    for p, (u, v, k) in enumerate(D):
        for q, (u2, v2, k2) in enumerate(D):
            if u2 == v and v2 != u:
                al = ang[q] - ang[p]
                al = (al + math.pi) % (2 * math.pi) - math.pi  # in (-pi, pi]
                Lam[p, q] = cmath.exp(1j * al / 2) * tweights[k2]
    return Lam, D, E

def even_gen(L, N, tw):
    """brute force even-subgraph generating function with edge weights tw (list)."""
    V, E, idx = cylinder(L, N)
    n = len(V); tot = 0
    for S in itertools.product([0, 1], repeat=len(E)):
        deg = [0] * n; wgt = 1
        for s, (u, v), x in zip(S, E, tw):
            if s: deg[u] += 1; deg[v] += 1; wgt *= x
        if all(d % 2 == 0 for d in deg): tot += wgt
    return tot

def odd_gen(L, N, tw):
    V, E, idx = cylinder(L, N)
    n = len(V); tot = 0
    for S in itertools.product([0, 1], repeat=len(E)):
        deg = [0] * n; wgt = 1
        for s, (u, v), x in zip(S, E, tw):
            if s: deg[u] += 1; deg[v] += 1; wgt *= x
        if all(d % 2 == 1 for d in deg): tot += wgt
    return tot

def perfect_matching_rungs(L, N):
    """rung matching for even L: layers (0,1),(2,3),...; for odd L: rungs for layers 0..L-2 and alternate ring edges on last layer."""
    V, E, idx = cylinder(L, N)
    gam = set()
    Lp = L if L % 2 == 0 else L - 1
    for k, (u, v) in enumerate(E):
        iu, ju = V[u]; iv, jv = V[v]
        if ju != jv:  # rung between layers ju<jv
            if ju < Lp and ju % 2 == 0: gam.add(k)
        else:
            if L % 2 == 1 and ju == L - 1 and iu % 2 == 0 and iv == (iu + 1) % N: gam.add(k)
    return gam
