# Verification of Theorem 3.2 (all-orders perturbative rigidity):
# Computes the single-span orbit-sum matrices M_{span=W} for W = 0..8
# and checks full rank (zero nullity) and smallest singular value.
import sys
import numpy as np

MUL = {
    ('I','I'):(1,'I'), ('I','X'):(1,'X'), ('I','Y'):(1,'Y'), ('I','Z'):(1,'Z'),
    ('X','I'):(1,'X'), ('Y','I'):(1,'Y'), ('Z','I'):(1,'Z'),
    ('X','X'):(1,'I'), ('Y','Y'):(1,'I'), ('Z','Z'):(1,'I'),
    ('X','Y'):(1j,'Z'), ('Y','Z'):(1j,'X'), ('Z','X'):(1j,'Y'),
    ('Y','X'):(-1j,'Z'), ('Z','Y'):(-1j,'X'), ('X','Z'):(-1j,'Y'),
}

def mul_p(p1, p2):
    ph = p1[0] * p2[0]
    d = dict(p1[1])
    for k, v in p2[1].items():
        f, nv = MUL[(d.get(k, 'I'), v)]
        ph *= f
        if nv == 'I': d.pop(k, None)
        else: d[k] = nv
    return (ph, d)

def canon_str(d):
    if not d: return ''
    m, M = min(d), max(d)
    return ''.join(d.get(i, 'I') for i in range(m, M + 1))

def alpha0(P):
    res = (P[0], {})
    for j in sorted(P[1]):
        p = P[1][j]
        step = (-1, {j-1:'Z', j:'X', j+1:'Z'}) if p=='X' else ((-1, {j:'Z'}) if p=='Y' else (-1, {j-1:'Z', j:'Y', j+1:'Z'}))
        res = mul_p(res, step)
    return res

def alpha0_inv(P):
    res = (P[0], {})
    for j in sorted(P[1]):
        p = P[1][j]
        step = (-1, {j-1:'Y', j:'X', j+1:'Y'}) if p=='X' else ((-1, {j-1:'Y', j:'Z', j+1:'Y'}) if p=='Y' else (-1, {j:'Y'}))
        res = mul_p(res, step)
    return res

def R_monomial(A):
    res = (1, {})
    for j in A: res = mul_p(res, (1, {j:'Y', j+1:'Z'}))
    return (1, res[1])

def orbit_rep(s, max_steps):
    d = {i: c for i, c in enumerate(s) if c != 'I'}
    best = (len(s), s, 1)
    for fn in (alpha0, alpha0_inv):
        cur = (1, d)
        for _ in range(max_steps):
            cur = fn(cur); cs = canon_str(cur[1])
            cand = (len(cs), cs, cur[0])
            if (cand[0], cand[1]) < (best[0], best[1]): best = cand
    return best[1], best[2]

def check_span(W):
    sets = [(0,)] if W == 0 else [
        tuple([0] + [i for i in range(1, W) if (mask >> (i-1)) & 1] + [W])
        for mask in range(1 << (W - 1))
    ]
    orbits = {}; cols = []
    for A in sets:
        P = R_monomial(A); col = {}
        for j in A:
            p = P[1][j]; nd = dict(P[1]); nd[j] = 'Y' if p=='X' else 'X'
            coeff = 2.0 if p=='X' else -2.0
            rep, ph = orbit_rep(canon_str(nd), max_steps=W + 2)
            if rep not in orbits: orbits[rep] = len(orbits)
            col[orbits[rep]] = col.get(orbits[rep], 0.0) + coeff * ph.real
        cols.append(col)
    M = np.zeros((len(orbits), len(sets)))
    for j, col in enumerate(cols):
        for i, val in col.items(): M[i, j] = val
    sv = np.linalg.svd(M, compute_uv=False)
    rk = int((sv > 1e-9).sum())
    print(f"span W={W}: sets={len(sets):3d} orbits={len(orbits):3d} rank={rk:3d} nullity={len(sets)-rk} min_sv={sv[-1]:.4f}", flush=True)

if __name__ == '__main__':
    ws = [int(a) for a in sys.argv[1:]] or list(range(0, 9))
    for W in ws: check_span(W)
