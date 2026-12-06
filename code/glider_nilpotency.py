# Verification of Proposition 4.2 and Theorem 4.3 (fixed-field rigidity):
#   1. Exact nilpotency of E_W(pi/4) on traceless Pauli strings (W = 1..6).
#   2. Absence of finite-range TI conserved charges: nullity(tau_h - I) for W = 2..4.
import itertools, sys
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

def alpha0(d):
    res = (1, {})
    for j in sorted(d):
        p = d[j]
        step = (-1, {j-1:'Z', j:'X', j+1:'Z'}) if p=='X' else ((-1, {j:'Z'}) if p=='Y' else (-1, {j-1:'Z', j:'Y', j+1:'Z'}))
        res = mul_p(res, step)
    return res

def tau_pi4(d):
    res = (1, {})
    for j in sorted(d):
        p = d[j]
        step = (1, {j-1:'Z', j:'Y', j+1:'Z'}) if p=='X' else ((-1, {j:'Z'}) if p=='Y' else (-1, {j-1:'Z', j:'X', j+1:'Z'}))
        res = mul_p(res, step)
    return res[1]

def check_nilpotency(W_max=6):
    print("== Nilpotency of E_W(pi/4) on traceless Pauli strings ==")
    for W in range(1, W_max + 1):
        nxt = {}
        for s in itertools.product('IXYZ', repeat=W):
            if all(c == 'I' for c in s): continue
            ad = tau_pi4({i: c for i, c in enumerate(s) if c != 'I'})
            if not any(k < 1 or k > W for k in ad):
                nxt[s] = tuple(ad.get(k, 'I') for k in range(1, W + 1))
        memo = {}; has_cycle = False
        for s in nxt:
            if s in memo: continue
            path = []; seen = {}; cur = s
            while cur in nxt and cur not in memo:
                if cur in seen: has_cycle = True; break
                seen[cur] = len(path); path.append(cur); cur = nxt[cur]
            if has_cycle: break
            base = memo.get(cur, 0)
            for i, node in enumerate(reversed(path)): memo[node] = base + i + 1
        max_len = max(memo.values()) if memo else 0
        print(f"  W={W}: surviving={len(nxt):4d}/{4**W-1:4d}  has_cycle={has_cycle}  nilpotency_index={max_len+1}")

def tau_h_pauli(s, h):
    ph, ad = alpha0({i: c for i, c in enumerate(s) if c != 'I'})
    c2, s2 = np.cos(2*h), np.sin(2*h)
    terms = [(ph.real, {})]
    for j in sorted(ad):
        p = ad[j]
        if p == 'Z':
            terms = [(v, {**td, j:'Z'}) for v, td in terms]
        elif p == 'X':
            terms = [(v*c2, {**td, j:'X'}) for v, td in terms] + [(-v*s2, {**td, j:'Y'}) for v, td in terms]
        else:
            terms = [(v*c2, {**td, j:'Y'}) for v, td in terms] + [(v*s2, {**td, j:'X'}) for v, td in terms]
    out = {}
    for v, td in terms:
        cs = canon_str(td); out[cs] = out.get(cs, 0.0) + v
    return out

def check_finite_range(W_max=4):
    print("\n== Finite-range conserved charges: nullity(tau_h - I) ==")
    for name, h in [('0.0', 0.0), ('0.3', 0.3), ('pi/4', np.pi/4), ('pi/2', np.pi/2)]:
        for W in range(2, W_max + 1):
            basis = [''.join(s) for L in range(1, W+1) for s in itertools.product('IXYZ', repeat=L) if s[0]!='I' and s[-1]!='I']
            rows = {s: i for i, s in enumerate(basis)}; cols = []
            for s in basis:
                res = tau_h_pauli(s, h); res[s] = res.get(s, 0.0) - 1.0
                for k in res:
                    if k not in rows: rows[k] = len(rows)
                cols.append(res)
            M = np.zeros((len(rows), len(basis)))
            for j, res in enumerate(cols):
                for k, v in res.items(): M[rows[k], j] = v
            sv = np.linalg.svd(M, compute_uv=False)
            print(f"  h={name:4s} W={W}: dim={len(basis):3d}  nullity={int((sv<1e-9).sum())}  min_sv={sv[-1]:.4f}")

if __name__ == '__main__':
    check_nilpotency(int(sys.argv[1]) if len(sys.argv) > 1 else 6)
    check_finite_range(int(sys.argv[2]) if len(sys.argv) > 2 else 4)
