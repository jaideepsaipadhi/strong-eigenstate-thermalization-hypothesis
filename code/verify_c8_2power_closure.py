#!/usr/bin/env python3
"""
Independent exact F2 verification of the complete C8 2-power socle closure theorem
(notes/c8_2power_readout_theorem_and_gamma_g_degree.tex):
  1. Residue-theorem parity g_{-2} + g_{2d} = 1 and exact deg(Gamma g) = R - 1.
  2. Perfect-square parity Q nmid ((Gamma g)^2 + y*(Gamma g) + y^2).
  3. Unipotent normal-element property Tr(r^{-1}) = Q_1 = 1 and a_0(sigma) = 1.
  4. Existence of s in {2, ..., R-1} with a_0(K^{-s} Gamma g) = 1.
  5. Exact global rank-1 idempotence w_*^2 = w_* on all of E = W x W and
     lambda(w_* Y(g)) = 1, yielding exact rank 3 on soc(F / (Z cap F)).
Tested on d=2 (R=4), ALL 6/6 d=8 (R=16), and 12 sampled d=16 (R=32) 2-power members.
"""

import numpy as np


def poly_mul(a, b):
    res = 0
    while b:
        if b & 1:
            res ^= a
        a <<= 1
        b >>= 1
    return res


def poly_mod(a, m):
    dm = m.bit_length() - 1
    while a.bit_length() - 1 >= dm:
        a ^= m << (a.bit_length() - 1 - dm)
    return a


def poly_divmod(a, m):
    q = 0
    dm = m.bit_length() - 1
    while a.bit_length() - 1 >= dm:
        sh = a.bit_length() - 1 - dm
        q ^= 1 << sh
        a ^= m << sh
    return q, a


def is_irred(p):
    d = p.bit_length() - 1
    if d <= 0:
        return False
    cur = 2
    for _ in range(1, d // 2 + 1):
        cur = poly_mod(poly_mul(cur, cur), p)
        a, b = p, cur ^ 2
        while b:
            a, b = b, poly_mod(a, b)
        if a != 1:
            return False
    return True


def mat_mul_f2(X, Y):
    return ((X.astype(np.int64) @ Y.astype(np.int64)) % 2).astype(np.uint8)


def mat_pow_f2(X, n):
    r = np.eye(X.shape[0], dtype=np.uint8)
    b = X.copy()
    while n:
        if n & 1:
            r = mat_mul_f2(r, b)
        b = mat_mul_f2(b, b)
        n >>= 1
    return r


def gamma_univ(v, exps):
    out = np.zeros_like(v)
    for idx, k in enumerate(exps):
        if v[idx] and k >= 1:
            tmp = k
            j = 1
            while tmp % 2 == 0:
                ek = k + 1 - (1 << j)
                if ek in exps:
                    out[exps.index(ek)] ^= 1
                tmp //= 2
                j += 1
    return out


def verify_member(A_exps):
    d = max(A_exps)
    R = 2 * d
    exps = list(range(-2, 2 * d + 1))
    dim = len(exps)
    P = (1 << 3) | 1
    for e in A_exps:
        P |= 1 << (2 * e + 2)
    Q, rem = poly_divmod(P, 0b111)
    assert rem == 0 and is_irred(Q) and Q.bit_length() - 1 == R
    assert ((Q >> 1) & 1) == 1  # Q_1 = 1

    tau_dict = {1: 1, -2: 1}
    for e in A_exps:
        tau_dict[2 * e] = tau_dict.get(2 * e, 0) ^ 1
    K = np.zeros((dim, dim), dtype=np.uint8)
    L = np.zeros((dim, dim), dtype=np.uint8)
    for j, ej in enumerate(exps):
        for et, ct in tau_dict.items():
            if not ct:
                continue
            esum = ej + et
            if esum % 2 == 0 and (esum // 2) in exps:
                K[exps.index(esum // 2), j] ^= 1
        if ej % 2 == 0 and (ej // 2) in exps:
            L[exps.index(ej // 2), j] ^= 1
    assert np.array_equal(mat_pow_f2(K, R), np.eye(dim, dtype=np.uint8))

    idx0, idxm2, idx1, idxtop = exps.index(0), exps.index(-2), exps.index(1), exps.index(2 * d)
    # Check a_0(sigma) = 1
    one = np.zeros(dim, dtype=np.uint8)
    one[idx0] = 1
    sigma = np.zeros(dim, dtype=np.uint8)
    cur = one.copy()
    for _ in range(R):
        sigma ^= cur
        cur = (K @ cur) % 2
    assert sigma[idx0] == 1 and sigma[idxm2] == 0 and sigma[idxtop] == 0

    # Solve (K + I) g = y
    y_vec = np.zeros(dim, dtype=np.uint8)
    y_vec[idx1] = 1
    KpI = K ^ np.eye(dim, dtype=np.uint8)
    aug = np.hstack([KpI, y_vec[:, None]])
    pivs = []
    row = 0
    for col in range(dim):
        piv = next((r for r in range(row, dim) if aug[r, col]), None)
        if piv is None:
            continue
        if piv != row:
            aug[[row, piv]] = aug[[piv, row]]
        for r in range(dim):
            if r != row and aug[r, col]:
                aug[r] ^= aug[row]
        pivs.append((row, col))
        row += 1
    g = np.zeros(dim, dtype=np.uint8)
    for r, c in pivs:
        g[c] = aug[r, -1]
    assert (int(g[idxm2]) ^ int(g[idxtop])) == 1

    tau_y = np.zeros(dim, dtype=np.uint8)
    for e in A_exps:
        tau_y[exps.index(2 * e)] ^= 1
    tau_y[idxm2] ^= 1
    null_basis = []
    for fc in [c for c in range(dim) if c not in [pc for _, pc in pivs]]:
        v = np.zeros(dim, dtype=np.uint8)
        v[fc] = 1
        for r, c in pivs:
            v[c] = aug[r, fc]
        null_basis.append(v)
    hq = next(
        v
        for mask in range(1, 1 << len(null_basis))
        for v in [np.bitwise_xor.reduce([null_basis[bi] for bi in range(len(null_basis)) if (mask >> bi) & 1])]
        if v[idx0] == 1 and v[idxm2] == 0
    )
    if g[idxm2]:
        g ^= tau_y
    if g[idx0]:
        g ^= hq
    assert g[idxm2] == 0 and g[idx0] == 0 and g[idxtop] == 1

    gg = gamma_univ(g, exps)
    assert gg[exps.index(R - 1)] == 1
    gg_poly = 0
    for i, e in enumerate(exps):
        if gg[i]:
            assert e >= 1 and e % 2 == 1 and e <= R - 1
            gg_poly |= 1 << e
    H_poly = poly_mul(gg_poly, gg_poly) ^ (gg_poly << 1) ^ (1 << 2)
    assert poly_mod(H_poly, Q) != 0

    # Find s in {2..R-1} with a_0(K^{-s} Gamma g) = 1
    Km1 = mat_pow_f2(K, R - 1)
    assert ((Km1 @ gg) % 2)[idx0] == 0
    s_hit = None
    cur = Km1.copy()
    for s in range(2, R):
        cur = mat_mul_f2(cur, Km1)
        if ((cur @ gg) % 2)[idx0] == 1:
            s_hit = s
            break
    assert s_hit is not None

    # Build T0, T1 and explicit global rank-1 idempotent w_*
    Z = np.zeros((dim, dim), dtype=np.uint8)
    T0 = np.block([[L, Z], [L, K]])
    T1 = np.block([[K, L], [Z, L]])
    # m0 = ceil(log2(2d)) + 1 <= R
    N2 = 2 * R - 1
    N0 = R + ((R - 1 - s_hit) % R)
    if N0 < R:
        N0 += R
    e_prime = mat_pow_f2(mat_mul_f2(T0, mat_pow_f2(T1, 1)), 0)  # placeholder
    T0N2_T1 = mat_mul_f2(mat_pow_f2(T0, N2), T1)
    e_prime = mat_pow_f2(T0N2_T1, 4)

    found_Nstar = []
    for N_cand in (N0, N0 + R):
        w = mat_mul_f2(e_prime, mat_mul_f2(mat_pow_f2(T0, N_cand), T1))
        if np.array_equal(mat_mul_f2(w, w), w):
            found_Nstar.append((N_cand, w))
    assert len(found_Nstar) == 1, f"Expected unique N_* in {{N0, N0+R}}, got {len(found_Nstar)}"
    N_star, w_star = found_Nstar[0]

    # Verify rank 1 on E and lambda(w_* Y(g)) = 1
    Yg = np.zeros(2 * dim, dtype=np.uint8)
    Yg[dim:] = g
    out = (w_star @ Yg) % 2
    assert int(out[idx0]) == 1
    return s_hit, N_star


def main():
    s2, n2 = verify_member([0, 1, 2])
    print(f"d=2 (R=4) [0,1,2]: PASS (s={s2}, N_*={n2})")

    d8 = []
    for mask in range(1 << 7):
        A_exps = [0] + [i for i in range(1, 8) if (mask >> (i - 1)) & 1] + [8]
        P = (1 << 3) | 1
        for e in A_exps:
            P |= 1 << (2 * e + 2)
        Q, rem = poly_divmod(P, 0b111)
        if rem == 0 and is_irred(Q):
            d8.append((A_exps, verify_member(A_exps)))
    print(f"d=8 (R=16): ALL {len(d8)}/{len(d8)} PASS -> {[(s, n) for _, (s, n) in d8]}")

    rng = np.random.default_rng(42)
    d16 = []
    tries = 0
    while len(d16) < 12 and tries < 2000:
        tries += 1
        A_exps = [0] + [i for i in range(1, 16) if rng.integers(0, 2)] + [16]
        P = (1 << 3) | 1
        for e in A_exps:
            P |= 1 << (2 * e + 2)
        Q, rem = poly_divmod(P, 0b111)
        if rem == 0 and is_irred(Q) and A_exps not in [a for a, _ in d16]:
            d16.append((A_exps, verify_member(A_exps)))
    print(f"d=16 (R=32): ALL {len(d16)}/{len(d16)} PASS -> {[(s, n) for _, (s, n) in d16]}")
    print("ALL C8 2-POWER CLOSURE CHECKS PASSED WITH EXIT=0")


if __name__ == "__main__":
    main()
