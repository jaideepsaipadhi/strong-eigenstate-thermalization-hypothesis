"""
Verification of:
  1. Exact chiral tensor-factorization Phi(A_{[1,inf)}) = C_0 (x) A_{[1,inf)} and
     pairwise commutation [C_j, C_k] = 0 for C_k = Phi^k(C_0), plus exact identity
     tilde{Y}_1 = -T^{-1}(tilde{Z}_0 tilde{Z}_1).
  2. Exact h-independence of the finite-window relative commutant dimension:
     dim(Phi^n(A_{[1,inf)})' cap A_{[-2n+1, 0]}) = 4^n and anticommuting subspace
     {Q, X_0} = {Q, Y_0} = 0 has dimension 2 * 4^{n-1} for all h.
  3. Exact backward-evolution factorization Phi^{-n}(X_0) = Y_0 (x) W_n and
     Phi^{-n}(Y_0) = Y_0 (x) tilde{W}_n with W_n, tilde{W}_n unitary in A_{[1,inf)},
     yielding {Q_-, pi_omega(Phi^k(Z_{-1}))} = 0 and {Q_-, T^{+-1}(Q_-)} = 0.
  4. Exact open-boundary circuit implementation of the non-expanding coboundary
     subalgebras on [0, W-1] for m = 0 and m = +1.
"""
import numpy as np

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PMAP = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}


def mul_pauli_char(a, b):
    if a == 'I':
        return (1, b)
    if b == 'I':
        return (1, a)
    if a == b:
        return (1, 'I')
    table = {
        ('X', 'Y'): (1j, 'Z'), ('Y', 'Z'): (1j, 'X'), ('Z', 'X'): (1j, 'Y'),
        ('Y', 'X'): (-1j, 'Z'), ('Z', 'Y'): (-1j, 'X'), ('X', 'Z'): (-1j, 'Y'),
    }
    return table[(a, b)]


def mul_strings(s1, s2):
    d1, d2 = dict(s1), dict(s2)
    sites = sorted(set(d1.keys()) | set(d2.keys()))
    phase = 1.0 + 0j
    out = []
    for k in sites:
        p, c = mul_pauli_char(d1.get(k, 'I'), d2.get(k, 'I'))
        phase *= p
        if c != 'I':
            out.append((k, c))
    return phase, tuple(out)


def add_lc(a, b, scale=1.0):
    res = dict(a)
    for k, v in b.items():
        res[k] = res.get(k, 0j) + scale * v
        if abs(res[k]) < 1e-13:
            del res[k]
    return res


def mul_lc(a, b):
    res = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            p, k = mul_strings(k1, k2)
            res[k] = res.get(k, 0j) + v1 * v2 * p
    return {k: v for k, v in res.items() if abs(v) > 1e-13}


def phi_single(j, ch, h):
    c2, s2 = np.cos(2 * h), np.sin(2 * h)
    if ch == 'Y':
        return {((j - 1, 'Z'),): -1.0}
    if ch == 'X':
        d = {}
        if abs(c2) > 1e-13:
            d[((j - 2, 'Z'), (j - 1, 'X'), (j, 'Z'))] = -c2
        if abs(s2) > 1e-13:
            d[((j - 2, 'Z'), (j - 1, 'Y'), (j, 'Z'))] = s2
        return d
    if ch == 'Z':
        d = {}
        if abs(s2) > 1e-13:
            d[((j - 2, 'Z'), (j - 1, 'X'), (j, 'Z'))] = -s2
        if abs(c2) > 1e-13:
            d[((j - 2, 'Z'), (j - 1, 'Y'), (j, 'Z'))] = -c2
        return d
    raise ValueError(ch)


def phi_inv_single(j, ch, h):
    # Phi^{-1} = tau_h^{-1} T: shift j -> j+1, then apply tau_h^{-1}
    k = j + 1
    c2, s2 = np.cos(2 * h), np.sin(2 * h)
    if ch == 'Z':
        return {((k, 'Y'),): -1.0}
    if ch == 'X':
        d = {}
        if abs(c2) > 1e-13:
            d[((k - 1, 'Y'), (k, 'X'), (k + 1, 'Y'))] = -c2
        if abs(s2) > 1e-13:
            d[((k - 1, 'Y'), (k, 'Z'), (k + 1, 'Y'))] = -s2
        return d
    if ch == 'Y':
        d = {}
        if abs(s2) > 1e-13:
            d[((k - 1, 'Y'), (k, 'X'), (k + 1, 'Y'))] = s2
        if abs(c2) > 1e-13:
            d[((k - 1, 'Y'), (k, 'Z'), (k + 1, 'Y'))] = -c2
        return d
    raise ValueError(ch)


def apply_map(lc, fn, h):
    res = {}
    for s, coeff in lc.items():
        cur = {(): coeff}
        for site, ch in s:
            cur = mul_lc(cur, fn(site, ch, h))
        res = add_lc(res, cur)
    return res


def lc_norm1(lc):
    return sum(abs(v) for v in lc.values())


def shift_lc(lc, m):
    return {tuple((site + m, ch) for site, ch in s): v for s, v in lc.items()}


def test_chiral_factorization():
    print("=== 1. Exact Chiral Tensor-Factorization & Identities ===")
    for name, h in [('0', 0.0), ('0.3', 0.3), ('pi/4', np.pi / 4), ('1.1', 1.1), ('pi/2', np.pi / 2)]:
        C0 = {
            'X': {((-1, 'Z'), (0, 'X')): 1.0},
            'Y': {((-1, 'Z'), (0, 'Y')): 1.0},
            'Z': {((0, 'Z'),): 1.0},
        }
        C1 = {k: apply_map(v, phi_single, h) for k, v in C0.items()}
        C2 = {k: apply_map(v, phi_single, h) for k, v in C1.items()}
        max_comm = 0.0
        for A, B in [(C0, C1), (C0, C2), (C1, C2)]:
            for va in A.values():
                for vb in B.values():
                    c = add_lc(mul_lc(va, vb), mul_lc(vb, va), -1.0)
                    max_comm = max(max_comm, lc_norm1(c))
        assert max_comm < 1e-12, f"Nonzero commutator {max_comm} at h={name}"
        z0z1 = mul_lc(C0['Z'], C1['Z'])
        diff = add_lc(C1['Y'], shift_lc(z0z1, -1), 1.0)
        err_id = lc_norm1(diff)
        assert err_id < 1e-12, f"Identity failed at h={name}: {err_id}"
        print(f"  h={name:4s}: max_comm={max_comm:.2e}, ||tY_1 + T^-1(tZ_0 tZ_1)||_1={err_id:.2e}")


def test_commutant_dimension_h_independence():
    print("\n=== 2. Finite-Window Relative Commutant Dimension (n=2 on [-3, 0]) ===")
    sites = [-3, -2, -1, 0]
    I16 = np.eye(16, dtype=complex)

    def lc_to_mat(lc):
        M = np.zeros((16, 16), dtype=complex)
        for st, v in lc.items():
            d = dict(st)
            term = np.array([[v]], dtype=complex)
            for s in sites:
                term = np.kron(term, PMAP[d.get(s, 'I')])
            M += term
        return M

    X0 = lc_to_mat({((0, 'X'),): 1.0})
    Y0 = lc_to_mat({((0, 'Y'),): 1.0})

    for name, h in [('0', 0.0), ('0.3', 0.3), ('pi/4', np.pi / 4), ('1.1', 1.1), ('pi/2', np.pi / 2)]:
        C0 = {
            'X': {((-1, 'Z'), (0, 'X')): 1.0},
            'Y': {((-1, 'Z'), (0, 'Y')): 1.0},
            'Z': {((0, 'Z'),): 1.0},
        }
        C1 = {k: apply_map(v, phi_single, h) for k, v in C0.items()}
        gens = [lc_to_mat(v) for v in list(C0.values()) + list(C1.values())]
        A = np.vstack([np.kron(M, I16) - np.kron(I16, M.T) for M in gens])
        svals = np.linalg.svd(A, compute_uv=False)
        dim_comm = int(np.sum(svals < 1e-9))
        A2 = np.vstack([
            A,
            np.kron(X0, I16) + np.kron(I16, X0.T),
            np.kron(Y0, I16) + np.kron(I16, Y0.T),
        ])
        svals2 = np.linalg.svd(A2, compute_uv=False)
        dim_anti = int(np.sum(svals2 < 1e-9))
        assert dim_comm == 16 and dim_anti == 8
        print(f"  h={name:4s}: dim(commutant)={dim_comm} (4^2), dim(anticommuting with X0,Y0)={dim_anti} (2*4^1)")


def test_backward_factorization():
    print("\n=== 3. Backward-Evolution Factorization Phi^{-n}(X_0) = Y_0 (x) W_n ===")
    for name, h in [('0', 0.0), ('pi/4', np.pi / 4), ('1.1', 1.1), ('pi/2', np.pi / 2)]:
        for ch in ['X', 'Y']:
            op = {((0, ch),): 1.0}
            for n in range(1, 5):
                op = apply_map(op, phi_inv_single, h)
                for st in op:
                    d = dict(st)
                    assert d.get(0, 'I') == 'Y', f"Site 0 not Y at h={name}, {ch}, n={n}"
                    assert all(site >= 0 for site in d), f"Negative site at h={name}, {ch}, n={n}"
                w_norm2 = sum(abs(v)**2 for v in op.values())
                assert abs(w_norm2 - 1.0) < 1e-11
        print(f"  h={name:4s}: Phi^{{-n}}(X_0), Phi^{{-n}}(Y_0) = Y_0 (x) unitary in A_{{[1,inf)}} verified for n=1..4")


def build_U_OBC(W, h):
    dim = 2**W
    idx = np.arange(dim)
    spins = np.array([1 - 2 * ((idx >> (W - 1 - j)) & 1) for j in range(W)], dtype=float)
    diag = h * np.sum(spins, axis=0)
    for j in range(W - 1):
        diag += (np.pi / 4.0) * spins[j] * spins[j + 1]
    UZ = np.exp(-1j * diag)
    ux1 = (I2 - 1j * X) / np.sqrt(2)
    UX = np.array([[1.0]], dtype=complex)
    for _ in range(W):
        UX = np.kron(UX, ux1)
    return UX * UZ[None, :]


def test_obc_coboundary_implementation():
    print("\n=== 4. Exact OBC Circuit Implementation of Non-Expanding Subalgebras ===")
    W = 4
    h = 1.1
    U4 = build_U_OBC(W, h)
    U5 = build_U_OBC(W + 1, h)
    E_tail = [np.kron(I2, I2), np.kron(Y, I2), np.kron(Z, Y), np.kron(X, Y)]
    rng = np.random.default_rng(42)
    max_resid = 0.0
    for E in E_tail:
        H = rng.standard_normal((4, 4)) + 1j * rng.standard_normal((4, 4))
        H = 0.5 * (H + H.conj().T)
        A1 = np.kron(H, E)
        img = U5.conj().T @ np.kron(I2, A1) @ U5
        B = 0.5 * (img[0::2, 0::2] + img[1::2, 1::2])
        resid = np.linalg.norm(img - np.kron(B, I2))
        max_resid = max(max_resid, resid)
    assert max_resid < 1e-13, f"m=+1 spill residual {max_resid}"
    U6 = build_U_OBC(6, h)
    H = rng.standard_normal((4, 4)) + 1j * rng.standard_normal((4, 4))
    H = 0.5 * (H + H.conj().T)
    A0 = np.kron(np.kron(Y, H), Y)
    img_4 = U4.conj().T @ A0 @ U4
    img_6 = U6.conj().T @ np.kron(np.kron(I2, A0), I2) @ U6
    err_m0 = np.linalg.norm(img_6 - np.kron(np.kron(I2, img_4), I2))
    assert err_m0 < 1e-13, f"m=0 OBC mismatch {err_m0}"
    print(f"  W=4, h=1.1: m=+1 right-spill residual={max_resid:.2e}, m=0 bulk match error={err_m0:.2e}")


if __name__ == '__main__':
    test_chiral_factorization()
    test_commutant_dimension_h_independence()
    test_backward_factorization()
    test_obc_coboundary_implementation()
    print("\nALL ASSERTIONS PASSED.")
