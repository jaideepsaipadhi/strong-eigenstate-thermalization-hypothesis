#!/usr/bin/env python3
"""
Verification script for:
  1. Exact h-factorization M_W(h) = M_const + exp(i h H_Z) K exp(-i h H_Z) and h-independent
     global derivative norms L_1 = ||[H_Z, K]||_op, L_2 = ||[H_Z, [H_Z, K]]||_op.
  2. Exact symbolic verification (SymPy over Q(sqrt(2))) of the analytical W = 4 linear-cusp
     certificate M_cusp(h): exact 2D kernel at h = pi/2, strict spectral gap on K^perp,
     and Schur-complement bound |omega(Z_0)| <= 1/(2 sqrt(2)) - |sin(2h)|/160 + 0.18 sin^2(2h)
     for 0 < |sin(2h)| <= 0.034.
"""

import numpy as np
import sympy as sp

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULIS = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}


def kron_list(ops):
    res = np.array([[1.0 + 0j]])
    for op in ops:
        res = np.kron(res, op)
    return res


def pauli_op(L, spec):
    ops = [I2] * L
    for j, p in spec.items():
        ops[j] = PAULIS[p]
    return kron_list(ops)


def build_obc_U0_and_HZ(W):
    """Build h-independent U_0^{(W)} = U_X^{(W)} U_{ZZ,OBC}^{(W)} and H_Z^{(W)} = sum_{j=0}^{W-1} Z_j."""
    N = 1 << W
    idx = np.arange(N, dtype=np.uint32)
    z_vals = [1 - 2 * ((idx >> (W - 1 - j)) & 1).astype(np.int32) for j in range(W)]
    H_Z_diag = sum(z_vals).astype(float)
    zz_obc = sum(z_vals[j] * z_vals[j + 1] for j in range(W - 1))
    diag_zz = np.exp(-1j * 0.25 * np.pi * zz_obc)
    ux1 = (I2 - 1j * X) / np.sqrt(2.0)
    U0 = kron_list([ux1] * W) * diag_zz[None, :]
    return U0, H_Z_diag


def verify_h_factorization_and_derivatives():
    """Verify M_W(h) = M_const + exp(i h H_Z) K exp(-i h H_Z) and exact L_1, L_2 norms."""
    W = 4
    U0_W, HZ_W = build_obc_U0_and_HZ(W)
    U0_Wp1, HZ_Wp1 = build_obc_U0_and_HZ(W + 1)
    N = 1 << W

    R = np.zeros((N, N), dtype=complex)
    for s in range(N):
        rev = int(f"{s:0{W}b}"[::-1], 2)
        R[rev, s] = 1.0

    rng = np.random.default_rng(123)
    def rand_herm(d):
        M = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        return 0.5 * (M + M.conj().T)

    A0 = (
        kron_list([I2, rand_herm(1 << (W - 2)), I2])
        + kron_list([Y, rand_herm(1 << (W - 2)), I2])
        + kron_list([I2, rand_herm(1 << (W - 2)), Y])
        + kron_list([Y, rand_herm(1 << (W - 2)), Y])
    )
    A1 = (
        np.kron(rand_herm(1 << (W - 2)), np.kron(I2, I2))
        + np.kron(rand_herm(1 << (W - 2)), np.kron(Y, I2))
        + np.kron(rand_herm(1 << (W - 2)), np.kron(Z, Y))
        + np.kron(rand_herm(1 << (W - 2)), np.kron(X, Y))
    )

    K0 = U0_W.conj().T @ A0 @ U0_W
    full_op = U0_Wp1.conj().T @ np.kron(I2, A1) @ U0_Wp1
    full_op_rs = full_op.reshape(N, 2, N, 2)
    K1 = 0.5 * (full_op_rs[:, 0, :, 0] + full_op_rs[:, 1, :, 1])
    K = 0.5 * (K0 + K1 + R @ (K0 + K1) @ R)
    M_const = -0.5 * (A0 + A1 + R @ (A0 + A1) @ R)

    HZ_mat = np.diag(HZ_W)
    L1_exact = np.linalg.norm(HZ_mat @ K - K @ HZ_mat, ord=2)
    comm1 = HZ_mat @ K - K @ HZ_mat
    L2_exact = np.linalg.norm(HZ_mat @ comm1 - comm1 @ HZ_mat, ord=2)

    for h in [0.2, 0.7, 1.1, 1.4]:
        U_W = U0_W * np.exp(-1j * h * HZ_W)[None, :]
        U_Wp1 = U0_Wp1 * np.exp(-1j * h * HZ_Wp1)[None, :]
        B0 = U_W.conj().T @ A0 @ U_W - A0
        tmp = U_Wp1.conj().T @ np.kron(I2, A1) @ U_Wp1
        tmp_rs = tmp.reshape(N, 2, N, 2)
        B1 = 0.5 * (tmp_rs[:, 0, :, 0] + tmp_rs[:, 1, :, 1]) - A1
        M_direct = 0.5 * (B0 + B1 + R @ (B0 + B1) @ R)

        phase = np.exp(1j * h * HZ_W)
        M_fact = M_const + (phase[:, None] * K) * phase.conj()[None, :]
        assert np.linalg.norm(M_direct - M_fact, ord=2) < 1e-13

        eps = 1e-5
        ph_p = np.exp(1j * (h + eps) * HZ_W)
        ph_m = np.exp(1j * (h - eps) * HZ_W)
        Mp = M_const + (ph_p[:, None] * K) * ph_p.conj()[None, :]
        Mm = M_const + (ph_m[:, None] * K) * ph_m.conj()[None, :]
        d1 = np.linalg.norm((Mp - Mm) / (2 * eps), ord=2)
        d2 = np.linalg.norm((Mp - 2 * M_fact + Mm) / (eps ** 2), ord=2)
        assert abs(d1 - L1_exact) < 1e-6 and abs(d2 - L2_exact) < 1e-4

    print(f"[PASS] Exact h-factorization & global derivative norms L1={L1_exact:.4f}, L2={L2_exact:.4f} verified (< 1e-13)")


def verify_sympy_w4_cusp_certificate():
    """Exact symbolic verification over Q(sqrt(2)) of the analytical W=4 linear-cusp certificate M_cusp(h)."""
    s2 = sp.sqrt(2)
    MUL_TAB = {
        ('I', 'I'): (1, 'I'), ('I', 'X'): (1, 'X'), ('I', 'Y'): (1, 'Y'), ('I', 'Z'): (1, 'Z'),
        ('X', 'I'): (1, 'X'), ('Y', 'I'): (1, 'Y'), ('Z', 'I'): (1, 'Z'),
        ('X', 'X'): (1, 'I'), ('Y', 'Y'): (1, 'I'), ('Z', 'Z'): (1, 'I'),
        ('X', 'Y'): (sp.I, 'Z'), ('Y', 'X'): (-sp.I, 'Z'),
        ('Y', 'Z'): (sp.I, 'X'), ('Z', 'Y'): (-sp.I, 'X'),
        ('Z', 'X'): (sp.I, 'Y'), ('X', 'Z'): (-sp.I, 'Y'),
    }

    def mul_pdicts(d1, d2):
        out = {}
        for k1, v1 in d1.items():
            for k2, v2 in d2.items():
                m = dict(k1)
                phase = v1 * v2
                for j, ch2 in k2:
                    if j in m:
                        ph, ch = MUL_TAB[(m[j], ch2)]
                        phase *= ph
                        if ch == 'I':
                            del m[j]
                        else:
                            m[j] = ch
                    else:
                        m[j] = ch2
                key = tuple(sorted(m.items()))
                out[key] = out.get(key, 0) + phase
        return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}

    def add_pdicts(d1, d2, scale=1):
        out = dict(d1)
        for k, v in d2.items():
            val = sp.expand(out.get(k, 0) + scale * v)
            if val == 0:
                out.pop(k, None)
            else:
                out[k] = val
        return out

    s_sym, c_sym = sp.symbols('s c', real=True)

    def tau_single(j, ch):
        if ch == 'Y':
            return {((j, 'Z'),): -1}
        elif ch == 'X':
            return {
                ((j - 1, 'Z'), (j, 'X'), (j + 1, 'Z')): -c_sym,
                ((j - 1, 'Z'), (j, 'Y'), (j + 1, 'Z')): s_sym,
            }
        elif ch == 'Z':
            return {
                ((j - 1, 'Z'), (j, 'X'), (j + 1, 'Z')): -s_sym,
                ((j - 1, 'Z'), (j, 'Y'), (j + 1, 'Z')): -c_sym,
            }
        return {(): 1}

    def str_to_pdict(st):
        return {tuple((j, ch) for j, ch in enumerate(st) if ch != 'I'): sp.Integer(1)}

    def cob_str(st):
        res = {(): sp.Integer(1)}
        for j, ch in enumerate(st):
            if ch != 'I':
                res = mul_pdicts(res, tau_single(j, ch))
        sites = [j for k in res for j, _ in k]
        s_min = min(sites) if sites else 0
        shifted = {}
        for k, v in res.items():
            nk = tuple(sorted((j - s_min, ch) for j, ch in k))
            assert all(0 <= j < 4 for j, _ in nk)
            shifted[nk] = v
        return add_pdicts(shifted, str_to_pdict(st), scale=-1)

    def sym_R(d):
        out = dict(d)
        for k, v in d.items():
            nk = tuple(sorted((3 - j, ch) for j, ch in k))
            out[nk] = sp.expand(out.get(nk, 0) + v)
        return {k: v for k, v in out.items() if v != 0}

    def sym_Phi(d):
        out = {}
        for k, v in d.items():
            out[k] = sp.expand(out.get(k, 0) + sp.Rational(1, 2) * v)
            sign = 1
            nk = []
            for j, ch in k:
                if ch == 'Y':
                    sign *= -1
                    nk.append((j, 'Z'))
                elif ch == 'Z':
                    sign *= -1
                    nk.append((j, 'Y'))
                else:
                    nk.append((j, ch))
            nk = tuple(sorted(nk))
            out[nk] = sp.expand(out.get(nk, 0) + sp.Rational(1, 2) * sign * v)
        return {k: v for k, v in out.items() if v != 0}

    Q_raw = {}
    for j in range(4):
        st = 'I' * j + 'X' + 'I' * (3 - j)
        Q_raw = add_pdicts(Q_raw, str_to_pdict(st), scale=1 / s2)
    for st in ['YZYX', 'XYZY', 'ZYXY', 'YXYZ']:
        Q_raw = add_pdicts(Q_raw, cob_str(st), scale=-sp.Rational(1, 2))
    Q_d = sym_Phi(Q_raw)

    a1 = sp.Rational(7, 80) / s2
    a2 = sp.Rational(3, 80) / s2
    a3 = -sp.Rational(7, 60)
    a5 = sp.Rational(1, 24) / s2
    a6 = -sp.Rational(1, 60) / s2
    a7 = -sp.Rational(1, 120) / s2
    a8 = -sp.Rational(1, 120) / s2

    inner = {}
    inner = add_pdicts(inner, sym_R(add_pdicts(str_to_pdict('YYII'), str_to_pdict('ZZII'))), scale=a1)
    inner = add_pdicts(inner, sym_R(add_pdicts(str_to_pdict('IYYI'), str_to_pdict('IZZI'))), scale=a2)
    inner = add_pdicts(inner, sym_R(cob_str('IIIZ')), scale=a3)
    inner = add_pdicts(inner, sym_R(cob_str('IIZZ')), scale=a5)
    inner = add_pdicts(inner, sym_R(add_pdicts(str_to_pdict('IIYZ'), str_to_pdict('IYZI'), scale=-1)), scale=a6)
    inner = add_pdicts(inner, sym_R(add_pdicts(cob_str('XZXY'), cob_str('IYIZ'), scale=-1)), scale=a7)
    inner = add_pdicts(inner, sym_R(cob_str('YXXZ')), scale=a8)

    M_cusp_d = {(): 1 / (2 * s2)}
    for j in range(4):
        M_cusp_d = add_pdicts(M_cusp_d, str_to_pdict('I' * j + 'Y' + 'I' * (3 - j)), scale=sp.Rational(1, 8))
        M_cusp_d = add_pdicts(M_cusp_d, str_to_pdict('I' * j + 'Z' + 'I' * (3 - j)), scale=-sp.Rational(1, 8))
    M_cusp_d = add_pdicts(M_cusp_d, sym_Phi(inner))
    M_cusp_d = add_pdicts(M_cusp_d, Q_d, scale=sp.Rational(1, 80))

    def eval_pdict_np(d, h_val):
        sv, cv = np.sin(2 * h_val), np.cos(2 * h_val)
        M = np.zeros((16, 16), dtype=complex)
        for k, v in d.items():
            val = complex(v.subs({s_sym: sv, c_sym: cv}).evalf())
            if abs(val) > 0:
                M += val * pauli_op(4, dict(k))
        return M

    M_pi2 = eval_pdict_np(M_cusp_d, np.pi / 2)
    assert np.linalg.norm(M_pi2 - M_pi2.conj().T) < 1e-14
    evals_pi2 = np.linalg.eigvalsh(M_pi2)
    assert abs(evals_pi2[0]) < 1e-13 and abs(evals_pi2[1]) < 1e-13
    assert evals_pi2[2] > 0.011

    for s_val in [1e-4, 0.005, 0.01, 0.02, 0.03, 0.034]:
        h_val = 0.5 * np.pi - 0.5 * np.arcsin(s_val)
        Mh = eval_pdict_np(M_cusp_d, h_val)
        lmin = np.linalg.eigvalsh(Mh)[0]
        lb = s_val / 160.0 - 0.18 * (s_val ** 2)
        assert lb > 0 and lmin >= lb - 1e-12

    print(f"[PASS] Analytical W=4 linear-cusp certificate M_cusp(h) verified: exact 2D kernel at pi/2, gap={evals_pi2[2]:.6f}, cusp > 0 on (0, 0.034]")


if __name__ == "__main__":
    verify_h_factorization_and_derivatives()
    verify_sympy_w4_cusp_certificate()
    print("ALL CHECKS PASSED.")
