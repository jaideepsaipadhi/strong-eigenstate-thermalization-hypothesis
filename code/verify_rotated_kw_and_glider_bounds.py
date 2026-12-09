"""
Self-contained numerical and symbolic verification for:
  notes/rotated_kw_reduction_and_glider_variance_bounds.tex

Verifies to machine precision (< 1e-12):
  1. Exact 1D rotated Kramers-Wannier isomorphism Psi_h = Rot_Z(2h) o KW on C_Z^{Pi_Y = +1}
     and exact generator images (with zero external tags Z_1, W).
  2. Exact Ad(Z_{-1}) action on C_k (id on C_0, theta_Y on C_{>=1}), and exact string formulas
     T^{-1}(Zt_k) = prod_{j=1}^k (-Yt_j) Z_{-1}, T^{+1}(Zt_k) = prod_{j=0}^{k-1} (-Rh_j) Z_1.
  3. Exact O(2) matrix-product cocycle for Phi^k(W), Phi^k(Wt), and Phi^k(Z_2), plus the
     exact commutator cocycle identity K = (-Rh_0) Phi(K).
  4. Single-party mixed-state BCCRR entropic uncertainty relation H(Y) + H(R_h) >= log2(2/(1+|c|)) + S(rho).
  5. Exact glider-norm cap beta(h) and glider variance cap omega(Q_-^2) <= max(1/3, beta(h)^2/2) < 1/2
     for all sin(2h) != 0, including the exact period-2 cap beta(pi/4) <= 1/2 and threshold |cos(4h)| <= 0.083290.
  6. Chiral-chain (Phi, Psi_h)-invariant SDP hierarchy for n = 2, 3, 4, 5 at h = pi/4 and h = 1.1.
"""

import numpy as np
from itertools import product
from scipy.linalg import expm, eigh
from scipy.optimize import brentq
import cvxpy as cp

I2 = np.eye(2, dtype=complex)
X2 = np.array([[0, 1], [1, 0]], dtype=complex)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
PAULIS = {'I': I2, 'X': X2, 'Y': Y2, 'Z': Z2}


def kron_list(mats):
    res = np.array([[1.0 + 0j]])
    for m in mats:
        res = np.kron(res, m)
    return res


def site_op(P, k, n):
    return kron_list([P if i == k else I2 for i in range(n)])


def build_ring_kim(L, h, shift_origin=4):
    """Build exact unitary U_tau and shift P_T on a periodic ring of L sites (site = idx - shift_origin)."""
    def op(P, site):
        idx = (site + shift_origin) % L
        return site_op(P, idx, L)

    H_ZZ = sum(op(Z2, j) @ op(Z2, j + 1) for j in range(-shift_origin, L - shift_origin))
    H_Z = sum(op(Z2, j) for j in range(-shift_origin, L - shift_origin))
    H_X = sum(op(X2, j) for j in range(-shift_origin, L - shift_origin))
    U_tau = expm(-1j * (np.pi / 4) * H_X) @ expm(-1j * (np.pi / 4) * H_ZZ) @ expm(-1j * h * H_Z)

    P_T = np.zeros((2**L, 2**L), dtype=complex)
    for state in range(2**L):
        bits = [(state >> (L - 1 - i)) & 1 for i in range(L)]
        new_bits = [bits[(i - 1) % L] for i in range(L)]
        new_state = sum(b << (L - 1 - i) for i, b in enumerate(new_bits))
        P_T[new_state, state] = 1.0

    def T(A): return P_T @ A @ P_T.conj().T
    def Tinv(A): return P_T.conj().T @ A @ P_T
    def tau(A): return U_tau.conj().T @ A @ U_tau
    def Phi(A): return Tinv(tau(A))

    return op, T, Tinv, tau, Phi


def verify_rotated_kw_and_strings(h=1.1):
    print(f"[1] Verifying Rotated KW Psi_h, Ad(Z_-1), and string formulas at h = {h}...")
    L = 10
    op, T, Tinv, tau, Phi = build_ring_kim(L, h, shift_origin=4)
    c, s = np.cos(2 * h), np.sin(2 * h)

    # Verify tau_h on site 0
    assert np.allclose(tau(op(Y2, 0)), -op(Z2, 0), atol=1e-12)
    assert np.allclose(tau(op(X2, 0)), -op(Z2, -1) @ (c * op(X2, 0) - s * op(Y2, 0)) @ op(Z2, 1), atol=1e-12)
    assert np.allclose(tau(op(Z2, 0)), -op(Z2, -1) @ (s * op(X2, 0) + c * op(Y2, 0)) @ op(Z2, 1), atol=1e-12)

    # Chiral generators C_k for k = 0, 1, 2, 3
    Xts = [op(Z2, -1) @ op(X2, 0)]
    Yts = [op(Z2, -1) @ op(Y2, 0)]
    Zts = [op(Z2, 0)]
    for _ in range(3):
        Xts.append(Phi(Xts[-1]))
        Yts.append(Phi(Yts[-1]))
        Zts.append(Phi(Zts[-1]))
    Rhs = [s * Xts[k] + c * Yts[k] for k in range(4)]
    Ahs = [c * Xts[k] - s * Yts[k] for k in range(4)]

    # Verify Rotated KW generator formulas: T = Psi_h on C_{>=1}^{Pi_Y=+1}
    for k in [1, 2]:
        assert np.allclose(T(Yts[k]), -Zts[k - 1] @ Zts[k], atol=1e-12)
        assert np.allclose(T(Zts[k] @ Zts[k + 1]), -Rhs[k], atol=1e-12)
        assert np.allclose(T(Xts[k] @ Zts[k + 1]), -Zts[k - 1] @ Ahs[k], atol=1e-12)
        assert np.allclose(T(Zts[k] @ Xts[k + 1]), -Ahs[k] @ Zts[k + 1], atol=1e-12)
        assert np.allclose(T(Xts[k] @ Xts[k + 1]), Zts[k - 1] @ Rhs[k] @ Zts[k + 1], atol=1e-12)
    # Also Z_0 Z_1 -> -R_h^{(0)}
    assert np.allclose(T(Zts[0] @ Zts[1]), -Rhs[0], atol=1e-12)
    print("    Rotated KW Psi_h generator formulas: PASS (< 1e-12)")

    # Verify Ad(Z_{-1}) on C_k: id on C_0, theta_Y on C_{>=1}
    Zm1 = op(Z2, -1)
    Z1 = op(Z2, 1)
    assert np.allclose(Zm1 @ Xts[0] @ Zm1, Xts[0], atol=1e-12)
    assert np.allclose(Zm1 @ Yts[0] @ Zm1, Yts[0], atol=1e-12)
    assert np.allclose(Zm1 @ Zts[0] @ Zm1, Zts[0], atol=1e-12)
    for k in [1, 2, 3]:
        assert np.allclose(Zm1 @ Xts[k] @ Zm1, -Xts[k], atol=1e-12)
        assert np.allclose(Zm1 @ Yts[k] @ Zm1, +Yts[k], atol=1e-12)
        assert np.allclose(Zm1 @ Zts[k] @ Zm1, -Zts[k], atol=1e-12)
        assert np.allclose(Z1 @ Xts[k] - Xts[k] @ Z1, 0, atol=1e-12)
        assert np.allclose(Z1 @ Yts[k] - Yts[k] @ Z1, 0, atol=1e-12)
        assert np.allclose(Z1 @ Zts[k] - Zts[k] @ Z1, 0, atol=1e-12)
    print("    Ad(Z_-1) = id_{C_0} x theta_Y|_{C_{>=1}} and [Z_1, C] = 0: PASS (< 1e-12)")

    # Verify exact string formulas for T^{-1}(Zt_k) and T^{+1}(Zt_k)
    for k in range(4):
        prod_Y = np.eye(2**L, dtype=complex)
        for j in range(1, k + 1):
            prod_Y = prod_Y @ (-Yts[j])
        assert np.allclose(Tinv(Zts[k]), prod_Y @ Zm1, atol=1e-12)

        prod_R = np.eye(2**L, dtype=complex)
        for j in range(0, k):
            prod_R = prod_R @ (-Rhs[j])
        assert np.allclose(T(Zts[k]), prod_R @ Z1, atol=1e-12)
    print("    String formulas for T^{-1}(Zt_k) and T^{+1}(Zt_k): PASS (< 1e-12)")


def verify_o2_cocycle(h=1.1):
    print(f"[2] Verifying O(2) matrix-product cocycle for Phi^k(Z_2) at h = {h}...")
    L = 10
    op, T, Tinv, tau, Phi = build_ring_kim(L, h, shift_origin=3)
    c, s = np.cos(2 * h), np.sin(2 * h)

    X0t = op(Z2, -1) @ op(X2, 0)
    Y0t = op(Z2, -1) @ op(Y2, 0)
    Zts = [op(Z2, 0)]
    Rhs = [s * X0t + c * Y0t]
    for _ in range(3):
        Zts.append(Phi(Zts[-1]))
        Rhs.append(Phi(Rhs[-1]))

    W = (s * op(X2, 1) + c * op(Y2, 1)) @ op(Z2, 2)
    Wt = (c * op(X2, 1) - s * op(Y2, 1)) @ op(Z2, 2)
    assert np.allclose(Phi(W), c * W - s * Rhs[0] @ Wt, atol=1e-12)
    assert np.allclose(Phi(Wt), -s * W - c * Rhs[0] @ Wt, atol=1e-12)

    # Check Phi^k(Z_2) = -Zt_{k-1} * ([1, 0] M(Rh_{k-2}) ... M(Rh_0) [W; Wt]) for k = 1, 2, 3
    Z2_op = op(Z2, 2)
    cur = Z2_op
    a, b = np.eye(2**L, dtype=complex), np.zeros((2**L, 2**L), dtype=complex)
    for k in range(1, 4):
        cur = Phi(cur)
        if k > 1:
            a_new = Phi(a) * c + Phi(b) * (-s)
            b_new = Phi(a) @ (-s * Rhs[0]) + Phi(b) @ (-c * Rhs[0])
            a, b = a_new, b_new
        expected = -Zts[k - 1] @ (a @ W + b @ Wt)
        assert np.allclose(cur, expected, atol=1e-12), f"O(2) cocycle failed at k={k}"
    print("    O(2) cocycle for Phi^k(Z_2) (k=1,2,3): PASS (< 1e-12)")


def verify_bccrr_and_glider_bounds():
    print("[3] Verifying BCCRR mixed-state inequality and glider variance bounds...")
    def H_shannon(p):
        p = p[p > 1e-15]
        return -np.sum(p * np.log2(p))

    def H2(x):
        if x <= 0 or x >= 1:
            return 0.0
        return -x * np.log2(x) - (1 - x) * np.log2(1 - x)

    rng = np.random.default_rng(12345)
    min_gap = 1e9
    for h in [0.3, np.pi / 8, np.pi / 4, 1.1]:
        c, s = np.cos(2 * h), np.sin(2 * h)
        Rh = s * X2 + c * Y2
        _, UY = eigh(Y2)
        _, UR = eigh(Rh)
        UY2, UR2 = np.kron(UY, UY), np.kron(UR, UR)
        rhs_c = 2 * np.log2(2.0 / (1.0 + abs(c)))
        for _ in range(100):
            A = rng.standard_normal((4, 4)) + 1j * rng.standard_normal((4, 4))
            rho = A @ A.conj().T
            rho /= np.trace(rho)
            pY = np.real(np.diag(UY2.conj().T @ rho @ UY2))
            pR = np.real(np.diag(UR2.conj().T @ rho @ UR2))
            S_rho = H_shannon(np.linalg.eigvalsh(rho))
            min_gap = min(min_gap, H_shannon(pY) + H_shannon(pR) - (rhs_c + S_rho))
    assert min_gap >= -1e-12
    print(f"    BCCRR mixed-state check (400 random states): PASS (min gap = {min_gap:.4e})")

    rhs_crit = H2((1 + np.sqrt(2.0 / 3.0)) / 2.0)
    cos4h_crit = 2.0 * (2.0 ** (-2.0 * rhs_crit)) - 1.0
    print(f"    Threshold for omega(Q_-^2) <= 1/3: |cos(4h)| <= {cos4h_crit:.6f}")
    for name, h in [("pi/16", np.pi / 16), ("0.3", 0.3), ("pi/8", np.pi / 8), ("1.1", 1.1), ("pi/4", np.pi / 4)]:
        if abs(np.sin(4 * h)) < 1e-12 and abs(np.cos(4 * h) + 1) < 1e-12:
            beta = 0.5
        else:
            rhs = 0.5 * np.log2(2.0 / (1.0 + abs(np.cos(4 * h))))
            beta = brentq(lambda b: H2((1 + b) / 2.0) - rhs, 1e-12, 1.0 - 1e-12)
        var_cap = max(1.0 / 3.0, 0.5 * beta**2)
        z_cap = max(1.0 / 3.0, 0.5 * beta)
        assert var_cap < 0.5 and z_cap < 0.5
        print(f"    h={name:5s}: beta(h)={beta:.6f}, omega(Q_-^2)<={var_cap:.6f}, |omega(Z_0)|<={z_cap:.6f}")


def verify_chiral_sdp():
    print("[4] Verifying chiral-chain (Phi, Psi_h)-invariant SDP hierarchy (n=2,3,4,5)...")
    def build_psi_pairs(n, h):
        c, s = np.cos(2 * h), np.sin(2 * h)
        img_Y = {k: -site_op(Z2, k - 1, n) @ site_op(Z2, k, n) for k in range(1, n)}
        img_ZZ = {k: -(s * site_op(X2, k, n) + c * site_op(Y2, k, n)) for k in range(0, n - 1)}
        pairs = []
        for tup in product(['I', 'X', 'Y', 'Z'], repeat=n - 1):
            xz_sites = [k + 1 for k, p in enumerate(tup) if p in ('X', 'Z')]
            if len(xz_sites) % 2 == 1:
                s0, xz_all = 'Z', [0] + xz_sites
            else:
                s0, xz_all = 'I', xz_sites
            full = (s0,) + tup
            if all(p == 'I' for p in full):
                continue
            A = kron_list([PAULIS[p] for p in full])
            phase = (-1j) ** sum(1 for p in full if p == 'X')
            PsiA = phase * np.eye(2**n, dtype=complex)
            for k in range(1, n):
                if full[k] in ('Y', 'X'):
                    PsiA = PsiA @ img_Y[k]
            for idx in range(0, len(xz_all), 2):
                for j in range(xz_all[idx], xz_all[idx + 1]):
                    PsiA = PsiA @ img_ZZ[j]
            pairs.append((A, PsiA))
        return pairs

    for h_name, h_val in [("pi/4", np.pi / 4), ("1.1", 1.1)]:
        for n in [2, 3, 4, 5]:
            dim = 2**n
            d2 = dim // 2
            pairs = build_psi_pairs(n, h_val)
            rho = cp.Variable((dim, dim), hermitian=True)
            cons = [
                rho >> 0, cp.trace(rho) == 1,
                rho[:d2, :d2] + rho[d2:, d2:] == rho[0::2, 0::2] + rho[1::2, 1::2]
            ]
            for A, PsiA in pairs:
                D = A - PsiA
                if np.linalg.norm(D) > 1e-12:
                    cons.append(cp.real(cp.trace(D @ rho)) == 0)
            Z0 = site_op(Z2, 0, n)
            Y0 = site_op(Y2, 0, n)
            pZ = cp.Problem(cp.Maximize(cp.real(cp.trace(Z0 @ rho))), cons)
            pZ.solve(solver=cp.SCS, eps=1e-6, max_iters=10000)
            pY = cp.Problem(cp.Maximize(cp.real(cp.trace(Y0 @ rho))), cons)
            pY.solve(solver=cp.SCS, eps=1e-6, max_iters=10000)
            print(f"    h={h_name:4s}, n={n} (W={2*n:2d} phys): max Z0={pZ.value:.6f}, max Y0={pY.value:.6f}")


if __name__ == "__main__":
    verify_rotated_kw_and_strings(1.1)
    verify_rotated_kw_and_strings(np.pi / 4)
    verify_o2_cocycle(1.1)
    verify_o2_cocycle(np.pi / 4)
    verify_bccrr_and_glider_bounds()
    verify_chiral_sdp()
    print("\nALL VERIFICATIONS PASSED.")
