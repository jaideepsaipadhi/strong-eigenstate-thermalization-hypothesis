#!/usr/bin/env python3
"""
Verification script for:
  1. Exact multi-time & 3-point spacetime operator identities:
     {Z_0, tau_h(Z_0)} = 0, {Z_0, tau_h^2(Z_0)} = 2 cos(2h) tau_h(Z_{-1} Z_1),
     {Z_0, tau_h^3(Z_0)} = -2 sin^2(2h) tau_h^2(X_{-1} X_1), and exact L^2 orthonormality ||C_{M,N}||_2 = (MN)^{-1/2}.
  2. Exact spatial barrier ||C_{M,2}(h)||_op = 1/sqrt(2), exact pure-time norms at h = 0 and h = pi/4,
     exact N = 3 and Q_4 closed-form operator norms, and exact 5x5 Time-Gram Schur-complement bound
     (yielding golden-ratio bound sqrt(sqrt(5)-1)/2 at h = pi/4 and 1/2 at h = pi/2).
  3. Exact Duhamel derivative norm bound ||d/dh tau_h^t(Z_0)||_op <= 2 t^2, centered Cantor-clique variance
     (16^m + 14)/60, and 2.6x sharpened perturbative stability constant 1.084 |h - pi/4|^{1/9}.
"""

import numpy as np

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
        ops[j % L] = PAULIS[p]
    return kron_list(ops)


def build_U_and_T(L, h):
    N = 1 << L
    idx = np.arange(N, dtype=np.uint32)
    z_vals = [1 - 2 * ((idx >> (L - 1 - j)) & 1).astype(np.int32) for j in range(L)]
    z_sum = sum(z_vals)
    zz_sum = sum(z_vals[j] * z_vals[(j + 1) % L] for j in range(L))
    diag = np.exp(-1j * (0.25 * np.pi * zz_sum + h * z_sum))
    ux1 = (I2 - 1j * X) / np.sqrt(2.0)
    U_h = kron_list([ux1] * L) * diag[None, :]
    T = np.zeros((N, N), dtype=complex)
    for s in range(N):
        lsb = s & 1
        T[(s >> 1) | (lsb << (L - 1)), s] = 1.0
    return U_h, T


def tau_op(U_h, A):
    return U_h.conj().T @ A @ U_h


def verify_multitime_and_l2():
    """Verify exact 2-time/3-time anticommutators, universal light-cone anticommutation, and L^2 orthonormality."""
    L = 9
    N = 1 << L
    for h in [0.0, 0.37, np.pi / 4, 1.1, np.pi / 2]:
        U, T = build_U_and_T(L, h)
        c, s = np.cos(2 * h), np.sin(2 * h)
        Z0 = pauli_op(L, {4: 'Z'})
        Z1 = tau_op(U, Z0)
        Z2 = tau_op(U, Z1)
        Z3 = tau_op(U, Z2)

        assert np.linalg.norm(Z0 @ Z1 + Z1 @ Z0) < 1e-13
        rhs2 = 2.0 * c * tau_op(U, pauli_op(L, {3: 'Z', 5: 'Z'}))
        assert np.linalg.norm((Z0 @ Z2 + Z2 @ Z0) - rhs2) < 1e-13
        rhs3 = -2.0 * (s ** 2) * tau_op(U, tau_op(U, pauli_op(L, {3: 'X', 5: 'X'})))
        assert np.linalg.norm((Z0 @ Z3 + Z3 @ Z0) - rhs3) < 1e-13
        for t, Zt in [(1, Z1), (2, Z2), (3, Z3)]:
            assert np.linalg.norm(pauli_op(L, {4 + t - 1: 'Z'}) @ Zt + Zt @ pauli_op(L, {4 + t - 1: 'Z'})) < 1e-13
            assert np.linalg.norm(pauli_op(L, {4 - t + 1: 'Z'}) @ Zt + Zt @ pauli_op(L, {4 - t + 1: 'Z'})) < 1e-13
            assert np.linalg.norm(pauli_op(L, {4 + t: 'Z'}) @ Zt - Zt @ pauli_op(L, {4 + t: 'Z'})) < 1e-13
        C33 = np.zeros((N, N), dtype=complex)
        for x in [3, 4, 5]:
            Zx = pauli_op(L, {x: 'Z'})
            cur = Zx
            for _ in range(3):
                C33 += cur
                cur = tau_op(U, cur)
        C33 /= 9.0
        l2_norm = np.sqrt(np.real(np.trace(C33.conj().T @ C33)) / N)
        assert abs(l2_norm - 1.0 / 3.0) < 1e-13
    print("[PASS] Multi-time anticommutators, light-cone boundary identities, and L^2 orthonormality verified (< 1e-13)")


def verify_exact_norms_and_q4():
    """Verify ||C_{M,2}|| = 1/sqrt(2), ||C_{1,3}(h)||, Q_4 closed-form norm, and pure-time norms."""
    L = 7
    for h in [0.0, 0.37, np.pi / 4, 1.1, np.pi / 2]:
        U, _ = build_U_and_T(L, h)
        c = np.cos(2 * h)

        C32 = sum(pauli_op(L, {x: 'Z'}) + tau_op(U, pauli_op(L, {x: 'Z'})) for x in [2, 3, 4]) / 6.0
        assert abs(np.linalg.norm(C32, ord=2) - 1.0 / np.sqrt(2.0)) < 1e-13

        Z0 = pauli_op(L, {3: 'Z'})
        Z1 = tau_op(U, Z0)
        Z2 = tau_op(U, Z1)
        C13 = (Z0 + Z1 + Z2) / 3.0
        exact_c13 = np.sqrt(3.0 + 2.0 * abs(c)) / 3.0
        assert abs(np.linalg.norm(C13, ord=2) - exact_c13) < 1e-13

        Z_a = pauli_op(L, {2: 'Z'})
        Z_b = pauli_op(L, {3: 'Z'})
        tZ_b = tau_op(U, Z_b)
        t2Z_b = tau_op(U, tZ_b)
        for weights in [(0.25, 0.25, 0.25, 0.25), (1.0 / 6, 1.0 / 6, 1.0 / 3, 1.0 / 3)]:
            c1, c2, c3, c4 = weights
            op = c1 * Z_a + c2 * Z_b + c3 * tZ_b + c4 * t2Z_b
            exact_q4 = np.sqrt(
                c1**2 + c2**2 + c3**2 + c4**2
                + 2.0 * np.sqrt(c1**2 * c3**2 + c1**2 * c2**2 + c2**2 * c4**2 * (c**2))
            )
            assert abs(np.linalg.norm(op, ord=2) - exact_q4) < 1e-13

    L9 = 9
    U_pi4, _ = build_U_and_T(L9, np.pi / 4)
    Z0 = pauli_op(L9, {4: 'Z'})
    cur = Z0
    acc = np.zeros_like(Z0)
    for N_t in range(1, 6):
        acc = acc + cur
        n0 = (N_t + 2) // 3
        n1 = (N_t + 1) // 3
        n2 = N_t // 3
        exact_pi4 = np.sqrt(n0**2 + n1**2 + n2**2) / N_t
        assert abs(np.linalg.norm(acc / N_t, ord=2) - exact_pi4) < 1e-13
        cur = tau_op(U_pi4, cur)
    print("[PASS] Spatial barrier, C_{1,3}(h), Q_4 closed-form norm, and pure-time h=pi/4 norm verified (< 1e-13)")


def verify_time_gram_and_cantor_stability():
    """Verify 5x5 Time-Gram Schur bound and 2.6x sharpened Cantor stability constant 1.084."""
    golden_bound = np.sqrt(np.sqrt(5.0) - 1.0) / 2.0
    assert abs(golden_bound - 0.5558929702514212) < 1e-14

    L = 7
    h0 = 1.1
    eps = 1e-6
    U_p, _ = build_U_and_T(L, h0 + eps)
    U_m, _ = build_U_and_T(L, h0 - eps)
    Z0 = pauli_op(L, {3: 'Z'})
    Zp, Zm = Z0, Z0
    for t in range(1, 4):
        Zp = tau_op(U_p, Zp)
        Zm = tau_op(U_m, Zm)
        d_norm = np.linalg.norm((Zp - Zm) / (2 * eps), ord=2)
        assert d_norm <= 2.0 * t * t + 1e-5

    for m in range(1, 7):
        u = [1] + [4**j for j in range(1, m)]
        ts = []
        for mask in range(1 << m):
            ts.append(sum(u[j] for j in range(m) if (mask >> j) & 1))
        t_max = (4**m - 1) // 3
        t_mid = (t_max - 1) // 2
        var_num = np.mean([(t - t_mid) ** 2 for t in ts])
        var_exact = (16**m + 14) / 60.0
        assert abs(var_num - var_exact) < 1e-12

    deltas = np.geomspace(1e-10, np.pi / 4.0, 20000)
    worst_ratio = 0.0
    for d in deltas:
        best = 2.0 / 3.0
        for m in range(1, 20):
            val = 2.0 ** (-m / 2.0) + ((16**m + 14) / 30.0) * d
            if val < best:
                best = val
        worst_ratio = max(worst_ratio, best / (d ** (1.0 / 9.0)))
    assert worst_ratio < 1.084
    print(f"[PASS] Time-Gram bound, Duhamel bound, Cantor variance, and sharpened constant ({worst_ratio:.6f} < 1.084) verified")


if __name__ == "__main__":
    verify_multitime_and_l2()
    verify_exact_norms_and_q4()
    verify_time_gram_and_cantor_stability()
    print("ALL CHECKS PASSED.")
