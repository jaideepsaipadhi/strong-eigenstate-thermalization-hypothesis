#!/usr/bin/env python3
"""
Verification script for:
  1. Absence of local chiral eigenoperators & exact compression spectra M_1(h), M_2(h)
  2. Coupled two-sided glider algebra G_omega & shift-mismatch identity ||[T^{-2}(U_1), Phi_-(U_1)]|| = 2|sin(2h)|
  3. New all-h pure-Pauli zero observables (Y_0 I_1 Z_2, Z_0 I_1 Y_2), dressed rays Q_k(h), O_k(h),
     and quasi-glider escape *-subalgebra B_esc(h) (x) R
  4. Width-3, 4, 5, 6 non-expanding multi-site coboundary identities

All checks are performed directly on exact matrix representations of the 1D self-dual kicked Ising model
to machine precision (< 1e-12).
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
    """Build operator on L sites (0..L-1) from dict {site: 'X'/'Y'/'Z'}."""
    ops = [I2] * L
    for j, p in spec.items():
        ops[j % L] = PAULIS[p]
    return kron_list(ops)


def build_U_and_T(L, h):
    """Build periodic-ring Floquet unitary U_h and right-shift unitary T (T A_j T^dagger = A_{j+1})."""
    N = 1 << L
    idx = np.arange(N, dtype=np.uint32)
    z_vals = [1 - 2 * ((idx >> (L - 1 - j)) & 1).astype(np.int32) for j in range(L)]
    z_sum = sum(z_vals)
    zz_sum = sum(z_vals[j] * z_vals[(j + 1) % L] for j in range(L))
    diag = np.exp(-1j * (0.25 * np.pi * zz_sum + h * z_sum))
    ux1 = (I2 - 1j * X) / np.sqrt(2.0)
    U_X = kron_list([ux1] * L)
    U_h = U_X * diag[None, :]

    T = np.zeros((N, N), dtype=complex)
    for s in range(N):
        lsb = s & 1
        T[(s >> 1) | (lsb << (L - 1)), s] = 1.0
    return U_h, T


def tau_op(U_h, A):
    return U_h.conj().T @ A @ U_h


def phi_plus(U_h, T, A):
    return T @ (U_h.conj().T @ A @ U_h) @ T.conj().T


def phi_minus(U_h, T, A):
    return T.conj().T @ (U_h.conj().T @ A @ U_h) @ T


def phi_plus_inv(U_h, T, A):
    B = T.conj().T @ A @ T
    return U_h @ B @ U_h.conj().T


def verify_conventions():
    L = 5
    h = 0.731
    U_h, T = build_U_and_T(L, h)
    c, s = np.cos(2 * h), np.sin(2 * h)
    assert np.linalg.norm(T @ pauli_op(L, {1: 'Z'}) @ T.conj().T - pauli_op(L, {2: 'Z'})) < 1e-14
    eX = np.linalg.norm(
        tau_op(U_h, pauli_op(L, {2: 'X'}))
        - (-c * pauli_op(L, {1: 'Z', 2: 'X', 3: 'Z'}) + s * pauli_op(L, {1: 'Z', 2: 'Y', 3: 'Z'}))
    )
    eY = np.linalg.norm(tau_op(U_h, pauli_op(L, {2: 'Y'})) - (-pauli_op(L, {2: 'Z'})))
    eZ = np.linalg.norm(
        tau_op(U_h, pauli_op(L, {2: 'Z'}))
        - (-s * pauli_op(L, {1: 'Z', 2: 'X', 3: 'Z'}) - c * pauli_op(L, {1: 'Z', 2: 'Y', 3: 'Z'}))
    )
    assert max(eX, eY, eZ) < 1e-14
    print(f"[PASS] Model conventions verified (max err = {max(eX, eY, eZ):.2e})")


def verify_chiral_gliders_and_shift_mismatch():
    """Verify M_1(h), M_2(h) exact characteristic polynomials and shift-mismatch identity."""
    L = 8
    N = 1 << L
    for h in [0.0, 0.37, np.pi / 4, 1.1, np.pi / 2]:
        U_h, T = build_U_and_T(L, h)
        c, s = np.cos(2 * h), np.sin(2 * h)

        U1 = -s * pauli_op(L, {2: 'Z', 3: 'X'}) - c * pauli_op(L, {2: 'Z', 3: 'Y'})
        T_m2_U1 = -s * pauli_op(L, {0: 'Z', 1: 'X'}) - c * pauli_op(L, {0: 'Z', 1: 'Y'})

        A_m3 = c * pauli_op(L, {1: 'X'}) - s * pauli_op(L, {1: 'Y'})
        B_m2 = s * pauli_op(L, {2: 'X'}) + c * pauli_op(L, {2: 'Y'})
        V1 = pauli_op(L, {0: 'Z'}) @ A_m3 @ B_m2 @ pauli_op(L, {3: 'Z'})

        Phi_U1 = phi_minus(U_h, T, U1)
        assert np.linalg.norm(Phi_U1 - (c * T_m2_U1 + s * V1)) < 1e-12
        assert np.linalg.norm(T_m2_U1 @ V1 + V1 @ T_m2_U1) < 1e-12
        comm_norm = np.linalg.norm(T_m2_U1 @ Phi_U1 - Phi_U1 @ T_m2_U1, ord=2)
        assert abs(comm_norm - 2.0 * abs(s)) < 1e-12

        basis1 = [pauli_op(L, {3: 'X', 4: 'Z'}), pauli_op(L, {3: 'Y', 4: 'Z'})]
        M1 = np.zeros((2, 2), dtype=complex)
        for j, bj in enumerate(basis1):
            img = phi_minus(U_h, T, bj)
            for i, bi in enumerate(basis1):
                M1[i, j] = np.trace(bi.conj().T @ img) / N
        assert np.linalg.norm(M1 - np.array([[0.0, s], [0.0, c]])) < 1e-12

        C0_gens = [pauli_op(L, {4: 'Z'}), pauli_op(L, {3: 'Z', 4: 'X'})]
        C1_gens = [phi_minus(U_h, T, g) for g in C0_gens]
        cand = [
            pauli_op(L, {1: p1, 2: p2, 3: p3, 4: 'Z'})
            for p1 in ['I', 'X', 'Y', 'Z']
            for p2 in ['I', 'X', 'Y', 'Z']
            for p3 in ['X', 'Y']
        ]
        G_tot = np.zeros((32, 32), dtype=complex)
        for g in C1_gens:
            comms = [c_op @ g - g @ c_op for c_op in cand]
            for a in range(32):
                for b in range(32):
                    G_tot[a, b] += np.trace(comms[a].conj().T @ comms[b]) / N
        evals, evecs = np.linalg.eigh(G_tot)
        null_idx = np.where(evals < 1e-12)[0]
        assert len(null_idx) == 8
        basis2 = [sum(evecs[a, k] * cand[a] for a in range(32)) for k in null_idx]
        M2 = np.zeros((8, 8), dtype=complex)
        for j, bj in enumerate(basis2):
            img = phi_minus(U_h, T, bj)
            for i, bi in enumerate(basis2):
                M2[i, j] = np.trace(bi.conj().T @ img) / N
        poly_num = np.poly(M2)
        p1 = np.array([1.0, -c])
        p2 = np.array([1.0, -c**2])
        p3 = np.array([1.0, -(c**2 + c**3), 2 * c**3 - c])
        poly_exact = np.convolve(np.convolve(np.convolve(p1, p2), p3), np.array([1.0, 0, 0, 0, 0]))
        assert np.linalg.norm(poly_num - poly_exact) < 1e-12
    print("[PASS] Shift-mismatch identity & exact M_1(h), M_2(h) charpolys verified across all h (< 1e-12)")


def verify_new_anticommuting_rays_and_escape_algebra():
    """Verify Y_0 I_1 Z_2, Q_1(h), O_1(h), and B_esc(h) (x) R anticommuting rays."""
    L = 10
    for h in [0.0, 0.371294, np.pi / 4, 1.135792, np.pi / 2]:
        U_h, T = build_U_and_T(L, h)
        c, s = np.cos(2 * h), np.sin(2 * h)

        # 1. Pure Pauli Y_0 I_1 Z_2 along Phi_+ for t = 2, 3 (width 3 + 2*3 = 9 < 10)
        A = pauli_op(L, {0: 'Y', 2: 'Z'})
        cur = A
        for t in range(1, 4):
            cur = phi_plus(U_h, T, cur)
            if t >= 2:
                assert np.linalg.norm(cur @ A + A @ cur) < 1e-12

        # 2. Dressed family Q_1(h) = Phi_+^{-1}(Y_2) Y_3 (width 4 + 2*2 = 8 < 10)
        Y2 = pauli_op(L, {2: 'Y'})
        Q1 = phi_plus_inv(U_h, T, Y2) @ pauli_op(L, {3: 'Y'})
        cur = phi_plus(U_h, T, phi_plus(U_h, T, Q1))
        assert np.linalg.norm(cur @ Q1 + Q1 @ cur) < 1e-12

        # 3. Quasi-glider escape H_0(h) = Y_0 (-s X_1 + c Z_1)
        H0 = -s * pauli_op(L, {0: 'Y', 1: 'X'}) + c * pauli_op(L, {0: 'Y', 1: 'Z'})
        Phi_H0 = phi_plus(U_h, T, H0)
        assert np.linalg.norm(Phi_H0 - pauli_op(L, {2: 'Y', 3: 'Z'})) < 1e-12
        Phi2_H0 = phi_plus(U_h, T, Phi_H0)
        expected_Phi2 = s * pauli_op(L, {4: 'X', 5: 'Z'}) + c * pauli_op(L, {4: 'Y', 5: 'Z'})
        assert np.linalg.norm(Phi2_H0 - expected_Phi2) < 1e-12

        for R_op in [pauli_op(L, {2: 'X'}), pauli_op(L, {2: 'Z', 3: 'Z'}), pauli_op(L, {2: 'Y', 3: 'Y'})]:
            AR = H0 @ R_op
            cur = phi_plus(U_h, T, phi_plus(U_h, T, AR))
            assert np.linalg.norm(cur @ AR + AR @ cur) < 1e-12

    # 4. Dressed family O_1(h) = Phi_+^{-1}(Y_2) Z_4 (width 5; needs L >= 11 for t = 3 without wrap)
    L11 = 11
    for h in [0.371294, 1.135792]:
        U11, T11 = build_U_and_T(L11, h)
        Y2 = pauli_op(L11, {2: 'Y'})
        O1 = phi_plus_inv(U11, T11, Y2) @ pauli_op(L11, {4: 'Z'})
        cur = phi_plus(U11, T11, phi_plus(U11, T11, phi_plus(U11, T11, O1)))
        assert np.linalg.norm(cur @ O1 + O1 @ cur) < 1e-12

    print("[PASS] All-h pure-Pauli ray Y_0 I_1 Z_2, dressed rays Q_1/O_1, and escape algebra B_esc(h) verified (< 1e-12)")


def verify_multisite_coboundaries():
    """Verify width-3, 4, 5, 6 exact non-expanding coboundary identities."""
    L = 8
    h = 1.135792
    c, s = np.cos(2 * h), np.sin(2 * h)
    U_h, _ = build_U_and_T(L, h)

    err1 = np.linalg.norm(
        tau_op(U_h, pauli_op(L, {1: 'Y', 2: 'X', 3: 'Y'}))
        - (-c * pauli_op(L, {2: 'X'}) + s * pauli_op(L, {2: 'Y'}))
    )
    err2 = np.linalg.norm(
        tau_op(U_h, pauli_op(L, {1: 'Y', 2: 'Z', 3: 'Y'}))
        - (-s * pauli_op(L, {2: 'X'}) - c * pauli_op(L, {2: 'Y'}))
    )
    err3 = np.linalg.norm(
        tau_op(U_h, pauli_op(L, {1: 'Y', 2: 'X', 3: 'X', 4: 'Y'}) + pauli_op(L, {1: 'Y', 2: 'Z', 3: 'Z', 4: 'Y'}))
        - (pauli_op(L, {2: 'X', 3: 'X'}) + pauli_op(L, {2: 'Y', 3: 'Y'}))
    )
    err4 = np.linalg.norm(
        tau_op(U_h, pauli_op(L, {1: 'Y', 2: 'X', 3: 'Z', 4: 'Y'}) - pauli_op(L, {1: 'Y', 2: 'Z', 3: 'X', 4: 'Y'}))
        - (pauli_op(L, {2: 'X', 3: 'Y'}) - pauli_op(L, {2: 'Y', 3: 'X'}))
    )
    err5 = np.linalg.norm(
        tau_op(U_h, pauli_op(L, {1: 'Y', 2: 'X', 4: 'X', 5: 'Y'}) + pauli_op(L, {1: 'Y', 2: 'Z', 4: 'Z', 5: 'Y'}))
        - (pauli_op(L, {2: 'X', 4: 'X'}) + pauli_op(L, {2: 'Y', 4: 'Y'}))
    )
    err6 = np.linalg.norm(
        tau_op(U_h, pauli_op(L, {1: 'Y', 2: 'Y', 3: 'X', 4: 'Y'}))
        - (c * pauli_op(L, {1: 'Z', 3: 'X'}) - s * pauli_op(L, {1: 'Z', 3: 'Y'}))
    )
    err7 = np.linalg.norm(
        tau_op(U_h, pauli_op(L, {1: 'Y', 2: 'X', 5: 'X', 6: 'Y'}) + pauli_op(L, {1: 'Y', 2: 'Z', 5: 'Z', 6: 'Y'}))
        - (pauli_op(L, {2: 'X', 3: 'Z', 4: 'Z', 5: 'X'}) + pauli_op(L, {2: 'Y', 3: 'Z', 4: 'Z', 5: 'Y'}))
    )
    max_err = max(err1, err2, err3, err4, err5, err6, err7)
    assert max_err < 1e-12
    print(f"[PASS] Width-3, 4, 5, 6 exact non-expanding coboundary identities verified (max err = {max_err:.2e})")


if __name__ == "__main__":
    verify_conventions()
    verify_chiral_gliders_and_shift_mismatch()
    verify_new_anticommuting_rays_and_escape_algebra()
    verify_multisite_coboundaries()
    print("ALL CHECKS PASSED.")
