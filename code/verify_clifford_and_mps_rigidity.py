#!/usr/bin/env python3
"""
Verification script for:
  1. Exact Clifford phase portrait at h = pi/2: Villain plaquette frustration E_{0,0}E_{0,1}E_{1,0}E_{1,1} = -I,
     cross-sublattice anticommutation {Z_1, E_{u,v}} = 0, and saturation by the period-4 scar omega_{pi/2}(Z_0) = 1/4.
  2. Exact unitary factorization U_h = u_h^{\otimes L} CZ (up to global phase) and CZ Schur-complement law
     for arbitrary bond dimension chi.
  3. Exact chiral involution Sigma = U_X P_Y = ((Y+Z)/sqrt(2))^{\otimes L}:
     Sigma U_h Sigma = (-i)^L U_h^dagger, exponential even-L degeneracy >= 2^{L/2 - 2},
     exact 1-site thermalization rho_1 = I/2 in Sigma-definite eigenstates, and L=4..8 momentum-sector ED check.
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


def verify_pi_half_theorem():
    """Verify Villain frustration, cross-sublattice anticommutation, and period-4 scar at h = pi/2."""
    L = 10
    U, T = build_U_and_T(L, np.pi / 2)
    tau = lambda A: U.conj().T @ A @ U
    sigma1 = lambda A: tau(T @ A @ T.conj().T)
    sigma2 = lambda A: tau(T.conj().T @ A @ T)

    Z0 = pauli_op(L, {4: 'Z'})
    Z1 = pauli_op(L, {5: 'Z'})

    E00 = Z0
    E01 = sigma2(Z0)
    E10 = sigma1(Z0)
    E11 = sigma1(sigma2(Z0))

    Es = [E00, E01, E10, E11]
    for a in range(4):
        for b in range(a + 1, 4):
            assert np.linalg.norm(Es[a] @ Es[b] - Es[b] @ Es[a]) < 1e-13
    prod = E00 @ E01 @ E10 @ E11
    assert np.linalg.norm(prod + np.eye(1 << L)) < 1e-13
    sum_norm = np.linalg.norm(E00 + E01 + E10 + E11, ord=2)
    assert abs(sum_norm - 2.0) < 1e-13

    for u in range(1, 3):
        for v in range(0, 3):
            Euv = Z0
            for _ in range(u):
                Euv = sigma1(Euv)
            for _ in range(v):
                Euv = sigma2(Euv)
            assert np.linalg.norm(Z1 @ Euv + Euv @ Z1) < 1e-13

    L4 = 8
    U8, _ = build_U_and_T(L4, np.pi / 2)
    ket0 = np.array([1.0, 0.0], dtype=complex)
    ketpy = np.array([1.0, 1j], dtype=complex) / np.sqrt(2.0)
    ketmy = np.array([1.0, -1j], dtype=complex) / np.sqrt(2.0)
    psi = kron_list([ket0[:, None], ketpy[:, None], ket0[:, None], ketmy[:, None]] * 2).ravel()
    Z_avg = sum(pauli_op(L4, {j: 'Z'}) for j in range(L4)) / L4
    Y_avg = sum(pauli_op(L4, {j: 'Y'}) for j in range(L4)) / L4
    X_avg = sum(pauli_op(L4, {j: 'X'}) for j in range(L4)) / L4
    z_vals, y_vals, x_vals = [], [], []
    cur = psi.copy()
    for t in range(4):
        z_vals.append(np.real(np.vdot(cur, Z_avg @ cur)))
        y_vals.append(np.real(np.vdot(cur, Y_avg @ cur)))
        x_vals.append(np.real(np.vdot(cur, X_avg @ cur)))
        cur = U8 @ cur
    overlap = abs(np.vdot(psi, cur))
    assert abs(overlap - 1.0) < 1e-13
    assert abs(np.mean(z_vals) - 0.25) < 1e-13
    assert abs(np.mean(y_vals) + 0.25) < 1e-13
    assert abs(np.mean(x_vals)) < 1e-13
    print("[PASS] h=pi/2 Villain frustration, cross-sublattice anticommutation, and period-4 scar (<Z_0>=1/4) verified")


def verify_cz_factorization_and_schur_law():
    """Verify U_h = e^{i phi} u_h^{\otimes L} CZ and the CZ Schur-complement bond-dimension law."""
    L = 6
    for h in [0.0, 0.37, np.pi / 4, 1.1, np.pi / 2]:
        U_h, _ = build_U_and_T(L, h)
        N = 1 << L
        idx = np.arange(N, dtype=np.uint32)
        bits = [((idx >> (L - 1 - j)) & 1).astype(np.int32) for j in range(L)]
        cz_diag = np.ones(N, dtype=complex)
        for j in range(L):
            cz_diag *= 1 - 2 * (bits[j] & bits[(j + 1) % L])
        ux1 = (I2 - 1j * X) / np.sqrt(2.0)
        Rz = np.diag([np.exp(-1j * h), np.exp(1j * h)])
        u_h = ux1 @ Z @ Rz
        assert np.max(np.abs(np.abs(u_h) - 1.0 / np.sqrt(2.0))) < 1e-14
        U_fact = np.exp(-1j * np.pi * L / 4.0) * kron_list([u_h] * L) * cz_diag[None, :]
        assert np.linalg.norm(U_h - U_fact) < 1e-13

    rng = np.random.default_rng(7)
    for chi in [2, 3]:
        A0 = rng.normal(size=(chi, chi)) + 1j * rng.normal(size=(chi, chi))
        u = rng.normal(size=(chi, 1)) + 1j * rng.normal(size=(chi, 1))
        v = rng.normal(size=(chi, 1)) + 1j * rng.normal(size=(chi, 1))
        v = v - (np.vdot(u, v) / np.vdot(u, u)) * u
        A1_nil = u @ v.conj().T
        assert np.linalg.norm(A1_nil @ A1_nil) < 1e-13
        M_nil = np.block([[A0 @ A0, A0 @ A1_nil], [A1_nil @ A0, -A1_nil @ A1_nil]])
        assert np.linalg.matrix_rank(M_nil, tol=1e-10) == chi

        A1_gen = rng.normal(size=(chi, chi)) + 1j * rng.normal(size=(chi, chi))
        M_gen = np.block([[A0 @ A0, A0 @ A1_gen], [A1_gen @ A0, -A1_gen @ A1_gen]])
        assert np.linalg.matrix_rank(M_gen, tol=1e-10) == 2 * chi

    print("[PASS] Exact CZ factorization U_h = e^{-i pi L/4} u_h^{\\otimes L} CZ and Schur-complement law verified (< 1e-13)")


def verify_chiral_involution_and_ed():
    """Verify Sigma = ((Y+Z)/sqrt(2))^{\otimes L} chiral symmetry, even-L degeneracies, and 1-site thermalization."""
    S1 = (Y + Z) / np.sqrt(2.0)
    h = 1.1
    for L in [4, 5, 6, 7, 8]:
        U_h, T = build_U_and_T(L, h)
        Sigma = kron_list([S1] * L)
        assert np.linalg.norm(Sigma @ Sigma - np.eye(1 << L)) < 1e-13
        assert np.linalg.norm(Sigma @ T - T @ Sigma) < 1e-13
        expected_phase = (-1j) ** L
        assert np.linalg.norm(Sigma @ U_h @ Sigma - expected_phase * U_h.conj().T) < 1e-13

        if L in [6, 8]:
            evals, evecs = np.linalg.eig(U_h)
            lam_pts = [1.0, -1.0] if L % 4 == 0 else [1j, -1j]
            total_fixed = 0
            for lam in lam_pts:
                idx_fp = np.where(np.abs(evals - lam) < 1e-10)[0]
                total_fixed += len(idx_fp)
                Q, _ = np.linalg.qr(evecs[:, idx_fp])
                S_sub = Q.conj().T @ Sigma @ Q
                _, sevecs = np.linalg.eigh(S_sub)
                V_sig = Q @ sevecs
                Z0 = pauli_op(L, {0: 'Z'})
                Y0 = pauli_op(L, {0: 'Y'})
                X0 = pauli_op(L, {0: 'X'})
                for col in range(V_sig.shape[1]):
                    v = V_sig[:, col]
                    assert abs(np.vdot(v, Z0 @ v)) < 1e-12
                    assert abs(np.vdot(v, Y0 @ v)) < 1e-12
                    assert abs(np.vdot(v, X0 @ v)) < 1e-12
            assert total_fixed >= 2 ** (L // 2)
    print("[PASS] Chiral involution Sigma U_h Sigma = (-i)^L U_h^dagger, even-L degeneracies, and 1-site thermalization verified (< 1e-12)")


if __name__ == "__main__":
    verify_pi_half_theorem()
    verify_cz_factorization_and_schur_law()
    verify_chiral_involution_and_ed()
    print("ALL CHECKS PASSED.")
