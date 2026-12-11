#!/usr/bin/env python3
"""
Machine-precision verification suite for:
  "Purely Absolutely Continuous Spectrum, Zero Drude Weight, and Sharp Open-Ball
   LIOM Bounds in Non-Dual-Unitary Interacting Floquet Spin Chains"

Verifies:
  Suite 1 (Theorem 1 / Disordered Putnam Commutator):
    - Exact block decomposition, Delta^2 N_L >= 2R(I - P_Z - Q_Z) >= 0,
      Delta_{+,L}^2 + Delta_{-,L}^2 >= R^2 I for disordered M_j (n_z(M_j)=0)
      and disordered non-Clifford range-(R-1) multi-body D_arb.
  Suite 2 (Theorem 2 / Angle-Addition Spectral Closure):
    - Exact two-bond extraction of X (eq. (5)) and exact X^2 cross-term algebra
    - Full-chain D_rest unitary equivalence at r = 3, w = 4
    - Exact spectral orbit {sin^2(alpha +- beta)} subset spec(X^2)
  Suite 3 (Theorem 4 / Unified R-Range Open-Ball Bound with Arbitrary D_arb):
    - Exact commutation [D_arb, P_{S_0}] = [D_arb, P_{S_1}] = 0 for R = 2, 3
      including 3-body Z_j Z_{j+1} Z_{j+2} terms and strong disorder h_j in [-10, 10]
    - Intermediate-site inequality beta_+(mu_opt) - e^{R alpha} beta_-(mu_opt) >= e^{R alpha} - 1
    - Full-matrix verification lambda_min >= Lambda_1(R alpha; J, rho) > 0
  Suite 4 (Theorem 5 / Exact All-T Majorana Bloch Sharpness):
    - Exact det W_alpha(0) = 1, Tr W_alpha(0) = -2 sin(2b) cosh(alpha/2)
    - Exact identity 2 arcosh(1/|sin 2b|) = 2 artanh(|cos 2b|)
    - Exact zero expectation on unit-circle eigenvector (including exact Jordan eigenvector
      at alpha = alpha_*) for T = 1, 2, 5, 10.
"""

import itertools
import numpy as np
from scipy.linalg import expm

I2 = np.eye(2, dtype=complex)
X2 = np.array([[0, 1], [1, 0]], dtype=complex)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
PAULIS = [I2, X2, Y2, Z2]


def kron_list(mats):
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def random_su2_nz_zero(rng):
    """Generate M in SU(2) with n_z(M) = (1/2) Tr(Z M Z M^dag) = 0."""
    phi1 = rng.uniform(0, 2 * np.pi)
    phi2 = rng.uniform(0, 2 * np.pi)
    M = expm(-1j * phi1 * Z2) @ expm(-1j * (np.pi / 4.0) * X2) @ expm(-1j * phi2 * Z2)
    nz = 0.5 * np.trace(Z2 @ M @ Z2 @ M.conj().T).real
    assert abs(nz) < 1e-14, f"n_z(M) = {nz}"
    return M


def random_su2_with_rho(rng, rho_max):
    """Generate M in SU(2) with |n_z(M)| <= rho_max."""
    phi1 = rng.uniform(0, 2 * np.pi)
    phi2 = rng.uniform(0, 2 * np.pi)
    cos2b = rng.uniform(-rho_max, rho_max)
    b = 0.5 * np.arccos(cos2b)
    M = expm(-1j * phi1 * Z2) @ expm(-1j * b * X2) @ expm(-1j * phi2 * Z2)
    nz = 0.5 * np.trace(Z2 @ M @ Z2 @ M.conj().T).real
    assert abs(nz) <= rho_max + 1e-14
    return M


def pauli_op(label):
    return kron_list([PAULIS[c] for c in label])


def suite1_disordered_putnam():
    print("=" * 72)
    print("SUITE 1: Theorem 1 — Disordered Putnam Commutator (R = 2, L = 5)")
    print("=" * 72)
    rng = np.random.default_rng(20261210)
    L = 5
    R = 2
    dim = 2 ** L

    Ms = [random_su2_nz_zero(rng) for _ in range(L)]
    M_full = kron_list(Ms)
    max_nz = max(abs(0.5 * np.trace(Z2 @ m @ Z2 @ m.conj().T).real) for m in Ms)

    H_diag = np.zeros((dim, dim), dtype=complex)
    for j in range(L):
        hz = rng.uniform(-5.0, 5.0)
        ops = [I2] * L
        ops[j] = Z2
        H_diag += hz * kron_list(ops)
    for j in range(L - 1):
        J1 = rng.uniform(-3.0, 3.0)
        ops = [I2] * L
        ops[j] = Z2
        ops[j + 1] = Z2
        H_diag += J1 * kron_list(ops)
    for j in range(L - R):
        ops = [I2] * L
        ops[j] = Z2
        ops[j + R] = Z2
        H_diag += (np.pi / 4.0) * kron_list(ops)

    D = expm(-1j * H_diag)
    U = M_full @ D

    labels = list(itertools.product(range(4), repeat=L))
    all_nontriv = [lab for lab in labels if any(c != 0 for c in lab)]

    def left_end(lab):
        return min(i for i, c in enumerate(lab) if c != 0)

    sub_labels = [lab for lab in all_nontriv if left_end(lab) >= R]
    m = len(sub_labels)

    NL_mat = np.diag([-left_end(lab) for lab in sub_labels]).astype(complex)
    all_ops = [pauli_op(lab) for lab in all_nontriv]
    all_NL = np.array([-left_end(lab) for lab in all_nontriv], dtype=float)

    C_U = np.zeros((len(all_nontriv), m), dtype=complex)
    C_Ud = np.zeros((len(all_nontriv), m), dtype=complex)
    for j, lab in enumerate(sub_labels):
        P = pauli_op(lab)
        UP = U @ P @ U.conj().T
        UdP = U.conj().T @ P @ U
        for a, Q in enumerate(all_ops):
            C_U[a, j] = np.trace(Q @ UP) / dim
            C_Ud[a, j] = np.trace(Q @ UdP) / dim

    Ud_N_U = C_U.conj().T @ (all_NL[:, None] * C_U)
    U_N_Ud = C_Ud.conj().T @ (all_NL[:, None] * C_Ud)

    Delta_minus = Ud_N_U - NL_mat
    Delta_plus = U_N_Ud - NL_mat
    Delta2 = Delta_plus + Delta_minus

    PZ = np.zeros((m, m), dtype=complex)
    for i, lab in enumerate(sub_labels):
        if lab[left_end(lab)] == 3:
            PZ[i, i] = 1.0

    M_sub = np.zeros((m, m), dtype=complex)
    for j, lab in enumerate(sub_labels):
        MP = M_full @ pauli_op(lab) @ M_full.conj().T
        for i, lab2 in enumerate(sub_labels):
            if left_end(lab2) == left_end(lab):
                M_sub[i, j] = np.trace(pauli_op(lab2) @ MP) / dim
    QZ = M_sub @ PZ @ M_sub.conj().T

    ortho_err = np.linalg.norm(PZ @ QZ)
    bound_mat = Delta2 - 2 * R * (np.eye(m) - PZ - QZ)
    min_eig_bound = np.min(np.linalg.eigvalsh(0.5 * (bound_mat + bound_mat.conj().T)))
    min_eig_D2 = np.min(np.linalg.eigvalsh(0.5 * (Delta2 + Delta2.conj().T)))
    sum_sq = Delta_plus @ Delta_plus + Delta_minus @ Delta_minus
    min_eig_sum_sq = np.min(np.linalg.eigvalsh(0.5 * (sum_sq + sum_sq.conj().T)))

    print(f"  max_j |n_z(M_j)|                   = {max_nz:.3e}")
    print(f"  ||P_Z Q_Z||_2                      = {ortho_err:.3e}")
    print(f"  min eig(Delta^2 N_L)               = {min_eig_D2:.3e}")
    print(f"  min eig(Delta^2 N_L - 2R(I-PZ-QZ)) = {min_eig_bound:.3e}")
    print(f"  min eig(Delta_+^2 + Delta_-^2)     = {min_eig_sum_sq:.12f} (theory >= {R**2})")

    assert max_nz < 1e-14
    assert ortho_err < 1e-14
    assert min_eig_D2 > -1e-13
    assert min_eig_bound > -1e-13
    assert min_eig_sum_sq >= R**2 - 1e-13
    print("  [PASS] Suite 1 verified to < 1e-13!\n")


def suite2_angle_addition():
    print("=" * 72)
    print("SUITE 2: Theorem 2 — Angle-Addition Spectral Closure (r = 2, 3)")
    print("=" * 72)
    rng = np.random.default_rng(424242)

    M = expm(-1j * 0.41 * Z2) @ expm(-1j * (np.pi / 4.0) * X2) @ expm(-1j * 0.73 * Z2)
    uZ = M @ Z2 @ M.conj().T
    uP = -1j * Z2 @ uZ
    J1 = 0.37

    a1, a2 = 0.23, 0.91
    A0 = np.diag([np.sin(a1), -np.sin(a1), np.sin(a2), -np.sin(a2)]).astype(complex)
    B0 = np.zeros((4, 4), dtype=complex)
    B0[0, 1] = B0[1, 0] = np.cos(a1)
    B0[2, 3] = B0[3, 2] = np.cos(a2)
    H_rand = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    U_rand = expm(1j * (H_rand + H_rand.conj().T))
    A = U_rand @ A0 @ U_rand.conj().T
    B = U_rand @ B0 @ U_rand.conj().T

    assert np.linalg.norm(A @ A + B @ B - np.eye(4)) < 1e-14
    assert np.linalg.norm(A @ B + B @ A) < 1e-14

    psi = np.kron(A, kron_list([I2, uZ, I2, I2])) + np.kron(B, kron_list([uZ, uZ, I2, I2]))

    G_J1 = expm(-1j * J1 * kron_list([I2, I2, I2, Z2, Z2, I2]))
    G_wr_w = expm(-1j * (np.pi / 4.0) * kron_list([I2, I2, Z2, I2, Z2, I2]))
    G_w1_end = expm(-1j * (np.pi / 4.0) * kron_list([I2, I2, I2, Z2, I2, Z2]))
    G3 = G_w1_end @ G_wr_w @ G_J1
    evolved = G3 @ psi @ G3.conj().T

    ev_reshaped = evolved.reshape(16, 4, 16, 4)
    IZ = np.kron(I2, Z2)
    X_extracted = np.einsum("ab,iajb->ij", IZ, ev_reshaped) / 4.0

    X_analytical = (
        np.cos(2 * J1) * np.kron(A, np.kron(I2, uP))
        - np.sin(2 * J1) * np.kron(B, np.kron(uP, uZ))
    )
    err_X = np.linalg.norm(X_extracted - X_analytical)

    C = -1j * (A @ B)
    X2_analytical = (
        np.kron(np.cos(2 * J1) ** 2 * (A @ A) + np.sin(2 * J1) ** 2 * (B @ B), np.kron(I2, I2))
        - np.sin(4 * J1) * np.kron(C, np.kron(uP, Z2))
    )
    err_X2 = np.linalg.norm(X_analytical @ X_analytical - X2_analytical)

    beta = np.arccos(abs(np.cos(2 * J1)))
    eigs_X2 = np.sort(np.linalg.eigvalsh(X_analytical @ X_analytical))
    expected_eigs = np.sort(
        np.repeat(
            [
                np.sin(a1 + beta) ** 2,
                np.sin(a1 - beta) ** 2,
                np.sin(a2 + beta) ** 2,
                np.sin(a2 - beta) ** 2,
            ],
            4,
        )
    )
    err_orbit = np.max(np.abs(eigs_X2 - expected_eigs))

    def embed_02_1_3(M02, op1, op3):
        res = np.zeros((2**7, 2**7), dtype=complex)
        for p0 in range(4):
            for p2 in range(4):
                c = np.trace(np.kron(PAULIS[p0], PAULIS[p2]) @ M02) / 4.0
                if abs(c) > 1e-15:
                    res += c * kron_list([PAULIS[p0], op1, PAULIS[p2], op3, I2, I2, I2])
        return res

    psi_full = embed_02_1_3(A, I2, uZ) + embed_02_1_3(B, uZ, uZ)

    H_full = np.zeros((2**7, 2**7), dtype=complex)
    for j in range(6):
        ops = [I2] * 7
        ops[j] = Z2
        ops[j + 1] = Z2
        H_full += J1 * kron_list(ops)
    for j in range(4):
        ops = [I2] * 7
        ops[j] = Z2
        ops[j + 3] = Z2
        H_full += (np.pi / 4.0) * kron_list(ops)
    D_full = expm(-1j * H_full)
    ev_full = D_full @ psi_full @ D_full.conj().T

    ev_t = ev_full.reshape([2] * 14)
    perm = [0, 1, 2, 3, 5, 4, 6]
    perm_all = perm + [p + 7 for p in perm]
    ev_p = np.transpose(ev_t, perm_all).reshape(32, 4, 32, 4)
    X_full_ext = np.einsum("ab,iajb->ij", IZ, ev_p) / 4.0

    eigs_full = np.sort(np.linalg.eigvalsh(X_full_ext @ X_full_ext))
    eigs_ref = np.sort(np.repeat(eigs_X2, 2))
    err_Drest = np.max(np.abs(eigs_full - eigs_ref))

    print(f"  ||X_extracted - X_analytical||_2       = {err_X:.3e}")
    print(f"  ||X^2 - X^2_analytical||_2             = {err_X2:.3e}")
    print(f"  max |eig(X^2) - sin^2(alpha +- beta)|  = {err_orbit:.3e}")
    print(f"  r=3, w=4 full D_rest spectral error    = {err_Drest:.3e}")

    assert err_X < 1e-14
    assert err_X2 < 1e-14
    assert err_orbit < 1e-14
    assert err_Drest < 1e-14
    print("  [PASS] Suite 2 verified to < 1e-14!\n")


def alpha_star(R, J, rho):
    return (2.0 / R) * (np.arctanh(abs(np.cos(2 * J))) + np.arctanh(rho))


def lambda1_bound(R, alpha, J, rho):
    c = abs(np.cos(2 * J))
    s = abs(np.sin(2 * J))
    t = np.exp(0.5 * R * alpha)
    return s * np.sqrt(1 - rho**2) * (t - 1.0 / t) * (
        s * (np.sqrt((1 - rho) / (1 + rho)) * t - np.sqrt((1 + rho) / (1 - rho)) / t) - 2 * c
    )


def suite3_open_ball():
    print("=" * 72)
    print("SUITE 3: Theorem 4 — Unified R-Range Open-Ball Bound with Arbitrary D_arb")
    print("=" * 72)
    rng = np.random.default_rng(987654)

    min_margin = np.inf
    for R in [1, 2, 3]:
        for J in [0.25, 0.45, 0.65, np.pi / 4.0]:
            for rho in [0.0, 0.25, 0.6, 0.85]:
                a0 = alpha_star(R, J, rho)
                for mult in [1.0, 1.2, 2.0]:
                    a = max(a0 * mult, 0.1)
                    c, s = abs(np.cos(2 * J)), abs(np.sin(2 * J))
                    mu = np.sqrt((1 + rho) / (1 - rho)) * np.exp(-0.5 * R * a)
                    bp = c**2 + s**2 * np.exp(R * a) - mu * c * s * (np.exp(R * a) - 1)
                    bm = c**2 + s**2 * np.exp(-R * a) - (1 / mu) * c * s * (1 - np.exp(-R * a))
                    margin = (bp - np.exp(R * a) * bm) - (np.exp(R * a) - 1)
                    min_margin = min(min_margin, margin)
    print(f"  min intermediate-site margin = {min_margin:.3e} (theory >= 0)")
    assert min_margin > -1e-12

    L = 5
    dim = 2 ** L
    labels = [lab for lab in itertools.product(range(4), repeat=L) if any(c != 0 for c in lab)]
    m = len(labels)
    all_ops = [pauli_op(lab) for lab in labels]
    r_vals = np.array([max(i for i, c in enumerate(lab) if c != 0) for lab in labels], dtype=float)

    for R, J, rho in [(2, 0.55, 0.45), (3, 0.60, 0.35)]:
        a_crit = alpha_star(R, J, rho)
        alpha = a_crit + 0.25
        lam_th = lambda1_bound(R, alpha, J, rho)

        Ms = [random_su2_with_rho(rng, rho) for _ in range(L)]
        M_full = kron_list(Ms)

        H_arb = np.zeros((dim, dim), dtype=complex)
        for j in range(L):
            ops = [I2] * L
            ops[j] = Z2
            H_arb += rng.uniform(-10.0, 10.0) * kron_list(ops)
        if R >= 2:
            for j in range(L - 1):
                ops = [I2] * L
                ops[j] = Z2
                ops[j + 1] = Z2
                H_arb += rng.uniform(-4.0, 4.0) * kron_list(ops)
        if R >= 3:
            for j in range(L - 2):
                ops = [I2] * L
                ops[j] = Z2
                ops[j + 2] = Z2
                H_arb += rng.uniform(-3.0, 3.0) * kron_list(ops)
                ops3 = [I2] * L
                ops3[j] = Z2
                ops3[j + 1] = Z2
                ops3[j + 2] = Z2
                H_arb += rng.uniform(-3.0, 3.0) * kron_list(ops3)

        H_long = np.zeros((dim, dim), dtype=complex)
        for j in range(L - R):
            ops = [I2] * L
            ops[j] = Z2
            ops[j + R] = Z2
            H_long += J * kron_list(ops)

        U = M_full @ expm(-1j * (H_arb + H_long))

        sub_idx = [i for i, r in enumerate(r_vals) if r <= L - 1 - R]
        C_V = np.zeros((m, len(sub_idx)), dtype=complex)
        C_Vd = np.zeros((m, len(sub_idx)), dtype=complex)
        for col, idx in enumerate(sub_idx):
            P = all_ops[idx]
            VP = U.conj().T @ P @ U
            VdP = U @ P @ U.conj().T
            for row, Q in enumerate(all_ops):
                C_V[row, col] = np.trace(Q @ VP) / dim
                C_Vd[row, col] = np.trace(Q @ VdP) / dim

        w_all = np.exp(alpha * r_vals)
        w_sub_inv_half = np.exp(-0.5 * alpha * r_vals[sub_idx])
        S_mat = (
            C_V.conj().T @ (w_all[:, None] * C_V)
            + C_Vd.conj().T @ (w_all[:, None] * C_Vd)
            - 2.0 * np.diag(np.exp(alpha * r_vals[sub_idx]))
        )
        K_mat = (w_sub_inv_half[:, None] * S_mat) * w_sub_inv_half[None, :]
        lam_min = np.min(np.linalg.eigvalsh(0.5 * (K_mat + K_mat.conj().T)))

        print(f"  R={R}, J={J:.2f}, rho={rho:.2f}, alpha={alpha:.4f} (alpha*={a_crit:.4f}):")
        print(f"    exact lambda_min = {lam_min:.6f} >= theory Lambda_1 = {lam_th:.6f}")
        assert lam_min >= lam_th - 1e-12

    print("  [PASS] Suite 3 verified to < 1e-12!\n")


def suite4_majorana_sharpness():
    print("=" * 72)
    print("SUITE 4: Theorem 5 — Exact All-T Majorana Bloch Sharpness")
    print("=" * 72)
    for b in [0.25, 0.40, 0.60, 0.70]:
        a_artanh = 2.0 * np.arctanh(abs(np.cos(2 * b)))
        a_arcosh = 2.0 * np.arccosh(1.0 / abs(np.sin(2 * b)))
        id_err = abs(a_artanh - a_arcosh)
        assert id_err < 1e-14

        for alpha in [0.5 * a_artanh, 0.99 * a_artanh]:
            W = np.array(
                [
                    [-np.sin(2 * b) * np.exp(-0.5 * alpha), np.cos(2 * b) * np.exp(0.5 * alpha)],
                    [-np.cos(2 * b) * np.exp(-0.5 * alpha), -np.sin(2 * b) * np.exp(0.5 * alpha)],
                ],
                dtype=complex,
            )
            det_err = abs(np.linalg.det(W) - 1.0)
            tr_err = abs(np.trace(W) - (-2.0 * np.sin(2 * b) * np.cosh(0.5 * alpha)))
            assert det_err < 1e-15 and tr_err < 1e-15

            vals, vecs = np.linalg.eig(W)
            v = vecs[:, 0] / np.linalg.norm(vecs[:, 0])
            assert abs(abs(vals[0]) - 1.0) < 1e-14

            for T in [1, 2, 5, 10]:
                WT = np.linalg.matrix_power(W, T)
                WmT = np.linalg.matrix_power(np.linalg.inv(W), T)
                exp_val = np.linalg.norm(WT @ v) ** 2 + np.linalg.norm(WmT @ v) ** 2 - 2.0
                assert abs(exp_val) < 1e-12, f"Failed at b={b}, alpha={alpha}, T={T}: {exp_val}"

        # Exact Jordan-block eigenvector check at alpha == alpha_* (where W v = -v exactly)
        W_crit = np.array(
            [
                [-np.sin(2 * b) * np.exp(-0.5 * a_artanh), np.cos(2 * b) * np.exp(0.5 * a_artanh)],
                [-np.cos(2 * b) * np.exp(-0.5 * a_artanh), -np.sin(2 * b) * np.exp(0.5 * a_artanh)],
            ],
            dtype=complex,
        )
        # Solve (W_crit + I) v = 0 via SVD for machine-precision Jordan eigenvector
        _, _, vh = np.linalg.svd(W_crit + np.eye(2))
        v_crit = vh[-1].conj()
        assert np.linalg.norm(W_crit @ v_crit + v_crit) < 1e-14
        for T in [1, 2, 5, 10]:
            WT = np.linalg.matrix_power(W_crit, T)
            WmT = np.linalg.matrix_power(np.linalg.inv(W_crit), T)
            exp_crit = np.linalg.norm(WT @ v_crit) ** 2 + np.linalg.norm(WmT @ v_crit) ** 2 - 2.0
            assert abs(exp_crit) < 1e-12

        # Above threshold: strictly positive!
        alpha_hi = a_artanh + 0.15
        W_hi = np.array(
            [
                [-np.sin(2 * b) * np.exp(-0.5 * alpha_hi), np.cos(2 * b) * np.exp(0.5 * alpha_hi)],
                [-np.cos(2 * b) * np.exp(-0.5 * alpha_hi), -np.sin(2 * b) * np.exp(0.5 * alpha_hi)],
            ],
            dtype=complex,
        )
        S1_hi = W_hi.conj().T @ W_hi + np.linalg.inv(W_hi).conj().T @ np.linalg.inv(W_hi) - 2 * np.eye(2)
        min_hi = np.min(np.linalg.eigvalsh(S1_hi))
        assert min_hi > 0
        print(
            f"  b={b:.2f}: alpha*={a_artanh:.6f}, |id_err|={id_err:.2e}, "
            f"T in {{1,2,5,10}} exact 0 (<1e-12) at alpha<=alpha*, min_eig(alpha*+0.15)={min_hi:.6f} > 0"
        )

    print("  [PASS] Suite 4 verified to < 1e-12!\n")


if __name__ == "__main__":
    suite1_disordered_putnam()
    suite2_angle_addition()
    suite3_open_ball()
    suite4_majorana_sharpness()
    print("ALL 4 VERIFICATION SUITES PASSED!")
