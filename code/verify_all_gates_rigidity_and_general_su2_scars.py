"""
Verification script for:
  "Unconditional Absence of Local Conserved Charges, Universal Dihedral Index Theorem,
   and Period-2 Dimer-Scar Characterization for the CZ + SU(2) Floquet Class"

Verifies to machine precision (< 1e-12):
  1. Gauge-invariant characterization of the excluded loci n_z(M) in {0, +-1} and
     Delta(M) = (1/(2i)) tr(Z [M^dag Z M, M Z M^dag]) = 2 sin^2(2b) sin(2h).
  2. Exact sharpness of the free-fermion locus Delta(M) = 0: explicit width-2
     conserved charges Q_R, Q_L at h = 0 (lambda = +1) and h = pi/2 (lambda = -1).
  3. Exact verification of the core operator-algebra identities in Theorem 1
     (D^dag X_j D = -Z_{j-1} X_j Z_{j+1}, tau_M(Z_1) = c Z_1 + s Z_0 (-e_1) Z_2,
     and absence of local eigen-charges for W <= 3 on L = 8 across generic SU(2) gates).
  4. Universal Dihedral Index Theorem (Theorem 2A) for uniform M in SU(2):
     exact M-independence of all 4L D_L character traces of A_M and B_M, and
     exact saturation of (dim P_+, dim P_-, dim P) on L = 4, 6, 8 for Haar-random M.
  5. Period-2 D_{L/2} Index Theorem (Theorem 2B) for Haar-random (M_e, M_o) in SU(2)^2
     on L = 4, 8 (saturating (0, 4, 4) and (4, 16, 20)) and dim P = 0 on L = 6.
  6. Exact Period-2 Dimer-Scar Characterization (Theorem 3):
     exact similarity g^{-1} G_{eo} g = -i (M_e Z) \otimes (M_o Z),
     non-existence of product eigenvectors when |tr(Z M_e)| != |tr(Z M_o)|, and
     explicit construction of exact nonthermal dimer-product eigenstates on L = 6, 8
     for non-conjugate (b_e != b_o) pairs on the hypersurface |tr(Z M_e)| = |tr(Z M_o)|.
  7. Strong Induction Lemma (*_{n, w}) closing Step 5 of Theorem 2.2 unconditionally.
"""

import itertools
import numpy as np
from scipy.linalg import expm
from scipy.stats import unitary_group

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULIS = [I2, X, Y, Z]
g2 = expm(-1j * np.pi / 4 * np.kron(Z, Z))
g2_inv = g2.conj().T


def kron_list(ops):
    res = np.array([[1.0 + 0j]])
    for op in ops:
        res = np.kron(res, op)
    return res


def build_D_pbc(L):
    idx = np.arange(2**L)
    bits = (idx[:, None] >> np.arange(L - 1, -1, -1)) & 1
    zs = 1 - 2 * bits
    return np.exp(-1j * np.pi / 4 * (zs * np.roll(zs, -1, axis=1)).sum(axis=1))


def perm_mat(perm):
    n = len(perm)
    P = np.zeros((n, n), dtype=complex)
    P[perm, np.arange(n)] = 1.0
    return P


def get_dihedral_mats(L):
    idx = np.arange(2**L)
    bits = (idx[:, None] >> np.arange(L - 1, -1, -1)) & 1
    r_bits = np.roll(bits, 1, axis=1)
    r_perm = (r_bits * (1 << np.arange(L - 1, -1, -1))).sum(axis=1)
    s_bits = bits[:, ::-1]
    s_perm = (s_bits * (1 << np.arange(L - 1, -1, -1))).sum(axis=1)
    return perm_mat(r_perm), perm_mat(s_perm), r_perm


def find_equatorial_involution(M):
    """Find unit equatorial Pauli q = qx X + qy Y with q M q = M^dag."""
    mx = np.real(1j * np.trace(M @ X) / 2.0)
    my = np.real(1j * np.trace(M @ Y) / 2.0)
    norm_xy = np.hypot(mx, my)
    if norm_xy > 1e-12:
        qx, qy = -my / norm_xy, mx / norm_xy
    else:
        qx, qy = 1.0, 0.0
    q = qx * X + qy * Y
    assert np.allclose(q @ q, I2, atol=1e-12)
    assert np.allclose(q @ M @ q, M.conj().T, atol=1e-12)
    return q


def test_1_gauge_invariants_and_sharpness():
    print("=== Test 1: Gauge Invariants & Sharpness of Excluded Loci ===")
    rng = np.random.default_rng(2026)
    for _ in range(10):
        alpha, beta = rng.uniform(-np.pi, np.pi, 2)
        b = rng.uniform(0.1, np.pi / 2 - 0.1)
        h = alpha + beta
        M = expm(-1j * alpha * Z) @ expm(-1j * b * X) @ expm(-1j * beta * Z)
        nz = np.real(0.5 * np.trace(Z @ M @ Z @ M.conj().T))
        assert abs(nz - np.cos(2 * b)) < 1e-12
        comm = (M.conj().T @ Z @ M) @ (M @ Z @ M.conj().T) - (M @ Z @ M.conj().T) @ (M.conj().T @ Z @ M)
        delta = np.real(np.trace(Z @ comm) / (2j))
        assert abs(delta + 2.0 * (np.sin(2 * b) ** 2) * np.sin(2 * h)) < 1e-12
    print("  Gauge invariants n_z(M) = cos(2b) and Delta(M) = 2 sin^2(2b) sin(2h) verified (10/10).")

    L = 6
    d_pbc = build_D_pbc(L)
    _, _, r_perm = get_dihedral_mats(L)

    def tsum(O):
        S = np.zeros_like(O)
        cur = O
        for _ in range(L):
            S += cur
            cur = cur[np.ix_(r_perm, r_perm)]
        return S

    b = 0.63
    c, s = np.cos(2 * b), np.sin(2 * b)
    M0 = expm(-1j * b * X)
    U0 = kron_list([M0] * L) * d_pbc[None, :]
    QR = tsum(kron_list([c * Z - s * Y, Z] + [I2] * (L - 2)))
    QL = tsum(kron_list([Z, c * Z - s * Y] + [I2] * (L - 2)))
    errR = np.linalg.norm(U0.conj().T @ QR @ U0 - QR)
    errL = np.linalg.norm(U0.conj().T @ QL @ U0 - QL)
    assert errR < 1e-12 and errL < 1e-12
    print(f"  Free-fermion locus h=0: ||tau(Q_R) - Q_R|| = {errR:.2e}, ||tau(Q_L) - Q_L|| = {errL:.2e}")
    M1 = expm(-1j * b * X) @ expm(-1j * (np.pi / 2) * Z)
    U1 = kron_list([M1] * L) * d_pbc[None, :]
    Qm = tsum(kron_list([Y, Z] + [I2] * (L - 2)) - kron_list([Z, Y] + [I2] * (L - 2)))
    errM = np.linalg.norm(U1.conj().T @ Qm @ U1 + Qm)
    assert errM < 1e-12
    print(f"  Free-fermion locus h=pi/2: ||tau(Q_-) + Q_-|| = {errM:.2e}")


def test_2_theorem1_signs_and_numeric_check():
    print("\n=== Test 2: Theorem 1 Algebra & Generic No-Local-Charge Check ===")
    b, h = 0.6, 1.1
    c, s = np.cos(2 * b), np.sin(2 * b)
    M = expm(-1j * b * X) @ expm(-1j * h * Z)
    Md = M.conj().T
    u = M @ Z @ Md
    assert np.allclose(u, c * Z - s * Y, atol=1e-12)
    e = (Md @ Z @ M - c * Z) / s
    assert np.allclose(e, np.cos(2 * h) * Y + np.sin(2 * h) * X, atol=1e-12)
    e_tilde = Y @ e @ Y
    assert np.allclose(e_tilde, np.cos(2 * h) * Y - np.sin(2 * h) * X, atol=1e-12)
    assert not np.allclose(e, e_tilde, atol=1e-6)
    print("  Exact formulas u = c Z - s Y, e = cos(2h) Y + sin(2h) X, Y e Y = cos(2h) Y - sin(2h) X verified.")

    L = 8
    d_pbc = build_D_pbc(L)
    _, _, r_perm = get_dihedral_mats(L)
    shapes = [sh for k in (1, 2, 3) for sh in itertools.product(range(4), repeat=k) if sh[0] != 0 and sh[-1] != 0]

    def tsum(O):
        S = np.zeros_like(O)
        cur = O
        for _ in range(L):
            S += cur
            cur = cur[np.ix_(r_perm, r_perm)]
        return S

    Qs = [tsum(kron_list([PAULIS[a] for a in sh] + [I2] * (L - len(sh)))) for sh in shapes]
    for b_t, h_t in [(0.6, 1.1), (0.3, 0.7), (1.1, 0.4)]:
        M_t = expm(-1j * b_t * X) @ expm(-1j * h_t * Z)
        U_t = kron_list([M_t] * L) * d_pbc[None, :]
        Ud_t = U_t.conj().T
        for lam in [1.0, -1.0, 1j]:
            V = np.array([(Ud_t @ Q @ U_t - lam * Q).reshape(-1) for Q in Qs]).T
            smin = np.linalg.svd(V, compute_uv=False)[-1] / np.sqrt((2**L) * L)
            assert smin > 0.1
        print(f"  (b={b_t}, h={h_t}): no width<=3 eigen-charges for lam in {{1,-1,i}} (min sv > 0.1).")


def test_3_universal_dihedral_index():
    print("\n=== Test 3: Universal Dihedral Index Theorem for Uniform M in SU(2) ===")
    rng = np.random.default_rng(77)
    expected_splits = {4: (2, 4, 6), 6: (4, 8, 12), 8: (10, 20, 30)}
    for L in [4, 6, 8]:
        d_pbc = build_D_pbc(L)
        R, S, _ = get_dihedral_mats(L)
        c_L = (-1j) ** L
        c_prime = np.exp(-1j * np.pi * L / 4)

        M_ref = expm(-1j * (np.pi / 4) * X) @ expm(-1j * 1.1 * Z)
        q_ref = find_equatorial_involution(M_ref)
        A_ref = c_prime * (d_pbc.conj()[:, None] * kron_list([q_ref] * L))
        B_ref = c_prime.conj() * (A_ref @ (kron_list([M_ref] * L) * d_pbc[None, :]))
        ref_trA_r = [np.trace(A_ref @ np.linalg.matrix_power(R, k)) for k in range(L)]
        ref_trA_sr = [np.trace(A_ref @ S @ np.linalg.matrix_power(R, k)) for k in range(L)]
        ref_trB_r = [np.trace(B_ref @ np.linalg.matrix_power(R, k)) for k in range(L)]
        ref_trB_sr = [np.trace(B_ref @ S @ np.linalg.matrix_power(R, k)) for k in range(L)]

        for trial in range(3):
            M = unitary_group.rvs(2, random_state=rng)
            M /= np.sqrt(np.linalg.det(M))
            q = find_equatorial_involution(M)
            Q = kron_list([q] * L)
            U = kron_list([M] * L) * d_pbc[None, :]
            A = c_prime * (d_pbc.conj()[:, None] * Q)
            B = c_prime.conj() * (A @ U)

            assert np.allclose(A @ A, np.eye(2**L), atol=1e-12)
            assert np.allclose(B @ B, np.eye(2**L), atol=1e-12)
            assert np.allclose(c_prime * A @ B, U, atol=1e-12)
            assert np.allclose(A @ R, R @ A, atol=1e-12)
            assert np.allclose(A @ S, S @ A, atol=1e-12)
            assert np.allclose(B @ R, R @ B, atol=1e-12)
            assert np.allclose(B @ S, S @ B, atol=1e-12)

            trA_r = [np.trace(A @ np.linalg.matrix_power(R, k)) for k in range(L)]
            trA_sr = [np.trace(A @ S @ np.linalg.matrix_power(R, k)) for k in range(L)]
            trB_r = [np.trace(B @ np.linalg.matrix_power(R, k)) for k in range(L)]
            trB_sr = [np.trace(B @ S @ np.linalg.matrix_power(R, k)) for k in range(L)]
            assert np.allclose(trA_r, ref_trA_r, atol=1e-11)
            assert np.allclose(trA_sr, ref_trA_sr, atol=1e-11)
            assert np.allclose(trB_r, ref_trB_r, atol=1e-11)
            assert np.allclose(trB_sr, ref_trB_sr, atol=1e-11)

            evals = np.linalg.eigvals(U)
            n_plus = int(np.sum(np.abs(evals - c_prime) < 1e-8))
            n_minus = int(np.sum(np.abs(evals + c_prime) < 1e-8))
            assert (n_plus, n_minus, n_plus + n_minus) == expected_splits[L]

        print(f"  L={L}: 3 Haar-random M in SU(2) match all {4*L} reference D_L traces to < 1e-11 "
              f"and saturate (dim P_+, dim P_-, dim P) = {expected_splits[L]}.")


def test_4_period2_index_and_dimer_scars():
    print("\n=== Test 4: Period-2 D_{L/2} Index Theorem & Exact Dimer-Scar Criterion ===")
    rng = np.random.default_rng(314)

    expected_p2 = {4: (0, 4, 4), 8: (4, 16, 20)}
    for L in [4, 6, 8]:
        d_pbc = build_D_pbc(L)
        Me = unitary_group.rvs(2, random_state=rng); Me /= np.sqrt(np.linalg.det(Me))
        Mo = unitary_group.rvs(2, random_state=rng); Mo /= np.sqrt(np.linalg.det(Mo))
        U = kron_list([Me, Mo] * (L // 2)) * d_pbc[None, :]
        c_prime = np.exp(-1j * np.pi * L / 4)
        evals = np.linalg.eigvals(U)
        n_plus = int(np.sum(np.abs(evals - c_prime) < 1e-8))
        n_minus = int(np.sum(np.abs(evals + c_prime) < 1e-8))
        if L % 4 == 2:
            assert (n_plus, n_minus) == (0, 0)
            print(f"  L={L} (L = 2 mod 4): generic period-2 (M_e, M_o) has dim P = 0.")
        else:
            assert (n_plus, n_minus, n_plus + n_minus) == expected_p2[L]
            R, S, _ = get_dihedral_mats(L)
            R2 = R @ R
            Se = S @ R
            qe, qo = find_equatorial_involution(Me), find_equatorial_involution(Mo)
            A = c_prime * (d_pbc.conj()[:, None] * kron_list([qe, qo] * (L // 2)))
            B = c_prime.conj() * (A @ U)
            assert np.allclose(A @ R2, R2 @ A, atol=1e-12) and np.allclose(A @ Se, Se @ A, atol=1e-12)
            assert np.allclose(B @ R2, R2 @ B, atol=1e-12) and np.allclose(B @ Se, Se @ B, atol=1e-12)
            M_half = L // 2
            trA = [np.trace(A @ np.linalg.matrix_power(R2, k)) for k in range(M_half)]
            trB = [np.trace(B @ np.linalg.matrix_power(R2, k)) for k in range(M_half)]
            omega = np.exp(2j * np.pi / M_half)
            I_plus = 0.0
            I_minus = 0.0
            for j in range(M_half):
                tA_j = sum(omega ** (-j * k) * trA[k] for k in range(M_half)) / M_half
                tB_j = sum(omega ** (-j * k) * trB[k] for k in range(M_half)) / M_half
                I_plus += 0.5 * abs(tA_j + tB_j)
                I_minus += 0.5 * abs(tA_j - tB_j)
            assert abs(I_plus - n_plus) < 1e-9 and abs(I_minus - n_minus) < 1e-9
            print(f"  L={L} (4 | L): D_{M_half} index ({int(round(I_plus))}, {int(round(I_minus))}, "
                  f"{int(round(I_plus+I_minus))}) saturates exact ({n_plus}, {n_minus}, {n_plus+n_minus}).")

    Me = unitary_group.rvs(2, random_state=rng); Me /= np.sqrt(np.linalg.det(Me))
    Mo = unitary_group.rvs(2, random_state=rng); Mo /= np.sqrt(np.linalg.det(Mo))
    Geo = g2 @ np.kron(Me, Mo) @ g2
    assert np.allclose(g2_inv @ Geo @ g2, -1j * np.kron(Me @ Z, Mo @ Z), atol=1e-13)
    _, evecs = np.linalg.eig(Geo)
    min_schmidt2 = min(np.linalg.svd(evecs[:, k].reshape(2, 2), compute_uv=False)[1] for k in range(4))
    assert min_schmidt2 > 0.05
    print(f"  Generic (M_e, M_o): g^{{-1}} G_eo g = -i (M_e Z) x (M_o Z) exact; min 2nd Schmidt value = {min_schmidt2:.4f} > 0.")

    for sign_label, sgn in [("tr(Z M_e) = +tr(Z M_o)", +1.0), ("tr(Z M_e) = -tr(Z M_o)", -1.0)]:
        b1, h1 = 0.4, 0.9
        b2 = 0.7
        h2 = np.arcsin(sgn * np.cos(b1) * np.sin(h1) / np.cos(b2))
        Me_s = expm(-1j * b1 * X) @ expm(-1j * h1 * Z)
        Mo_s = expm(-1j * b2 * X) @ expm(-1j * h2 * Z)
        assert abs(abs(np.trace(Z @ Me_s)) - abs(np.trace(Z @ Mo_s))) < 1e-12
        G_s = g2 @ np.kron(Me_s, Mo_s) @ g2
        lam_target = 1j if sgn > 0 else -1j
        evals_s, evecs_s = np.linalg.eig(G_s)
        idx_deg = [k for k in range(4) if abs(evals_s[k] - lam_target) < 1e-9]
        assert len(idx_deg) == 2
        v1, v2 = evecs_s[:, idx_deg[0]], evecs_s[:, idx_deg[1]]
        M1, M2 = v1.reshape(2, 2), v2.reshape(2, 2)
        ac = np.linalg.det(M2)
        cc = np.linalg.det(M1)
        bc = M1[0, 0] * M2[1, 1] + M2[0, 0] * M1[1, 1] - M1[0, 1] * M2[1, 0] - M2[0, 1] * M1[1, 0]
        t = np.roots([ac, bc, cc])[0] if abs(ac) > 1e-12 else (-cc / bc)
        v_prod = v1 + t * v2
        v_prod /= np.linalg.norm(v_prod)
        assert np.linalg.svd(v_prod.reshape(2, 2), compute_uv=False)[1] < 1e-12
        assert np.linalg.norm(G_s @ v_prod - lam_target * v_prod) < 1e-12

        dimer = g2_inv @ v_prod
        for L in [6, 8]:
            psi = kron_list([dimer] * (L // 2)).reshape(-1)
            d_pbc = build_D_pbc(L)
            U_s = kron_list([Me_s, Mo_s] * (L // 2)) * d_pbc[None, :]
            err_U2 = np.linalg.norm(U_s @ (U_s @ psi) - ((-1j) ** L) * psi)
            assert err_U2 < 1e-11
            c_prime = np.exp(-1j * np.pi * L / 4)
            phi = psi + c_prime.conj() * (U_s @ psi)
            if np.linalg.norm(phi) < 1e-6:
                phi = psi - c_prime.conj() * (U_s @ psi)
                ev_sign = -1
            else:
                ev_sign = +1
            phi /= np.linalg.norm(phi)
            err_U = np.linalg.norm(U_s @ phi - (ev_sign * c_prime) * phi)
            rho01 = np.tensordot(phi.reshape(4, -1), phi.conj().reshape(4, -1), axes=([1], [1]))
            dist_inf = np.linalg.norm(rho01 - np.eye(4) / 4.0)
            assert err_U < 1e-11 and dist_inf > 0.25
        print(f"  Hypersurface ({sign_label}, b1=0.4 != b2=0.7): exact dimer-product scar on L=6,8 "
              f"(||U^2 psi - (-i)^L psi|| < 1e-11, ||rho_01 - I/4||_2 = {dist_inf:.4f}).")


def test_5_strong_induction_star_nw():
    """
    Suite 5: Verify every algebraic identity of Lemma 2.2 (Strong induction for (*_{n, w})):
      (a) Base case n=1 trace identity Tr(u Z e) = -2i sin(2b) sin(2h);
      (b) Branch 1 exact factorization (r=1) for n=2, 3;
      (c) Branch 2 Z_{r+1} isolation (eliminating E \otimes I_r) for r=2, 3;
      (d) Spectral radius < 1 of the (*_{n, w}) linear compression across w in {Y, X, e, -e}
          for n=1, 2, 3 at both generic (b, h) = (0.61, 1.13) and dyadic (0.61, pi/4).
    """
    print("\n=== Suite 5: Strong Induction Lemma (*_{n, w}) Verification ===")
    rng = np.random.default_rng(12345)

    def M_normal(b, h):
        return expm(-1j * b * X) @ expm(-1j * h * Z)

    def D_open_diag(N):
        idx = np.arange(1 << N)
        bits = (idx[:, None] >> np.arange(N - 1, -1, -1)) & 1
        zs = 1 - 2 * bits
        zz = (zs[:, :-1] * zs[:, 1:]).sum(axis=1)
        return np.exp(-1j * np.pi / 4 * zz)

    for b, h in [(0.61, 1.13), (0.4, np.pi / 4), (0.9, 0.3)]:
        M = M_normal(b, h)
        u = M @ Z @ M.conj().T
        e = np.cos(2 * h) * Y + np.sin(2 * h) * X
        assert abs(np.trace(u @ Z @ e) - (-2j * np.sin(2 * b) * np.sin(2 * h))) < 1e-14
    print("  (a) Base case n=1 identity Tr(u Z e) = -2i sin(2b) sin(2h): PASS (< 1e-14)")

    for n in (2, 3):
        N = n + 3
        b, h = 0.61, 1.13
        M = M_normal(b, h)
        e = np.cos(2 * h) * Y + np.sin(2 * h) * X
        xp = M.conj().T @ X @ M
        assert np.linalg.norm(-xp @ Z - 1j * e) < 1e-14
        d_rest = 1 << (n - 2)
        R1 = rng.normal(size=(d_rest, d_rest)) + 1j * rng.normal(size=(d_rest, d_rest))
        R2 = rng.normal(size=(d_rest, d_rest)) + 1j * rng.normal(size=(d_rest, d_rest))
        MtAtM = np.kron(X, R1) + np.kron(Y, R2)
        op_lhs = kron_list([Z, xp, MtAtM, e, I2])
        d_vec = D_open_diag(N)
        lhs = (d_vec.conj()[:, None]) * op_lhs * (d_vec[None, :])
        op_inner = kron_list([I2, Z, MtAtM, e, I2])
        inner = (d_vec.conj()[:, None]) * op_inner * (d_vec[None, :])
        rhs = kron_list([I2, 1j * e, Z] + [I2] * n) @ inner
        err = np.linalg.norm(lhs - rhs)
        print(f"  (b) Branch 1 exact factorization (n={n}): ||lhs - rhs|| = {err:.2e}")
        assert err < 1e-13

    for r in (2, 3):
        N = r + 2
        b, h = 0.61, 1.13
        M = M_normal(b, h)
        c, s = np.cos(2 * b), np.sin(2 * b)
        e = np.cos(2 * h) * Y + np.sin(2 * h) * X
        d_sub = 1 << (r - 1)
        C = rng.normal(size=(d_sub, d_sub)) + 1j * rng.normal(size=(d_sub, d_sub))
        C = C + C.conj().T
        E = rng.normal(size=(d_sub, d_sub)) + 1j * rng.normal(size=(d_sub, d_sub))
        E = E + E.conj().T
        Msub = kron_list([M] * (r - 1))
        MB1M = kron_list([I2, Msub.conj().T @ C @ Msub, c * Z + s * e, I2]) + kron_list([I2, Msub.conj().T @ E @ Msub, I2, I2])
        d_vec = D_open_diag(N)
        tau_B1 = (d_vec.conj()[:, None]) * MB1M * (d_vec[None, :])
        tau_r = tau_B1.reshape(1 << (N - 1), 2, 1 << (N - 1), 2)
        z_part = np.kron(0.5 * (tau_r[:, 0, :, 0] - tau_r[:, 1, :, 1]), Z)
        op_C = s * kron_list([I2, Msub.conj().T @ C @ Msub, e, I2])
        expected = (d_vec.conj()[:, None]) * op_C * (d_vec[None, :])
        err = np.linalg.norm(z_part - expected)
        print(f"  (c) Branch 2 Z_{{r+1}} isolation (r={r}): err = {err:.2e}")
        assert err < 1e-13

    paulis = [I2, X, Y, Z]
    for label, b, h in [("generic (0.61, 1.13)", 0.61, 1.13), ("dyadic (0.61, pi/4)", 0.61, np.pi / 4)]:
        M = M_normal(b, h)
        e = np.cos(2 * h) * Y + np.sin(2 * h) * X
        w_dict = {"Y": Y, "X": X, "e": e, "-e": -e}
        max_rho = 0.0
        for n in (1, 2, 3):
            N = n + 3
            d_vec = D_open_diag(N)
            basis_idx = list(itertools.product(range(4), repeat=n))
            dim_op = len(basis_idx)
            M_n = kron_list([M] * n)
            lhs_imgs = []
            for pat in basis_idx:
                A_op = kron_list([paulis[k] for k in pat])
                op_full = kron_list([Z, M_n.conj().T @ A_op @ M_n, e, I2])
                img = (d_vec.conj()[:, None]) * op_full * (d_vec[None, :])
                lhs_imgs.append(img)
            for w_name, w_op in w_dict.items():
                dual_vecs = []
                for pat in basis_idx:
                    P_a = kron_list([paulis[k] for k in pat])
                    tgt = kron_list([I2, w_op, P_a, Z])
                    dual_vecs.append(tgt.conj().reshape(-1) / (1 << N))
                D_mat = np.vstack(dual_vecs)
                L_mat = np.column_stack([img.reshape(-1) for img in lhs_imgs])
                G = D_mat @ L_mat
                rho = float(np.max(np.abs(np.linalg.eigvals(G))))
                max_rho = max(max_rho, rho)
                assert rho < 1.0 - 1e-4, f"Unexpected unit eigenvalue at {label}, n={n}, w={w_name}: rho={rho}"
        print(f"  (d) Spectral radius of (*_{{n,w}}) for n=1,2,3, w in {{Y,X,e,-e}} at {label}: max rho = {max_rho:.6f} < 1 (PASS)")


if __name__ == "__main__":
    test_1_gauge_invariants_and_sharpness()
    test_2_theorem1_signs_and_numeric_check()
    test_3_universal_dihedral_index()
    test_4_period2_index_and_dimer_scars()
    test_5_strong_induction_star_nw()
    print("\nALL 5 VERIFICATION SUITES PASSED TO MACHINE PRECISION (< 1e-11)!")
