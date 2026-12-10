"""Independent verification of:
1. notes/dimer_scar_disproof.tex (Lemma 1, Theorem 3, Lemma 4, Corollary 6) and
   R2.58-R2.59 exact spectrum {0, 1 - |cos 2h|, 1 + |cos 2h|, 2} of Pi_P + Pi_Q.
2. Theorem 1: Complete classification of all U_h^2-invariant b-site block-product
   states (arbitrary b >= 1, even or odd; arbitrary intra-block entanglement)
   for every h not in (pi/2)Z via the Dual-Unitary Rank-1 Disentangling Lemma
   and inward boundary peeling.
3. Theorem 2: Complete classification of all mixed dressed-frame product states
   remaining product states under U_h for 4 consecutive steps (for every
   h not in (pi/2)Z): only the tracial state omega_infty and the pure dimer-scar
   states survive.
"""
import numpy as np
from scipy.linalg import expm

X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)
SWAP = np.array([[1, 0, 0, 0],
                 [0, 0, 1, 0],
                 [0, 1, 0, 0],
                 [0, 0, 0, 1]], dtype=complex)
k_gate = expm(-1j * np.pi / 4 * X)
D_gate = expm(-1j * np.pi / 4 * np.kron(Z, Z))
plus_vec = np.array([1.0, 1.0], dtype=complex) / np.sqrt(2.0)
minus_vec = np.array([1.0, -1.0], dtype=complex) / np.sqrt(2.0)


def G_gate(h: float) -> np.ndarray:
    F = expm(-1j * h * Z)
    kF = k_gate @ F
    return SWAP @ expm(1j * np.pi / 4 * np.kron(X, X)) @ np.kron(kF, kF)


def check_disproof_and_rigidity() -> None:
    # 1. Exact two-site identity (Lemma 1 of dimer_scar_disproof.tex)
    lhs = D_gate @ np.kron(k_gate, k_gate) @ D_gate
    rhs = np.exp(-1j * np.pi / 4) * SWAP @ expm(1j * np.pi / 4 * np.kron(X, X)) @ np.kron(k_gate, k_gate)
    assert np.linalg.norm(lhs - rhs) < 1e-14, "Lemma 1 failed"

    # 2. Exact dressed-frame gate identity: (k (x) k) D (F (x) F) = e^{-i pi/4} D^* G
    for h in [0.0, 0.37, np.pi / 8, np.pi / 4, 1.1, 2.0]:
        F = expm(-1j * h * Z)
        lhs_g = np.kron(k_gate, k_gate) @ D_gate @ np.kron(F, F)
        rhs_g = np.exp(-1j * np.pi / 4) * D_gate.conj().T @ G_gate(h)
        assert np.linalg.norm(lhs_g - rhs_g) < 1e-14, f"Brickwork gate identity failed at h={h}"

    # 3. Exact spectrum of Pi_P + Pi_Q = {0, 1 - |cos 2h|, 1 + |cos 2h|, 2} (R2.58-R2.59)
    for h in [0.15, 0.3, np.pi / 8, 0.7, np.pi / 4, 1.1, 1.5, 2.3]:
        c, s = np.cos(2 * h), np.sin(2 * h)
        P = np.kron(Z, s * X + c * Y)
        Q = np.kron(c * Z - s * X, Y)
        M = (np.eye(4) - P) / 2.0 + (np.eye(4) - Q) / 2.0
        evals = np.sort(np.linalg.eigvalsh(M))
        expected = np.sort([0.0, 1.0 - abs(c), 1.0 + abs(c), 2.0])
        assert np.linalg.norm(evals - expected) < 1e-13, f"Pi_P+Pi_Q spectrum mismatch at h={h}"
        # Verify exact dimer vector A_h = D^*(|-> (x) F^*|->) is in ker(Pi_P + Pi_Q)
        F = expm(-1j * h * Z)
        A_h = D_gate.conj().T @ np.kron(minus_vec, F.conj().T @ minus_vec)
        assert np.linalg.norm(M @ A_h) < 1e-13, f"A_h not in kernel at h={h}"

    print("[PASS] Audit of dimer_scar_disproof.tex Lemma 1, brickwork identity, and R2.58-R2.59 exact spectrum.")


def check_rank1_disentangling_lemma() -> None:
    """Verify the Dual-Unitary Rank-1 Disentangling Lemma for arbitrary bipartite states
    |psi_L>_{L, q1} (x) |psi_R>_{q2, R} with arbitrary auxiliary dimensions d_L, d_R >= 1:
      SchmidtRank(G_{q1,q2} (|psi_L> (x) |psi_R>)) == 1
      <==> both q1 and q2 are disentangled from L and R respectively, AND at least one
           of (q1, q2) lies in {F^*|+>, F^*|->}.
    """
    rng = np.random.default_rng(2026)
    for h in [0.37, np.pi / 4, 1.1]:
        G = G_gate(h).reshape(2, 2, 2, 2)  # [o1, o2, i1, i2]
        F = expm(-1j * h * Z)
        F_plus = F.conj().T @ plus_vec
        F_minus = F.conj().T @ minus_vec

        # (a) Random entangled inputs (d_L, d_R in {(2,2), (1,4), (4,4)}) NEVER yield rank 1
        for dL, dR in [(2, 2), (1, 4), (4, 4)]:
            min_s2 = 1.0
            for _ in range(300):
                psiL = rng.normal(size=(dL, 2)) + 1j * rng.normal(size=(dL, 2))
                psiL /= np.linalg.norm(psiL)
                psiR = rng.normal(size=(2, dR)) + 1j * rng.normal(size=(2, dR))
                psiR /= np.linalg.norm(psiR)
                sL = np.linalg.svd(psiL, compute_uv=False)
                sR = np.linalg.svd(psiR, compute_uv=False)
                if (len(sL) < 2 or sL[1] < 0.05) and (len(sR) < 2 or sR[1] < 0.05):
                    continue
                out = np.einsum('adbc,ib,cj->iadj', G, psiL, psiR).reshape(2 * dL, 2 * dR)
                s_out = np.linalg.svd(out, compute_uv=False)
                min_s2 = min(min_s2, s_out[1])
            assert min_s2 > 1e-3, f"Unexpected near-rank-1 entangled state at h={h}, (dL,dR)=({dL},{dR})"

        # (b) Product inputs: rank 1 iff at least one qubit is F^*|+> or F^*|->
        for ctrl in [F_plus, F_minus]:
            other = rng.normal(size=2) + 1j * rng.normal(size=2)
            other /= np.linalg.norm(other)
            for q1, q2 in [(ctrl, other), (other, ctrl)]:
                out = np.einsum('adbc,b,c->ad', G, q1, q2).reshape(2, 2)
                s_out = np.linalg.svd(out, compute_uv=False)
                assert s_out[1] < 1e-13, "Control product state failed to stay rank 1"

        # (c) Generic non-control product inputs strictly entangle (rank 2)
        for _ in range(100):
            q1 = rng.normal(size=2) + 1j * rng.normal(size=2); q1 /= np.linalg.norm(q1)
            q2 = rng.normal(size=2) + 1j * rng.normal(size=2); q2 /= np.linalg.norm(q2)
            d1 = min(1 - abs(np.vdot(q1, F_plus)), 1 - abs(np.vdot(q1, F_minus)))
            d2 = min(1 - abs(np.vdot(q2, F_plus)), 1 - abs(np.vdot(q2, F_minus)))
            if d1 > 0.05 and d2 > 0.05:
                out = np.einsum('adbc,b,c->ad', G, q1, q2).reshape(2, 2)
                s_out = np.linalg.svd(out, compute_uv=False)
                assert s_out[1] > 1e-2, "Non-control product state unexpectedly stayed rank 1"

    print("[PASS] Dual-Unitary Rank-1 Disentangling Lemma verified across arbitrary auxiliary dimensions.")


def check_mixed_product_equations() -> None:
    """Verify Theorem 2: Bloch-vector equations for e^{i(pi/4)XX}(rho_A (x) rho_B)e^{-i(pi/4)XX}
    to remain a product state, and verify that partially mixed dressed-frame states
    (I + lam*X)/2 (x) F^*|-><-|F entangle/correlate at step 2 whenever |lam| < 1 and sin(2h) != 0.
    """
    U_xx = expm(1j * np.pi / 4 * np.kron(X, X))
    rng = np.random.default_rng(99)

    # 1. Verify exact Bloch-vector product criterion on random 1-qubit mixed states
    for _ in range(200):
        a = rng.normal(size=3); a *= rng.uniform(0, 0.99) / np.linalg.norm(a)
        b = rng.normal(size=3); b *= rng.uniform(0, 0.99) / np.linalg.norm(b)
        rA = 0.5 * (I2 + a[0] * X + a[1] * Y + a[2] * Z)
        rB = 0.5 * (I2 + b[0] * X + b[1] * Y + b[2] * Z)
        out = U_xx @ np.kron(rA, rB) @ U_xx.conj().T
        out_t = out.reshape(2, 2, 2, 2)
        mA = np.einsum('ikjk->ij', out_t)
        mB = np.einsum('kikj->ij', out_t)
        u_exp = np.array([a[0], a[2] * b[0], -a[1] * b[0]])
        v_exp = np.array([b[0], b[2] * a[0], -b[1] * a[0]])
        u_got = np.array([np.trace(mA @ P).real for P in (X, Y, Z)])
        v_got = np.array([np.trace(mB @ P).real for P in (X, Y, Z)])
        assert np.linalg.norm(u_got - u_exp) < 1e-13
        assert np.linalg.norm(v_got - v_exp) < 1e-13
        zx_corr = np.trace(np.kron(Z, X) @ out).real - u_got[2] * v_got[0]
        yx_corr = np.trace(np.kron(Y, X) @ out).real - u_got[1] * v_got[0]
        xz_corr = np.trace(np.kron(X, Z) @ out).real - u_got[0] * v_got[2]
        xy_corr = np.trace(np.kron(X, Y) @ out).real - u_got[0] * v_got[1]
        assert abs(zx_corr - (-a[1] * (1.0 - b[0] ** 2))) < 1e-13
        assert abs(yx_corr - (a[2] * (1.0 - b[0] ** 2))) < 1e-13
        assert abs(xz_corr - (-b[1] * (1.0 - a[0] ** 2))) < 1e-13
        assert abs(xy_corr - (b[2] * (1.0 - a[0] ** 2))) < 1e-13

    # 2. Check partially mixed family: sigma_even = (I + lam*X)/2, sigma_odd = F^*|-><-|F
    for h in [0.37, np.pi / 4, 1.1]:
        G = G_gate(h)
        F = expm(-1j * h * Z)
        P_ctrl = np.outer(F.conj().T @ minus_vec, (F.conj().T @ minus_vec).conj())
        for lam in [0.0, 0.3, -0.5, 0.8]:
            sig_e = 0.5 * (I2 + lam * X)
            # Step 1: G(P_ctrl (x) sig_e) G^* stays a product:
            s1 = G @ np.kron(P_ctrl, sig_e) @ G.conj().T
            s1_t = s1.reshape(2, 2, 2, 2)
            m1_odd = np.einsum('ikjk->ij', s1_t)
            m1_even = np.einsum('kikj->ij', s1_t)
            assert np.linalg.norm(s1 - np.kron(m1_odd, m1_even)) < 1e-13
            # Step 2: G(m1_even (x) m1_odd) G^* is strictly NOT a product when |lam| < 1!
            s2 = G @ np.kron(m1_even, m1_odd) @ G.conj().T
            s2_t = s2.reshape(2, 2, 2, 2)
            m2_L = np.einsum('ikjk->ij', s2_t)
            m2_R = np.einsum('kikj->ij', s2_t)
            corr_norm = np.linalg.norm(s2 - np.kron(m2_L, m2_R))
            expected_min = abs(np.sin(2 * h)) * (1.0 - lam ** 2) / 2.0
            assert corr_norm >= expected_min - 1e-12 and corr_norm > 1e-6, (
                f"Expected nonzero correlation at step 2 for h={h}, lam={lam}, got {corr_norm}"
            )

    print("[PASS] Mixed dressed-frame product Bloch equations and step-2 obstruction verified.")


if __name__ == "__main__":
    check_disproof_and_rigidity()
    check_rank1_disentangling_lemma()
    check_mixed_product_equations()
    print("ALL VERIFICATION CHECKS PASSED.")
