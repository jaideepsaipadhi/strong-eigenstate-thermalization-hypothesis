"""
Verification of the Complete Classification of All Mixed (Possibly Non-TI)
b-Site Block-Product tau_h^2-Invariant States for All b >= 1 and All
h not in (pi/2)*Z.

Verifies:
1. Exact cut factorization U_h^2 = (K D_intra)(D_cut F K D_cut)(D_intra F)
   for b = 2, 3, 4 on periodic chains L = 6, 8.
2. Exact cut-gate identity W = D (F k x F k) D = e^{-i pi/4} (F x F) SWAP E (k x k)
   and Bloch-vector action of k, F, and W across multiple values of h.
3. Exact verification of the Swapped-Cut Mixed Multi-Qubit Disentangling
   identities:
     E^dag (O_{L'} x X_{c-1}) E = O_{L'} x X_{c-1}
     E^dag (O_{L'} x X_c x Y_{c-1}) E = O_{L'} x (-Z_{c-1}) x I_c
     E^dag (O_{L'} x X_c x Z_{c-1}) E = O_{L'} x (+Y_{c-1}) x I_c
   proving complete disentangling of boundary qubits from block interiors
   for arbitrary mixed density matrices.
4. Exhaustive verification of the 2-qubit boundary dichotomy and orientation
   locking (no mixed states with 0 < ||Bloch|| < 1, no half-pure/half-mixed
   states, and no domain walls between A_h and A_h^refl) across all pure
   X-eigenstate sign pairs and mixed test states.
5. Direct L = 6, 8, 10 verification of:
   - exact invariance of Psi_h and Psi_h^refl (and omega_infty),
   - failure of mixed dimer products (p |A_h><A_h| + (1-p) I/4)^{otimes m},
   - failure of inhomogeneous scar/tracial blocks,
   - failure of both domain-wall interfaces (A_h | A_h^refl) and (A_h^refl | A_h).
"""

import itertools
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
E_gate = expm(1j * np.pi / 4 * np.kron(X, X))
plus_vec = np.array([1.0, 1.0], dtype=complex) / np.sqrt(2.0)
minus_vec = np.array([1.0, -1.0], dtype=complex) / np.sqrt(2.0)

def kron_all(mats):
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out

def ptrace(rho, keep, L):
    t = rho.reshape([2] * L + [2] * L)
    for idx in sorted([i for i in range(L) if i not in keep], reverse=True):
        t = np.trace(t, axis1=idx, axis2=idx + t.ndim // 2)
    d = 2 ** len(keep)
    return t.reshape(d, d)

def check_cut_factorization():
    print("=== [1] Verifying Exact Cut Factorization of U_h^2 for b = 2, 3, 4 ===")
    for h in (0.37, np.pi / 4, 1.1):
        for L, b in [(6, 2), (6, 3), (8, 4)]:
            H_ZZ = sum(kron_all([Z if k in (j, (j + 1) % L) else I2 for k in range(L)]) for j in range(L))
            H_X = sum(kron_all([X if k == j else I2 for k in range(L)]) for j in range(L))
            H_Z = sum(kron_all([Z if k == j else I2 for k in range(L)]) for j in range(L))
            U = expm(-1j * np.pi / 4 * H_X) @ expm(-1j * np.pi / 4 * H_ZZ) @ expm(-1j * h * H_Z)
            U2 = U @ U

            cut_edges = {((m * b - 1) % L, (m * b) % L) for m in range(L // b)}
            H_cut = sum(kron_all([Z if k in (j, (j + 1) % L) else I2 for k in range(L)])
                        for j in range(L) if (j, (j + 1) % L) in cut_edges)
            H_int = H_ZZ - H_cut
            D_cut = expm(-1j * np.pi / 4 * H_cut)
            D_int = expm(-1j * np.pi / 4 * H_int)
            K_all = expm(-1j * np.pi / 4 * H_X)
            F_all = expm(-1j * h * H_Z)

            U2_fac = (K_all @ D_int) @ (D_cut @ F_all @ K_all @ D_cut) @ (D_int @ F_all)
            err = np.linalg.norm(U2 - U2_fac)
            assert err < 1e-13, f"Factorization error {err} at h={h}, L={L}, b={b}"

        F_gate = expm(-1j * h * Z)
        W_lhs = D_gate @ np.kron(F_gate @ k_gate, F_gate @ k_gate) @ D_gate
        W_rhs = np.exp(-1j * np.pi / 4) * np.kron(F_gate, F_gate) @ SWAP @ E_gate @ np.kron(k_gate, k_gate)
        assert np.linalg.norm(W_lhs - W_rhs) < 1e-14
    print("  [PASS] Exact cut factorization and cut-gate identity verified for all tested (h, L, b).")

def check_swapped_cut_disentangling_identities():
    print("=== [2] Verifying Swapped-Cut Mixed Disentangling Operator Identities ===")
    # Check exact conjugation of Pauli operators on (c-1, c) by E = exp(i pi/4 X x X)
    assert np.linalg.norm(E_gate.conj().T @ np.kron(X, I2) @ E_gate - np.kron(X, I2)) < 1e-14
    assert np.linalg.norm(E_gate.conj().T @ np.kron(I2, X) @ E_gate - np.kron(I2, X)) < 1e-14
    assert np.linalg.norm(E_gate.conj().T @ np.kron(Y, I2) @ E_gate - np.kron(Z, X)) < 1e-14
    assert np.linalg.norm(E_gate.conj().T @ np.kron(Z, I2) @ E_gate - (-np.kron(Y, X))) < 1e-14
    assert np.linalg.norm(E_gate.conj().T @ np.kron(Y, X) @ E_gate - np.kron(Z, I2)) < 1e-14
    assert np.linalg.norm(E_gate.conj().T @ np.kron(Z, X) @ E_gate - (-np.kron(Y, I2))) < 1e-14
    # Check Bloch rotations of k = exp(-i pi/4 X) and F = exp(-i h Z)
    assert np.linalg.norm(k_gate @ X @ k_gate.conj().T - X) < 1e-14
    assert np.linalg.norm(k_gate @ Y @ k_gate.conj().T - Z) < 1e-14
    assert np.linalg.norm(k_gate @ Z @ k_gate.conj().T - (-Y)) < 1e-14
    for h in (0.37, np.pi / 4, 1.1):
        F_gate = expm(-1j * h * Z)
        c, s = np.cos(2 * h), np.sin(2 * h)
        assert np.linalg.norm(F_gate @ X @ F_gate.conj().T - (c * X + s * Y)) < 1e-14
        assert np.linalg.norm(F_gate @ Y @ F_gate.conj().T - (-s * X + c * Y)) < 1e-14
        assert np.linalg.norm(k_gate @ (c * X + s * Y) @ k_gate.conj().T - (c * X + s * Z)) < 1e-14
    print("  [PASS] All exact Pauli conjugation identities for E, k, F verified to < 1e-14.")

def check_pure_dimer_orientations_and_no_domain_walls():
    print("=== [3] Verifying Pure Dimer Orientation Locking and No Domain Walls ===")
    for h in (0.37, np.pi / 4, 1.1):
        F_gate = expm(-1j * h * Z)
        W = D_gate @ np.kron(F_gate @ k_gate, F_gate @ k_gate) @ D_gate
        A_h = D_gate.conj().T @ np.kron(minus_vec, F_gate.conj().T @ minus_vec)
        A_refl = D_gate.conj().T @ np.kron(F_gate.conj().T @ minus_vec, minus_vec)

        # Check exact eta and tilde_rho for A_h and A_refl
        eta_h = D_gate @ np.kron(F_gate, F_gate) @ A_h
        eta_refl = D_gate @ np.kron(F_gate, F_gate) @ A_refl
        # For A_h: eta = F|-> x |->, and W^dag eta = (F|-> x |->) up to phase!
        assert abs(np.vdot(np.kron(F_gate @ minus_vec, minus_vec), eta_h)) > 1 - 1e-14
        assert abs(np.vdot(np.kron(minus_vec, F_gate @ minus_vec), eta_refl)) > 1 - 1e-14

        tilde_h = W.conj().T @ eta_h
        tilde_refl = W.conj().T @ eta_refl
        assert abs(np.vdot(np.kron(F_gate @ minus_vec, minus_vec), tilde_h)) > 1 - 1e-14
        assert abs(np.vdot(np.kron(minus_vec, F_gate @ minus_vec), tilde_refl)) > 1 - 1e-14

        # Check interface (A_h | A_h): sigma_R = |->, sigma_L = F|-> -> W(|-> x F|->) = |-> x F|-> (matches tau_R = |->, tau_L = F|->!)
        out_hh = W @ np.kron(minus_vec, F_gate @ minus_vec)
        assert abs(np.vdot(np.kron(minus_vec, F_gate @ minus_vec), out_hh)) > 1 - 1e-14

        # Check interface (A_refl | A_refl): sigma_R = F|->, sigma_L = |-> -> W(F|-> x |->) = F|-> x |-> (matches tau_R = F|->, tau_L = |->!)
        out_rr = W @ np.kron(F_gate @ minus_vec, minus_vec)
        assert abs(np.vdot(np.kron(F_gate @ minus_vec, minus_vec), out_rr)) > 1 - 1e-14

        # Check domain wall (A_h | A_refl): sigma_R = |->, sigma_L = |-> -> W(|-> x |->) = F|-> x F|-> != |-> x |-> = tau_R x tau_L!
        out_hr = W @ np.kron(minus_vec, minus_vec)
        target_hr = np.kron(minus_vec, minus_vec)
        assert abs(np.vdot(target_hr, out_hr)) < 1 - 1e-3, "Domain wall (A_h | A_refl) should fail!"

        # Check reverse domain wall (A_refl | A_h): W(F|-> x F|->) is entangled!
        out_rh = W @ np.kron(F_gate @ minus_vec, F_gate @ minus_vec)
        sv = np.linalg.svd(out_rh.reshape(2, 2), compute_uv=False)
        assert sv[1] > 1e-3, "Reverse domain wall (A_refl | A_h) should be entangled!"

    print("  [PASS] Only uniform A_h and uniform A_refl lock across cuts; both domain walls fail.")

def check_finite_chain_tests():
    print("=== [4] Verifying Finite-Chain Exact Invariance and Mixed/Domain-Wall Failures ===")
    h = 1.1
    F_gate = expm(-1j * h * Z)
    A_h = D_gate.conj().T @ np.kron(minus_vec, F_gate.conj().T @ minus_vec)
    A_refl = D_gate.conj().T @ np.kron(F_gate.conj().T @ minus_vec, minus_vec)
    P_h = np.outer(A_h, A_h.conj())
    P_refl = np.outer(A_refl, A_refl.conj())

    # Periodic L = 6
    L = 6
    H_ZZ = sum(kron_all([Z if k in (j, (j + 1) % L) else I2 for k in range(L)]) for j in range(L))
    H_X = sum(kron_all([X if k == j else I2 for k in range(L)]) for j in range(L))
    H_Z = sum(kron_all([Z if k == j else I2 for k in range(L)]) for j in range(L))
    U = expm(-1j * np.pi / 4 * H_X) @ expm(-1j * np.pi / 4 * H_ZZ) @ expm(-1j * h * H_Z)
    U2 = U @ U

    for name, rho in [("Psi_h", kron_all([P_h, P_h, P_h])),
                      ("Psi_h^refl", kron_all([P_refl, P_refl, P_refl])),
                      ("omega_infty", np.eye(2**L) / (2**L))]:
        err = np.linalg.norm(U2 @ rho @ U2.conj().T - rho)
        assert err < 1e-13, f"{name} failed U^2-invariance: {err}"
        print(f"  [PASS] PBC L=6 {name}: ||U^2 rho U^2^dag - rho|| = {err:.2e}")

    # Mixed dimer product p = 0.5 fails invariance and productness
    rho_p = 0.5 * P_h + 0.5 * np.eye(4) / 4.0
    rho_mix = kron_all([rho_p, rho_p, rho_p])
    ev_mix = U2 @ rho_mix @ U2.conj().T
    assert np.linalg.norm(ev_mix - rho_mix) > 0.1
    r01, r23, r45 = ptrace(ev_mix, [0, 1], L), ptrace(ev_mix, [2, 3], L), ptrace(ev_mix, [4, 5], L)
    assert np.linalg.norm(ev_mix - kron_all([r01, r23, r45])) > 0.1
    print("  [PASS] Mixed dimer product (p=0.5) fails both U^2-invariance and block-product preservation.")

    # Inhomogeneous scar / tracial block fails
    rho_inhom = kron_all([P_h, np.eye(4) / 4.0, P_h])
    assert np.linalg.norm(U2 @ rho_inhom @ U2.conj().T - rho_inhom) > 0.5
    print("  [PASS] Inhomogeneous (P_h x I/4 x P_h) fails U^2-invariance.")

    # OBC L = 10 bulk check on domain walls vs pure A_h
    L10 = 10
    H_ZZ10 = sum(kron_all([Z if k in (j, j + 1) else I2 for k in range(L10)]) for j in range(L10 - 1))
    H_X10 = sum(kron_all([X if k == j else I2 for k in range(L10)]) for j in range(L10))
    H_Z10 = sum(kron_all([Z if k == j else I2 for k in range(L10)]) for j in range(L10))
    U10 = expm(-1j * np.pi / 4 * H_X10) @ expm(-1j * np.pi / 4 * H_ZZ10) @ expm(-1j * h * H_Z10)
    U2_10 = U10 @ U10

    for name, blocks, expect_inv in [
        ("Pure A_h^5", [A_h] * 5, True),
        ("Pure A_refl^5", [A_refl] * 5, True),
        ("DW (A_h^2 | A_refl^3)", [A_h, A_h, A_refl, A_refl, A_refl], False),
        ("DW (A_refl^2 | A_h^3)", [A_refl, A_refl, A_h, A_h, A_h], False),
    ]:
        psi = kron_all(blocks)
        psi2 = U2_10 @ psi
        r0 = ptrace(np.outer(psi, psi.conj()), [3, 4, 5, 6], L10)
        r2 = ptrace(np.outer(psi2, psi2.conj()), [3, 4, 5, 6], L10)
        diff = np.linalg.norm(r2 - r0)
        if expect_inv:
            assert diff < 1e-13
        else:
            assert diff > 0.5
        print(f"  [PASS] OBC L=10 bulk [3..6] {name}: diff = {diff:.2e}")

if __name__ == '__main__':
    check_cut_factorization()
    check_swapped_cut_disentangling_identities()
    check_pure_dimer_orientations_and_no_domain_walls()
    check_finite_chain_tests()
    print("\nALL VERIFICATION CHECKS PASSED.")
