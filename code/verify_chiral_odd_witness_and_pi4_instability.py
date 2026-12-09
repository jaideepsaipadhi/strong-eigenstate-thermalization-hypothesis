#!/usr/bin/env python3
"""
Exact verification of:
  1. Theorem 1: Full Chiral Odd-(X_tilde, Z_tilde) Anticommutation Law,
     2-Shift h-Breaking Identity, and Nearest-Neighbour Collapse under Central Tail.
  2. Theorem 2: Exact O(eps^2) Secular Drift of the h = pi/4 Stabilizer Scar omega_00
     via the exact S-coset sum-of-squares formula and direct many-body unitary evolution
     (plus the 4-coset TI scar omega_* check at T = 2).
"""

import numpy as np

# ---------------------------------------------------------------------------
# Basic single-qubit and periodic-ring Pauli utilities
# ---------------------------------------------------------------------------

I2 = np.eye(2, dtype=np.complex128)
X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)


def kron_list(ops):
    out = ops[0]
    for op in ops[1:]:
        out = np.kron(out, op)
    return out


def site_op(op, site, L):
    ops = [I2] * L
    ops[site % L] = op
    return kron_list(ops)


def build_U_h(L, h):
    """Build exact Floquet unitary U_h on periodic ring of length L."""
    dim = 1 << L
    idx = np.arange(dim, dtype=np.uint64)
    z_vals = np.empty((L, dim), dtype=np.float64)
    for j in range(L):
        bits = (idx >> (L - 1 - j)) & 1
        z_vals[j] = 1.0 - 2.0 * bits
    phase = np.zeros(dim, dtype=np.float64)
    for j in range(L):
        phase += -0.25 * np.pi * z_vals[j] * z_vals[(j + 1) % L] - h * z_vals[j]
    diag = np.exp(1j * phase)

    ux = (I2 - 1j * X2) / np.sqrt(2.0)
    Ux_full = kron_list([ux] * L)
    return Ux_full * diag[np.newaxis, :]


def build_shift(L):
    """Right spatial shift T such that T A_j T^dagger = A_{j+1}."""
    dim = 1 << L
    T = np.zeros((dim, dim), dtype=np.complex128)
    for s in range(dim):
        last_bit = s & 1
        shifted = (s >> 1) | (last_bit << (L - 1))
        T[shifted, s] = 1.0
    return T


def tau_op(U, A):
    return U.conj().T @ A @ U


def shift_op(T, A, k=1):
    out = A
    if k > 0:
        for _ in range(k):
            out = T @ out @ T.conj().T
    elif k < 0:
        for _ in range(-k):
            out = T.conj().T @ out @ T
    return out


def phi_op(U, T, A, t=1):
    """Phi = T^{-1} o tau_h."""
    out = A
    for _ in range(t):
        out = shift_op(T, tau_op(U, out), -1)
    return out


# ---------------------------------------------------------------------------
# PART 1: Verify Theorem 1 (Chiral Odd-(X_tilde, Z_tilde) Anticommutation Law)
# ---------------------------------------------------------------------------

def verify_theorem_1():
    print("=" * 72)
    print("PART 1: Theorem 1 — Chiral Odd-(X_tilde, Z_tilde) Anticommutation Law")
    print("=" * 72)

    L = 10
    h = 1.1
    U = build_U_h(L, h)
    T = build_shift(L)

    Z0 = site_op(Z2, 0, L)
    Z1 = site_op(Z2, 1, L)
    Zm1 = site_op(Z2, -1, L)
    X0 = site_op(X2, 0, L)
    Y0 = site_op(Y2, 0, L)
    assert np.max(np.abs(shift_op(T, Z0, 1) - Z1)) < 1e-14

    # Verify Floquet action conventions
    assert np.max(np.abs(tau_op(U, Y0) + Z0)) < 1e-13
    expected_tauZ0 = -Zm1 @ (np.sin(2 * h) * X0 + np.cos(2 * h) * Y0) @ Z1
    assert np.max(np.abs(tau_op(U, Z0) - expected_tauZ0)) < 1e-13

    # Chiral qubit algebra C_0 = Alg(X_tilde_0, Y_tilde_0, Z_tilde_0)
    I_full = np.eye(1 << L, dtype=np.complex128)
    C0 = {"I": I_full, "X": Zm1 @ X0, "Y": Zm1 @ Y0, "Z": Z0}
    C1 = {k: phi_op(U, T, v, 1) for k, v in C0.items()}

    # Verify [C_0, C_1] = 0
    max_c0c1 = max(np.max(np.abs(a @ b - b @ a)) for a in C0.values() for b in C1.values())
    assert max_c0c1 < 1e-13
    print(f"  [C_0, C_1] max norm error: {max_c0c1:.3e}")

    # Verify all 16 chiral Pauli strings P in C_0 tensor C_1 for t = 1, 2
    max_odd_X0 = max_odd_Y0 = 0.0
    max_even_X0 = max_even_Y0 = 0.0
    for s0 in ("I", "X", "Y", "Z"):
        for s1 in ("I", "X", "Y", "Z"):
            P = C0[s0] @ C1[s1]
            n_xz = int(s0 in ("X", "Z")) + int(s1 in ("X", "Z"))
            for t in (1, 2):
                Pt = phi_op(U, T, P, t)
                if n_xz % 2 == 1:
                    max_odd_X0 = max(max_odd_X0, np.max(np.abs(Pt @ X0 + X0 @ Pt)))
                    max_odd_Y0 = max(max_odd_Y0, np.max(np.abs(Pt @ Y0 + Y0 @ Pt)))
                else:
                    max_even_X0 = max(max_even_X0, np.max(np.abs(Pt @ X0 - X0 @ Pt)))
                    max_even_Y0 = max(max_even_Y0, np.max(np.abs(Pt @ Y0 - Y0 @ Pt)))

    assert max_odd_X0 < 1e-13 and max_odd_Y0 < 1e-13
    assert max_even_X0 < 1e-13 and max_even_Y0 < 1e-13
    print(f"  All 16 strings in C_0 x C_1 (t=1,2, L={L}, h={h}):")
    print(f"    odd  n_XZ max ||{{Phi^t(P), X_0}}||: {max_odd_X0:.3e},  ||{{Phi^t(P), Y_0}}||: {max_odd_Y0:.3e}")
    print(f"    even n_XZ max ||[Phi^t(P), X_0]||:  {max_even_X0:.3e},  ||[Phi^t(P), Y_0]||:  {max_even_Y0:.3e}")

    # Verify exact 2-shift h-breaking identity:
    # T^2(X_tilde_1) = -Z_{-1} (cos 2h X_0 - sin 2h Y_0) (sin 2h X_1 + cos 2h Y_1) Z_2
    X1 = site_op(X2, 1, L)
    Y1 = site_op(Y2, 1, L)
    Z2_op = site_op(Z2, 2, L)
    lhs = shift_op(T, C1["X"], 2)
    rhs = -Zm1 @ (np.cos(2 * h) * X0 - np.sin(2 * h) * Y0) @ (np.sin(2 * h) * X1 + np.cos(2 * h) * Y1) @ Z2_op
    err_2shift = np.max(np.abs(lhs - rhs))
    assert err_2shift < 1e-13
    print(f"  2-shift identity ||T^2(X_tilde_1) - RHS||: {err_2shift:.3e}")
    print("  [PASS] Theorem 1 verified.")


# ---------------------------------------------------------------------------
# PART 2: Exact Clifford / Symplectic Verification of Theorem 2
# ---------------------------------------------------------------------------

def pauli_mul_single(a, b):
    """Multiply single-site Paulis a, b in {0:I, 1:X, 2:Y, 3:Z}."""
    if a == 0:
        return 0, b
    if b == 0:
        return 0, a
    if a == b:
        return 0, 0
    if (a, b) in ((1, 2), (2, 3), (3, 1)):
        return 1, 6 - a - b
    return 3, 6 - a - b


def pauli_mul(p1, p2):
    ph1, d1 = p1
    ph2, d2 = p2
    ph = (ph1 + ph2) % 4
    out = dict(d1)
    for s, v2 in d2.items():
        v1 = out.get(s, 0)
        dp, nv = pauli_mul_single(v1, v2)
        ph = (ph + dp) % 4
        if nv == 0:
            out.pop(s, None)
        else:
            out[s] = nv
    return ph, out


def pauli_anticommutes(p1, p2):
    _, d1 = p1
    _, d2 = p2
    c = sum(1 for s, v1 in d1.items() if d2.get(s, 0) not in (0, v1))
    return (c % 2) == 1


def tau_pi4_pauli(p):
    """Exact Clifford action tau_{pi/4} on a signed Pauli string on Z."""
    ph, d = p
    acc = (ph, {})
    for j in sorted(d.keys()):
        v = d[j]
        if v == 1:
            img = (0, {j - 1: 3, j: 2, j + 1: 3})
        elif v == 2:
            img = (2, {j: 3})
        else:
            img = (2, {j - 1: 3, j: 1, j + 1: 3})
        acc = pauli_mul(acc, img)
    return acc


def stabilizer_gen_a(m):
    return (2, {2 * m: 1, 2 * m + 1: 1})


def stabilizer_gen_b(m):
    return (2, {2 * m - 2: 3, 2 * m - 1: 2, 2 * m: 2, 2 * m + 1: 2, 2 * m + 2: 2, 2 * m + 3: 3})


def pauli_to_f2_vec(d, sites):
    n = len(sites)
    idx_map = {s: i for i, s in enumerate(sites)}
    vec = np.zeros(2 * n, dtype=np.uint8)
    for s, v in d.items():
        i = idx_map[s]
        if v in (1, 2):
            vec[i] = 1
        if v in (2, 3):
            vec[n + i] = 1
    return vec


def f2_row_reduce(rows):
    M = np.array(rows, dtype=np.uint8).copy()
    nrows, ncols = M.shape
    pivots = []
    r = 0
    for c in range(ncols):
        if r >= nrows:
            break
        piv = next((i for i in range(r, nrows) if M[i, c]), None)
        if piv is None:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        for i in range(nrows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        pivots.append(c)
        r += 1
    return M[:r], pivots


def exact_c2_infinite_chain(T_val):
    """
    Compute exact c_2(T) = -[eps^2] omega_{00}(tau_{pi/4 + eps}^T(a_0))
    on the infinite chain Z using exact S-coset decomposition.
    """
    assert T_val >= 2 and T_val % 2 == 0

    gT = stabilizer_gen_a(0)
    for _ in range(T_val):
        gT = tau_pi4_pauli(gT)

    supp_gT = list(gT[1].keys())
    s_min, s_max = min(supp_gT), max(supp_gT)

    zk_list = [(0, {0: 3})]
    for _ in range(T_val - 1):
        zk_list.append(tau_pi4_pauli(zk_list[-1]))

    N_T = []
    for k in range(T_val):
        ph0, d0 = zk_list[k]
        for j in range(s_min - k, s_max + k + 1):
            Pkj = (ph0, {s + j: v for s, v in d0.items()})
            if pauli_anticommutes(Pkj, gT):
                N_T.append((k, j, Pkj))

    all_sites_set = set(supp_gT)
    for _, _, (_, d) in N_T:
        all_sites_set.update(d.keys())
    box_min = min(all_sites_set) - 6
    box_max = max(all_sites_set) + 6

    m_min = (box_min // 2) - 4
    m_max = (box_max // 2) + 4
    gens = []
    for m in range(m_min, m_max + 1):
        gens.append(stabilizer_gen_a(m))
        gens.append(stabilizer_gen_b(m))

    gen_sites = set(all_sites_set)
    for _, d in gens:
        gen_sites.update(d.keys())
    sites = sorted(gen_sites)

    n_gens = len(gens)
    n_cols = 2 * len(sites)
    G_mat = np.zeros((n_gens, n_cols), dtype=np.uint8)
    for i, (_, d) in enumerate(gens):
        G_mat[i] = pauli_to_f2_vec(d, sites)

    aug = np.hstack([G_mat, np.eye(n_gens, dtype=np.uint8)])
    rref_aug, pivots = f2_row_reduce(aug)
    pauli_rows = [i for i, p in enumerate(pivots) if p < n_cols]
    basis_vecs = rref_aug[pauli_rows, :n_cols]
    basis_combos = rref_aug[pauli_rows, n_cols:]
    basis_pivots = [pivots[i] for i in pauli_rows]

    def in_S_sign(P_prod):
        ph, d = P_prod
        if ph not in (0, 2):
            return 0
        v = pauli_to_f2_vec(d, sites).copy()
        combo = np.zeros(n_gens, dtype=np.uint8)
        for row_idx, piv in enumerate(basis_pivots):
            if v[piv]:
                v ^= basis_vecs[row_idx]
                combo ^= basis_combos[row_idx]
        if np.any(v):
            return 0
        g = (0, {})
        for idx in np.where(combo)[0]:
            g = pauli_mul(g, gens[idx])
        assert g[1] == d and g[0] in (0, 2)
        return 1 if g[0] == ph else -1

    cosets = []
    for k, j, Pkj in N_T:
        placed = False
        for c_idx, (rep, s_eta, cnt) in enumerate(cosets):
            eta = in_S_sign(pauli_mul(Pkj, rep))
            if eta != 0:
                cosets[c_idx] = (rep, s_eta + eta, cnt + 1)
                placed = True
                break
        if not placed:
            cosets.append((Pkj, 1, 1))

    c2 = sum(2 * (s_eta ** 2) for (_, s_eta, _) in cosets)
    return c2, len(N_T), len(cosets)


def apply_pauli_statevector(psi_in, ph, d, L):
    res = psi_in.reshape([2] * L)
    for s, v in d.items():
        site = s % L
        mat = X2 if v == 1 else (Y2 if v == 2 else Z2)
        res = np.tensordot(mat, res, axes=([1], [site]))
        res = np.moveaxis(res, 0, site)
    return ((1j) ** ph) * res.reshape(1 << L)


def build_omega00_statevector(L):
    """Build exact stabilizer state |psi_00> on even ring L >= 8."""
    assert L % 2 == 0 and L >= 8
    dim = 1 << L
    rng = np.random.default_rng(42)
    psi = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    psi /= np.linalg.norm(psi)

    for m in range(L // 2):
        for g in (stabilizer_gen_a(m), stabilizer_gen_b(m)):
            psi = 0.5 * (psi + apply_pauli_statevector(psi, g[0], g[1], L))
            nrm = np.linalg.norm(psi)
            assert nrm > 1e-10
            psi /= nrm

    for m in range(L // 2):
        for g in (stabilizer_gen_a(m), stabilizer_gen_b(m)):
            assert np.linalg.norm(apply_pauli_statevector(psi, g[0], g[1], L) - psi) < 1e-13
    return psi


def apply_U_h_statevector(psi, L, h):
    """Apply U_h to statevector psi in O(L * 2^L) time."""
    dim = 1 << L
    idx = np.arange(dim, dtype=np.uint64)
    phase = np.zeros(dim, dtype=np.float64)
    for j in range(L):
        zj = 1.0 - 2.0 * ((idx >> (L - 1 - j)) & 1)
        z_next = 1.0 - 2.0 * ((idx >> (L - 1 - ((j + 1) % L))) & 1)
        phase += -0.25 * np.pi * zj * z_next - h * zj
    res = (psi * np.exp(1j * phase)).reshape([2] * L)
    ux = (I2 - 1j * X2) / np.sqrt(2.0)
    for j in range(L):
        res = np.tensordot(ux, res, axes=([1], [j]))
        res = np.moveaxis(res, 0, j)
    return res.reshape(dim)


def verify_theorem_2():
    print("\n" + "=" * 72)
    print("PART 2: Theorem 2 — Exact O(eps^2) Secular Drift of pi/4 Scar")
    print("=" * 72)

    exact_table = {}
    print("  Exact infinite-chain S-coset sum-of-squares formula c_2(T):")
    print(f"    {'T':>4}  {'|N_T|':>6}  {'2|N_T|':>7}  {'#cosets':>8}  {'c_2(T) exact':>13}")
    for T_val in (2, 4, 6, 8, 10, 12):
        c2, n_anti, n_cosets = exact_c2_infinite_chain(T_val)
        exact_table[T_val] = c2
        print(f"    {T_val:>4}  {n_anti:>6}  {2*n_anti:>7}  {n_cosets:>8}  {c2:>13}")

    assert exact_table == {2: 12, 4: 28, 6: 40, 8: 52, 10: 52, 12: 56}

    L = 16
    eps = 1e-3
    psi0 = build_omega00_statevector(L)
    a0 = stabilizer_gen_a(0)

    # Check exact unperturbed invariance at eps = 0 for T = 2, 4, 6, 8
    psi_unp = psi0.copy()
    for t in range(1, 9):
        psi_unp = apply_U_h_statevector(psi_unp, L, np.pi / 4)
        if t % 2 == 0:
            val0 = np.vdot(psi_unp, apply_pauli_statevector(psi_unp, a0[0], a0[1], L)).real
            assert abs(val0 - 1.0) < 1e-12

    # Perturbed evolution at h = pi/4 +/- eps
    psi_p = psi0.copy()
    psi_m = psi0.copy()
    print(f"\n  Direct many-body unitary verification for omega_00 on L = {L} (eps = {eps}):")
    print(f"    {'T':>4}  {'<a_0(T)>_+':>14}  {'(1-<a_0>)/eps^2':>16}  {'exact c_2(T)':>13}  {'rel err':>10}")
    for t in range(1, 9):
        psi_p = apply_U_h_statevector(psi_p, L, np.pi / 4 + eps)
        psi_m = apply_U_h_statevector(psi_m, L, np.pi / 4 - eps)
        if t % 2 == 0:
            val_p = np.vdot(psi_p, apply_pauli_statevector(psi_p, a0[0], a0[1], L)).real
            val_m = np.vdot(psi_m, apply_pauli_statevector(psi_m, a0[0], a0[1], L)).real
            first_deriv = abs(val_p - val_m) / (2.0 * eps)
            assert first_deriv < 1e-4
            num_c2 = (1.0 - 0.5 * (val_p + val_m)) / (eps ** 2)
            ex_c2 = exact_table[t]
            rel_err = abs(num_c2 - ex_c2) / ex_c2
            print(f"    {t:>4}  {val_p:>14.10f}  {num_c2:>16.6f}  {ex_c2:>13}  {rel_err:>10.2e}")
            assert rel_err < 1e-3

    # 4-coset TI scar omega_* check at T = 2 on L = 12
    L4 = 12
    psi00 = build_omega00_statevector(L4)
    shift_vec = lambda v: np.moveaxis(v.reshape([2] * L4), -1, 0).reshape(-1)
    psi10 = shift_vec(psi00)
    psi01 = apply_U_h_statevector(psi00, L4, np.pi / 4)
    psi11 = shift_vec(psi01)
    c2_cosets = []
    for psi in (psi00, psi10, psi01, psi11):
        v0 = np.vdot(psi, apply_pauli_statevector(psi, a0[0], a0[1], L4)).real
        pp = apply_U_h_statevector(apply_U_h_statevector(psi, L4, np.pi / 4 + eps), L4, np.pi / 4 + eps)
        pm = apply_U_h_statevector(apply_U_h_statevector(psi, L4, np.pi / 4 - eps), L4, np.pi / 4 - eps)
        vp = np.vdot(pp, apply_pauli_statevector(pp, a0[0], a0[1], L4)).real
        vm = np.vdot(pm, apply_pauli_statevector(pm, a0[0], a0[1], L4)).real
        c2_cosets.append((v0 - 0.5 * (vp + vm)) / (eps ** 2))
    omega_star_c2 = float(np.mean(c2_cosets))
    assert abs(omega_star_c2 - 4.0) < 1e-3
    print(f"\n  4-coset TI scar omega_* at T = 2 (L = {L4}):")
    print(f"    coset drifts (00, 10, 01, 11): {[round(x, 6) for x in c2_cosets]}")
    print(f"    average c_2^*(2) = {omega_star_c2:.6f} (exact: 4)")
    print("  [PASS] Theorem 2 verified.")


if __name__ == "__main__":
    verify_theorem_1()
    verify_theorem_2()
    print("\nALL VERIFICATIONS PASSED.")
