#!/usr/bin/env python3
"""
Exact verification of the Universal 5-Term Cayley-Hamilton Stabilizer Scar Theorem,
the bond-dimension chi=2 logical-dimer cluster-state scar |psi_{-XX}>, and the
infinite linearly independent tower of (T, tau_{pi/4})-invariant stabilizer states
at h = pi/4 for the 1D SD-KIM.

Verifies:
1. Exact 5-term Cayley-Hamilton identity R(P) = P * T^{-2}tau^2(P) * tau^2(P) * T^2 tau^2(P) * tau^4(P):
   R(X_0) = -iI, R(Y_0) = -iI, R(Z_0) = +iI (all supported within [-4, 4]).
2. Exact signs R(X_0 X_{2k+1}) = -I, R(Y_0 Z_{2k+1}) = +I, R(Z_0 Y_{2k+1}) = +I for
   all k = 0..8 (and unconditionally for all k >= 4 by disjoint support).
3. Exact (T^2, tau^2)-invariance and pairwise commutation of G_{-XX} = <g1_m, g2_m>
   on the infinite chain Z, plus exact logical-dimer cluster-state form
   K_m = -Z_{2m-2} Y_{2m-1} Z_{2m} Z_{2m+1} Y_{2m+2} Z_{2m+3} = Y_{L,m-1} Z_{L,m} Y_{L,m+1}.
4. Exact finite-ring verification of |psi_{-XX}> on even rings L = 4, 6, 8, 10:
   pure state (Tr(P) = 1), exact eigenstate U_{pi/4}^2 |psi_{-XX}> = (-1)^{L/2} |psi_{-XX}>,
   area-law entanglement S(L/2) = 2 bits for L = 8, 12, 16, 20, 24 (chi = 2 MPS on PBC),
   and exact 4-fold average expectations bar_omega_{-XX}(X_0 X_1) = -1/4 (for L >= 8)
   with zero on all other width-1 and width-2 Paulis.
5. Infinite tower of pure area-law scars Q_k = +Y_0 Z_{2k+1} on L = 32 PBC
   (S(L/2) = 0, 4, 6, 8, 10 bits; exact diagonal matrix bar_omega_k^{(YZ)}(Y_0 Z_{2j+1}) = +1/4 delta_{j,k})
   and Family B P_k = -X_0 X_{2k+1} on L = 30 PBC (exact upper-triangular matrix
   bar_omega_k^{(XX)}(X_0 X_{2j+1}) = -1/4 at j = k and 0 for j < k).
"""

import numpy as np

# ============================================================================
# 1. Exact signed Pauli algebra on Z and on PBC rings of even length L
# ============================================================================

MUL_SINGLE = {
    ('X', 'Y'): (1, 'Z'), ('Y', 'X'): (3, 'Z'),
    ('Y', 'Z'): (1, 'X'), ('Z', 'Y'): (3, 'X'),
    ('Z', 'X'): (1, 'Y'), ('X', 'Z'): (3, 'Y'),
}

def pmul(p1, p2):
    ph = (p1[0] + p2[0]) % 4
    d = dict(p1[1])
    for j, c2 in p2[1].items():
        if j not in d:
            d[j] = c2
        elif d[j] == c2:
            del d[j]
        else:
            dp, c3 = MUL_SINGLE[(d[j], c2)]
            ph = (ph + dp) % 4
            d[j] = c3
    return (ph, d)

def tau_signed(p):
    res = (p[0], {})
    for j in sorted(p[1].keys()):
        ch = p[1][j]
        if ch == 'Y':
            img = (2, {j: 'Z'})
        elif ch == 'Z':
            img = (2, {j - 1: 'Z', j: 'X', j + 1: 'Z'})
        elif ch == 'X':
            img = (0, {j - 1: 'Z', j: 'Y', j + 1: 'Z'})
        res = pmul(res, img)
    return res

def shift_signed(p, r):
    return (p[0], {j + r: ch for j, ch in p[1].items()})

def R_op(p):
    p2 = tau_signed(tau_signed(p))
    p4 = tau_signed(tau_signed(p2))
    res = pmul(p, shift_signed(p2, -2))
    res = pmul(res, p2)
    res = pmul(res, shift_signed(p2, 2))
    res = pmul(res, p4)
    return res

def tau_pbc(p, L):
    res = (p[0], {})
    for j in sorted(p[1].keys()):
        ch = p[1][j]
        jm, jp = (j - 1) % L, (j + 1) % L
        if ch == 'Y':
            img = (2, {j: 'Z'})
        elif ch == 'Z':
            img = pmul(pmul((2, {jm: 'Z'}), (0, {j: 'X'})), (0, {jp: 'Z'}))
        elif ch == 'X':
            img = pmul(pmul((0, {jm: 'Z'}), (0, {j: 'Y'})), (0, {jp: 'Z'}))
        res = pmul(res, img)
    return res

def shift_pbc(p, r, L):
    return (p[0], {(j + r) % L: ch for j, ch in p[1].items()})

def p_to_bits(p, L):
    assert p[0] in (0, 2)
    bits = 0
    for j, ch in p[1].items():
        if ch in ('X', 'Y'):
            bits |= (1 << j)
        if ch in ('Z', 'Y'):
            bits |= (1 << (L + j))
    return bits, (p[0] // 2)

# ============================================================================
# 2. Exact matrix builders for small even rings L = 4, 6, 8, 10
# ============================================================================

I2 = np.eye(2, dtype=complex)
X_MAT = np.array([[0, 1], [1, 0]], dtype=complex)
Y_MAT = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z_MAT = np.array([[1, 0], [0, -1]], dtype=complex)
PMAP = {'I': I2, 'X': X_MAT, 'Y': Y_MAT, 'Z': Z_MAT}

def pmat(d, L, ph=0):
    M = np.array([[1.0]], dtype=complex) * (1j ** ph)
    for j in range(L):
        M = np.kron(M, PMAP[d.get(j, 'I')])
    return M

def build_U_pi4(L):
    k1 = np.cos(np.pi / 4) * I2 - 1j * np.sin(np.pi / 4) * X_MAT
    f1 = np.cos(np.pi / 4) * I2 - 1j * np.sin(np.pi / 4) * Z_MAT
    K_op = np.array([[1.0]], dtype=complex)
    F_op = np.array([[1.0]], dtype=complex)
    for _ in range(L):
        K_op = np.kron(K_op, k1)
        F_op = np.kron(F_op, f1)
    diag = np.ones(1 << L, dtype=complex)
    for idx in range(1 << L):
        s = 0
        for j in range(L):
            b1 = 1 - 2 * ((idx >> (L - 1 - j)) & 1)
            b2 = 1 - 2 * ((idx >> (L - 1 - ((j + 1) % L))) & 1)
            s += b1 * b2
        diag[idx] = np.exp(-1j * (np.pi / 4) * s)
    return K_op @ (diag[:, None] * F_op)

def stabilizer_half_entanglement(basis, L):
    A_sz = L // 2
    B_mask = sum((1 << j) | (1 << (L + j)) for j in range(A_sz, L))
    b_bas = {}
    for g in basis.values():
        b, _ = p_to_bits(g, L)
        proj = b & B_mask
        while proj:
            piv = proj.bit_length() - 1
            if piv in b_bas:
                proj ^= b_bas[piv]
            else:
                b_bas[piv] = proj
                break
    return A_sz - (len(basis) - len(b_bas))

def build_stabilizer_basis_pbc(g1, L):
    g2 = tau_pbc(tau_pbc(g1, L), L)
    basis = {}
    for j in range(0, L, 2):
        for g in (shift_pbc(g1, j, L), shift_pbc(g2, j, L)):
            cur = g
            while True:
                b, sgn = p_to_bits(cur, L)
                if b == 0:
                    assert sgn == 0, f"Inconsistent (-I) at L={L}"
                    break
                piv = b.bit_length() - 1
                if piv in basis:
                    cur = pmul(cur, basis[piv])
                else:
                    basis[piv] = cur
                    break
    return basis

def in_group_sign(basis, p, L):
    cur = p
    while True:
        b, sgn = p_to_bits(cur, L)
        if b == 0:
            return 1.0 if sgn == 0 else -1.0
        piv = b.bit_length() - 1
        if piv in basis:
            if pmul(cur, basis[piv]) != pmul(basis[piv], cur):
                return 0.0
            cur = pmul(cur, basis[piv])
        else:
            return 0.0

def main():
    print("=== CHECK 1: Universal 5-Term Cayley-Hamilton Identity on Single Sites ===")
    assert R_op((0, {0: 'X'})) == (3, {})  # -iI
    assert R_op((0, {0: 'Y'})) == (3, {})  # -iI
    assert R_op((0, {0: 'Z'})) == (1, {})  # +iI
    for ch in ('X', 'Y', 'Z'):
        p0 = (0, {0: ch})
        p2 = tau_signed(tau_signed(p0))
        p4 = tau_signed(tau_signed(p2))
        sites = set(p0[1]) | set(shift_signed(p2, -2)[1]) | set(p2[1]) | set(shift_signed(p2, 2)[1]) | set(p4[1])
        assert min(sites) >= -4 and max(sites) <= 4
    print("  PASS: R(X_0) = -iI, R(Y_0) = -iI, R(Z_0) = +iI, all 5 factors supported within [-4, 4].")

    print("\n=== CHECK 2: Exact Signs for Infinite Families P_k, Q_k, Q_k^refl ===")
    for k in range(9):
        d = 2 * k + 1
        assert R_op((0, {0: 'X', d: 'X'})) == (2, {})  # -I -> -X_0 X_{2k+1} has R = +I
        assert R_op((0, {0: 'Y', d: 'Z'})) == (0, {})  # +I
        assert R_op((0, {0: 'Z', d: 'Y'})) == (0, {})  # +I
    print("  PASS: R(X_0 X_{2k+1}) = -I, R(Y_0 Z_{2k+1}) = R(Z_0 Y_{2k+1}) = +I for all k = 0..8 (and all k >= 4 by disjoint support).")

    print("\n=== CHECK 3: Exact Infinite-Chain Automorphism of G_{-XX} ===")
    g1_0 = (2, {0: 'X', 1: 'X'})
    K_0 = (2, {-2: 'Z', -1: 'Y', 0: 'Z', 1: 'Z', 2: 'Y', 3: 'Z'})
    for m in range(-5, 6):
        g1_m = shift_signed(g1_0, 2 * m)
        K_m = shift_signed(K_0, 2 * m)
        assert pmul(g1_0, g1_m) == pmul(g1_m, g1_0)
        assert pmul(g1_0, K_m) == pmul(K_m, g1_0)
        assert pmul(K_0, K_m) == pmul(K_m, K_0)
    assert tau_signed(tau_signed(g1_0)) == pmul(g1_0, K_0)
    rhs = g1_0
    for m in (-1, 1):
        rhs = pmul(rhs, shift_signed(g1_0, 2 * m))
        rhs = pmul(rhs, shift_signed(K_0, 2 * m))
    assert tau_signed(tau_signed(K_0)) == rhs
    inv_g1 = pmul(pmul(K_0, shift_signed(g1_0, -2)), shift_signed(g1_0, 2))
    assert tau_signed(tau_signed(inv_g1)) == g1_0
    print("  PASS: G_{-XX} = <-X_{2m}X_{2m+1}, K_m> is abelian and tau_{pi/4}^2 is an exact automorphism on Z.")

    print("\n=== CHECK 4: Exact Finite-Ring Eigenstates & Area-Law Entanglement of |psi_{-XX}> ===")
    for L in (4, 6, 8, 10):
        g1 = (2, {0: 'X', 1: 'X'})
        g2 = tau_pbc(tau_pbc(g1, L), L)
        P = np.eye(1 << L, dtype=complex)
        for j in range(0, L, 2):
            P = P @ (0.5 * (np.eye(1 << L) + pmat(shift_pbc(g1, j, L)[1], L, shift_pbc(g1, j, L)[0])))
            P = P @ (0.5 * (np.eye(1 << L) + pmat(shift_pbc(g2, j, L)[1], L, shift_pbc(g2, j, L)[0])))
        assert abs(np.trace(P) - 1.0) < 1e-12
        _, evecs = np.linalg.eigh(P)
        psi = evecs[:, -1]
        U = build_U_pi4(L)
        U2psi = U @ (U @ psi)
        expected_eig = (-1) ** (L // 2)
        assert np.linalg.norm(U2psi - expected_eig * psi) < 1e-12
        if L >= 8:
            Tpsi = psi.reshape([2] * L).transpose(list(range(1, L)) + [0]).reshape(-1)
            orbit = [psi, Tpsi, U @ psi, U @ Tpsi]
            for a in 'IXYZ':
                for b in 'IXYZ':
                    if a == 'I' and b == 'I':
                        continue
                    op = pmat({0: a, 1: b}, L)
                    avg = np.mean([np.vdot(v, op @ v).real for v in orbit])
                    target = -0.25 if (a == 'X' and b == 'X') else 0.0
                    assert abs(avg - target) < 1e-12
        print(f"  PASS L={L:2d}: pure state, U_{{pi/4}}^2 |psi_{{-XX}}> = {expected_eig:+d} |psi_{{-XX}}>.")

    for L in (8, 12, 16, 20, 24):
        basis = build_stabilizer_basis_pbc((2, {0: 'X', 1: 'X'}), L)
        assert len(basis) == L
        assert stabilizer_half_entanglement(basis, L) == 2
    print("  PASS: Constant area-law entanglement S(L/2) = 2 bits verified for L = 8, 12, 16, 20, 24.")

    print("\n=== CHECK 5: Infinite Tower of Pure Area-Law Scars Q_k = +Y_0 Z_{2k+1} (L = 32) ===")
    L = 32
    expected_S = [0, 4, 6, 8, 10]
    for k in range(5):
        d = 2 * k + 1
        basis = build_stabilizer_basis_pbc((0, {0: 'Y', d: 'Z'}), L)
        assert len(basis) == L
        S_half = stabilizer_half_entanglement(basis, L)
        assert S_half == expected_S[k], f"k={k}: S={S_half} != {expected_S[k]}"
        row = []
        for j in range(5):
            op = (0, {0: 'Y', 2 * j + 1: 'Z'})
            ops4 = [op, shift_pbc(op, 1, L), tau_pbc(op, L), shift_pbc(tau_pbc(op, L), 1, L)]
            val = sum(in_group_sign(basis, q, L) for q in ops4) / 4.0
            row.append(val)
            assert val == (0.25 if j == k else 0.0)
        print(f"  PASS Q_{k} (+Y_0 Z_{d}): pure, S(16)={S_half:2d} bits, [bar_omega_k^(YZ)(Y_0 Z_{{2j+1}})] = {row}")

    print("\n=== CHECK 6: Upper-Triangular Family P_k = -X_0 X_{2k+1} (L = 30) ===")
    L = 30
    for k in range(3):
        d = 2 * k + 1
        basis = build_stabilizer_basis_pbc((2, {0: 'X', d: 'X'}), L)
        row = []
        for j in range(3):
            op = (0, {0: 'X', 2 * j + 1: 'X'})
            ops4 = [op, shift_pbc(op, 1, L), tau_pbc(op, L), shift_pbc(tau_pbc(op, L), 1, L)]
            val = sum(in_group_sign(basis, q, L) for q in ops4) / 4.0
            row.append(val)
            if j < k:
                assert val == 0.0
            elif j == k:
                assert val == -0.25
        print(f"  PASS P_{k} (-X_0 X_{d}): rank={len(basis)}/{L}, [bar_omega_k^(XX)(X_0 X_{{2j+1}})] = {row}")

    print("\nALL VERIFICATION CHECKS PASSED.")

if __name__ == '__main__':
    main()
