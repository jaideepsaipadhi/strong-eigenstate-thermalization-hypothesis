#!/usr/bin/env python3
"""
Independent symbolic and numerical verification for:
  "Unconditional Disproof of Strong ETH in Local Nonintegrable Spin-1/2 Chains"
  (notes/nonintegrable_hamiltonian_strong_eth_disproof.tex)

Verifies:
  Part A (Theorem I - Inhomogeneous / Staggered-Field Ising Chain):
    A1. Exact symbolic verification of interior-bond non-interference
        ([Z_m Z_{m+1}, P_m Q_{m+1}] never outputs {X,Y} x {X,Y}).
    A2. Exact numerical nullspace of ad(H_stag) on ALL non-TI k-local operators
        (1 <= k <= 3) on periodic ring L=8 (period-2 staggered and single-site
        impurity, null_dim = 1) and R2.89 open chain N=9 (null_dim = 1).

  Part B (Theorem II - Period-1 TI Spin-1/2 XYZ Chain in a Magnetic Field):
    B1. Exact symbolic unitary equivalence H_tilde = R_y(theta)^dag H_XYZ R_y(theta)
        and exact product eigenstate H_XYZ |theta>^L = L e_theta |theta>^L.
    B2. Exact scar residuals ||(H_XYZ - L e_theta)|theta>^L|| < 1e-14 for L=3..8
        across M_4 (e_theta = 0.05), M_3 (e_theta = 0), and Shiraishi (h_x = 0).
    B3. Strict global non-degeneracy (mult = 1 across the FULL Hilbert space)
        for ALL L = 3..12 (even and odd) at a generic point on M_4
        (J_x=1.3, J_y=0.5, J_z=-0.7, e_theta=0.05).
    B4. Exact canonical thermal expectation Tr(rho_{beta_L} O_bar_theta) vs.
        the Peierls + Weyl uniform-in-L lower bound exp(-2 beta_max C_0) for L=3..9.
    B5. Absence of spectral-reflection symmetry: exact verification of
        Tr(H_XYZ^3) / 2^L = 6 L (J_x h_x^2 + J_z h_z^2 - J_x J_y J_z) != 0,
        plus chaotic level-spacing statistics <r> in the k=1 sector at L=12.
    B6. Exact symbolic verification of the Sub-Theorem II.5 doubling-product
        telescoping identity for k = 3..10, plus numerical non-TI local charge
        absence (null_dim = 1) on ring L=8 (k <= 3) for tilted-field M_4,
        single-field Shiraishi, and verification of the J_y = -J_z, h_z = 0,
        even-L staggered U(1) edge case (null_dim = 2).
"""

import numpy as np
from itertools import product
from scipy.sparse import csc_matrix
from scipy.linalg import svdvals
from scipy.optimize import brentq
from sympy import symbols, cos, sin, simplify

# =============================================================================
# Pauli algebra utilities
# =============================================================================
PM = [
    [(1, 0), (1, 1), (1, 2), (1, 3)],
    [(1, 1), (1, 0), (1j, 3), (-1j, 2)],
    [(1, 2), (-1j, 3), (1, 0), (1j, 1)],
    [(1, 3), (1j, 2), (-1j, 1), (1, 0)],
]
I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)


def eps_pauli(a, b):
    """For a != b in {1,2,3}, returns (sign, c) with sigma^a sigma^b = i*sign*sigma^c."""
    if (a, b) in [(1, 2), (2, 3), (3, 1)]:
        return 1, 6 - a - b
    return -1, 6 - a - b


def kron_list(ops):
    out = ops[0]
    for op in ops[1:]:
        out = np.kron(out, op)
    return out


def commutator_nullity(H_terms, basis, L):
    """Compute nullspace dimension of Q -> [H, Q] on given Pauli-string basis."""
    def to_full(pos, s):
        arr = [0] * L
        for idx, p in enumerate(s):
            arr[(pos + idx) % L] = p
        return tuple(arr)

    out_map = {}
    rows, cols, vals = [], [], []
    for col, (pos, s) in enumerate(basis):
        full_q = to_full(pos, s)
        for h_coeff, h_sites in H_terms:
            c1, c2 = 1.0 + 0j, 1.0 + 0j
            res = list(full_q)
            for site, hp in h_sites:
                qp = full_q[site]
                m1, r1 = PM[hp][qp]
                m2, _ = PM[qp][hp]
                c1 *= m1
                c2 *= m2
                res[site] = r1
            diff = h_coeff * (c1 - c2)
            if abs(diff) > 1e-12:
                rt = tuple(res)
                if rt not in out_map:
                    out_map[rt] = len(out_map)
                rows.append(out_map[rt])
                cols.append(col)
                vals.append(diff)
    M = csc_matrix((vals, (rows, cols)), shape=(len(out_map), len(basis))).toarray()
    S = svdvals(M)
    null_dim = int(np.sum(S < 1e-9))
    min_pos = float(S[S >= 1e-9][-1]) if np.any(S >= 1e-9) else 0.0
    return len(basis), len(out_map), null_dim, min_pos


def build_basis(L, k_max, periodic=True):
    basis = []
    for k in range(1, k_max + 1):
        max_pos = L if periodic else (L - k + 1)
        for pos in range(max_pos):
            if k == 1:
                for a in (1, 2, 3):
                    basis.append((pos, (a,)))
            else:
                for a in (1, 2, 3):
                    for b in (1, 2, 3):
                        for mid in product((0, 1, 2, 3), repeat=k - 2):
                            basis.append((pos, (a,) + mid + (b,)))
    return basis


# =============================================================================
# PART A: Theorem I (Staggered-Field / Inhomogeneous Ising Chain)
# =============================================================================
def verify_part_A():
    print("=" * 72)
    print("PART A: Theorem I - Inhomogeneous / Staggered-Field Ising Chain")
    print("=" * 72)

    xy_produced = False
    for p in range(4):
        for q in range(4):
            c1, r1 = PM[3][p]
            c2, r2 = PM[3][q]
            d1, _ = PM[p][3]
            d2, _ = PM[q][3]
            if abs(c1 * c2 - d1 * d2) > 1e-12:
                if r1 in (1, 2) and r2 in (1, 2):
                    xy_produced = True
    assert not xy_produced, "FAIL: [ZZ, PQ] produced {X,Y}x{X,Y}"
    print("[PASS] A1: [Z_m Z_{m+1}, P_m Q_{m+1}] never outputs {X,Y} x {X,Y}.")

    J, hx, hz = 0.83, 0.61, 0.47
    L = 8
    basis_ring = build_basis(L, 3, periodic=True)
    for label, hz_profile in [
        ("Period-2 staggered ring L=8", [hz if j % 2 == 1 else 0.0 for j in range(L)]),
        ("Single-site impurity ring L=8", [hz if j == 3 else 0.0 for j in range(L)]),
    ]:
        H_terms = []
        for j in range(L):
            H_terms.append((J, [(j, 3), ((j + 1) % L, 3)]))
            H_terms.append((hx, [(j, 1)]))
            if hz_profile[j] != 0.0:
                H_terms.append((hz_profile[j], [(j, 3)]))
        nb, no, nd, mp = commutator_nullity(H_terms, basis_ring, L)
        assert nd == 1, f"FAIL: {label} expected null_dim=1, got {nd}"
        print(f"[PASS] A2 ({label}, k<=3 non-TI): dim={nb}, null_dim={nd}, min_sv={mp:.4e}")

    N = 9
    c_mid = 4
    basis_obc = build_basis(N, 3, periodic=False)
    H_obc = []
    for j in range(N - 1):
        H_obc.append((J, [(j, 3), (j + 1, 3)]))
    for j in range(N):
        H_obc.append((hx, [(j, 1)]))
        if abs(j - c_mid) % 2 == 1:
            H_obc.append((hz, [(j, 3)]))
    nb, no, nd, mp = commutator_nullity(H_obc, basis_obc, N)
    assert nd == 1, f"FAIL: OBC N=9 expected null_dim=1, got {nd}"
    print(f"[PASS] A2 (R2.89 OBC open chain N=9, k<=3 non-TI): dim={nb}, null_dim={nd}, min_sv={mp:.4e}")


# =============================================================================
# PART B: Theorem II (Period-1 TI Spin-1/2 XYZ Chain in a Magnetic Field)
# =============================================================================
def build_H_XYZ_full(L, Jx, Jy, Jz, hx, hz):
    dim = 2**L
    H = np.zeros((dim, dim), dtype=complex)
    for j in range(L):
        jp1 = (j + 1) % L
        for coeff, op1, op2 in [(Jx, SX, SX), (Jy, SY, SY), (Jz, SZ, SZ)]:
            ops = [I2] * L
            ops[j] = op1
            ops[jp1] = op2
            H += coeff * kron_list(ops)
        for coeff, op1 in [(hx, SX), (hz, SZ)]:
            if coeff != 0.0:
                ops = [I2] * L
                ops[j] = op1
                H += coeff * kron_list(ops)
    return H


def xyz_momentum_blocks(L, Jx, Jy, Jz, hx, hz):
    """Build exact momentum blocks k = 0..L-1 of H_XYZ on periodic ring of length L."""
    N = 1 << L
    mask = N - 1

    def rot(s):
        return ((s << 1) & mask) | (s >> (L - 1))

    visited = np.zeros(N, dtype=bool)
    rep_of = np.empty(N, dtype=np.int32)
    shift_of = np.empty(N, dtype=np.int32)
    orbits = []
    for s in range(N):
        if not visited[s]:
            orb = []
            cur = s
            for r in range(L):
                if visited[cur]:
                    break
                visited[cur] = True
                rep_of[cur] = len(orbits)
                shift_of[cur] = r
                orb.append(cur)
                cur = rot(cur)
            orbits.append((s, len(orb)))

    results = {}
    for k in range(L):
        valid_orbs = [idx for idx, (_, per) in enumerate(orbits) if (k * per) % L == 0]
        orb_to_col = {idx: col for col, idx in enumerate(valid_orbs)}
        dim_k = len(valid_orbs)
        Hk = np.zeros((dim_k, dim_k), dtype=complex)
        omega = np.exp(-2j * np.pi * k / L)
        for col, orb_idx in enumerate(valid_orbs):
            s, per = orbits[orb_idx]
            diag = 0.0
            for j in range(L):
                jp1 = (j + 1) % L
                zj = 1.0 if ((s >> j) & 1) == 0 else -1.0
                zjp1 = 1.0 if ((s >> jp1) & 1) == 0 else -1.0
                diag += Jz * zj * zjp1 + hz * zj
            Hk[col, col] += diag
            if hx != 0.0:
                for j in range(L):
                    ns = s ^ (1 << j)
                    t_orb = rep_of[ns]
                    if t_orb in orb_to_col:
                        row = orb_to_col[t_orb]
                        t_per = orbits[t_orb][1]
                        sh = shift_of[ns]
                        Hk[row, col] += hx * (omega ** (-sh)) * np.sqrt(per / t_per)
            for j in range(L):
                jp1 = (j + 1) % L
                b1 = (s >> j) & 1
                b2 = (s >> jp1) & 1
                ns = s ^ (1 << j) ^ (1 << jp1)
                amp = (Jx - Jy) if (b1 == b2) else (Jx + Jy)
                t_orb = rep_of[ns]
                if t_orb in orb_to_col:
                    row = orb_to_col[t_orb]
                    t_per = orbits[t_orb][1]
                    sh = shift_of[ns]
                    Hk[row, col] += amp * (omega ** (-sh)) * np.sqrt(per / t_per)
        Hk = 0.5 * (Hk + Hk.conj().T)
        results[k] = Hk
    return results


def verify_part_B():
    print("\n" + "=" * 72)
    print("PART B: Theorem II - Period-1 TI Spin-1/2 XYZ Chain in a Magnetic Field")
    print("=" * 72)

    Jx_s, Jz_s, hz_s, th_s = symbols('Jx Jz hz th', real=True)
    c, s = cos(th_s), sin(th_s)
    Jy_s = Jz_s + (Jx_s - Jz_s) * c**2
    hx_s = (s / c) * (hz_s - 2 * (Jx_s - Jz_s) * c)
    c_XX = simplify(Jx_s * c**2 + Jz_s * s**2)
    c_YY = simplify(Jy_s)
    c_ZZ = simplify(Jx_s * s**2 + Jz_s * c**2)
    c_XZ = simplify((Jx_s - Jz_s) * c * s)
    c_X = simplify(hx_s * c - hz_s * s)
    c_Z = simplify(hx_s * s + hz_s * c)
    assert simplify(c_XX - c_YY) == 0
    assert simplify(2 * c_XZ + c_X) == 0
    e_th_s = simplify(c_ZZ + c_Z)
    assert simplify(e_th_s - (hz_s / c - Jx_s + Jy_s + Jz_s)) == 0
    print("[PASS] B1: Symbolic unitary equivalence R_y(th)^dag H_XYZ R_y(th) = H_tilde verified.")

    def params_from_J(Jx, Jy, Jz, e_th):
        cos_th = np.sqrt((Jy - Jz) / (Jx - Jz))
        sin_th = np.sqrt(1.0 - cos_th**2)
        hz = (e_th + Jx - Jy - Jz) * cos_th
        hx = (sin_th / cos_th) * (hz - 2.0 * (Jx - Jz) * cos_th)
        return cos_th, sin_th, hx, hz

    test_points = [
        ("M_4 generic (e_th=0.05)", 1.3, 0.5, -0.7, 0.05),
        ("M_3 E=0 locus", 1.3, 0.5, -0.7, 0.0),
        ("Shiraishi h_x=0 E=0", -0.2, -0.5, -0.7, 0.0),
    ]
    for label, Jx, Jy, Jz, e_th in test_points:
        cos_th, sin_th, hx, hz = params_from_J(Jx, Jy, Jz, e_th)
        th = np.arccos(cos_th)
        psi1 = np.array([np.cos(th / 2), np.sin(th / 2)], dtype=complex)
        max_res = 0.0
        for L in range(3, 9):
            H = build_H_XYZ_full(L, Jx, Jy, Jz, hx, hz)
            psi = kron_list([psi1] * L)
            res = np.linalg.norm(H @ psi - (L * e_th) * psi)
            max_res = max(max_res, res)
        assert max_res < 1e-13, f"FAIL: {label} max_res={max_res}"
        print(f"[PASS] B2 ({label}, hx={hx:+.5f}, hz={hz:+.5f}): max ||(H-Le)|th>^L|| (L=3..8) = {max_res:.2e}")

    Jx, Jy, Jz, e_th = 1.3, 0.5, -0.7, 0.05
    cos_th, sin_th, hx, hz = params_from_J(Jx, Jy, Jz, e_th)
    print(f"\n  B3: Checking strict global non-degeneracy on M_4 (Jx={Jx}, Jy={Jy}, Jz={Jz}, e_th={e_th}):")
    for L in range(3, 13):
        E_scar = L * e_th
        if L <= 9:
            H = build_H_XYZ_full(L, Jx, Jy, Jz, hx, hz)
            evals = np.linalg.eigvalsh(H)
        else:
            blocks = xyz_momentum_blocks(L, Jx, Jy, Jz, hx, hz)
            evals = np.concatenate([np.linalg.eigvalsh(Hk) for Hk in blocks.values()])
        mult = int(np.sum(np.abs(evals - E_scar) < 1e-9))
        min_gap = float(np.min(np.abs(evals[np.abs(evals - E_scar) >= 1e-9] - E_scar)))
        assert mult == 1, f"FAIL: L={L} expected mult=1, got {mult}"
        print(f"    L={L:2d}: E_scar={E_scar:+.4f}, global mult={mult}, min_gap={min_gap:.4e}")
    print("[PASS] B3: Strict global non-degeneracy verified across ALL L = 3..12 (even and odd).")

    O1 = sin_th * SX + cos_th * SZ
    e_plus = Jx - hx
    assert e_plus > e_th > 0
    beta_max = np.log(2.0) / (e_plus - e_th)
    C0 = 2.0 * (abs(Jx) + abs(Jy) + abs(Jz)) + abs(hx) + abs(hz)
    analytic_lb = np.exp(-2.0 * beta_max * C0)
    print(f"\n  B4: Bulk ETH violation bound (e_th={e_th}, e_+={e_plus:.4f}, beta_max={beta_max:.4f}, C0={C0:.4f}):")
    print(f"      Uniform-in-L analytic lower bound exp(-2*beta_max*C0) = {analytic_lb:.6e}")
    for L in range(3, 10):
        H = build_H_XYZ_full(L, Jx, Jy, Jz, hx, hz)
        evals, evecs = np.linalg.eigh(H)
        def f_beta(b):
            w = np.exp(-b * (evals - np.min(evals) if b > 0 else evals - np.max(evals)))
            return float(np.dot(w, evals) / (L * np.sum(w))) - e_th
        beta_L = brentq(f_beta, -beta_max, 0.0)
        assert abs(beta_L) <= beta_max + 1e-12
        O_full = kron_list([O1] + [I2] * (L - 1))
        w = np.exp(-beta_L * (evals - np.max(evals)))
        w /= np.sum(w)
        O_diag = np.real(np.sum(evecs.conj() * (O_full @ evecs), axis=0))
        O_th = float(np.dot(w, O_diag))
        viol = 1.0 - O_th
        assert viol >= analytic_lb - 1e-12
        print(f"    L={L}: beta_L={beta_L:+.6f} (|b|<={beta_max:.4f}), <O>_th={O_th:+.6f}, violation={viol:.6f} >= {analytic_lb:.4e}")
    print("[PASS] B4: Uniform-in-L Peierls + Weyl bulk ETH violation bound verified for L=3..9.")

    for L in [4, 5, 6]:
        H = build_H_XYZ_full(L, Jx, Jy, Jz, hx, hz)
        tr3_num = float(np.real(np.trace(H @ H @ H))) / (2**L)
        tr3_exact = 6.0 * L * (Jx * hx**2 + Jz * hz**2 - Jx * Jy * Jz)
        assert abs(tr3_num - tr3_exact) < 1e-10
    print(f"[PASS] B5: Tr(H^3)/2^L = 6L(Jx hx^2 + Jz hz^2 - Jx Jy Jz) verified (coeff={6*(Jx*hx**2+Jz*hz**2-Jx*Jy*Jz):+.4f} != 0 => no chiral symmetry).")

    blocks12 = xyz_momentum_blocks(12, Jx, Jy, Jz, hx, hz)
    e1 = np.sort(np.linalg.eigvalsh(blocks12[1]))
    n1 = len(e1)
    mid = e1[int(0.2 * n1):int(0.8 * n1)]
    sp = np.diff(mid)
    r_vals = np.minimum(sp[:-1], sp[1:]) / np.maximum(sp[:-1], sp[1:])
    r_mean = float(np.mean(r_vals))
    assert 0.48 < r_mean < 0.58, f"Unexpected <r>={r_mean}"
    print(f"[PASS] B5: L=12 k=1 bulk level-spacing ratio <r> = {r_mean:.4f} (GOE = 0.5307, Poisson = 0.3863).")

    Jx_sym, Jy_sym, Jz_sym, hx_sym, hz_sym = symbols('Jx Jy Jz hx hz')
    J_sym = {1: Jx_sym, 2: Jy_sym, 3: Jz_sym}
    H_sym = {1: hx_sym, 2: 0, 3: hz_sym}

    def dp_coeff(s):
        k = len(s)
        P = [s[0]]
        sgn = 1
        for m in range(1, k - 1):
            if s[m] == P[-1] or s[m] == 0:
                return 0
            _, nxt = eps_pauli(P[-1], s[m])
            e_dp, _ = eps_pauli(P[-1], nxt)
            sgn *= e_dp
            P.append(nxt)
        if s[-1] != P[-1]:
            return 0
        val = sgn
        for p in P:
            val = val * J_sym[p]
        return val

    def V_coeff(B):
        k = len(B)
        tot = 0
        for pos in range(k):
            for p in (1, 2, 3):
                if H_sym[p] != 0 and p != B[pos]:
                    _, a = eps_pauli(p, B[pos])
                    e, _ = eps_pauli(p, a)
                    A = B[:pos] + (a,) + B[pos + 1:]
                    cA = dp_coeff(A)
                    if cA != 0:
                        tot += e * H_sym[p] * cA
        return simplify(tot)

    def right_info(B):
        p = B[-1]
        if B[-2] == p:
            return None, 0
        _, a = eps_pauli(p, B[-2])
        e, _ = eps_pauli(p, a)
        return B[:-2] + (a,), e * J_sym[p]

    def left_info(B):
        p = B[0]
        if B[1] == p:
            return None, 0
        _, a = eps_pauli(p, B[1])
        e, _ = eps_pauli(p, a)
        return (a,) + B[2:], e * J_sym[p]

    for k in range(3, 11):
        def B_of(r):
            if r == 0:
                return (1,) * (k - 1) + (3 if k % 2 == 1 else 2,)
            elif r == k - 2:
                return (3 if r % 2 == 1 else 2,) + (1,) * (k - 3) + (2, 2)
            else:
                return (3 if r % 2 == 1 else 2,) + (1,) * (r - 1) + (2,) + (1,) * (k - 2 - r) + (3 if (k - r) % 2 == 1 else 2,)

        Bs = [B_of(r) for r in range(k - 1)]
        ws = [1]
        for r in range(k - 2):
            AR, Rr = right_info(Bs[r])
            AL_next, Lnext = left_info(Bs[r + 1])
            assert AR == AL_next
            ws.append(simplify(-ws[-1] * Rr / Lnext))
        assert left_info(Bs[0])[0] is None and right_info(Bs[-1])[0] is None
        total = simplify(sum(ws[r] * V_coeff(Bs[r]) for r in range(k - 1)))
        expected = (k - 1) * ((-1) ** ((k - 2) // 2)) * (Jy_sym ** ((k - 2) // 2)) * (Jz_sym ** ((k - 1) // 2)) * hz_sym * (Jx_sym - Jy_sym)
        assert simplify(total - expected) == 0, f"FAIL at k={k}: {total} != {expected}"
    print("[PASS] B6: Symbolic telescoping identity for Sub-Theorem II.5 verified for all k = 3..10.")

    L = 8
    basis_ring = build_basis(L, 3, periodic=True)
    for label, (j1, j2, j3, f1, f3), exp_nd in [
        ("XYZ M_4 (e_th=0.05) non-TI L=8", (Jx, Jy, Jz, hx, hz), 1),
        ("XYZ Shiraishi h_x=0 non-TI L=8", (-0.2, -0.5, -0.7, 0.0, 2 * np.sqrt(0.1)), 1),
        ("XYZ Jy=-Jz, hz=0 even-L edge case", (1.3, 0.7, -0.7, 0.5, 0.0), 2),
    ]:
        H_terms = []
        for j in range(L):
            H_terms.append((j1, [(j, 1), ((j + 1) % L, 1)]))
            H_terms.append((j2, [(j, 2), ((j + 1) % L, 2)]))
            H_terms.append((j3, [(j, 3), ((j + 1) % L, 3)]))
            if f1 != 0.0:
                H_terms.append((f1, [(j, 1)]))
            if f3 != 0.0:
                H_terms.append((f3, [(j, 3)]))
        nb, no, nd, mp = commutator_nullity(H_terms, basis_ring, L)
        assert nd == exp_nd, f"FAIL {label}: expected null_dim={exp_nd}, got {nd}"
        print(f"[PASS] B6 ({label}, k<=3): dim={nb}, null_dim={nd}, min_sv={mp:.4e}")


if __name__ == "__main__":
    verify_part_A()
    verify_part_B()
    print("\nALL VERIFICATION CHECKS PASSED.")
