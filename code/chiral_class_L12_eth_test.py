#!/usr/bin/env python3
"""
Exact T^2-momentum-blocked L=8 and L=12 test of diagonal thermalization in the
index-protected eigenspace K = ker(U^2 - 1) (dim K = 2^{L/2}) of generic
C-odd chiral Floquet drives U = exp(-i H_2) exp(-i H_1).

Setup:
  - Ring of length L divisible by 4 (L = 8, 12).
  - Chiral operator C = \prod_{even j} X_j \prod_{odd j} Z_j, C^2 = I.
  - Translation-invariant (under T^2) local Hamiltonians H_1, H_2 anticommuting
    with C: C H_alpha C = -H_alpha.
  - Diagonalizes U exactly in the L/2 momentum sectors of T^2 (at L=12, 6 blocks
    of size ~682) and computes max_{|\psi> in K} |<\psi|A|\psi>| = ||P_K A P_K||_op
    against the Haar-random subspace scaling 2 * sqrt(dim K / 2^L) = 2 * 2^{-L/4}.
"""

from itertools import product
import numpy as np
from scipy.linalg import expm


def anticommutes_with_C(p_tuple):
    cnt = 0
    for j, p in enumerate(p_tuple):
        if p == 0:
            continue
        if j % 2 == 0:
            if p in (2, 3):
                cnt += 1
        else:
            if p in (1, 2):
                cnt += 1
    return (cnt % 2) == 1


def generate_C_odd_terms(maxbody):
    terms = []
    for start in (0, 1):
        for width in range(1, maxbody + 1):
            for pat in product((0, 1, 2, 3), repeat=width):
                if pat[0] == 0 or pat[-1] == 0:
                    continue
                full = (0,) * start + pat
                if anticommutes_with_C(full):
                    terms.append((start, pat))
    return terms


def build_T2_orbits(L):
    N = 1 << L
    visited = np.zeros(N, dtype=bool)
    orbits = []
    for s in range(N):
        if visited[s]:
            continue
        orb = []
        cur = s
        while not visited[cur]:
            visited[cur] = True
            orb.append(cur)
            cur = ((cur >> 2) | ((cur & 3) << (L - 2)))
        orbits.append(orb)
    return orbits


def apply_pauli_string_to_state(s, L, site_start, pat):
    phase = 1.0 + 0.0j
    out = s
    for offset, p in enumerate(pat):
        if p == 0:
            continue
        j = (site_start + offset) % L
        bit_pos = L - 1 - j
        bit = (out >> bit_pos) & 1
        if p == 1:
            out ^= (1 << bit_pos)
        elif p == 2:
            out ^= (1 << bit_pos)
            phase *= (1j if bit == 0 else -1j)
        elif p == 3:
            if bit == 1:
                phase = -phase
    return out, phase


def build_momentum_blocks_H(L, coeffs_terms, orbits):
    N = 1 << L
    M = L // 2
    orb_id = np.empty(N, dtype=np.int32)
    orb_pos = np.empty(N, dtype=np.int32)
    orb_len = np.array([len(o) for o in orbits], dtype=np.int32)
    for idx, orb in enumerate(orbits):
        for pos, s in enumerate(orb):
            orb_id[s] = idx
            orb_pos[s] = pos

    sector_orbs = []
    orb_to_sec_idx = []
    for k in range(M):
        sel = [i for i, o in enumerate(orbits) if (k * len(o)) % M == 0]
        sector_orbs.append(sel)
        orb_to_sec_idx.append({oi: j for j, oi in enumerate(sel)})

    H_blocks = [np.zeros((len(sel), len(sel)), dtype=complex) for sel in sector_orbs]
    omegas = [np.exp(2j * np.pi * k / M) for k in range(M)]

    for oi, orb in enumerate(orbits):
        s_a = orb[0]
        La = len(orb)
        acc = {}
        for coeff, start, pat in coeffs_terms:
            for m in range(M):
                s_out, ph = apply_pauli_string_to_state(s_a, L, (start + 2 * m) % L, pat)
                acc[s_out] = acc.get(s_out, 0.0j) + coeff * ph
        for s_out, amp in acc.items():
            if abs(amp) < 1e-15:
                continue
            ob = orb_id[s_out]
            pos_b = orb_pos[s_out]
            Lb = orb_len[ob]
            fac = np.sqrt(La / Lb) * amp
            for k in range(M):
                mp = orb_to_sec_idx[k]
                if oi in mp and ob in mp:
                    H_blocks[k][mp[ob], mp[oi]] += fac * (omegas[k] ** (-pos_b))
    return H_blocks, sector_orbs


def lift_vector_to_full(v_sec, sel_orbs, orbits, k, M, N):
    psi = np.zeros(N, dtype=complex)
    omega = np.exp(2j * np.pi * k / M)
    for j, oi in enumerate(sel_orbs):
        amp = v_sec[j]
        if abs(amp) < 1e-15:
            continue
        orb = orbits[oi]
        norm = 1.0 / np.sqrt(len(orb))
        for r, s in enumerate(orb):
            psi[s] += amp * norm * (omega ** r)
    return psi


def apply_local_obs_to_matrix(K_mat, L, site_start, pat):
    N = 1 << L
    idx = np.arange(N)
    out_idx = idx.copy()
    phase = np.ones(N, dtype=complex)
    for offset, p in enumerate(pat):
        if p == 0:
            continue
        j = (site_start + offset) % L
        bit_pos = L - 1 - j
        bit = (out_idx >> bit_pos) & 1
        if p == 1:
            out_idx ^= (1 << bit_pos)
        elif p == 2:
            out_idx ^= (1 << bit_pos)
            phase *= np.where(bit == 0, 1j, -1j)
        elif p == 3:
            phase *= np.where(bit == 1, -1.0, 1.0)
    AK = np.empty_like(K_mat)
    AK[out_idx, :] = phase[:, None] * K_mat
    return AK


def run_test(L, maxbody, seed):
    rng = np.random.default_rng(seed)
    terms = generate_C_odd_terms(maxbody)
    c1 = rng.normal(scale=0.5 / np.sqrt(len(terms)), size=len(terms))
    c2 = rng.normal(scale=0.5 / np.sqrt(len(terms)), size=len(terms))
    H1_terms = [(c1[i], t[0], t[1]) for i, t in enumerate(terms)]
    H2_terms = [(c2[i], t[0], t[1]) for i, t in enumerate(terms)]

    orbits = build_T2_orbits(L)
    H1_blocks, sector_orbs = build_momentum_blocks_H(L, H1_terms, orbits)
    H2_blocks, _ = build_momentum_blocks_H(L, H2_terms, orbits)

    M = L // 2
    N = 1 << L
    K_vecs = []
    for k in range(M):
        H1 = H1_blocks[k]
        H2 = H2_blocks[k]
        assert np.linalg.norm(H1 - H1.conj().T) < 1e-12
        assert np.linalg.norm(H2 - H2.conj().T) < 1e-12
        U_k = expm(-1j * H2) @ expm(-1j * H1)
        evals, evecs = np.linalg.eig(U_k)
        idx_pm = np.where(np.abs(evals**2 - 1.0) < 1e-8)[0]
        for idx in idx_pm:
            v_full = lift_vector_to_full(evecs[:, idx], sector_orbs[k], orbits, k, M, N)
            K_vecs.append(v_full)

    K_mat, _ = np.linalg.qr(np.column_stack(K_vecs))
    dim_K = K_mat.shape[1]
    assert dim_K == (1 << (L // 2)), f"Expected dim_K={1<<(L//2)}, got {dim_K}"

    obs_list = [
        ("X0", 0, (1,)),
        ("Z0", 0, (3,)),
        ("X1", 1, (1,)),
        ("Z1", 1, (3,)),
        ("Z0Z1", 0, (3, 3)),
        ("X0X1", 0, (1, 1)),
        ("Z0Z2", 0, (3, 0, 3)),
    ]
    res = {}
    for name, st, pat in obs_list:
        AK = apply_local_obs_to_matrix(K_mat, L, st, pat)
        P_A_P = K_mat.conj().T @ AK
        res[name] = float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (P_A_P + P_A_P.conj().T)))))
    return dim_K, res


if __name__ == "__main__":
    print("Exact T^2-momentum-blocked test of chiral-class index subspace local ETH")
    print("Benchmark: Haar-random subspace 2*sqrt(dim K / 2^L) = 2 * 2^{-L/4}")
    print("-" * 78)
    for L in (8, 12):
        rand_scale = 2.0 * (2.0 ** (-L / 4.0))
        for maxbody in (2, 3):
            vals_all = []
            for seed in (101, 202, 303):
                dim_K, res = run_test(L, maxbody, seed)
                vals_all.append(res)
            means = {k: np.mean([v[k] for v in vals_all]) for k in vals_all[0]}
            maxs = {k: np.max([v[k] for v in vals_all]) for k in vals_all[0]}
            s_mean = " ".join(f"{k}={means[k]:.3f}" for k in means)
            print(f"L={L:2d} maxbody={maxbody} dimK={dim_K:2d} rand={rand_scale:.3f} (3-seed mean) | {s_mean}")
            s_max = " ".join(f"{k}={maxs[k]:.3f}" for k in maxs)
            print(f"{'':41s} (3-seed max ) | {s_max}")
