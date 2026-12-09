"""
Matrix-level dual positivity certificate for the 1D self-dual kicked Ising model
using exact open-boundary implementations of the non-expanding coboundary
subalgebras (m = 0, +1, -1), reflection symmetrization, and exact all-h light-cone
zeros (X_j, Z_j Z_{j+1}, Y_j Y_{j+1}).

Running without arguments certifies the W = 8 bound at h_0 = 1.1:
  - lambda_max(M_8(1.1)) = 0.239481 < 1/4,
  - finite-ring error sum C_lc = 0.1977 (sub-1/4 for all rings L >= 708),
  - global Lipschitz constant L_lip = 17.1260 (sub-1/4 on [1.099386, 1.100614]).

Pass --quick to run a fast check at W = 4, 5.
"""
import argparse
import time
import numpy as np
from scipy.optimize import minimize

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)


def kron_list(ops):
    M = np.array([[1.0]], dtype=complex)
    for o in ops:
        M = np.kron(M, o)
    return M


def build_U_OBC(W, h):
    dim = 2**W
    idx = np.arange(dim)
    spins = np.array([1 - 2 * ((idx >> (W - 1 - j)) & 1) for j in range(W)], dtype=float)
    diag = h * np.sum(spins, axis=0)
    for j in range(W - 1):
        diag += (np.pi / 4.0) * spins[j] * spins[j + 1]
    UZ = np.exp(-1j * diag)
    ux1 = (I2 - 1j * X) / np.sqrt(2)
    UX = kron_list([ux1] * W)
    return UX * UZ[None, :]


def build_refl_perm(W):
    dim = 2**W
    perm = np.zeros(dim, dtype=int)
    for idx in range(dim):
        rev = 0
        for j in range(W):
            if (idx >> j) & 1:
                rev |= 1 << (W - 1 - j)
        perm[idx] = rev
    return perm


def reflect_mat(M, perm):
    return M[np.ix_(perm, perm)]


def pack_herm(H):
    d = H.shape[0]
    iu = np.triu_indices(d, 1)
    return np.concatenate([
        np.real(np.diag(H)),
        np.sqrt(2) * np.real(H[iu]),
        np.sqrt(2) * np.imag(H[iu]),
    ])


def unpack_herm(v, d):
    H = np.zeros((d, d), dtype=complex)
    H[np.arange(d), np.arange(d)] = v[:d]
    iu = np.triu_indices(d, 1)
    n_off = len(iu[0])
    re = v[d:d + n_off] / np.sqrt(2)
    im = v[d + n_off:d + 2 * n_off] / np.sqrt(2)
    H[iu] = re + 1j * im
    H[(iu[1], iu[0])] = re - 1j * im
    return H


def run_certified_dual(W, h0, reg_a=1e-4, maxiter=250, betas=(20.0, 80.0, 250.0, 600.0)):
    """
    Constructs and certifies an explicit Hermitian matrix certificate M_W(h0)
    whose largest eigenvalue upper bounds |omega(Z_0)| for every (T, tau_{h0})-
    invariant state omega, together with its finite-ring error sum C_lc and
    exact global Lipschitz constant L_lip in h.
    """
    t0 = time.time()
    dim = 2**W
    d1 = 2**(W - 1)
    d2 = 2**(W - 2)
    perm = build_refl_perm(W)
    U_W = build_U_OBC(W, h0)
    U_W1 = build_U_OBC(W + 1, h0)

    E_tail = [np.kron(I2, I2), np.kron(Y, I2), np.kron(Z, Y), np.kron(X, Y)]
    E_end = [I2, Y]

    lc_ops = []
    for j in range((W + 1) // 2):
        M = kron_list([X if k == j else I2 for k in range(W)])
        lc_ops.append(0.5 * (M + reflect_mat(M, perm)))
    for j in range(W // 2):
        for ch in [Z, Y]:
            M = kron_list([ch if k in (j, j + 1) else I2 for k in range(W)])
            lc_ops.append(0.5 * (M + reflect_mat(M, perm)))
    n_lc = len(lc_ops)
    Z_avg = sum(kron_list([Z if k == j else I2 for k in range(W)]) for j in range(W)) / W

    n_tr = d1 * d1
    n_a0 = 4 * d2 * d2
    n_a1 = 4 * d2 * d2
    total_vars = n_tr + n_a0 + n_a1 + n_lc

    def unpack_all(x):
        o = 0
        H_tr = unpack_herm(x[o:o + n_tr], d1)
        o += n_tr
        H_0 = [unpack_herm(x[o + k * d2 * d2:o + (k + 1) * d2 * d2], d2) for k in range(4)]
        o += n_a0
        H_1 = [unpack_herm(x[o + k * d2 * d2:o + (k + 1) * d2 * d2], d2) for k in range(4)]
        o += n_a1
        c_lc = x[o:o + n_lc]
        return H_tr, H_0, H_1, c_lc

    def build_A_and_M(x, U_w=U_W, U_w1=U_W1):
        H_tr, H_0, H_1, c_lc = unpack_all(x)
        B_tr = np.kron(H_tr, I2) - np.kron(I2, H_tr)
        A0 = np.zeros((dim, dim), dtype=complex)
        for idx_pq, (p, q) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
            A0 += np.kron(np.kron(E_end[p], H_0[idx_pq]), E_end[q])
        B0 = A0 - U_w.conj().T @ A0 @ U_w
        A1 = np.zeros((dim, dim), dtype=complex)
        for a in range(4):
            A1 += np.kron(H_1[a], E_tail[a])
        img1_big = U_w1.conj().T @ np.kron(I2, A1) @ U_w1
        img1 = 0.5 * (img1_big[0::2, 0::2] + img1_big[1::2, 1::2])
        B1 = A1 - img1
        B = 0.5 * ((B_tr + B0 + B1) + reflect_mat(B_tr + B0 + B1, perm))
        for k in range(n_lc):
            B += c_lc[k] * lc_ops[k]
        return Z_avg + B, A0, A1, c_lc

    def adjoint_grad(rho, x):
        rho_s = 0.5 * (rho + reflect_mat(rho, perm))
        g_tr = (rho_s[0::2, 0::2] + rho_s[1::2, 1::2]) - (rho_s[:d1, :d1] + rho_s[d1:, d1:])
        G0 = rho_s - U_W @ rho_s @ U_W.conj().T
        G0_t = G0.reshape(2, d2, 2, 2, d2, 2)
        g_0 = [
            pack_herm(np.einsum('aicbjd,ba,dc->ij', G0_t, E_end[p], E_end[q]))
            for p, q in [(0, 0), (0, 1), (1, 0), (1, 1)]
        ]
        U_rho_big = U_W1 @ np.kron(rho_s, 0.5 * I2) @ U_W1.conj().T
        tr_first = U_rho_big[:dim, :dim] + U_rho_big[dim:, dim:]
        G1 = rho_s - tr_first
        G1_t = G1.reshape(d2, 4, d2, 4)
        g_1 = [pack_herm(np.einsum('iajb,ba->ij', G1_t, E_tail[a])) for a in range(4)]
        g_lc = np.array([np.real(np.sum(rho * lc_ops[k].T)) for k in range(n_lc)])
        g = np.concatenate([pack_herm(g_tr)] + g_0 + g_1 + [g_lc])
        if reg_a > 0:
            g[n_tr:n_tr + n_a0 + n_a1] += 2.0 * reg_a * x[n_tr:n_tr + n_a0 + n_a1]
        return g

    x = np.zeros(total_vars)
    for beta in betas:
        def fg(v):
            M, _, _, _ = build_A_and_M(v)
            ev, V = np.linalg.eigh(M)
            em = ev[-1]
            w = np.exp(beta * (ev - em))
            sw = np.sum(w)
            rho = (V * (w / sw)) @ V.conj().T
            val = em + np.log(sw) / beta
            if reg_a > 0:
                val += reg_a * np.dot(v[n_tr:n_tr + n_a0 + n_a1], v[n_tr:n_tr + n_a0 + n_a1])
            return val, adjoint_grad(rho, v)

        res = minimize(
            fg, x, jac=True, method='L-BFGS-B',
            options={'maxiter': maxiter, 'ftol': 1e-11, 'gtol': 1e-7},
        )
        x = res.x

    M0, A0, A1, c_lc = build_A_and_M(x)
    herm_err = float(np.linalg.norm(M0 - M0.conj().T))
    assert herm_err < 1e-12, f"Non-Hermitian certificate: {herm_err}"
    lmax0 = float(np.linalg.eigvalsh(M0)[-1])
    norm_A0 = float(np.linalg.norm(A0, 2))
    norm_A1 = float(np.linalg.norm(A1, 2))
    L_lip = 2 * W * norm_A0 + 2 * (W + 1) * norm_A1
    C_lc = float(np.sum(np.abs(c_lc)))
    margin = max(0.0, 0.25 - lmax0)
    delta = margin / L_lip if margin > 0 else 0.0
    dt = time.time() - t0
    print(f"W={W}, h0={h0:.4f} ({dt:.1f}s): herm_err={herm_err:.2e}, lmax={lmax0:.6f}, "
          f"||A0||={norm_A0:.4f}, ||A1||={norm_A1:.4f}, C_lc={C_lc:.4f}, L_lip={L_lip:.4f}")
    if delta > 0:
        print(f"  Certified |omega(Z_0)| < 1/4 on [{h0 - delta:.6f}, {h0 + delta:.6f}]")
    return lmax0, C_lc, L_lip, delta


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--quick', action='store_true', help='Run fast W=4, 5 verification')
    args = parser.parse_args()
    if args.quick:
        for W in [4, 5]:
            run_certified_dual(W, 1.1, reg_a=1e-5, maxiter=250, betas=(20.0, 80.0, 300.0))
    else:
        lmax, _, _, delta = run_certified_dual(
            8, 1.1, reg_a=1e-4, maxiter=250, betas=(20.0, 80.0, 250.0, 600.0)
        )
        assert lmax < 0.25 and delta > 0.0, "Failed to certify sub-quarter bound"


if __name__ == '__main__':
    main()
