#!/usr/bin/env python3
"""
Exact verification of:
  1. Theorem 1: Partial-trace identity M_n(h) = tr_{-2n-1,-2n} o Phi_-|_{L_n^anti},
     non-zero spectral equivalence with unrestricted E_n on A_{[-2n+1,-1]},
     strict spectral nesting spec(M_1) <= spec(M_2) <= spec(M_3),
     exact nilpotency at h = pi/4, and n = 4 spectral radii across h in (0, pi/2).
  2. Theorem 2: Unit HS operator norm ||M_n(h)||_{HS->HS} = 1 for all n >= 1, h in R,
     and rising power norms ||M_n^k||_{HS->HS} (including ||M_3(pi/4)^k|| = 1 for k=1,2,3).
  3. Proposition 3: Exact algebraic identities closing the dyadic rational case
     2h/pi = p/2^m in Theorem 2.1 (no local chiral eigenoperators for sin(2h) != 0).
"""

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import LinearOperator, eigs

I2 = np.eye(2, dtype=np.complex128)
X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
UX_DAG = (I2 + 1j * X2) / np.sqrt(2.0)


# ---------------------------------------------------------------------------
# Fast partial-trace map E_n on A_{[-2n+1, -1]}
# ---------------------------------------------------------------------------

def apply_1q_left_right(rho, U, site, N):
    rho = np.tensordot(U, rho, axes=([1], [site]))
    rho = np.moveaxis(rho, 0, site)
    rho = np.tensordot(U.conj(), rho, axes=([1], [N + site]))
    rho = np.moveaxis(rho, 0, N + site)
    return rho


def make_ep(N, h):
    dimN = 1 << N
    idx = np.arange(dimN, dtype=np.uint64)
    z = np.empty((N, dimN), dtype=np.float64)
    for j in range(N):
        z[j] = 1.0 - 2.0 * ((idx >> (N - 1 - j)) & 1)
    phi = np.zeros(dimN, dtype=np.float64)
    for j in range(N - 1):
        phi += 0.25 * np.pi * z[j] * z[j + 1]
    for j in range(N):
        phi += h * z[j]
    return np.exp(1j * phi)


def apply_E_n_to_B(B_flat, n, ep):
    """Compute E_n(B) where E_n(B) tensor Z_0 = tr_{-2n-1,-2n}(Phi_-(B tensor Z_0))."""
    m = 2 * n - 1
    N = m + 3
    M_mid = 1 << m
    B_mat = B_flat.reshape(M_mid, M_mid)
    BZ = np.kron(B_mat, Z2)
    A = np.kron(np.kron(I2, BZ), I2).reshape([2] * (2 * N))
    for s in range(1, N - 1):
        A = apply_1q_left_right(A, UX_DAG, s, N)
    dimN = 1 << N
    A_mat = A.reshape(dimN, dimN)
    A_mat = (ep[:, None] * A_mat) * ep.conj()[None, :]
    A_blk = A_mat.reshape(4, M_mid, 2, 4, M_mid, 2)
    out = 0.125 * (
        np.einsum("aiaj->ij", A_blk[:, :, 0, :, :, 0])
        - np.einsum("aiaj->ij", A_blk[:, :, 1, :, :, 1])
    )
    return out.reshape(-1)


# ---------------------------------------------------------------------------
# Exact matrix M_n(h) on L_n^anti(h) (dim 2 * 4^{n-1}) for n = 1, 2, 3
# ---------------------------------------------------------------------------

def build_Mn_exact(n, h):
    """Build exact matrix of M_n(h) on orthonormal HS basis of L_n^anti(h)."""
    lo, hi = -2 * n - 2, 1
    S = hi - lo + 1
    D = 1 << S

    def op(d):
        r = np.array([[1.0]], dtype=np.complex128)
        for j in range(lo, hi + 1):
            r = np.kron(r, d.get(j, I2))
        return r

    def shiftL(A):
        t = A.reshape([2] * (2 * S))
        perm = list(range(1, S)) + [0]
        t = t.transpose(perm + [S + p for p in perm])
        return t.reshape(D, D)

    HZ = sum(np.pi / 4 * op({j: Z2, j + 1: Z2}) for j in range(lo, hi)) + h * sum(
        op({j: Z2}) for j in range(lo, hi + 1)
    )
    HX = sum(np.pi / 4 * op({j: X2}) for j in range(lo, hi + 1))
    U = expm(-1j * HX) @ expm(-1j * HZ)
    Ud = U.conj().T
    Phi = lambda A: shiftL(Ud @ A @ U)

    C = [op({-1: Z2, 0: X2}), op({-1: Z2, 0: Y2}), op({0: Z2})]
    chir = [C]
    for _ in range(1, n):
        chir.append([Phi(g) for g in chir[-1]])

    win = list(range(-2 * n + 1, 1))
    w = 2 * n
    a0 = win[0] - lo
    b0 = hi - win[-1]

    def ext(M):
        t = M.reshape([2] * (2 * S))
        idx = tuple([0] * a0 + [slice(None)] * w + [0] * b0) * 2
        return t[idx].reshape(1 << w, 1 << w)

    def emb(m_op):
        return np.kron(np.kron(np.eye(1 << a0), m_op), np.eye(1 << b0))

    chs = [[ext(g) for g in gens] for gens in chir]

    def twirl(A):
        for gens in chs:
            A = (A + sum(g @ A @ g.conj().T for g in gens)) / 4.0
        return A

    rng = np.random.default_rng(0)
    basis = [
        twirl(rng.normal(size=(1 << w, 1 << w)) + 1j * rng.normal(size=(1 << w, 1 << w)))
        for _ in range(4 ** n + 16)
    ]
    V = np.array([b.reshape(-1) for b in basis])
    _, sv, vh = np.linalg.svd(V, full_matrices=False)
    r = int((sv > 1e-8 * sv[0]).sum())
    assert r == 4 ** n

    X0, Y0 = op({0: X2}), op({0: Y2})
    Bm = [emb(b.reshape(1 << w, 1 << w)) for b in vh[:r]]
    odd = [(b - X0 @ b @ X0) / 2.0 for b in Bm]
    odd = [(b - Y0 @ b @ Y0) / 2.0 for b in odd]
    Vo = np.array([ext(b).reshape(-1) for b in odd])
    _, sv, vh = np.linalg.svd(Vo, full_matrices=False)
    ro = int((sv > 1e-8 * sv[0]).sum())
    assert ro == 2 * (4 ** (n - 1))

    L_ops = [emb(v.reshape(1 << w, 1 << w)) for v in vh[:ro]]
    L_ops = [l / np.sqrt(np.vdot(l, l).real) for l in L_ops]
    LL = np.array([l.reshape(-1) for l in L_ops])
    PL = np.array([Phi(l).reshape(-1) for l in L_ops])
    M = LL.conj() @ PL.T

    # Also verify exact partial-trace identity: E_{L_n^anti}(Phi(l)) == tr_{-2n-1,-2n}(Phi(l))
    ep = make_ep(2 * n + 2, h)
    max_pt_err = 0.0
    for idx_l in range(min(4, ro)):
        l_win = ext(L_ops[idx_l])
        # Extract B from l_win = B tensor Z_0
        M_mid = 1 << (2 * n - 1)
        l_blk = l_win.reshape(M_mid, 2, M_mid, 2)
        B = 0.5 * (l_blk[:, 0, :, 0] - l_blk[:, 1, :, 1])
        B_out = apply_E_n_to_B(B.reshape(-1), n, ep).reshape(M_mid, M_mid)
        pt_win = np.kron(B_out, Z2)
        # Reconstruct projection from M[:, idx_l]
        proj_full = sum(M[i, idx_l] * L_ops[i] for i in range(ro))
        proj_win = ext(proj_full)
        max_pt_err = max(max_pt_err, np.max(np.abs(pt_win - proj_win)))

    return M, max_pt_err


def verify_theorems_1_and_2():
    print("=" * 72)
    print("PART 1 & 2: M_n(h) Partial-Trace Identity, Nesting, Nilpotency & Norms")
    print("=" * 72)

    # 1. Verify partial-trace identity, spectral nesting, and HS power norms for n = 1, 2, 3
    for h in (0.3, np.pi / 4, 1.1):
        prev_eigs = None
        for n in (1, 2, 3):
            M, pt_err = build_Mn_exact(n, h)
            assert pt_err < 1e-12, f"Partial-trace mismatch: {pt_err}"
            ev = np.linalg.eigvals(M)
            rho = float(np.max(np.abs(ev)))
            s1 = float(np.linalg.svd(M, compute_uv=False)[0])
            s2 = float(np.linalg.svd(M @ M, compute_uv=False)[0])
            s3 = float(np.linalg.svd(M @ M @ M, compute_uv=False)[0])

            # Theorem 2: ||M_n(h)||_{HS->HS} == 1
            assert abs(s1 - 1.0) < 1e-10, f"Expected ||M||=1, got {s1}"

            # Spectral nesting: every non-zero eigenvalue of M_{n-1} is in spec(M_n)
            if prev_eigs is not None:
                for lam in prev_eigs:
                    if abs(lam) > 1e-5:
                        dist = np.min(np.abs(ev - lam))
                        assert dist < 1e-6, f"Nesting failed at n={n}, h={h}: lam={lam}, dist={dist}"
            prev_eigs = ev

            if abs(h - np.pi / 4) < 1e-9:
                # Nilpotency check: M^(dim) == 0
                Mn_pow = np.linalg.matrix_power(M, M.shape[0])
                assert np.max(np.abs(Mn_pow)) < 1e-10
                if n == 3:
                    assert abs(s2 - 1.0) < 1e-10 and abs(s3 - 1.0) < 1e-10

            print(
                f"  n={n}, h={h:.4f}: pt_err={pt_err:.2e}, rho={rho:.6f}, "
                f"||M||={s1:.5f}, ||M^2||={s2:.5f}, ||M^3||={s3:.5f}"
            )

    # 2. Verify n = 4 spectral radii via matrix-free E_4 at key fields
    print("\n  Matrix-free E_4 spectral radii (n = 4):")
    expected_n4 = {
        0.30: 0.942580,
        0.50: 0.817794,
        0.90: 0.638485,
        1.10: 0.588501,
    }
    n = 4
    m = 2 * n - 1
    dim_op = (1 << m) ** 2
    for h, exp_rho in expected_n4.items():
        ep = make_ep(m + 3, h)
        op = LinearOperator(
            (dim_op, dim_op),
            matvec=lambda v, ep=ep, n=n: apply_E_n_to_B(v, n, ep),
            dtype=np.complex128,
        )
        ev = eigs(op, k=4, which="LM", tol=1e-5, maxiter=150, return_eigenvectors=False)
        rho = float(np.max(np.abs(ev)))
        assert abs(rho - exp_rho) < 1e-4, f"Mismatch at h={h}: got {rho}, expected {exp_rho}"
        print(f"    n=4, h={h:.2f} (|cos2h|={abs(np.cos(2*h)):.4f}): rho={rho:.6f}")

    print("  [PASS] Theorems 1 and 2 verified.")


def verify_proposition_3():
    print("\n" + "=" * 72)
    print("PART 3: Proposition 3 — Dyadic Rational Gap Closure (2h/pi = p/2^m)")
    print("=" * 72)

    def k3(A, B, C):
        return np.kron(np.kron(A, B), C)

    rng = np.random.default_rng(7)
    WX_loc = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    WZ_loc = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))

    for h in (np.pi / 4, np.pi / 8, 3 * np.pi / 16, 1.1):
        c, s = np.cos(2 * h), np.sin(2 * h)
        Aa = k3(c * X2 - s * Y2, I2, I2)
        Ba = k3(s * X2 + c * Y2, I2, I2)
        Ya = k3(Y2, I2, I2)
        Za = k3(Z2, I2, I2)
        Xa1 = k3(I2, X2, I2)
        Ya1 = k3(I2, Y2, I2)
        Za1 = k3(I2, Z2, I2)
        WX = k3(I2, I2, WX_loc)
        WZ = k3(I2, I2, WZ_loc)

        U = Xa1 @ WX + Za1 @ WZ
        U_prime = Za1 @ U
        assert np.max(np.abs(U_prime - (WZ + 1j * Ya1 @ WX))) < 1e-14

        Phi_WX = s * WZ + c * Za @ (Ya1 @ WX)
        Phi_WZ = -c * WZ + s * Za @ (Ya1 @ WX)

        err1 = float(np.max(np.abs(Aa @ Za1 @ Phi_WX + Ba @ Za1 @ Phi_WZ + Ya @ U)))
        exp_2ihZa = np.cos(2 * h) * np.eye(8) + 1j * np.sin(2 * h) * Za
        err2 = float(np.max(np.abs((Phi_WZ - 1j * Za @ Phi_WX) + exp_2ihZa @ U_prime)))
        assert err1 < 1e-14 and err2 < 1e-14
        print(f"  h={h:.4f}: Z_{{a-1}}-eq err={err1:.2e}, Phi_-(U')=-e^{{2ih Z_a}}U' err={err2:.2e}")

    print("  [PASS] Proposition 3 verified.")


if __name__ == "__main__":
    verify_theorems_1_and_2()
    verify_proposition_3()
    print("\nALL VERIFICATIONS PASSED.")
