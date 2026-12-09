"""Verification of all-h light-cone anticommuting rays (X_0, Z_0 Z_1, Y_0 Y_1),
the sharp universal TI magnetization bound |omega(Z_0)| <= 1/2, the h = 0
counterexample omega_0, and the 3-site / 5-site TI coboundary bootstrap.
"""

import itertools
import numpy as np
from scipy.optimize import minimize

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}


def pmat(s):
    M = np.array([[1.0]], dtype=complex)
    for ch in s:
        M = np.kron(M, PAULI[ch])
    return M


def build_U(L, h, periodic=True):
    N = 1 << L
    zd = np.array([[1 - 2 * ((s >> (L - 1 - k)) & 1) for k in range(L)] for s in range(N)])
    if periodic:
        zz = (zd * np.roll(zd, -1, axis=1)).sum(1)
    else:
        zz = (zd[:, :-1] * zd[:, 1:]).sum(1)
    E = (np.pi / 4.0) * zz + h * zd.sum(1)
    kick = (I2 - 1j * X) / np.sqrt(2.0)
    K = np.array([[1.0]], dtype=complex)
    for _ in range(L):
        K = np.kron(K, kick)
    return K @ np.diag(np.exp(-1j * E))


def build_shift(L):
    N = 1 << L
    T = np.zeros((N, N), dtype=complex)
    for s in range(N):
        bits = [(s >> (L - 1 - k)) & 1 for k in range(L)]
        new_bits = [bits[(k - 1) % L] for k in range(L)]
        s2 = 0
        for b in new_bits:
            s2 = (s2 << 1) | b
        T[s2, s] = 1.0
    return T


def verify_all_h_rays():
    print("=== Theorem 2.2: All-h pairwise-anticommuting rays (L=9) ===")
    L = 9
    N = 1 << L
    T = build_shift(L)
    Td = T.conj().T
    for h in [0.0, 0.3, np.pi / 4.0, 1.1]:
        U = build_U(L, h, periodic=True)
        Ud = U.conj().T
        for name, pat, n_steps in [('X_0', 'X' + 'I' * (L - 1), 5),
                                   ('Z_0 Z_1', 'ZZ' + 'I' * (L - 2), 4),
                                   ('Y_0 Y_1', 'YY' + 'I' * (L - 2), 4)]:
            P = pmat(pat)
            ops = [P]
            O = P
            for _ in range(1, n_steps):
                O = T @ (Ud @ O @ U) @ Td
                ops.append(O)
            max_ac = max(
                np.linalg.norm(ops[i] @ ops[j] + ops[j] @ ops[i])
                for i in range(n_steps) for j in range(i + 1, n_steps)
            )
            S = sum(ops)
            sq_err = np.linalg.norm(S @ S - n_steps * np.eye(N))
            assert max_ac < 1e-11 and sq_err < 1e-11
            print(f"  h={h:.4f} {name:7s} (N={n_steps}): max||{{A_i,A_j}}||={max_ac:.2e}, ||S^2-NI||={sq_err:.2e}")


def verify_universal_half_bound_and_h0_state():
    print("\n=== Theorem 2.3: Sharp |omega(Z_0)| <= 1/2 and h=0 counterexample ===")
    M = 0.25 * (pmat('ZI') + pmat('IZ') - pmat('YI') - pmat('IY')) - 0.25 * (pmat('ZZ') + pmat('YY'))
    ev = np.linalg.eigvalsh(M)
    assert abs(ev[-1] - 0.5) < 1e-12
    print(f"  2-site certificate eigenvalues: {np.round(ev, 6)} (max = {ev[-1]:.6f})")

    L = 6
    U0 = build_U(L, 0.0, periodic=True)
    T = build_shift(L)
    v0 = np.array([1.0, 0.0], dtype=complex)
    vm = np.array([1.0, -1j], dtype=complex) / np.sqrt(2.0)
    psi0 = np.array([1.0], dtype=complex)
    for j in range(L):
        psi0 = np.kron(psi0, v0 if j % 2 == 0 else vm)
    psi1 = T @ psi0
    overlap = abs(np.vdot(psi1, U0 @ psi0))
    assert abs(overlap - 1.0) < 1e-12
    rho0 = 0.5 * (np.outer(psi0, psi0.conj()) + np.outer(psi1, psi1.conj()))
    comm_U = np.linalg.norm(U0 @ rho0 @ U0.conj().T - rho0)
    comm_T = np.linalg.norm(T @ rho0 @ T.conj().T - rho0)
    z0_val = np.trace(rho0 @ pmat('Z' + 'I' * (L - 1))).real
    assert comm_U < 1e-12 and comm_T < 1e-12 and abs(z0_val - 0.5) < 1e-12
    print(f"  h=0 state omega_0 (L={L}): ||tau_0(rho0)-rho0||={comm_U:.2e}, ||T(rho0)-rho0||={comm_T:.2e}, omega_0(Z_0)={z0_val:.6f}")


def closed_form_ti_3site(h):
    c = abs(np.cos(2.0 * h))
    s = abs(np.sin(2.0 * h))
    if s < 1e-12:
        M = 4.0
    elif s * s <= c:
        M = (1.0 + c) ** 2
    else:
        M = 1.0 + 1.0 / (s * s)
    return np.sqrt(M / (4.0 + M))


def run_ti_bootstrap(n, h):
    Nn = 1 << n
    c = n // 2
    U = build_U(n, h, periodic=False)
    Ud = U.conj().T
    Z0 = pmat('I' * c + 'Z' + 'I' * (n - 1 - c))

    dirs = []
    for pat in itertools.product('IXYZ', repeat=n - 2):
        if all(ch == 'I' for ch in pat):
            continue
        P = pmat('I' + ''.join(pat) + 'I')
        dirs.append(Ud @ P @ U - P)
    for pat in itertools.product('IXYZ', repeat=n - 1):
        if all(ch == 'I' for ch in pat):
            continue
        Q = pmat(''.join(pat) + 'I')
        TQ = pmat('I' + ''.join(pat))
        dirs.append(TQ - Q)
    for j in range(n):
        s = ['I'] * n
        s[j] = 'X'
        O = pmat(''.join(s))
        dirs.append(O)
        if 1 <= j <= n - 2:
            dirs.append(Ud @ O @ U)
    for j in range(n - 1):
        for ch in ('Z', 'Y'):
            s = ['I'] * n
            s[j] = ch
            s[j + 1] = ch
            O = pmat(''.join(s))
            dirs.append(O)
            if ch == 'Z' and 1 <= j <= n - 3:
                dirs.append(Ud @ O @ U)

    V = np.array([D.ravel() for D in dirs])
    Vr = np.hstack([V.real, V.imag])
    U_svd, S_svd, _ = np.linalg.svd(Vr.T, full_matrices=False)
    U_svd = U_svd[:, S_svd > 1e-8]
    m_dim = U_svd.shape[1]
    D_arr = (U_svd[:Nn * Nn, :].T + 1j * U_svd[Nn * Nn:, :].T).reshape(m_dim, Nn, Nn)
    D_arr = (D_arr + np.swapaxes(D_arr.conj(), 1, 2)) / 2.0

    def obj(x, beta):
        M = Z0 + np.tensordot(x, D_arr, 1)
        ev, Vv = np.linalg.eigh(M)
        mx = ev[-1]
        wt = np.exp(beta * (ev - mx))
        Zp = wt.sum()
        Rmat = (Vv * wt) @ Vv.conj().T / Zp
        g = np.real(np.einsum('kij,ji->k', D_arr, Rmat))
        return mx + np.log(Zp) / beta, g

    x = np.zeros(m_dim)
    for beta in [20.0, 200.0, 2000.0]:
        x = minimize(obj, x, args=(beta,), jac=True, method='L-BFGS-B', options={'maxiter': 1000}).x
    return float(np.linalg.eigvalsh(Z0 + np.tensordot(x, D_arr, 1))[-1])


def verify_proposition_24():
    print("\n=== Proposition 2.4: Closed-form 3-site TI bound and 3/5-site TI bootstrap ===")
    for h in [0.0, 0.3, np.pi / 4.0, 1.1]:
        cf = closed_form_ti_3site(h)
        b3 = run_ti_bootstrap(3, h)
        b5 = run_ti_bootstrap(5, h)
        if abs(h) < 1e-12:
            assert b3 >= 0.5 - 1e-5 and b5 >= 0.5 - 1e-5
        print(f"  h={h:.4f}: closed-form(3)={cf:.6f}, TI-boot(3)={b3:.6f}, TI-boot(5)={b5:.6f}")


if __name__ == '__main__':
    verify_all_h_rays()
    verify_universal_half_bound_and_h0_state()
    verify_proposition_24()
    print("\nALL CHECKS PASSED.")
