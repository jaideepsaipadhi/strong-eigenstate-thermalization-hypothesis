"""Verification script for:
  1. Theorem 3.1: Exact (T, tau_{pi/2})-invariant period-4 product state omega_{pi/2}
     with omega_{pi/2}(Z_0) = +1/4 (and finite-ring joint eigenstates on L = 4, 8).
  2. Lemma 4.1: Exact all-h light-cone anticommutation {T^{+-(t-1)} tau_h^t(Z_0), Z_0} = 0
     for t = 1..4 and generic h.
"""

import numpy as np

I2 = np.eye(2, dtype=complex)
X2 = np.array([[0, 1], [1, 0]], dtype=complex)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z2 = np.array([[1, 0], [0, -1]], dtype=complex)


def build_U_T(L, h):
    dim = 1 << L
    diag = np.zeros(dim, dtype=float)
    for s in range(dim):
        bits = [(s >> (L - 1 - j)) & 1 for j in range(L)]
        spins = [1 - 2 * b for b in bits]
        e_zz = sum(spins[j] * spins[(j + 1) % L] for j in range(L))
        e_z = sum(spins)
        diag[s] = -(np.pi / 4) * e_zz - h * e_z
    Uz = np.diag(np.exp(1j * diag))
    ux = (I2 - 1j * X2) / np.sqrt(2)
    Ux = ux
    for _ in range(L - 1):
        Ux = np.kron(Ux, ux)
    U = Ux @ Uz
    T = np.zeros((dim, dim), dtype=complex)
    for s in range(dim):
        s2 = (s >> 1) | ((s & 1) << (L - 1))
        T[s2, s] = 1.0
    return U, T


def verify_theorem_3_1():
    """Verify exact (T, tau_{pi/2})-invariant state omega_{pi/2} with omega_{pi/2}(Z_0) = +1/4."""
    ket0 = np.array([1.0, 0.0], dtype=complex)
    ketpy = np.array([1.0, 1j], dtype=complex) / np.sqrt(2)
    ketmy = np.array([1.0, -1j], dtype=complex) / np.sqrt(2)

    for L in [4, 8]:
        U, T = build_U_T(L, np.pi / 2)
        psi = np.array([1.0 + 0j])
        for _ in range(L // 4):
            for k in [ket0, ketpy, ket0, ketmy]:
                psi = np.kron(psi, k)

        # Verify U^2 |psi> = phase * T^2 |psi>
        psi_u2 = U @ (U @ psi)
        psi_t2 = T @ (T @ psi)
        ov = abs(np.vdot(psi_t2, psi_u2))
        assert abs(ov - 1.0) < 1e-13

        # Build 8-coset invariant state rho
        rho = np.zeros((1 << L, 1 << L), dtype=complex)
        for a in range(4):
            for b in range(2):
                v = psi.copy()
                for _ in range(b):
                    v = U @ v
                for _ in range(a):
                    v = T @ v
                rho += np.outer(v, v.conj()) / 8.0

        Z0 = Z2
        Y0 = Y2
        for _ in range(L - 1):
            Z0 = np.kron(Z0, I2)
            Y0 = np.kron(Y0, I2)

        err_U = np.linalg.norm(U @ rho @ U.conj().T - rho)
        err_T = np.linalg.norm(T @ rho @ T.conj().T - rho)
        exp_Z0 = np.real(np.trace(rho @ Z0))
        exp_Y0 = np.real(np.trace(rho @ Y0))
        assert err_U < 1e-13
        assert err_T < 1e-13
        assert abs(exp_Z0 - 0.25) < 1e-13
        assert abs(exp_Y0 + 0.25) < 1e-13
        print(
            f"[PASS] Theorem 3.1 (h=pi/2, L={L}): |<T^2 psi|U^2 psi>|={ov:.12f}, "
            f"||[U,rho]||={err_U:.2e}, ||[T,rho]||={err_T:.2e}, "
            f"omega(Z_0)={exp_Z0:+.6f}, omega(Y_0)={exp_Y0:+.6f}"
        )


def mul_p1(a, b):
    if a == 0:
        return 1, b
    if b == 0:
        return 1, a
    if a == b:
        return 1, 0
    if (a, b) in [(1, 2), (2, 3), (3, 1)]:
        return 1j, 6 - a - b
    return -1j, 6 - a - b


def mul_str(s1, s2):
    d = dict(s1)
    ph = 1 + 0j
    for k, v in s2:
        if k in d:
            p, nv = mul_p1(d[k], v)
            ph *= p
            if nv == 0:
                del d[k]
            else:
                d[k] = nv
        else:
            d[k] = v
    return ph, tuple(sorted(d.items()))


def add_op(op, s, c):
    if abs(c) < 1e-13:
        return
    op[s] = op.get(s, 0j) + c
    if abs(op[s]) < 1e-13:
        del op[s]


def mul_op(op1, op2):
    res = {}
    for s1, c1 in op1.items():
        for s2, c2 in op2.items():
            ph, s = mul_str(s1, s2)
            add_op(res, s, c1 * c2 * ph)
    return res


def tau_single(site, p, h):
    c, s = np.cos(2 * h), np.sin(2 * h)
    if p == 2:
        return {((site, 3),): -1.0}
    if p == 1:
        res = {}
        add_op(res, ((site - 1, 3), (site, 1), (site + 1, 3)), -c)
        add_op(res, ((site - 1, 3), (site, 2), (site + 1, 3)), s)
        return res
    if p == 3:
        res = {}
        add_op(res, ((site - 1, 3), (site, 1), (site + 1, 3)), -s)
        add_op(res, ((site - 1, 3), (site, 2), (site + 1, 3)), -c)
        return res


def tau_op(op, h):
    res = {}
    for st, coeff in op.items():
        cur = {(): coeff}
        for site, p in st:
            cur = mul_op(cur, tau_single(site, p, h))
        for k, v in cur.items():
            add_op(res, k, v)
    return res


def shift_op(op, dx):
    return {tuple((s + dx, p) for s, p in st): c for st, c in op.items()}


def anticom_norm(op1, op2):
    ac = {}
    for s1, c1 in op1.items():
        for s2, c2 in op2.items():
            ph1, s = mul_str(s1, s2)
            ph2, _ = mul_str(s2, s1)
            add_op(ac, s, c1 * c2 * (ph1 + ph2))
    return np.sqrt(sum(abs(v) ** 2 for v in ac.values()))


def verify_lemma_4_1():
    """Verify {T^{+-(t-1)} tau_h^t(Z_0), Z_0} = 0 for t = 1..4 and multiple h."""
    Z0 = {((0, 3),): 1.0}
    for h in [0.0, 0.3, np.pi / 4, 1.1, np.pi / 2]:
        cur = Z0
        for t in range(1, 5):
            cur = tau_op(cur, h)
            ac_minus = anticom_norm(shift_op(cur, -(t - 1)), Z0)
            ac_plus = anticom_norm(shift_op(cur, +(t - 1)), Z0)
            assert ac_minus < 1e-12, f"Failed at h={h}, t={t}: {ac_minus}"
            assert ac_plus < 1e-12, f"Failed at h={h}, t={t}: {ac_plus}"
    print("[PASS] Lemma 4.1: Exact all-h light-cone anticommutation {T^{+-(t-1)} tau_h^t(Z_0), Z_0} = 0 verified (t=1..4).")


if __name__ == "__main__":
    verify_theorem_3_1()
    verify_lemma_4_1()
