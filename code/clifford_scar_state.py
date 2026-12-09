"""Verification of the exact period-2 stabilizer scar state omega_* at h = pi/4
(Theorem 5.1): infinite-chain commutativity and recurrence
tau_{pi/4}^2(b_m) = a_m b_{m-1} b_m b_{m+1}, rank-1 invariance on even rings
L = 4, 6, 8, 10, and omega_*(X_0 X_1) = -1/4.
"""

import itertools
import numpy as np

MUL = {
    ('I', 'I'): (0, 'I'), ('I', 'X'): (0, 'X'), ('I', 'Y'): (0, 'Y'), ('I', 'Z'): (0, 'Z'),
    ('X', 'I'): (0, 'X'), ('Y', 'I'): (0, 'Y'), ('Z', 'I'): (0, 'Z'),
    ('X', 'X'): (0, 'I'), ('Y', 'Y'): (0, 'I'), ('Z', 'Z'): (0, 'I'),
    ('X', 'Y'): (1, 'Z'), ('Y', 'X'): (3, 'Z'),
    ('Y', 'Z'): (1, 'X'), ('Z', 'Y'): (3, 'X'),
    ('Z', 'X'): (1, 'Y'), ('X', 'Z'): (3, 'Y'),
}


def mul(p1, p2):
    ph = (p1[0] + p2[0]) % 4
    d = dict(p1[1])
    for k, v in p2[1].items():
        cur = d.get(k, 'I')
        dp, nv = MUL[(cur, v)]
        ph = (ph + dp) % 4
        if nv == 'I':
            d.pop(k, None)
        else:
            d[k] = nv
    return (ph, d)


def tau_pi4(p):
    res = (p[0], {})
    for j in sorted(p[1].keys()):
        v = p[1][j]
        if v == 'X':
            fac = (0, {j - 1: 'Z', j: 'Y', j + 1: 'Z'})
        elif v == 'Y':
            fac = (2, {j: 'Z'})
        elif v == 'Z':
            fac = (2, {j - 1: 'Z', j: 'X', j + 1: 'Z'})
        res = mul(res, fac)
    return res


def anticomm(p1, p2):
    return sum(1 for k, v in p1[1].items() if p2[1].get(k) not in (None, v)) % 2


def verify_infinite_chain_relations():
    print("=== Theorem 5.1 (Infinite chain): Stabilizer group relations ===")
    a = {m: (2, {2 * m: 'X', 2 * m + 1: 'X'}) for m in range(-4, 5)}
    b = {m: tau_pi4(tau_pi4(a[m])) for m in range(-4, 5)}

    expected_b0 = (2, {-2: 'Z', -1: 'Y', 0: 'Y', 1: 'Y', 2: 'Y', 3: 'Z'})
    assert b[0] == expected_b0
    print("  b_0 = tau^2(a_0) = -Z_{-2} Y_{-1} Y_0 Y_1 Y_2 Z_3 verified.")

    gens = list(a.values()) + list(b.values())
    for i in range(len(gens)):
        for j in range(i + 1, len(gens)):
            assert anticomm(gens[i], gens[j]) == 0
    print(f"  All {len(gens)} generators {{a_m, b_m}} (m=-4..4) pairwise commute.")

    lhs = tau_pi4(tau_pi4(b[0]))
    rhs = mul(mul(mul(a[0], b[-1]), b[0]), b[1])
    assert lhs == rhs
    print("  Exact recurrence tau_{pi/4}^2(b_m) = a_m b_{m-1} b_m b_{m+1} verified.")


def verify_finite_rings():
    print("\n=== Theorem 5.1 (Finite even rings L=4, 6, 8, 10) ===")
    I2 = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    mp = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}

    def pmat(s):
        M = np.array([[1.0]], dtype=complex)
        for ch in s:
            M = np.kron(M, mp[ch])
        return M

    kick = (I2 - 1j * X) / np.sqrt(2.0)

    for L in [4, 6, 8, 10]:
        N = 1 << L
        zd = np.array([[1 - 2 * ((s >> (L - 1 - k)) & 1) for k in range(L)] for s in range(N)])
        E = (np.pi / 4.0) * (zd * np.roll(zd, -1, axis=1)).sum(1) + (np.pi / 4.0) * zd.sum(1)
        K = np.array([[1.0]], dtype=complex)
        for _ in range(L):
            K = np.kron(K, kick)
        U = K @ np.diag(np.exp(-1j * E))
        U2 = U @ U

        T = np.zeros((N, N), dtype=complex)
        for s in range(N):
            bits = [(s >> (L - 1 - k)) & 1 for k in range(L)]
            new_bits = [bits[(k - 1) % L] for k in range(L)]
            s2 = 0
            for b in new_bits:
                s2 = (s2 << 1) | b
            T[s2, s] = 1.0

        Proj = np.eye(N, dtype=complex)
        for m in range(L // 2):
            arr = ['I'] * L
            arr[2 * m] = 'X'
            arr[2 * m + 1] = 'X'
            a_m = -pmat(''.join(arr))
            b_m = U2.conj().T @ a_m @ U2
            Proj = Proj @ ((np.eye(N) + a_m) / 2.0) @ ((np.eye(N) + b_m) / 2.0)

        dim = np.trace(Proj).real
        comm_U2 = np.linalg.norm(U2 @ Proj - Proj @ U2)
        comm_T2 = np.linalg.norm((T @ T) @ Proj - Proj @ (T @ T))
        assert abs(dim - 1.0) < 1e-12 and comm_U2 < 1e-12 and comm_T2 < 1e-12

        rho_star = np.zeros((N, N), dtype=complex)
        for Ta in [np.eye(N), T]:
            for Ub in [np.eye(N), U]:
                V = Ta @ Ub
                rho_star += V @ Proj @ V.conj().T
        rho_star /= 4.0

        inv_U = np.linalg.norm(U @ rho_star @ U.conj().T - rho_star)
        inv_T = np.linalg.norm(T @ rho_star @ T.conj().T - rho_star)
        xx_val = np.trace(rho_star @ pmat('XX' + 'I' * (L - 2))).real
        assert inv_U < 1e-12 and inv_T < 1e-12
        if L >= 8:
            assert abs(xx_val + 0.25) < 1e-12
        print(f"  L={L:2d}: dim(Proj)={dim:.4f}, ||[U^2,Proj]||={comm_U2:.2e}, omega_*(X_0 X_1)={xx_val:+.6f}")

        if L == 10:
            nonzero = []
            for W in range(1, 4):
                for pat in itertools.product('IXYZ', repeat=W):
                    if pat[0] == 'I' or pat[-1] == 'I':
                        continue
                    s = ''.join(pat)
                    val = np.trace(rho_star @ pmat(s + 'I' * (L - W))).real
                    if abs(val) > 1e-9:
                        nonzero.append((s, round(val, 6)))
            assert nonzero == [('XX', -0.25)]
            print(f"  L=10: nonzero diameter <= 3 Pauli expectations of omega_*: {nonzero}")


if __name__ == '__main__':
    verify_infinite_chain_relations()
    verify_finite_rings()
    print("\nALL CHECKS PASSED.")
