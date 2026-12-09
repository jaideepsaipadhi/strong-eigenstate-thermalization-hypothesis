"""Verification of the Frobenius light-cone idempotent theorem (Theorem 3.1),
the characteristic-2 Cantor-set theorem for Z_0 at h = pi/4 (Lemma 4.1 &
Theorem 4.2), and the exact near-Clifford operator-norm drift bound (Theorem 6.1).
"""

import numpy as np


def verify_frobenius_idempotent():
    print("=== Theorem 3.1: Frobenius idempotent E_W = A_W^{D_W} = E_W^2 over F_2 ===")
    B0 = np.array([[0, 0], [1, 1]], dtype=int)
    B1 = np.array([[1, 1], [1, 0]], dtype=int)
    B2 = np.array([[0, 0], [1, 1]], dtype=int)

    def build_AW(W):
        A = np.zeros((2 * W, 2 * W), dtype=int)
        for i in range(W):
            A[2 * i:2 * i + 2, 2 * i:2 * i + 2] = B0
            if i + 1 < W:
                A[2 * (i + 1):2 * (i + 1) + 2, 2 * i:2 * i + 2] = B1
            if i + 2 < W:
                A[2 * (i + 2):2 * (i + 2) + 2, 2 * i:2 * i + 2] = B2
        return A

    def mat_pow_f2(M, k):
        res = np.eye(M.shape[0], dtype=int)
        base = M % 2
        while k > 0:
            if k & 1:
                res = (res @ base) % 2
            base = (base @ base) % 2
            k >>= 1
        return res

    for W in range(1, 10):
        D = 1
        while D < W:
            D <<= 1
        AW = build_AW(W)
        EW = mat_pow_f2(AW, D)
        assert np.array_equal(EW, (EW @ EW) % 2), f"Not idempotent at W={W}"
        J = np.zeros((2 * W, 2 * W), dtype=int)
        for i in range(W):
            J[2 * i, 2 * i + 1] = 1
            J[2 * i + 1, 2 * i] = 1
        JE = (J @ EW) % 2
        if W <= 6:
            N = 1 << (2 * W)
            cnt = 0
            for mask in range(N):
                v = np.array([(mask >> b) & 1 for b in range(2 * W)], dtype=int)
                if int(v @ JE @ v) % 2 == 1:
                    cnt += 1
            print(f"  W={W}, D_W={D:2d}: E_W^2 = E_W verified; q=1 count = {cnt}/{N} ({cnt / N:.6f})")
        else:
            print(f"  W={W}, D_W={D:2d}: E_W^2 = E_W verified")


def verify_cantor_set_and_doubling():
    print("\n=== Lemma 4.1 & Theorem 4.2: Char-2 doubling and Cantor set C_m ===")

    def poly_add(p, q):
        res = dict(p)
        for k, v in q.items():
            nv = (res.get(k, 0) + v) % 2
            if nv:
                res[k] = nv
            else:
                res.pop(k, None)
        return res

    def poly_mul_t(p):
        res = {}
        for k, v in p.items():
            for d in (-1, 0, 1):
                nv = (res.get(k + d, 0) + v) % 2
                if nv:
                    res[k + d] = nv
                else:
                    res.pop(k + d, None)
        return res

    def sq_u(p):
        return {2 * k: v for k, v in p.items()}

    a = [{}, {0: 1}]
    for _ in range(2, 200):
        a.append(poly_add(poly_mul_t(a[-1]), a[-2]))

    for n in range(1, 90):
        assert a[2 * n] == poly_mul_t(sq_u(a[n]))
        assert a[2 * n + 1] == poly_add(sq_u(a[n + 1]), sq_u(a[n]))
    print("  Verified a_{2n}(u) = t(u) a_n(u^2) and a_{2n+1}(u) = a_{n+1}(u^2) + a_n(u^2) for n=1..89.")

    for m in range(1, 5):
        pts = []
        for mask in range(1 << m):
            t = sum(2 * (4 ** k) for k in range(m) if (mask >> k) & 1)
            x = sum(-(4 ** k) for k in range(m) if (mask >> k) & 1)
            pts.append((t, x))
        bad = 0
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                dt = abs(pts[i][0] - pts[j][0])
                dx = abs(pts[i][1] - pts[j][1])
                if a[dt].get(dx, 0) != 1:
                    bad += 1
        assert bad == 0
        print(f"  C_{m}: |C_{m}|={len(pts):2d}, t_max={max(p[0] for p in pts):3d}, pairs={len(pts) * (len(pts) - 1) // 2:3d}, bad={bad}")


def verify_drift_bound():
    print("\n=== Theorem 6.1: Exact near-Clifford operator-norm drift bound ===")
    L = 9
    N = 1 << L
    I2 = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    zd = np.array([[1 - 2 * ((s >> (L - 1 - k)) & 1) for k in range(L)] for s in range(N)])
    zz = (zd * np.roll(zd, -1, axis=1)).sum(1)
    kick = (I2 - 1j * X) / np.sqrt(2.0)
    K = np.array([[1.0]], dtype=complex)
    for _ in range(L):
        K = np.kron(K, kick)

    def make_U(h):
        return K @ np.diag(np.exp(-1j * ((np.pi / 4.0) * zz + h * zd.sum(1))))

    U0 = make_U(np.pi / 4.0)
    Z0 = np.array([[1.0]], dtype=complex)
    for k in range(L):
        Z0 = np.kron(Z0, Z if k == L // 2 else I2)

    for delta in [1e-3, 1e-2, 5e-2]:
        Uh = make_U(np.pi / 4.0 + delta)
        O0, Oh = Z0.copy(), Z0.copy()
        for t in range(1, 4):
            O0 = U0.conj().T @ O0 @ U0
            Oh = Uh.conj().T @ Oh @ Uh
            diff = np.linalg.norm(Oh - O0, 2)
            bound = 2.0 * abs(delta) * t * (1 + t + 1)
            assert diff <= bound + 1e-12
            if t == 3:
                print(f"  delta={delta:.3f}, t={t}: ||tau_h^t(Z_0)-tau_{{pi/4}}^t(Z_0)|| = {diff:.6f} <= {bound:.6f}")


if __name__ == '__main__':
    verify_frobenius_idempotent()
    verify_cantor_set_and_doubling()
    verify_drift_bound()
    print("\nALL CHECKS PASSED.")
