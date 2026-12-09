"""Verification script for exact 2-site coboundaries, the universal rank-1
magnetization bound, the 3-site conditional Bloch-sphere bound, and the
reflection-symmetric W=5 TI coboundary bootstrap for the self-dual KIM.
"""

from itertools import product
import numpy as np
from scipy.optimize import minimize

I2 = np.eye(2, dtype=complex)
X2 = np.array([[0, 1], [1, 0]], dtype=complex)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
P = [I2, X2, Y2, Z2]


def kron_list(mats):
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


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


def verify_lemma_2_1():
    """Verify exact 2-site coboundary identities:
      tau_h(Z_0 Y_1) = Z_{-1}(sin(2h) X_0 + cos(2h) Y_0)
      tau_h(X_0 Y_1) = Z_{-1}(cos(2h) X_0 - sin(2h) Y_0)
    and their spatial reflections.
    """
    for h in [0.0, 0.3, np.pi / 4, 1.1, np.pi / 2, 2.3]:
        c2, s2 = np.cos(2 * h), np.sin(2 * h)
        # tau_h(Z_0 Y_1)
        t_zy = tau_op({((0, 3), (1, 2)): 1.0}, h)
        exp_zy = {}
        add_op(exp_zy, ((-1, 3), (0, 1)), s2)
        add_op(exp_zy, ((-1, 3), (0, 2)), c2)
        assert set(t_zy.keys()) == set(exp_zy.keys())
        for k in exp_zy:
            assert abs(t_zy[k] - exp_zy[k]) < 1e-13

        # tau_h(X_0 Y_1)
        t_xy = tau_op({((0, 1), (1, 2)): 1.0}, h)
        exp_xy = {}
        add_op(exp_xy, ((-1, 3), (0, 1)), c2)
        add_op(exp_xy, ((-1, 3), (0, 2)), -s2)
        assert set(t_xy.keys()) == set(exp_xy.keys())
        for k in exp_xy:
            assert abs(t_xy[k] - exp_xy[k]) < 1e-13

        # Reflected: tau_h(Y_0 Z_1) and tau_h(Y_0 X_1)
        t_yz = tau_op({((0, 2), (1, 3)): 1.0}, h)
        exp_yz = {}
        add_op(exp_yz, ((1, 1), (2, 3)), s2)
        add_op(exp_yz, ((1, 2), (2, 3)), c2)
        assert set(t_yz.keys()) == set(exp_yz.keys())
        for k in exp_yz:
            assert abs(t_yz[k] - exp_yz[k]) < 1e-13

        t_yx = tau_op({((0, 2), (1, 1)): 1.0}, h)
        exp_yx = {}
        add_op(exp_yx, ((1, 1), (2, 3)), c2)
        add_op(exp_yx, ((1, 2), (2, 3)), -s2)
        assert set(t_yx.keys()) == set(exp_yx.keys())
        for k in exp_yx:
            assert abs(t_yx[k] - exp_yx[k]) < 1e-13
    print("[PASS] Lemma 2.1: Exact 2-site coboundary identities verified.")


def verify_theorem_2_2():
    """Verify the exact rank-1 2-site certificate M_2(h) = lam(h)(I - 4|phi><phi|)
    with lam(h) = 0.5 * sqrt((1 + |sin h|) / (1 + 3|sin h|)) and uniform finite-ring
    error coefficient bound |c_X0| + |c_X1| + |c_ZZ| + |c_YY| <= 1.
    """
    D_mat = (Y2 - Z2) / np.sqrt(2)
    E_mat = (Y2 + Z2) / np.sqrt(2)
    _, evecs_D = np.linalg.eigh(D_mat)
    v_plus, v_minus = evecs_D[:, 1], evecs_D[:, 0]
    ph = np.vdot(v_plus, E_mat @ v_minus)
    v_minus = v_minus * np.conj(ph) / abs(ph)
    V1 = np.column_stack([v_plus, v_minus])
    assert np.allclose(V1.conj().T @ D_mat @ V1, Z2)
    assert np.allclose(V1.conj().T @ E_mat @ V1, X2)
    assert np.allclose(V1.conj().T @ X2 @ V1, Y2)
    V2 = np.kron(V1, V1)

    max_err = 0.0
    max_coeff_sum = 0.0
    hs = list(np.linspace(1e-4, np.pi - 1e-4, 50)) + [0.1, 0.3, np.pi / 4, 1.1, np.pi / 2]
    for h in hs:
        sh, ch = np.sin(h), np.cos(h)
        s = abs(sh)
        u = np.sqrt((1.0 + 3.0 * s) / (2.0 * (1.0 + s)))
        lam = 0.5 * np.sqrt((1.0 + s) / (1.0 + 3.0 * s))
        a = 0.5 * (1.0 + u)
        c = 0.5 * (1.0 - u)
        b = np.sqrt(2.0 * a * c)
        sgn = -1.0 if (sh * ch >= 0) else 1.0
        phi_D = np.array([a, sgn * 1j * b / np.sqrt(2), sgn * 1j * b / np.sqrt(2), c])
        phi = V2 @ phi_D
        assert abs(np.linalg.norm(phi) - 1.0) < 1e-14

        M = lam * np.eye(4, dtype=complex) - 4.0 * lam * np.outer(phi, phi.conj())
        ev = np.linalg.eigvalsh(M)
        assert np.allclose(ev, [-3 * lam, lam, lam, lam], atol=1e-13)

        def tr4(A):
            return np.real(np.trace(M @ A)) / 4.0

        c_Z0, c_Z1 = tr4(np.kron(Z2, I2)), tr4(np.kron(I2, Z2))
        c_Y0, c_Y1 = tr4(np.kron(Y2, I2)), tr4(np.kron(I2, Y2))
        c_X0, c_X1 = tr4(np.kron(X2, I2)), tr4(np.kron(I2, X2))
        c_XX = tr4(np.kron(X2, X2))
        c_YY = tr4(np.kron(Y2, Y2))
        c_ZZ = tr4(np.kron(Z2, Z2))
        c_ZY, c_YZ = tr4(np.kron(Z2, Y2)), tr4(np.kron(Y2, Z2))
        c_ZX, c_XZ = tr4(np.kron(Z2, X2)), tr4(np.kron(X2, Z2))
        c_XY, c_YX = tr4(np.kron(X2, Y2)), tr4(np.kron(Y2, X2))

        # Exact algebraic formulas for c_X0, c_ZZ, c_YY
        assert abs(abs(c_X0) - 0.25 * np.sqrt((1.0 - s) / (1.0 + s))) < 1e-13
        assert abs(c_ZZ + 0.5 * lam) < 1e-13
        assert abs(c_YY + 0.5 * lam) < 1e-13

        err = max(
            abs(c_Z0 - 0.25), abs(c_Z1 - 0.25),
            abs(c_Y0 + 0.25), abs(c_Y1 + 0.25),
            abs(c_XX),
            abs(c_ZY * ch + c_ZX * sh - c_XY * sh),
            abs(c_ZY - c_YZ), abs(c_ZX - c_XZ), abs(c_XY - c_YX),
        )
        max_err = max(max_err, err)
        csum = abs(c_X0) + abs(c_X1) + abs(c_ZZ) + abs(c_YY)
        assert csum <= 1.0 + 1e-13
        max_coeff_sum = max(max_coeff_sum, csum)

    print(
        f"[PASS] Theorem 2.2: Rank-1 2-site certificate verified across {len(hs)} h values "
        f"(max identity error = {max_err:.2e}, max error-coeff sum = {max_coeff_sum:.6f} <= 1)."
    )
    for name, h in [("0", 0.0), ("0.1", 0.1), ("0.3", 0.3), ("pi/4", np.pi / 4), ("1.1", 1.1), ("pi/2", np.pi / 2)]:
        s = abs(np.sin(h))
        lam = 0.5 * np.sqrt((1 + s) / (1 + 3 * s))
        bloch = 1.0 / (1.0 + np.sqrt(1.0 + s**2))
        print(f"       h={name:4s}: rank-1 bound = {lam:.6f} | 3-site Bloch bound = {bloch:.6f}")


def verify_w5_bootstrap():
    """Run reflection-symmetric W=5 TI coboundary bootstrap across benchmark h values."""
    W = 5
    mats = [np.array([[1.0 + 0j]])]
    for _ in range(W):
        mats = [np.kron(m, p) for p in P for m in mats]
    P_mats = np.array(mats)

    def refl_op(op):
        return {tuple(sorted((W - 1 - s, p) for s, p in st)): c for st, c in op.items()}

    def op_to_vec(d):
        v = np.zeros(4**W, dtype=float)
        for st, c in d.items():
            idx = sum(p * (4**s) for s, p in st)
            v[idx] = c.real
        return v

    print("\n=== Reflection-symmetric W=5 TI coboundary bootstrap ===")
    for h_name, h in [("0.0", 0.0), ("0.3", 0.3), ("pi/4", np.pi / 4), ("1.1", 1.1), ("pi/2", np.pi / 2)]:
        gens = []
        for tup in product(range(4), repeat=W - 1):
            if all(x == 0 for x in tup):
                continue
            st = tuple((i, p) for i, p in enumerate(tup) if p != 0)
            st_sh = tuple((i + 1, p) for i, p in enumerate(tup) if p != 0)
            d = {st_sh: 1.0, st: -1.0}
            for k, v in refl_op(d).items():
                add_op(d, k, v)
            if d:
                gens.append(d)

        for p0 in [0, 2]:
            for p_last in [0, 2]:
                for mid in product(range(4), repeat=W - 2):
                    tup = (p0,) + mid + (p_last,)
                    if all(x == 0 for x in tup):
                        continue
                    st = tuple((i, p) for i, p in enumerate(tup) if p != 0)
                    t_op = tau_op({st: 1.0}, h)
                    if all(0 <= s < W for k in t_op for s, _ in k):
                        add_op(t_op, st, -1.0)
                        for k, v in refl_op(t_op).items():
                            add_op(t_op, k, v)
                        if t_op:
                            gens.append(t_op)

        for p in [1, 2, 3]:
            st = ((2, p),)
            t2 = tau_op(tau_op({st: 1.0}, h), h)
            if all(0 <= s < W for k in t2 for s, _ in k):
                add_op(t2, st, -1.0)
                for k, v in refl_op(t2).items():
                    add_op(t2, k, v)
                if t2:
                    gens.append(t2)

        sh, ch = np.sin(h), np.cos(h)
        for j in range(W):
            d = {((j, 1),): 1.0}
            for k, v in refl_op(d).items():
                add_op(d, k, v)
            gens.append(d)
        for j in range(W - 1):
            for p in [2, 3]:
                d = {((j, p), (j + 1, p)): 1.0}
                for k, v in refl_op(d).items():
                    add_op(d, k, v)
                gens.append(d)
            if abs(sh) > 1e-10:
                d1 = {((j, 3), (j + 1, 2)): sh, ((j, 3), (j + 1, 1)): -ch}
                for k, v in refl_op(d1).items():
                    add_op(d1, k, v)
                gens.append(d1)
                d2 = {((j, 1), (j + 1, 2)): 1.0, ((j, 3), (j + 1, 1)): 1.0}
                for k, v in refl_op(d2).items():
                    add_op(d2, k, v)
                gens.append(d2)

        V = np.array([op_to_vec(g) for g in gens])
        _, S, Vt = np.linalg.svd(V, full_matrices=False)
        rank = int(np.sum(S > 1e-8))
        Bvecs = Vt[:rank]

        tvec = op_to_vec({((j, 3),): 1.0 / W for j in range(W)})
        Bmats = np.tensordot(Bvecs, P_mats, axes=([1], [0]))
        Tmat = np.tensordot(tvec, P_mats, axes=([0], [0]))

        def obj_and_grad(c, beta=50.0):
            M = Tmat + np.tensordot(c, Bmats, axes=1)
            evals, evecs = np.linalg.eigh(M)
            mx = evals[-1]
            ex = np.exp(beta * (evals - mx))
            w = ex / np.sum(ex)
            rho = (evecs * w) @ evecs.conj().T
            val = mx + np.log(np.sum(ex)) / beta
            grad = np.real(np.einsum("kij,ji->k", Bmats, rho))
            return val, grad

        c = np.zeros(rank)
        for beta, it in [(15.0, 150), (60.0, 200), (250.0, 250)]:
            res = minimize(obj_and_grad, c, args=(beta,), jac=True, method="L-BFGS-B", options={"maxiter": it, "ftol": 1e-10})
            c = res.x
        M = Tmat + np.tensordot(c, Bmats, axes=1)
        lmax = np.linalg.eigvalsh(M)[-1]
        print(f"  h={h_name:4s} (refl-sym rank {rank:3d}): |omega(Z_0)| <= {lmax:.6f}")


if __name__ == "__main__":
    verify_lemma_2_1()
    verify_theorem_2_2()
    verify_w5_bootstrap()
