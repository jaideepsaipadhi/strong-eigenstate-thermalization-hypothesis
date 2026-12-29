"""Check for Paper A, Theorem `thm:clifwit` (a Clifford witness for every even L >= 6).

Gate G = CZ.SWAP on every bond, single-qubit gate V = S H (first H, then S).
M = (W_e W_o')^2 with W_o' = V^{(x)L} W_o, W_o applied first.

For each even L in 6..30 and every site j this script computes the Pauli strings
S_s(j) = M s_j M^* (s = X, Y, Z) on the ring with stim, and checks:
  (a) S_X(j) has the factor Y at j and S_Y(j) has the factor X at j;
  (b) S_Z(j) has the factor Z at j and the factor Y at j-1 and at j+1;
  (c) there are at least two frame sites (factors of S_X(j), S_Y(j) distinct and nontrivial).
It prints the infinite-chain table (L = 30, window j-4..j+4) used in the paper, and checks
stim's conventions against dense matrices at L = 6.

Requires: pip install stim numpy
"""
import numpy as np
import stim


def m_tableau(L):
    c = stim.Circuit()

    def layer(par, with_v):
        for i in range(par, L, 2):
            c.append("CZ", [i, (i + 1) % L])
            c.append("SWAP", [i, (i + 1) % L])
        if with_v:
            for q in range(L):
                c.append("H", [q])
                c.append("S", [q])

    for _ in range(2):
        layer(1, True)   # W_o' = V^L W_o
        layer(0, False)  # W_e
    return c.to_tableau()  # t(P) = M P M^*


def strings(t, L, j):
    out = {}
    for s in "XYZ":
        p = stim.PauliString(L)
        p[j] = s
        out[s] = t(p)
    return out


def check_ring(L):
    t = m_tableau(L)
    for j in range(L):
        S = strings(t, L, j)
        assert S["X"][j] == 2 and S["Y"][j] == 1, (L, j)          # Y and X at j
        assert S["Z"][j] == 3, (L, j)                             # Z at j
        assert S["Z"][(j - 1) % L] == 2 and S["Z"][(j + 1) % L] == 2, (L, j)  # Y at j +- 1
        frames = sum(1 for k in range(L)
                     if S["X"][k] and S["Y"][k] and S["X"][k] != S["Y"][k])
        assert frames >= 2, (L, j, frames)
    return True


def dense_check(L=6):
    I2 = np.eye(2)
    P = {0: I2, 1: np.array([[0, 1], [1, 0]]), 2: np.array([[0, -1j], [1j, 0]]), 3: np.diag([1.0, -1])}
    H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    V = np.diag([1, 1j]) @ H
    G = np.diag([1, 1, 1, -1.0]) @ np.eye(4)[[0, 2, 1, 3]]

    def op_on(A, a, b):
        perm = [a, b] + [k for k in range(L) if k not in (a, b)]
        full = np.kron(A, np.eye(2 ** (L - 2))).reshape([2] * (2 * L))
        inv = list(np.argsort(perm))
        return full.transpose(inv + [L + i for i in inv]).reshape(2 ** L, 2 ** L)

    def layer(par):
        U = np.eye(2 ** L)
        for i in range(par, L, 2):
            U = op_on(G, i, (i + 1) % L) @ U
        return U

    VL = V
    for _ in range(L - 1):
        VL = np.kron(VL, V)
    Wo = VL @ layer(1)
    We = layer(0)
    M = We @ Wo @ We @ Wo
    t = m_tableau(L)
    err = 0.0
    for j in range(L):
        for s in (1, 2, 3):
            p = stim.PauliString(L)
            p[j] = s
            q = t(p)
            Q = np.array([[1]])
            O = np.array([[1]])
            for k in range(L):
                Q = np.kron(Q, P[q[k]])
                O = np.kron(O, P[s] if k == j else I2)
            err = max(err, np.abs(M @ O @ M.conj().T - complex(q.sign) * Q).max())
    return err


if __name__ == "__main__":
    for L in range(6, 31, 2):
        check_ring(L)
    print("checks (a), (b), (c) hold for every site of every even ring 6 <= L <= 30")
    L = 30
    t = m_tableau(L)
    for j in (14, 15):
        S = strings(t, L, j)
        for s in "XYZ":
            w = "".join("IXYZ"[S[s][j + d]] for d in range(-4, 5))
            assert all(S[s][k] == 0 for k in range(L) if abs(k - j) > 4)
            print(f"j {'even' if j % 2 == 0 else 'odd '}  S_{s}(j) on j-4..j+4: {w}")
    print("dense check at L = 6, max error:", dense_check(6))
