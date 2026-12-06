# Verification of Proposition 5.2 (finite-ring diagonal identity and commutant dimensions):
#   1. Exact diagonal identity diag([E+, E-]) = (Z_tot - sum_j Z_{j-1} Z_j Z_{j+1}) / 2 on (C^2)^{\otimes L}.
#   2. Commutant dimensions of {SU(2), sum ZZZ, T} vs {SU(2), sum ZZ, T} and {SU(2), Q, T}.
import sys
import numpy as np
import scipy.linalg as sla

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Z = np.diag([1., -1.]).astype(complex)

def kron(ops):
    r = np.array([[1.0]], dtype=complex)
    for o in ops: r = np.kron(r, o)
    return r

def sector_basis(T, L, N):
    out = []
    for k in range(L):
        Pk = sum(np.exp(-2j*np.pi*k*m/L) * np.linalg.matrix_power(T, m) for m in range(L)) / L
        w, v = sla.eigh((Pk + Pk.conj().T) / 2)
        out.append(v[:, w > 0.5])
    return out

def comm_null(mats, n):
    G = np.zeros((n*n, n*n), complex)
    for A in mats:
        M = np.kron(A, np.eye(n)) - np.kron(np.eye(n), A.T)
        G += M.conj().T @ M
    w, v = sla.eigh(G)
    return v[:, w < 1e-9 * max(w.max(), 1)]

def run(L):
    N = 2**L; idx = np.arange(N)
    bits = (idx[:, None] >> (L - 1 - np.arange(L))) & 1
    z = 1 - 2 * bits
    sh = ((idx << 1) | (idx >> (L - 1))) & (N - 1)
    T = np.zeros((N, N)); T[sh, idx] = 1
    SX = sum(kron([X if i == j else I for i in range(L)]) for j in range(L))
    SZ = np.diag(z.sum(1).astype(float))
    SZZ = np.diag((z * np.roll(z, -1, axis=1)).sum(1).astype(float))
    SZZZ = np.diag((z * np.roll(z, -1, axis=1) * np.roll(z, -2, axis=1)).sum(1).astype(float))
    c = np.array([sum(bits[s, i] == 1 and bits[s, (i - 1) % L] == 0 for i in range(L)) for s in range(N)])
    Q = np.diag((-1.0) ** c)

    Sm = np.zeros((N, N))
    for s in range(N):
        for j in range(L):
            if bits[s, j] == 0: Sm[s | (1 << (L - 1 - j)), s] = 1
    Em = 0.5 * (Sm + Q @ Sm @ Q); Ep = Em.T
    C = Ep @ Em - Em @ Ep
    diag_err = np.max(np.abs(np.diag(C) - 0.5 * (np.diag(SZ) - np.diag(SZZZ))))

    secs = sector_basis(T, L, N)
    d_zzz = d_zz = d_q = 0
    for V in secs:
        n = V.shape[1]; r = lambda M: V.conj().T @ M @ V
        d_zzz += comm_null([r(SX), r(SZ), r(SZZZ)], n).shape[1]
        d_zz  += comm_null([r(SX), r(SZ), r(SZZ)], n).shape[1]
        d_q   += comm_null([r(SX), r(SZ), r(Q)], n).shape[1]
    dih = L + (2 if L % 2 == 0 else 1)
    print(f"L={L}: max|diag([E+,E-]) - (SZ-SZZZ)/2|={diag_err:.1e} | comm(SU2,ZZZ,T)={d_zzz}  comm(SU2,ZZ,T)={d_zz}  comm(SU2,Q,T)={d_q}  (dihedral={dih})", flush=True)

if __name__ == '__main__':
    for L in ([int(a) for a in sys.argv[1:]] or [3, 4, 5, 6, 7]):
        run(L)
