#!/usr/bin/env python3
"""
eth_probe.py -- exact-diagonalization probe for the strong-ETH mechanism.

For EVERY eigenstate |n> of an open chain of length L it measures, on the
central block of l sites (l = 1..lmax):

  S_l(n)        von Neumann entropy of the eigenstate's block state
  S_l^th(n)     entropy of the Gibbs block state at beta(E_n)  (same chain, same block)
  dS_l(n)       = S_l^th - S_l          entropy deficit  (the quantity strong ETH needs -> small)
  D_l(n)        trace distance between eigenstate and Gibbs block states
  lam_l(n)      smallest eigenvalue of the eigenstate block state, divided by the
                Gibbs block state's smallest eigenvalue.  lam << 1 means there is a
                local operator Q on the block with Q|n> ~ 0  (the "local certificate",
                hypothesis (A)).
  nnull_l(n)    number of block eigenvalues below tol / 2^l  (dimension of the
                approximate local annihilator space)

The Gibbs block state is built from the SAME spectrum:
  rho_beta(l) = sum_m w_m(beta) rho_m(l),  w_m ~ exp(-beta E_m),
so no separate thermal computation is needed and finite-size effects match.

Models (open boundary conditions -> no translation degeneracies):
  mfim : H = sum Z_i Z_{i+1} + hx sum X_i + hz sum Z_i   (default hx=0.9045, hz=0.809: chaotic)
  pxp  : H = sum P X_i P on the Rydberg-blockade subspace (no two adjacent up spins);
         known quantum many-body scars -> control where hypothesis (A) should fire.

Outputs  <out>.npz  (all arrays)  and  <out>_summary.txt  and  <out>.png
"""
import argparse, time, sys
import numpy as np

def kron_list(ops):
    out = ops[0]
    for o in ops[1:]:
        out = np.kron(out, o)
    return out

X = np.array([[0, 1], [1, 0]], float)
Z = np.array([[1, 0], [0, -1]], float)
I2 = np.eye(2)

def site_op(op, i, L):
    ops = [I2] * L
    ops[i] = op
    return kron_list(ops)

def mfim(L, hx, hz):
    # build diagonally for ZZ and Z, X via bit flips: dense but cheap to assemble
    N = 2 ** L
    idx = np.arange(N)
    bits = (idx[:, None] >> (L - 1 - np.arange(L))) & 1      # site 0 = most significant bit
    z = 1 - 2 * bits
    diag = (z[:, :-1] * z[:, 1:]).sum(1) + hz * z.sum(1)
    H = np.diag(diag.astype(float))
    for i in range(L):
        H[idx, idx ^ (1 << (L - 1 - i))] += hx
    return H, None

def pxp(L):
    N = 2 ** L
    idx = np.arange(N)
    allowed = (idx & (idx >> 1)) == 0                       # no adjacent 1s (open chain)
    basis = idx[allowed]
    pos = -np.ones(N, int); pos[basis] = np.arange(len(basis))
    H = np.zeros((len(basis), len(basis)))
    for a, s in enumerate(basis):
        for i in range(L):
            t = s ^ (1 << (L - 1 - i))
            if allowed[t]:
                H[a, pos[t]] = 1.0
    return H, basis

def block_states(V, basis, L, l):
    """Central-block reduced density matrices for all eigenvectors (columns of V)."""
    N = 2 ** L
    nstates = V.shape[1]
    c = (L - l) // 2
    block = list(range(c, c + l))
    rest = [i for i in range(L) if i not in block]
    perm = block + rest
    out = np.empty((nstates, 2 ** l, 2 ** l))
    chunk = max(1, int(2.5e8 // (N * 8)))                   # ~2 GB working set cap
    for s0 in range(0, nstates, chunk):
        s1 = min(nstates, s0 + chunk)
        full = np.zeros((N, s1 - s0))
        if basis is None:
            full[:] = V[:, s0:s1]
        else:
            full[basis] = V[:, s0:s1]
        T = full.reshape((2,) * L + (s1 - s0,))
        T = np.transpose(T, perm + [L]).reshape(2 ** l, 2 ** (L - l), s1 - s0)
        out[s0:s1] = np.einsum('anx,bnx->xab', T, T, optimize=True)
    return out

def entropy(rhos):
    ev = np.linalg.eigvalsh(rhos)
    ev = np.clip(ev, 0, None)
    with np.errstate(divide='ignore', invalid='ignore'):
        s = -np.where(ev > 0, ev * np.log(ev), 0).sum(-1)
    return s, ev

def beta_of_E(E, evals, lo=-20, hi=20):
    """Solve <H>_beta = E by bisection (beta may be negative)."""
    e0 = evals - evals.mean()
    def mean(b):
        w = np.exp(-b * (e0 - (e0.min() if b > 0 else e0.max())))
        return (w * evals).sum() / w.sum()
    if E <= evals.min() + 1e-12: return hi
    if E >= evals.max() - 1e-12: return lo
    a, b = lo, hi                                            # mean decreasing in beta
    for _ in range(80):
        m = 0.5 * (a + b)
        if mean(m) > E: a = m
        else: b = m
    return 0.5 * (a + b)

def gibbs_weights(b, evals):
    s = evals.min() if b > 0 else evals.max()
    w = np.exp(-b * (evals - s))
    return w / w.sum()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--model', default='mfim', choices=['mfim', 'pxp'])
    ap.add_argument('--L', type=int, default=10)
    ap.add_argument('--lmax', type=int, default=None, help='largest block (default L//2)')
    ap.add_argument('--hx', type=float, default=0.9045)
    ap.add_argument('--hz', type=float, default=0.809)
    ap.add_argument('--tol', type=float, default=1e-3, help='null threshold, units of 1/2^l')
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    L = a.L; lmax = a.lmax or L // 2
    out = a.out or f'{a.model}_L{L}'
    t0 = time.time()
    H, basis = (mfim(L, a.hx, a.hz) if a.model == 'mfim' else pxp(L))
    evals, V = np.linalg.eigh(H)
    print(f'[{time.time()-t0:6.1f}s] diagonalized dim={len(evals)}', flush=True)

    betas = np.array([beta_of_E(E, evals) for E in evals])
    res = {'evals': evals, 'betas': betas, 'L': L, 'model': a.model}
    lines = []
    for l in range(1, lmax + 1):
        rho = block_states(V, basis, L, l)
        S, ev = entropy(rho)
        # Gibbs block states at each beta_n: weighted sums of the eigenstate block states
        W = np.stack([gibbs_weights(b, evals) for b in betas])      # (n, m)
        rho_th = np.einsum('nm,mab->nab', W, rho, optimize=True)
        Sth, evth = entropy(rho_th)
        dS = Sth - S
        D = 0.5 * np.abs(np.linalg.eigvalsh(rho - rho_th)).sum(-1)
        # restrict to the support of the infinite-temperature block state (kills
        # kinematic nulls such as the PXP blockade); measure nulls inside it
        Sig = rho.mean(0)
        se, sv = np.linalg.eigh(Sig)
        P = sv[:, se > 1e-10 * se.max()]
        evr = np.linalg.eigvalsh(np.einsum('ai,nab,bj->nij', P, rho, P, optimize=True))
        evthr = np.linalg.eigvalsh(np.einsum('ai,nab,bj->nij', P, rho_th, P, optimize=True))
        lam = np.clip(evr[:, 0], 0, None) / np.maximum(evthr[:, 0], 1e-300)
        nnull = (evr < a.tol / P.shape[1]).sum(-1)
        res.update({f'S{l}': S, f'Sth{l}': Sth, f'dS{l}': dS, f'D{l}': D,
                    f'lam{l}': lam, f'nnull{l}': nnull})
        # bulk = middle 60% of spectrum, where ETH is expected
        n = len(evals); mid = slice(int(0.2 * n), int(0.8 * n))
        # running median/MAD over +-w neighbours in energy (deficit drifts with beta)
        w = max(25, n // 40)
        z = np.zeros(n); med = np.median(dS[mid]); mad = 0
        for k in range(n):
            nb = dS[max(0, k - w):k + w + 1]
            m_ = np.median(nb); s_ = 1.4826 * np.median(np.abs(nb - m_)) + 1e-12
            z[k] = (dS[k] - m_) / s_
        mad = np.median(np.abs(dS[mid] - med))
        res[f'z{l}'] = z
        out_idx = np.where(np.abs(z[mid]) > 6)[0] + mid.start
        lines.append(f'l={l}: bulk dS median {med:.4f}, MAD {mad:.4f}, max D {D[mid].max():.4f}; '
                     f'{len(out_idx)} bulk outliers (|z|>6); '
                     f'bulk states with nnull>0: {(nnull[mid] > 0).sum()}')
        for k in out_idx[:15]:
            lines.append(f'    n={k:5d} E/L={evals[k]/L:+.4f} beta={betas[k]:+.3f} '
                         f'dS={dS[k]:.4f} z={z[k]:+.1f} D={D[k]:.4f} lam={lam[k]:.2e} nnull={nnull[k]}')
        print(f'[{time.time()-t0:6.1f}s] l={l} done', flush=True)

    # Hypothesis (A): entropy deficit at large blocks  =>  local null direction at SMALL blocks.
    # Certificate block lc <= L//3 so the block is much smaller than its complement
    # (otherwise tiny eigenvalues are generic: Marchenko-Pastur hard edge).
    lc = max(1, L // 3)
    dS, lam = res[f'dS{lmax}'], res[f'lam{lc}']
    n = len(evals); mid = np.arange(int(0.2 * n), int(0.8 * n))
    zz = res[f'z{lmax}']
    top = mid[np.argsort(zz[mid])[-max(3, len(mid) // 100):]]          # top 1% energy-local outliers
    loglam = np.log10(np.maximum(lam, 1e-300))
    lines.append(f'(A)-test: deficit at l={lmax}, certificate at l={lc}')
    lines.append(f'    bulk median log10 lam = {np.median(loglam[mid]):+.2f};  '
                 f'top-1% deficit states median log10 lam = {np.median(loglam[top]):+.2f}')
    lines.append(f'    top-1% states with log10 lam < -3 : {(loglam[top] < -3).sum()}/{len(top)};  '
                 f'bulk: {(loglam[mid] < -3).sum()}/{len(mid)}')
    res['A_top'] = top; res['A_lc'] = lc

    np.savez_compressed(out + '.npz', **res)
    open(out + '_summary.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    try:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        for l in range(1, lmax + 1):
            ax[0].scatter(evals / L, res[f'dS{l}'], s=3, label=f'l={l}')
        ax[0].set_xlabel('E/L'); ax[0].set_ylabel('entropy deficit  S_th - S'); ax[0].legend(markerscale=4)
        ax[1].scatter(res[f'dS{lmax}'], np.log10(np.maximum(res[f'lam{lmax}'], 1e-16)), s=3)
        ax[1].set_xlabel(f'dS (l={lmax})'); ax[1].set_ylabel('log10 lam_min / lam_min^th')
        fig.suptitle(f'{a.model} L={L}'); fig.tight_layout(); fig.savefig(out + '.png', dpi=130)
    except Exception as e:
        print('plot skipped:', e)
    print(f'[{time.time()-t0:6.1f}s] wrote {out}.npz, {out}_summary.txt, {out}.png')

if __name__ == '__main__':
    main()
