# Referee Reconciliation & Frontier Status (2026-12-19)

Reconciles all five collaborator referee notes pushed on `ti-clifford-analysis` (`e0c3ca37`):
`review_all_gates_rigidity.md`, `review_collab_067cc7a.md`, `review_collab_40c90b2.md`,
`review_collab_e0cb355.md`, and `review_xyz_and_open_ball.md`, plus item #30 of `RESULTS_COMPILED.md`.

## 1. Completed Mathematical & Scope Fixes

1. **`notes/sp2_nonzero_shift_resolution_and_refined_dk.tex` (`ce518de` -> patched on `main`):**
   - Corrected the ring faithfulness threshold for the verified $r=2$ 1-site TI Clifford QCA from `L >= 242` to `L >= 360` (matching the measured light-cone width `359`).
   - Cross-referenced `notes/all_orders_generic_open_ball_strong_eth.tex` (`7f84e666`), which upgrades `prop:sharpened-dk` from first-order Rayleigh-Schrodinger to an exact all-orders Neumann-series bound on the reduced resolvent ($\rho \le 1/3 < 1$) across the multi-parameter local $\ell^1$-ball $\mathcal{B}(c_0)$ ($\sum_m |\delta_m|\,\|h_m\|_{\mathrm{op}} \le c_0 / D$).
   - Compiled cleanly with `pdflatex` (4 pages, zero errors).

2. **`notes/all_gates_conserved_charge_rigidity_and_general_su2_scars.tex` — Lemma `no_glider` repair:**
   - **Defect caught in `review_all_gates_rigidity.md`:** the original leftmost-letter argument overlooked that terms with $I_\ell$ can still produce $Z_{\ell+1}$ under $\tau_M$.
   - **Exact repaired proof (verified numerically for $(b,h) \in \{(0.3,0.7), (0.5,0.6), (1.1,0.4)\}$):** take $r = \max \operatorname{supp}(H_0)$. Since $\tau_M(H_0)$ carries only $I_{r+1}, Z_{r+1}$ at site $r+1$, $H_0 = R \otimes Z_r + E \otimes I_r$ with $R \neq 0$. Writing $M^\dagger Z_r M = c Z_r + s e_r$ ($c = n_z(M)$, $s = \sqrt{1-c^2}$, $e_r$ unit equatorial Pauli), the $Z_{r+1}$-component of $\tau_M(H_0)$ is $s D^\dagger((M^\dagger R M)\otimes e_r)D \cdot Z_{r+1}$ while that of $T(H_0)$ is $T(R)$. Taking normalized Hilbert-Schmidt norms gives $\|R\|_{\mathrm{HS}} = |s|\,\|R\|_{\mathrm{HS}}$; since $c \neq 0 \implies |s| < 1$, we get $R = 0$, contradiction.

3. **`notes/full_all_observable_strong_eth_uniquely_ergodic_qca.tex` (`40c90b2` calibration):**
   - Scope clarified: fixed, finite-range, **non-translation-invariant** sparse diagonal construction, with **no explicit decay rate**.
   - `Thm sp2_wall` restricted to $b = 0$ ($\det M = 1$), cross-referencing `sp2_nonzero_shift_resolution_and_refined_dk.tex` for the $b = 1$ clique escape (sizes 4 and 6).
   - Character-extension step explicitly requires $-I \notin G$ ($\mathbb{F}_2$-linear independence of the commuting sub-orbit).

4. **`notes/exponential_nonclifford_all_d_strong_eth.tex` (`e0cb355` calibration):**
   - Clarified as an $L$-dependent, non-translation-invariant extension of Tsuji's 1D Singer-cycle Strong ETH (arXiv:2611.22391) to $d$ dimensions by Clifford conjugation along a boustrophedon snake path.
   - Pillar 3 perturbation scale stated explicitly as exponentially small in volume ($O(D^{-3/2})$, upgraded to all-orders $O(L^{-d} D^{-1})$ in `7f84e666`).
   - Numerical verification scope: $d=2, L=3$ ($D=512$, $262{,}144$ pairs) and finite fields $\mathbb{F}_{64}, \mathbb{F}_{256}$.

5. **`notes/all_d_offdiag_strong_eth_and_mbl_dtc_exclusion.tex` (`067cc7a` calibration):**
   - Scope restricted to **single-super-site** observables (two-site strings $X_j X_{j+1}, Y_j Y_{j+1}, Z_j Z_{j+1}$ have fully commuting orbits and violate Strong ETH via `stab_lower`).
   - Open-ball result is $(O, \varepsilon)$-Strong ETH at fixed $\varepsilon$ with $L$-independent radius.

6. **`notes/nonintegrable_hamiltonian_strong_eth_disproof.tex` & `notes/open_ball_all_eigenstate_thermalization_and_frobenius_obstruction.tex`:**
   - Added explicit prior-art citations to Shiraishi, *EPL* **128**, 17002 (2019) (XYZ chain non-integrability) and Kurmann-Thomas-Muller (1982) (factorized ground states).
   - Open-ball abstract calibrated to fixed-tolerance $(O,\varepsilon)$-Strong ETH at $L$-independent radius (2-site bound `0.94`, not $\to 0$).

## 2. Exact Frontier Numerical Diagnostics (2026-12-19)

### A. $O(1)$-Strength Local Perturbation of $U_L^{(2)}$ ($\widetilde{U} = e^{-i\delta H_{\mathrm{loc}}} U_{\mathrm{magic}}$, $H_{\mathrm{loc}}$ scaled by $1/N$)
| Lattice | $\delta=0.000$ | $\delta=0.100$ | $\delta=0.250$ | $\delta=0.500$ | $\delta=1.000$ |
|---|---|---|---|---|---|
| $2\times 2$ ($D=16$) | max $=0.62653$, $\langle r\rangle=0.9333$ | $0.62560$, $0.8686$ | $0.62421$, $0.7831$ | $0.62036$, $0.6668$ | $0.55373$, $0.5380$ |
| $2\times 3$ ($D=64$) | max $=0.32833$, $\langle r\rangle=0.9841$ | $0.35506$, $0.8891$ | $0.41156$, $0.7683$ | $0.45111$, $0.6513$ | $0.37808$, $0.5864$ |
| $3\times 3$ ($D=512$) | max $=0.12068$, $\langle r\rangle=0.9980$ | $0.13556$, $0.7763$ | $0.15204$, $0.5964$ | $0.17032$, $0.5898$ | $0.17490$, $0.6197$ |

On $3\times 3$ at $\delta=1.000$: $\sqrt{D}\max|X_{\mathrm{ctr}}| = 3.958$, $\min S_1 = 0.9793/1.0$ bits, and $\langle r\rangle = 0.6197$ (CUE Wigner-Dyson $\approx 0.5996$).

### B. Self-Dual KIM ($J=b=\pi/4, h=0.6$), Exact Simultaneous $(U_h, T)$ Diagonalization
- $L=5$ ($D=32$, odd): $\max|\langle Z_0\rangle|=0.3888$, top $|\langle X_0X_1\rangle|=0.3748$.
- $L=6$ ($D=64$, even): $\max|\langle Z_0\rangle|=0.2707$, top $|\langle X_0X_1\rangle|=0.3531$.
- $L=7$ ($D=128$, odd): $\max|\langle Z_0\rangle|=0.2080$, top $|\langle X_0X_1\rangle|=0.2425$.
- $L=8$ ($D=256$, even): $\max|\langle Z_0\rangle|=0.2471$, top $|\langle X_0X_1\rangle|=0.2026$.
- $L=9$ ($D=512$, odd): $\max|\langle Z_0\rangle|=0.1491$, top $|\langle X_0X_1\rangle|=0.1756$.
(Exact even-$L$ dimer scar value: $\frac{1}{2}\cos(2h) = 0.1812$.)

## 3. Genuinely Open Targets (Not Claimed Solved)
1. **C8 2-power members (from `RESULTS_COMPILED.md` §G):** closed form for $\lambda e_N Y(g)$ at some $N$ with $K^{N+1} \neq I$ detecting the third socle class $Y(g)$ ($(K+I)g = y$, residue $c_g(r_i)=\omega^{2^i}$).
2. **Tower rings $L = 3^m$:** conditional on (H″) $\operatorname{ord}(\mu_{\mathrm{top}}) \ge |T'|^{1/2+\delta}$.
3. **$O(1)$-strength non-conjugate local perturbation of $U_L^{(d)}$** (beyond reduced-resolvent radius $\Theta(D^{-1})$).
4. **Fixed $O(1)$-range time-independent local Hamiltonian Strong ETH** (Open Quantum Problem B4).
5. **Self-dual KIM Refined Conjecture (RC)** on the infinite chain (with $Z_0$ as the wall).
