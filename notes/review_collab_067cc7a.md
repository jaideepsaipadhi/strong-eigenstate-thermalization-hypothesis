# Referee review of 067cc7a (all_d_offdiag_strong_eth_and_mbl_dtc_exclusion.tex) — 2026-12-18

## Verdict
The single-super-site results are correct and checked numerically. The title/abstract ("Strong ETH", "every nonzero
traceless quasi-local operator") overstate the scope: for the same circuit, nearest-neighbour two-site observables have
fully COMMUTING Heisenberg orbits, so by the collaborator's own independence-density theorem (40c90b2, Thm stab_lower)
strong ETH fails for them.

## Checked and correct
- Margolus gate V_α = Π + α u_X u_Xᵀ is symplectic (rank-one char-2 computation). Correct.
- Key combinatorial claim for k = 1: every single-site Pauli anticommutes with its image at every even time.
  code/collab_review/marg.py (d = 1, ring 1000, t ≤ 120, X/Y/Z, both sublattices): c(2n) = 1 for all n. marg2.py (d = 2,
  80×80 torus, t ≤ 30): same. The "dimension collapse" is consistent with this.
- Thm offdiag_eth: clique {0, 2, …} ⇒ twisted averages ≤ √(2/|S|) ⇒ all-pair single-site bound; the open-ball step is a
  sound light-cone perturbation estimate (error ≤ 2δ·N_cone(T), L-independent). This gives (O, ε)-strong ETH on an
  L-independent ball — a genuine and nice statement, valid for k-qubit single-super-site observables.
- Lemma nonherm_lb (1/4 bound for sums of one-site traceless terms) and Thm no_liom_dtc as STATED (operators dominated
  by one-super-site parts): correct.

## Problems
1. Scope. code/collab_review/iso.py: X_jX_{j+1}, Y_jY_{j+1}, Z_jZ_{j+1} have c(t) = 0 for every t ≤ 120 (both
   sublattices). The whole orbit commutes, so no clique exists, and the independence bound gives
   ||T⁻¹Σ U^{−t}(XX)U^t|| ≥ α(G)/T = 1 on the infinite line. Strong ETH fails for these two-site observables (and the
   paper's own Theorem stab_lower in 40c90b2 says exactly this). The paper never says that only one-super-site
   observables are covered; "Strong ETH", "volume-law floors" (only for |A| = one super-site) and the exclusion
   theorem's headline must be restricted.
2. Abstract item 3 says "every nonzero traceless quasi-local operator O (localized single-site or extensive sum)". The
   theorem only covers operators whose one-super-site part dominates (‖tail‖ ≤ η‖O‖). Operators built from the commuting
   XX orbit are not covered, and no claim about them is proved.
3. Rates: the unperturbed O(L^{−1/2}) (k = 1) is for single-site observables only; for k ≥ 2 the rate O(L^{−1/(2k)})
   depends on a normal α with Tr(α⁻¹) = 1 (Cohen–Huczynska), cited not proved — fine, but say so.
4. The open-ball radius δ(d,k,ε) ~ ε / N_cone(T_max) with T_max ~ 1/ε² (k = 1) is tiny but L-independent; good. But the
   result is (O,ε)-strong ETH at fixed ε, not strong ETH (ε → 0) on the perturbed circuits. The abstract should say so.

## Requested changes
- Title/abstract: "single-super-site strong ETH"; add a remark that two-site strings X_jX_{j+1} etc. have commuting
  orbits and are non-thermal (cite stab_lower).
- Restate item 3 of the abstract to match Thm no_liom_dtc's hypotheses.
- State that part (b) is (O, ε)-strong ETH at fixed ε.
