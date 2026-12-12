# Strong ETH for translation-invariant Clifford QCAs: theory summary (2026-12-12)

The detailed derivations, the retractions and the code pointers are in `clifford_strong_eth_program.md`.
Tags: [P] proved; [P*] proved modulo exact finite computations that were done; [N] numerical; [O] open.

## 1. General identities (any Clifford U, any observable O = Pauli)
* sup over eigenvectors of |<O>| = ||Ō||, where Ō is the full-period average (pinching). [P]
* Orbit-sum upper bound (Theorem U), biased-isotropic-group lower bound (Theorem 3), graph sandwich
  α₊/T ≤ ||Ō|| ≤ (ϑ(Cay(Z_T, D))/T)^{1/2}, and the clique bound 1/√K. [P]

## 2. Power-of-two rings (q = 2^a cells)
**Tools [P]:** residue-rigidity lemma; Cartier descent lemma; the ring commutation automaton (exact commutation pattern
on all 2^a rings at once); contraction to a finite box; the Fitting decomposition of the descent map D₀; the u-adic
rescaled recurrence (orbit ranks); the sign recursion λ_N(x) = λ_{N/2}((1+t)^{N/2}x) + ω(x, M^{N/2}x) and its closed
form; and the structure U^{2q} = Pauli × translation-invariant transvections.

**Criterion R'.** A local Pauli string O is non-thermal along 2^a rings ⇔ ∃ s with c(sk) = 0 ∀k on the infinite chain, where s ranges
over divisors of the ring periods (powers of 2 for unipotent circuits; 3·2^J for survivor);
where c(n) = [O anticommutes with U^nOU^{−n}].
* Decidable for every (U, O) (Büchi arithmetic; c is 2-automatic). [P]
* **Full iff proved, for all widths:** 4-layer circuit and depth6_hillclimb (here only s = 2^J occur). [P*]
* depth6_survivor (non-unipotent; steps 3·2^J): U^{6q} ∝ I [P*]; (⇐) [P* modulo the t²+t+1-factor condition];
  (⇒) [P*: linear pumping covers all of V_inv except one s*-type state].
* rand_7: on 2^a rings the odd-step strings (XX@0, Y@1, …) have neither ring-isotropic sub-orbits nor pumping cliques;
  status open, and they are a genuine R1 test case. (An earlier claim that odd steps make them non-thermal is withdrawn.)
* Refuted along the way: "rigidity is necessary" and the Self-Similarity Conjecture. (The claim that odd steps are needed
  on 2^a rings for unipotent circuits was itself withdrawn: see rand_7.)
* Window for the 4-layer circuit: exactly 5 sites. [P*]

## 3. Odd rings (Artin-type ring families)
* (⇐)-type thermalisation for all eigenbases reduces, via Theorem U and Bourgain–Glibichuk–Konyagin / Bourgain–Chang
  sums, to the orbit-order hypothesis (H_ord⁻) and its ratio version (H_ord⁺). R3 reduces to K_v ≢ 0 plus (H_ord⁺). [P reduction]
* Assumes ERH (Alpöge) only for Artin's conjecture for 2 in infinite families.

## 4. Open
1. Pumping on the invertible part of D₀ in circuit-independent form (it is now a linear covering computation per circuit). The transvection step is now general: for every
   unipotent circuit, U^{n*} = Pauli × short-period transvections, via Frobenius Cayley–Hamilton and the Newton polygon.
2. (Done for all unipotent circuits tested: the dead-subspace quotient Q/N is small, 5 to 19 dims.) A proof that Q/N stays
   slender for every circuit is open.
3. A per-circuit bound on the odd steps that can occur.
4. (H_ord⁻)/(H_ord⁺): the planned route is density-one sets of ring sizes (Kurlberg–Rudnick style).
