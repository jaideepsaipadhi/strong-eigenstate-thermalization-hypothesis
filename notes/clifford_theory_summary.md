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
over all positive integers (odd steps act through light-cone windows; see rand_7);
where c(n) = [O anticommutes with U^nOU^{−n}].
* Decidable for every (U, O) (Büchi arithmetic; c is 2-automatic). [P]
* **Full iff proved, for all widths:** 4-layer circuit and depth6_hillclimb (here only s = 2^J occur). [P*]
* depth6_survivor (non-unipotent; steps 3·2^J): U^{6q} ∝ I [P*]; (⇐) [P* modulo the t²+t+1-factor condition];
  (⇒) [P*: linear pumping covers all of V_inv except one s*-type state].
* rand_7: the odd-step strings (XX@0, Y@1, …) are non-thermal on 2^a rings, with ⟨O⟩ ≥ 0.172 [N, exact signs to 128 cells],
  via light-cone-window commuting sets (step-3 progressions inside windows < q). These are not subgroup orbits.
* Refuted along the way: "rigidity is necessary" and the Self-Similarity Conjecture. (Odd steps are genuinely needed:
  rand_7.)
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

---
## STATUS UPDATE (2026-12-15): theta-based theory
**Main criterion.** For a TI Clifford QCA U and Pauli string O with ring orbit of length P, the commutation sequence is
c(n) = ω(v, Mⁿv) and G_P = Cay(ℤ_P, c^{-1}(1)). Then ‖Ō‖ ≤ √(ϑ(G_P)/P) (theta bound: de Gois–Hansenne–Gühne;
Xu–Schwonnek–Winter). ϑ for Cayley graphs is a Delsarte LP with dual certificates p = 1 + ŵ ≥ 0 supported on A = c^{-1}(1).
**Proved/derived tools.** Subgroup monotonicity (Lemma S). Pumping = Riesz products. Spectral (Fejér) certificate. Borrow clique
(forward-synchronising cells). Guarded cell Riesz products. **Transplant lemma:** line certificates give theta bounds on every
ring, of any parity.
**2^a rings (complete modulo write-up, any m).** ϑ/P ↛ 0 ⇔ c has density 0 on a Bohr neighbourhood (chain ∩ window). Proof: zoom +
labels + BKM Theorem C (structured = periodic + forward-sync + backward-sync; the rest highly Gowers uniform) + guarded cell Riesz
products, at rate ϑ/P ≲ 2^{−c√log P}. Bohr case ⇒ non-thermal via Bounded Exceptions + antiperiodicity + light-cone-window
Theorem 3. Ring automaton finite by box contraction.
**All rings.** Thermal direction via the transplant lemma (infinite-line Delsarte mass). Reflection-symmetric circuits: c_q = c_∞ =
ω(v(1), M(1)ⁿv(1)) on every ring, giving exact chain step = ord M(1). Typical (random) strings thermal on all rings (Gauss averages).
**Odd rings: mechanism.** F₂[y]/(y^q−1) is semisimple. P | (2^{2d} − 1)·(1 or 2) (split × non-split tori; the symplectic analogue
of Martin–Odlyzko–Wolfram). Normal form c(n) = S(n₁)[mn₁] + N(n₂)[mn₁]; the momentum couples the tori; the 2-kernel is full (not
automatic).
**The one open problem.** Specific local strings of moving circuits on odd rings with P ≫ q: need o(P) cancellation in
Σ_{n∈ℤ_P}ψ(Tr Σ_ζ a_ζ μ_ζⁿ) (≈ q/d components, algebraic data), at least at k = 0 for local functionals. Numerics: random-like
(max Fourier ≈ √(2P ln P), U² = (3/P)^{1/4} to 5%). Every internal averaging closes back onto the same sum.
**Numerical support.** m = 2: 18+ circuits; 1-qubit moving/odd-ring families; m = 3: 66 classes (reflection-symmetric ⇒ chains,
including odd step 7; broken reflection ⇒ decay).

**Update (later 2026-12-15): odd rings.**
* *Arithmetic (Hecke) strong ETH, all odd rings, all circuits and strings:* ‖O_𝒞‖ ≲ Π_C(2^{1−d_C/2})^{1/2}, proved by factorising over
  cyclotomic cosets and applying Weil to twisted Kloosterman sums on **full** tori (the char-2 Kurlberg–Rudnick). The only
  exception is when every coset is degenerate (a Kelmer-type invariant isotropic structure).
* *Strong ETH for all eigenbases* whenever the orbit fills a square-root share of the translation-extended Hecke group
  (P ≫ q·Π_C 2^{1+d_C/2}); covers few-coset rings, moving or static.
* *Open:* all eigenbases on many-coset rings. This is a multilinear small-subgroup sum over a cyclic subgroup of a product of r ≍ q/d
  tori: a char-2 multidimensional quantum-cat-map problem.
