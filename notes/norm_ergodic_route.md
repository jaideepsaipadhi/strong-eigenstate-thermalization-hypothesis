# A new route: operator-norm ergodic averages give every-eigenstate bounds from pre-wrap data (2026-12-08)

**Elementary identity.** If U|n⟩ = e^{iθ}|n⟩, then ⟨n|O|n⟩ = ⟨n|τ^t(O)|n⟩ for every t, and more generally ⟨n|C − τ(C)|n⟩ = 0 for every operator C. Hence, for **every** eigenstate and every T:
 |⟨n|O|n⟩ − tr(O)/2^L| ≤ ‖A_T(O)‖,  A_T(O) := (1/T) Σ_{t<T} τ^t(O − tr O/2^L),
 and more sharply |⟨n|O|n⟩| ≤ dist_{‖·‖}(O, {C − τ(C) : C supported on < L/2 sites}).
**Why this sidesteps the post-wrap wall.** For T < L/2 (resp. C supported on < L/2 sites), A_T(O) is supported on fewer than L sites, and τ^t on the ring equals τ^t on the infinite chain. So the bound is an **infinite-chain, pre-wrap operator-norm quantity**. It applies to every eigenstate simultaneously, because the operator norm is a worst case over all states. No eigenvector or Heisenberg-time information enters.
**What it is equivalent to.** By Hahn–Banach, lim_T ‖A_T(O)‖ = sup{|ω(O)| : ω a τ-invariant state of the infinite chain}, with *no* translation-invariance assumption. So: strong ETH for O follows, with explicit rate r(L) = ‖A_{⌊L/2⌋}(O)‖, from **unique ergodicity of the QCA τ_h on the infinite-chain algebra**. This is the bootstrap/uniqueness route made quantitative and finite-size (the earlier TI-uniqueness reduction becomes a norm estimate with a rate). It fails at h = 0 (gliders) and at π/4 (the non-tracial invariant state), as it must.
**Numerics (`code/tavg.c`, Lanczos, converged; open chain of 2T+3 sites = exact infinite-chain values):** λ_max(A_T(Z₀)):
| T | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|
| h=1.1 | .707 | .681 | .692 | .665 | .676 | .646 | .623 | .602 |
| h=0 | .707 | .745 | .707 | .721 | .707 | – | – | – |
| π/4 | .707 | .577 | .612 | .600 | .577 | – | – | – |
Two-site O = Z_cX_{c+1} (`code/tavg2.c`), T = 2…7: h = 1.1: .891 .860 .837 .821 .759 .740; h = .85: .751 .765 .731 .736 .691 .670; π/4: .707 .745 .707 .721 .667 .650.
**Readings.** At h = 1.1 the norm decays slowly but steadily for T ≥ 6 (.676 → .602 by T = 9; even/odd oscillation). At h = 0 it is flat at 1/√2 (even T), the glider obstruction. Values are still far from 0 at accessible T, so the data cannot yet distinguish slow decay to 0 from saturation at a positive constant (which would signal a non-tracial invariant state).
**What a proof needs.** (i) Unique ergodicity of τ_h at generic h (all invariant states, not only TI). Note: the π/4 analysis showed that zero-entropy non-tracial invariant states may survive *near* π/4; at fields far from π/4 (e.g. 1.1) the numerics are consistent with none. (ii) A rate for ‖A_T‖ → 0, which converts directly into a rate for strong ETH. This replaces the Heisenberg-time wall by an infinite-volume operator-algebraic ergodicity problem (where the π/4 counterexample, the leg decomposition and P3 all live), but it is no longer a statement about eigenvectors.

## Larger T (2026-12-08, `code/tavg3.c`: Horner form of A_T, 3T U-applications per apply; single precision; 25 Lanczos steps)
λ_max(A_T(Z₀)) on the infinite chain (open chain of 2T+3 sites):
| T | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|
| h = 1.1 | .676 | .646 | .623 | .602 | .579 | .564 |
| h = 0.85 | – | – | – | – | .599 | (running) |
| h = 0 | .707 | – | .707 | .712 | – | – |
**Readings.** At h = 1.1 the decay is steady but slow, with decrements .030, .023, .021, .023, .015. Two fits describe T = 6…11 equally well: a power law ≈ T^{−0.30}, or saturation a + b/T with a ≈ .43, b ≈ 1.5 (predicts .615 at T = 8 vs .623 measured). **Current data cannot decide** between decay to 0 (unique ergodicity, giving strong ETH with a rate) and saturation (a non-tracial τ-invariant state of the infinite chain with |ω(Z)| ≈ .4). h = 0.85 (near π/4) behaves similarly at T = 10 (.599). h = 0 stays at 1/√2 (gliders).
**How to decide (next).** (a) Extract the maximizing state at each T and test whether it converges (as T grows) to a translation-covariant, invariant-looking state; e.g. its single-site marginals far from the centre, and its overlap with stabilizer-like structure. Saturation would show up as a stable limit object; decay as a state that keeps spreading. (b) The bound only needs T up to L/2, so even slow decay (T^{−0.3}) would give |⟨n|Z|n⟩| ≲ L^{−0.3} for every eigenstate. Physically weak, but it would be the **first every-eigenstate thermalization bound for an interacting non-integrable local system**, if the decay is real and provable.

## The maximizing state (2026-12-08, `code/tavg4.c`: Ritz vector + diagnostics), h = 1.1
| T | λ_max | profile ⟨ψ|τ^t(Z_c)|ψ⟩, t = 0…T−1 | single-site marginals |
|---|---|---|---|
| 5 | .665 | .66 .67 .65 .67 .66 | ⟨Z_c⟩ = .66; all other ⟨Z_j⟩, ⟨X_j⟩ ≤ .09 |
| 7 | .646 | .66 .66 .59 .71 .59 .66 .66 | ⟨Z_c⟩ = .66; others ≤ .03 |
| 9 | .602 | .66 .56 .56 .68 .50 .68 .56 .56 .66 | ⟨Z_c⟩ = .66; others ≤ .02 |
**Readings.**
- The maximizer is **locally featureless** except at the centre spin: every other single-site marginal is ≈ maximally mixed. It is a highly entangled "designed revival" state that re-polarizes Z_c at every time step, not a frozen local structure.
- The profile is **palindromic** (t ↔ T−1−t): the time-reversal symmetry of the self-dual KIM is used to build an echo-like state.
- **The cost sits in the middle of the time window and grows with T:** the minimum of the profile falls .65 → .59 → .50 for T = 5, 7, 9, while the endpoints stay at .66. That is the signature expected from decay (revivals become harder to sustain over longer windows), not from a stable invariant limit object, which would have a flat profile.
Tentative conclusion: evidence leans toward decay (unique ergodicity at h = 1.1), but the rate is slow. A clean test is the profile minimum at T = 11 (predicted ≲ .45 if the trend continues).

## The estimate: free-probability law for ‖A_T‖ and a trace-moment reduction (2026-12-08, `code/mom.c`)
**Observation: λ_max(A_T(Z)) follows the free (Kesten) law.** For T free symmetric involutions u_t (u_t² = 1, τ(u_t) = 0), ‖(1/T)Σu_t‖ = 2√(T−1)/T. Compare with the measured values at h = 1.1:
| T | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|
| measured | .676 | .646 | .623 | .602 | .579 | .564 |
| 2√(T−1)/T | .745 | .700 | .661 | .629 | .600 | .575 |
| ratio | .91 | .92 | .94 | .96 | .965 | .98 |
The ratio climbs toward 1. **The time-evolved spins {τ^t(Z_c)} behave like asymptotically free involutions, in operator norm.** That predicts ‖A_T‖ ≈ 2/√T → 0, i.e. decay, not saturation. At h = 0 the law fails (flat 1/√2: the gliders create commuting families).
**Rigorous reduction (trace method).** A_T lives on n = 2T+3 qubits, so for every k,
 ‖A_T‖ ≤ (2^n m_{2k})^{1/2k},  m_{2k} := 2^{−n} Tr A_T^{2k}  (infinite-temperature 2k-point functions of τ^t(Z)).
**Moment Lemma (target).** At generic h, m_{2k} ≤ e^{o(k)} C_k T^{−k} for all k ≤ T (C_k = Catalan, i.e. free/non-crossing domination).
**Theorem (conditional on the Moment Lemma).** Taking k = T gives ‖A_T‖ ≤ (4 + o(1))/√T, and hence, for every eigenstate |n⟩ of the self-dual KIM on a ring of L sites (T = ⌊L/2⌋),
 **|⟨n|Z_j|n⟩| ≤ (4 + o(1))·√(2/L).**
The same works for any local O (with constants depending on its support).
**What is proved and what is checked.**
- m₂ = 1/T **exactly**: the two-point functions ⟨Z τ^d(Z)⟩_∞ vanish for d ≥ 1, because the single-site edge channel kills traceless operators (proved earlier: E_1 spectrum {1, 0, 0, 0} for every h). Numerically m₂T = 1.000.
- m₄T⁴ = 21.1, 50.6, 96.5 at T = 4, 6, 8 (h = 1.1), *below* the free values 28, 66, 120 (and far below the classical 40, 96, 176). m₆T⁶ = 133, 533, 1471 vs free 232, 876, 2192. Low moments sit at or below free.
- Low moments do **not** distinguish h = 0 (m₄T⁴ = 23.9, 60, 112, also ≤ free). The difference between chaotic and glider dynamics enters only at order k ~ T, where gliders produce rare commuting families whose contribution, weighted by 2^n, keeps the norm at 1/√2. **So the Moment Lemma is precisely a statement about 2k-point infinite-temperature correlators at order k ~ T**: exclude "crossing" (commuting-family) contributions of total weight ≥ 2^{−n}. In dual-unitary circuits such correlators are contractions of a folded network with 2k replicas, where non-crossing pairings are the leading diagrams (cf. the free-probability ETH literature and Fava et al. on free independence from chaotic evolution).
**Status.** This is the most concrete form of the problem yet. Every-eigenstate thermalization with an explicit rate L^{−1/2} follows from a combinatorial bound on multi-time correlation functions of a single spin, with no eigenvectors, nothing past the wrap, and a precise failure mechanism at h = 0. The Moment Lemma at k ~ T is open.

## Toward the Moment Lemma: crossing weights = same-site OTOCs (2026-12-08, `code/otoc.c`)
**Weaker lemma that suffices.** It is enough that m_{2k} ≤ C_k T^{−k} e^{ck²/T} for k ≤ εT, with any fixed ε > 0. The trace method with k = εT then gives ‖A_T‖ ≤ 2^{1+1/ε} e^{cε/2}/√T = O(T^{−1/2}). So every eigenstate has |⟨n|Z|n⟩| = O(L^{−1/2}), with a worse constant.
**Mechanism.** In the moment expansion, non-crossing pairings give the free (Catalan) term. Each *crossing* of two pairs at times s, t enters through the four-point function F(|s−t|) = ⟨Z Z(d) Z Z(d)⟩_∞ (same-site OTOC). Free behaviour needs crossings to be penalized: |F(d)| → 0. Commuting pairs (F = +1) are exactly the "classical" contributions that inflate high moments.
**Data (3 random-state samples, error ≈ .02):**
| d | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| h = 1.1 | −1 | −.31 | −.15 | −.52 | .05 | −.10 | .03 | −.10 |
| h = 0 | −1 | +1 | −1 | +1 | −1 | +1 | −1 | +1 |
| π/4 | −1 | −1 | +1 | −1 | −1 | +1 | −1 | −1 |
- **h = 0:** Z(0) and Z(d) *commute* for every even d (|F| = 1). These are the glider/free-fermion commuting families (Z_c = iγγ, and the evolved Majorana pairs are disjoint), and they are exactly what pins ‖A_T‖ at 1/√2.
- **π/4:** they commute for d ≡ 0 (mod 3), the same period-3 Clifford structure found at the start (M has order 3 at u = 1).
- **Generic h = 1.1:** the crossing weight decays, |F(d)| ≲ .1 for d ≥ 5 (with a non-monotone excursion at d = 4).
**Sub-lemma (target): crossing penalty.** At generic h, |⟨Z Z(d) Z Z(d)⟩_∞| ≤ Ce^{−γd}. This is a same-site OTOC deep inside the light cone of a dual-unitary circuit, a quantity the DU literature computes through light-cone transfer matrices (Claeys–Lamacraft and Bertini–Kos–Prosen-type methods), and it fails exactly at h = 0 and π/4. **Remaining gap:** the Moment Lemma needs control of *all* crossing structures at order k ~ εT (not only pairwise), i.e. a cluster expansion in which each crossing costs ≤ e^{−γ·(time separation)} and the number of crossing patterns at fixed total cost is controlled.

## Crossing-penalty sub-lemma: reformulation and literature (2026-12-08)
**Exact reformulation.** Split Z(d) = A + B into its parts commuting / anticommuting with Z_c. Then Z_c Z(d) Z_c = A − B and F(d) = ‖A‖₂² − ‖B‖₂² = 1 − 2 w_{XY}(d), where w_{XY}(d) is the Hilbert–Schmidt weight of τ^d(Z_c) on Pauli strings carrying X or Y at the origin. **So the crossing penalty is "letter equilibration at the origin":** the evolved spin's local letter distribution at its own starting site becomes balanced between {I, Z} and {X, Y}. At h = 0 the even-time operators carry only I/Z at the origin (F = +1); at π/4 the same happens with period 3.
**Literature.** Claeys–Lamacraft (arXiv:2003.01133, "Maximum velocity quantum circuits") compute long-time OTOCs in dual-unitary circuits, including the integrable and non-integrable kicked Ising model, by light-cone transfer matrices. They find exponential decay away from the light cone, with decay rate and long-time value fixed by the two-point (light-cone channel) data. For the maximally chaotic class, the long-time OTOC inside the light cone is set by the one-site channels. For the self-dual KIM those channels annihilate traceless operators (our E_1 = projection onto 𝟙), so the predicted long-time interior value of F is 0. That is the crossing penalty, with an exponential rate coming from their transfer-matrix gap. Our data (|F| ≲ .1 for d ≥ 5 at h = 1.1; ±1 at h = 0 and π/4) are consistent. **Remaining step to make it a citation-level lemma:** check that their interior-OTOC result covers the same-site, odd-parity configuration used here, with uniform exponential rate at fixed generic h.
**Remaining genuine gap (unchanged).** The Moment Lemma needs control of all crossing patterns at order k ~ εT: a cluster expansion in which nested and multiple crossings cost products of such penalties, and the number of patterns at fixed cost is bounded. Pairwise OTOC decay is necessary but not sufficient (higher crossing patterns are 2j-point OTOCs).

## Cluster expansion test: higher crossings do NOT factorize (2026-12-08, `code/word.c`), h = 1.1
Fully crossing 3-pair words ⟨Z(a)Z(b)Z(c)Z(a)Z(b)Z(c)⟩ vs the product of pairwise penalties F(b−a)F(c−b)F(c−a) (2 random-state samples, error ≈ .02):
| (a,b,c) | ⟨abcabc⟩ | F·F·F | nested ⟨abccba⟩ |
|---|---|---|---|
| (0,3,6) | −.041 | −.002 | 1 |
| (0,2,5) | .264 | .002 | 1 |
| (0,4,7) | .101 | .002 | 1 |
| (0,3,7) | .102 | .002 | 1 |
| (0,5,6) | −.100 | .005 | 1 |
| (0,2,6) | .088 | −.017 | 1 |
(Nested words equal 1 trivially, since Z(t)² = 1.)
**Readings.** Triple crossings have magnitude ~ .04–.26, **one to two orders above** the product of pairwise penalties. Higher crossing patterns are only mildly suppressed individually, and their signs vary. A cluster expansion with multiplicative crossing costs is therefore **false**. Yet the measured moments sit *below* free (m₄, m₆), so the Moment Lemma, if true, holds through **sign cancellation among crossing patterns**, not through per-pattern smallness.
**Updated status of the open link.** The Moment Lemma at order k ~ εT is a cancellation statement over crossing patterns of 2k-point infinite-temperature correlators. It is combinatorially structured (patterns, not Hilbert-space sums), but it is not a positivity/penalty argument. This is where the wall now sits in this formulation: much closer to known territory (free-probability ETH, where exact vanishing of free cumulants is the target statement), but still open. **Precise target:** show that the *free cumulants* κ_j of the family {τ^t(Z)} (mixed cumulants of distinct times) are summable at order j ≤ εT, i.e. Σ over time-tuples of |κ_j| ≤ (C/T)^{j/2}·e^{o(j)}. That would give the Moment Lemma through the moment–cumulant formula over non-crossing partitions. The data say individual crossing correlators are O(.1), so the cumulants must absorb them.

## Free cumulants of A_T measured (2026-12-08, `code/mom.c`, h = 1.1)
Normalize x = √T·A_T (so m2 = 1 exactly). Free cumulants κ4 = m4 − 2, κ6 = m6 − 6m4 + 5; semicircle has κ4 = κ6 = 0, and the Kesten law (T free ±1 spins) has m4 = 2 − 1/T.
| T | m4·T² | Kesten 2−1/T | κ4(x) | Kesten κ4 = −1/T | m6·T³ | κ6(x) |
|---|---|---|---|---|---|---|
| 4 | 1.314 | 1.750 | -0.686 | -0.250 | 2.078 | -0.804 |
| 5 | 1.334 | 1.800 | -0.666 | -0.200 | 2.144 | -0.860 |
| 6 | 1.404 | 1.833 | -0.596 | -0.167 | 2.458 | -0.965 |
| 7 | 1.453 | 1.857 | -0.547 | -0.143 | 2.676 | -1.043 |
| 8 | 1.509 | 1.875 | -0.491 | -0.125 | 2.879 | -1.177 |
**Readings.**
1. The absolute-summability target from the last section is **false at accessible T**. |κ4| decays only like ~T^{−1/2} (0.69 → 0.49 from T = 4 to 8), and |κ6| *grows* (0.80 → 1.18). Free cumulants of τ^t(Z) are not small in absolute value.
2. **Every measured cumulant is negative**, and the moments sit below even the Kesten law, not just below the semicircle. x is *more concentrated* than free, so the deviation is in the favorable direction for the upper bound.
3. So the right form of the Moment Lemma is one-sided, a **domination** statement: m_{2k}(x) ≤ Cat_k·C^k for k ≤ εT. Equivalently, the spectral edge of √T·A_T stays ≤ 2 + o(1). The bound need not come from small cumulants; signed cumulants with favorable sign suffice.
4. Mechanism to pin down: the m4 deficit relative to free is the sum over crossing quadruples of ⟨Z(a)Z(b)Z(a)Z(b)⟩ = F(b−a). The F(d) values are dominated by negative ones (F(1) = −1 exactly, F(2) ≈ −.31, F(3) ≈ −.15, F(4) ≈ −.53 (measured in the triple-crossing runs)), so the crossing sum is negative. Explicit: m4·T⁴ = 2T² − T + Σ_{a≠b} F(|a−b|)·(#crossing placements). Negative OTOC sums are what push A_T below free.
**Revised target (Moment Lemma, one-sided).** Bound the *signed* sum of all crossing-pattern weights at order 2k from above by C^k times the non-crossing count. The natural tool is a comparison / interlacing argument (moments of a compressed or more concentrated law), not a cluster expansion.

## Adjacent anticommutation and the exact 4th-moment identity (2026-12-08)
**Lemma (F(1) = −1, all h).** Z(1) = U⁻¹Z_cU = D⁻¹(K⁻¹Z_cK)D. The kick rotates Z_c into ±Y_c. Conjugating by the diagonal D = exp(−i(π/4ΣZZ + hΣZ)) gives X_c·g + Y_c·g′, with g, g′ functions of Z_{c−1}, Z_c, Z_{c+1} that commute with Z_c. Every such operator anticommutes with Z_c. So Z(t)Z(t+1) = −Z(t+1)Z(t) exactly, and F(1) = −1 for every h. ∎
**The comparison model does not lower the edge.** For involutions with only adjacent anticommutation and free otherwise: pair them up as P_j = Z_{2j}+Z_{2j+1}, so P_j² = 2. Then √T·A_T is a free sum of T/2 involutions scaled by √(2/T), with edge 2√(1 − 2/T) → 2. Exact 4th moment: m4(x) = (2T² − 3T + 2)/T² (1.66 at T = 8, vs measured 1.51). Adjacent anticommutation is a **1/T effect**, not a shift of the edge.
**Exact identity (Z(t)² = 1, so the only m4 crossings are abab):** m4·T⁴ = 2T² − T + Σ_{d≥1} 2(T−d)F(d). With the measured F, the prediction vs the direct measurement is 50.64 vs 50.54 (T=6), 71.57 vs 71.21 (T=7), 96.56 vs 96.60 (T=8). Net S = Σ_d F(d) ≈ −2.0, so m4(x) = 2 + (4S − 1 + O(dF))/T → 2.
**What this means.** The edge of √T·A_T is asymptotically 2, the semicircle edge. Every deviation measured so far is a 1/T correction (pairwise) or O(1) per crossing pattern at higher order. The Moment Lemma in its weak form, m_{2k}(x) ≤ Cat_k·e^{ck²/T}, is exactly the statement that **these corrections exponentiate**: a 2k-word has O(k²) crossing pairs, each costing a 1/T-sized correction. The one-sided "below free" phenomenon is just S < 0 at h = 1.1 and isn't structural. **Precise next test:** the 6th-moment analogue. Write m6·T⁶ as non-crossing + Σ(single-crossing placements)·F + Σ(triple-crossing placements)·G(a,b,c), and check whether the G-sum is O(T) (exponentiation holds) or O(T²) (it fails).

## 6th-order genuine crossing sum (2026-12-08, `code/g6.py` + `word.c`), h = 1.1
Correct bookkeeping: in x = √T·A_T, the 6th moment is (Σ over 6-tuples)/T³. The non-crossing part is ≈ 5T³. Genuine irreducible 3-letter words, G_T = Σ_{t1<t2<t3} Σ over 24 cyclically non-adjacent patterns ⟨word⟩, give a vanishing (1/T) correction iff G_T = O(T²). If G_T ~ T³, the edge shifts. (The previous section's "T vs T²" was off by one power.)
| T | words | G_T | G_T/T² | G_T/T³ | mean per word |
|---|---|---|---|---|---|
| 4 | 96 | 21.1 | 1.32 | .330 | .220 |
| 5 | 240 | 43.7 | 1.75 | .349 | .182 |
| 6 | 480 | 75.9 | 2.11 | .351 | .158 |
| 7 | 840 | 111.1 | 2.27 | .324 | .132 |
| 8 | 1344 | 151.4 | 2.37 | .296 | .113 |
**Reading.** G_T/T² is saturating (increments .43, .36, .16, .10), and G_T/T³ turned down after T = 6. The mean weight per word falls steadily: triples spread out as T grows, and the genuine weight decays with separation. A two-term fit on T = 7, 8 gives G_T ≈ 3.0T² − 5.5T. This is consistent with **O(T²)**, so the genuine 3-body crossings give a 1/T correction and exponentiation survives at order 6. It's evidence, not proof: T ≤ 8, and the T = 8 run cost 7 min, which is the limit of this method.
**Mechanism behind it:** the genuine 3-letter weight must decay summably in the *two* gaps (Σ_{d1,d2} |G| < ∞). Then the triple sum is T·O(1)·(positions) ... more precisely, the free-sum count of crossing placements gives T² × (summable kernel). That's the k = 3 instance of the general target: **the genuine j-letter crossing weight is summable in its j−1 gaps, with constant ≤ C^j.** This is a decay-of-correlations statement for multi-time OTOCs of one site, and dual-unitarity + exact light cones are the tools to prove it.

## Toward the j = 3 decay: structure (2026-12-08)
**Lemma A (exact one-step map, all h).** With K = exp(−iπ/4 ΣX) and D = exp(−iH), H = π/4ΣZ_jZ_{j+1} + hΣZ_j:
K†Z_cK = Y_c, and D†Y_cD = Y_c·exp(−2iZ_c(h + π/4(Z_{c−1}+Z_{c+1}))). Since exp(−iπ/2·Z_c(Z_{c−1}+Z_{c+1})) = −Z_{c−1}Z_{c+1},
  **Z(1) = −(cos 2h·Y_c + sin 2h·X_c)·Z_{c−1}Z_{c+1}.**
So one step sends Z_c to a *single* Pauli string with a rotated in-plane Pauli at c. This reproves F(1) = −1 and shows exactly where branching enters: the in-plane Pauli splits at the next step into a Z-branch (from Y, weight cos 2h) and an X-branch (weight sin 2h).
**Lemma B (fully crossing words are 4-replica objects for every j).** For t1 < … < tj with gaps d_i, cyclicity of the trace gives
  ⟨Z_{t1}…Z_{tj}Z_{t1}…Z_{tj}⟩ = ω(Z U^{−d1} Z U^{−d2} ⋯ Z U^{D} Z U^{−d1} ⋯ Z U^{D}), D = t_j − t_1.
Only two copies of U and two of U† appear, whatever j is. So G_j = ⟨⟨∅| E_{d1} Q E_{d2} Q ⋯ |∅⟩⟩, with E_d the d-step **4-replica** transfer superoperator and Q a Z insertion on two replicas. This is the same space that carries F(d) (Claeys–Lamacraft). Other irreducible patterns (abacbc …) need 6 replicas. The fully crossing family is the 4-replica sector of the problem.
**Reduction.** Split E_d = Π + R_d, where Π projects onto the replica-pairing fixed points (identity and swap). All-Π terms reproduce exactly the lower-order (pairwise / non-crossing) contributions. Every genuine crossing term contains at least one R_d. So summability of G_j in its gaps with constant C^j follows from
  **(Gap)** ‖R_d(Q·X)‖ ≤ C λ^d for 4-replica X supported in a light cone of radius ≤ D, uniformly in D.
**Where the difficulty sits.** For a single insertion (X = local), (Gap) is the OTOC decay F(d) → 0 at an exponential rate, which is the Claeys–Lamacraft regime. For j ≥ 3 the earlier gaps have already spread X over a light cone of radius d1 + … , and (Gap) needs decay *uniform in that radius*. That's an infinite-volume spectral gap of the 4-replica channel on the subspace orthogonal to the pairings, in a norm that doesn't grow with support. It's the single, model-specific statement the whole Moment Lemma now hangs on. The data (mean genuine weight .22 → .11 as T: 4 → 8) are consistent with it, but it isn't proved.

## Attack on (Gap): Clifford point and perturbation around it (2026-12-08)
**Clifford point h = π/4: (Gap) fails, as it must.** Here U = K·exp(−iπ/4ΣZZ)·exp(−iπ/4ΣZ) is Clifford, and Z(d) is a single Pauli string for every d. F(d) = −1, −1, +1, … has period 3 with |F| = 1, so there is no decay. In 4-replica language, the Clifford commutant (Gross–Nezami–Walter) has extra fixed points beyond the pairings, and the dynamics never leaves them. ETH genuinely fails here (cf. the non-tracial invariant state). So any proof of (Gap) must use 2h ∉ (π/2)ℤ.
**Decomposition.** U = (Clifford C) ∘ R_h with R_h = exp(−i(h−π/4)ΣZ). The only non-Clifford ingredient is a uniform in-plane rotation by 2ε, ε = h − π/4. This is a deterministic, homogeneous "magic-doped Clifford" circuit. The random analogues (T-doped Clifford circuits, Leone–Oliviero–Hamma; Haferkamp et al.) reach Haar OTOC values, but those proofs use randomness.
**Proposition (exact, all h).** F(2) = cos 4h.
*Proof.* By Lemma A, Z(1) = −σ_c Z_{c−1}Z_{c+1} with σ = cos2h·Y + sin2h·X. Then Z(2) = −σ_c(1)·Z_{c−1}(1)Z_{c+1}(1). The neighbour factor equals σ_{c−1}σ_{c+1}Z_{c−2}Z_{c+2}·(Z_c)² and commutes with Z_c. From Y(1) = −Z_c and X(1) = −(cos2h X − sin2h Y)_c Z_{c−1}Z_{c+1},
σ_c(1) = −cos2h·Z_c − sin2h·(…)_{in-plane}Z_{c−1}Z_{c+1}: weight cos²2h on strings commuting with Z_c and sin²2h on anticommuting ones. The branches are orthogonal Pauli strings, so F(2) = cos²2h − sin²2h = cos 4h. ∎
Checks: h = 1.1 gives cos 4.4 = −.3073 (measured −.3073); ε = .05, .1, .2 give −.9801, −.9211, −.6967 (measured identical to 4 digits).
**Near-Clifford numerics** (F(d), d = 1..8):
| ε | d=2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| 0 | −1 | 1 | −1 | −1 | 1 | −1 | −1 |
| .05 | −.980 | .960 | −.943 | −.961 | .886 | −.887 | −.801 |
| .1 | −.921 | .845 | −.794 | −.853 | .601 | −.617 | −.405 |
| .2 | −.697 | .439 | −.476 | −.492 | .007 | −.077 | −.047 |
1 − |F(d)| = ε²·g(d) + O(ε⁴), with g(d) ≈ 8, 16, 23, ·, 46, ·, 80 for d = 2, 3, 4, 6, 8 (the ε = .1/.05 ratio is 3.5–4.0). So decay switches on at the **golden-rule rate ε²**, linear in d at first (≈ 8(d−1)) and then accelerating as the operator spreads.
**Consequence for strategy.** Near the Clifford point there is a small parameter. The 4-replica dynamics is a perturbation, of size ε, of a Clifford dynamics whose 4-replica orbit structure is explicit (single Pauli strings, the GNW commutant). The natural provable statement is **(Gap) for 0 < |ε| ≤ ε₀ at rate λ = 1 − cε²**, via a Pauli-path expansion around Clifford orbits. The difficulty doesn't go away (uniformity in the light-cone radius), but it becomes a perturbative problem with explicit unperturbed dynamics instead of a generic one.

## Exact Pauli-path computation of F(d) (2026-12-08, `code/pstep.py`)
Single-site rules (c = cos2h, s = sin2h, N_j = Z_{j−1}Z_{j+1}); the map is an automorphism, so these determine everything:
Z_j → −(cY_j + sX_j)N_j,  X_j → −(cX_j − sY_j)N_j,  Y_j → −Z_j. (Consistency: Y = iXZ maps to −Z. ✓)
Exact symbolic results, with F(d) = Σ_P |a_P|²·(±1 according to commutation with Z_c):
| d | # strings | F(d) | at h = 1.1 (measured) |
|---|---|---|---|
| 1 | 2 | −1 | −1 |
| 2 | 12 | 1 − 2s² = cos 4h | −.3073 (−.3073) |
| 3 | 108 | **2s⁴ − 1** | −.1454 (−.1454) |
| 4 | 1260 | degree-10 polynomial in c | −.5264 (−.5315 ± .005) |
(The d = 5 run timed out: 1260 → ~15k strings.)
**Near-Clifford check.** s = cos2ε, so F(2) ≈ −(1 − 8ε²) and F(3) ≈ 1 − 16ε². These are exactly the golden-rule coefficients g(2) = 8 and g(3) = 16 measured earlier.
**Golden-rule structure.** At ε = 0, Z(d) is one Clifford string. To first order in ε², each in-plane site of the Clifford trajectory at step t < d can take the "wrong" branch, with weight sin²2ε ≈ 4ε². That branch then flips commutation with Z_c at time d or doesn't. So 1 − |F(d)| = 4ε²·N(d) + O(ε⁴), where N(d) counts the flipping deviations along the Clifford orbit (N(2) = 2, N(3) = 4). N(d) grows at least linearly because Clifford strings spread ballistically. This is the explicit unperturbed object a perturbative proof of (Gap) has to control: **(Gap)'s first-order content is a counting problem on one explicit Clifford trajectory.**

## First-order deviation count N(d) on the Clifford orbit, and exponentiation (2026-12-08, `code/nd.py`)
Amplitudes are truncated at first order in c = cos2h ≈ −2ε. The main Clifford string carries weight O(1), and each deviated string carries amplitude ∝ c; coincident deviations are summed **coherently**. Then 1 − |F(d)| = 8ε²·N(d) + O(ε⁴), where N(d) is the coherent weight of deviated strings whose commutation with Z_c is opposite to the main string's.
N(d), d = 1..40: 0 1 2 3 2 6 6 11 10 15 8 22 8 19 18 39 14 44 30 49 38 53 36 78 44 65 46 69 46 84 62 139 74 109 84 152 76 119 86 177.
Total first-order weight W(d) = 1, 4, 6, 11, …, 631 at d = 40, ≈ 0.39 d². The flip fraction N/W fluctuates in .15–.35, so N(d) ≈ 0.1 d². The Clifford string length grows linearly and irregularly (≈1.4 d), so deviation opportunities accumulate **quadratically**. The decay time is therefore d* ~ 1/ε, not 1/ε².
**Exponentiation test:** |F(d)| vs exp(−8ε²N(d)), against the exact numerics:
| ε | d=2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| .05 | .980/.980 | .960/.961 | .943/.942 | .961/.961 | .886/.887 | .887/.887 | .801/.803 |
| .1 | .921/.923 | .845/.852 | .794/.787 | .853/.852 | .601/.619 | .617/.619 | .405/.415 |
| .2 | .697/.726 | .439/.527 | .476/.383 | .491/.527 | .007/.147 | .077/.147 | .047/.030 |
At ε ≤ .1 the first-order count *exponentiated* reproduces F(d) to ≤ 3% through d = 8, including the non-monotone wiggles (d = 5 is above d = 4, and d = 7 ≈ d = 6, both tracking N). At ε = .2 (εd ≳ 1) it is only qualitative.
**Conjecture (near-Clifford exponentiation).** |F(d)| = exp(−2 sin²(2ε)·N(d))·(1 + O(ε²N(d)·ε²)), with N(d) ≍ d² from Clifford operator spreading. If this holds, the 2-point (Gap) follows for small ε, with decay exp(−cε²d²) (Gaussian in d, faster than exponential). The proof would be a Pauli-path cluster expansion, with *independent deviations* as the polymers. The ε = .1 data say the cross-terms between deviations are small, which is exactly the polymer-smallness condition.

## The Clifford orbit as an F₂ cellular automaton: exact structure of N(d) (2026-12-08, `code/ca.py`)
At h = π/4, write a Pauli string (signs dropped) as (x, z) ∈ F₂[u, u⁻¹]², with s = u + u⁻¹. One step is linear:
  **x′ = x + z,  z′ = (1+s)x + s z**,  i.e. M = [[1,1],[1+s,s]], det M = 1, char poly λ² + (1+s)λ + 1.
Check: the main-string lengths from this CA (1, 3, 5, 5, 7, 9, 9, 11, 13, 17, …, 59 at d = 40) agree exactly with the full Pauli-path code.
**First-order deviations are linear too.** A deviation at step t+1, site j, multiplies the string by Z_j, at both Z-sites and X-sites. So it flips commutation with Z_c at time d iff the x-component of M^{d−t−1}(0,1) is 1 at site −j. Hence
  **N(d) = Σ_{t<d} Σ_j [x_t ⊕ z_t]_j · [x_{d−t−1}]_{−j}**  (a convolution over F₂-supports).
This reproduces the coherent count from `nd.py` exactly (d ≤ 40), so there's no interference at first order.
**Exact laws (verified for k ≤ 11):**
- Length: L(2^k − 1) = (4·2^k − 1)/3, L(2^k) = L(2^k − 1) + 2. The string is ≈ (4/3)d at powers of two, and fractal in between: the mean over [0,T) ∝ T^{α} with growth ratio → (3+√17)/4 ≈ 1.7808 per doubling, so α = log₂((3+√17)/4) ≈ 0.832.
- **N(2^{k+1}) = 3N(2^k) + 2N(2^{k−1})**: 495, 1763, 6279, 22363, 79647, 283667 (d = 64 … 2048). So N(2^k) ∝ λ^k with λ = (3+√17)/2, i.e. N ≍ d^{1+α} ≈ d^{1.83} along powers of two.
- Over random d ∈ [T/2, T), the mean N grows like T^{~1.45} and the minimum like T^{~1.5} (64 → 2048: 74, 254, 706, 2326, 7876, 21030). **N(d) → ∞ polynomially for all d**, with no sporadic returns. This contrasts with F at ε = 0, which has period 3.
**Consequence (conditional on the exponentiation conjecture).** |F(d)| ≲ exp(−cε²d^{~1.5}) for all d: superexponential and summable, with Σ_d |F(d)| = O(ε^{−4/3}). That's the 2-point (Gap) near the Clifford point.
**Proof route for the exact laws.** Over F₂, Frobenius gives s(u)² = s(u²), and M's recurrence is v_{t+2} = (1+s)v_{t+1} + v_t (Chebyshev type). Then v_{2t} is expressible via v_t(u²) (doubling formula), which yields the self-similar support and the λ² = 3λ + 2 recursion, as for Pascal's triangle mod 2. This is routine automatic-sequence combinatorics. **The unperturbed input of the cluster expansion is provable.**

## Doubling lemma for the Clifford CA (2026-12-08, verified by `code/cheb.py`)
**Lemma C (Chebyshev form).** Let τ = 1 + s = 1 + u + u⁻¹ and define U_n ∈ F₂[u^{±1}] by U_{−1} = 0, U_0 = 1, U_{n+1} = τU_n + U_{n−1}. Then M^t = U_{t−1}M + U_{t−2}I (Cayley–Hamilton, M² = τM + I), and so for the evolved Z_c:
  **x_t = U_{t−1}(τ),  z_t = s·U_{t−1} + U_{t−2}.**
**Lemma D (doubling).** In characteristic 2,
  **U_{2n+1} = τ·U_n²,  U_{2n} = U_n² + U_{n−1}²,  and U_n(u)² = U_n(u²)** (Frobenius, since τ(u)² = τ(u²)).
*Proof.* The standard identities U_{2n+1} = U_n(U_{n+1} − U_{n−1}) and U_{2n} = (U_n + U_{n−1})(U_n − U_{n−1}) hold over ℤ[τ]. Reduce mod 2 and use U_{n+1} + U_{n−1} = τU_n. ∎ (Checked symbolically for n < 150, and x_t, z_t checked against the CA for t < 300.)
**Corollaries.**
1. U_{2^k−1} = τ^{2^k−1} = Π_{i<k}(1 + u^{2^i} + u^{−2^i}). The Clifford orbit at t = 2^k is an explicit product (Sierpiński-type), which is the source of the powers-of-two laws.
2. The F₂-array (t, j) ↦ [u^j]x_t is **2-automatic** (Lemma D expresses U_{2n}, U_{2n+1} through U_n, U_{n−1} at u², i.e. a finite 2-kernel; cf. Allouche–Shallit, *Automatic Sequences*, linear cellular automata). Integer counts of supports and of overlaps between two such arrays, such as L(t) and N(d), are therefore **2-regular sequences**. So N(2^k) satisfies *some* integer linear recurrence, and N(d) has polynomial growth with exponents given by joint spectral radii of finitely many matrices.
**Status.** Proved: Lemmas C and D, Corollary 1, and the 2-regularity of N. The *specific* recurrence N(2^{k+1}) = 3N(2^k) + 2N(2^{k−1}) (λ = (3+√17)/2) and the lower bound N(d) ≳ d^{1.5} are verified for k ≤ 11 but not yet derived. Deriving them means writing out the finite 2-kernel of N explicitly. That's mechanical, and the joint spectral radius of its "even/odd" matrices gives the exact lower exponent.

## Second order of the near-Clifford expansion (2026-12-08, `code/nd2.py`)
Amplitudes are truncated at c² (c = cos2h, s = 1 − c²/2 − c⁴/8). This gives |F(d)| exactly to O(c⁴); write log|F(d)| = −2c²N(d) + c⁴R(d) + O(c⁶). Check: d = 3 gives 1 − 4c² + 2c⁴, matching the exact 2s⁴ − 1.
| d | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| N | 1 | 2 | 3 | 2 | 6 | 6 | 11 | 10 | 15 | 8 | 22 | 8 | 19 |
| R | −2 | −6 | −4 | 2 | −16 | 2 | −28 | −46 | −14 | −56 | −116 | −184 | −54 |
| R/W | | | | | | | | | | | 1.6 | 2.3 | |
**Readings.**
1. R is **not** controlled by N (d = 13: N = 8 but R = −184). It *is* controlled by the total first-order weight W(d) ≈ 0.39d²: |R| ≤ 2.3W through d = 14. So the second cumulant is **extensive in the number of deviation opportunities**, which is the polymer-type behaviour a cluster expansion needs (|A_k| ≤ C^k W).
2. R < 0 in 11 of 13 cases, and the two positive values are +2. Two-deviation interference mostly *adds* decay.
3. **Real obstruction found.** First order scales like N(d), which can be as small as ~d^{1.5}. The cumulants scale like W(d) ~ d². So a convergent-in-W expansion controls log|F| only while c²W ≲ N, i.e. d ≲ c^{−4}. At the sparse "bad" d (N ≪ W) and beyond that horizon, the perturbative series cannot certify decay unless higher cumulants keep the negative sign. Near-Clifford exponentiation is solid for d ≲ c^{−4}, where it already gives |F| ≤ exp(−c^{−2}) at the horizon. Beyond it a **non-perturbative** argument is required. The natural candidate is a contraction property: once the evolved operator has spread its weight off the Clifford orbit, it cannot reassemble onto Z_c-commuting/anticommuting-coherent strings.

## Sign-definiteness test: fails (2026-12-08)
Exact F(4) (degree-10 polynomial in c = cos2h): log|F(4)| = −6c² − 4c⁴ − 16c⁵ − 6c⁶ − 64c⁷ − 10c⁸ − 176c⁹ − (716/5)c¹⁰ − 448c¹¹ − …
- **All Taylor coefficients in c are negative**, but **odd powers appear**. So the series is sign-definite only for c > 0 (h ∈ (π/4, π/2) mod π/2 has c < 0). The model is not symmetric under c → −c.
- c > 0: |F(4)| ≤ e^{−6c²} holds for c ≤ .5 (.9412/.9418 at .1, …, .1328/.2231 at .5) and fails at c = .6 (.475 vs .115), beyond the radius set by the zero of F(4) near c ≈ .45.
- c < 0 (which **includes h = 1.1**, c = cos 2.2 = −.589): it fails already at c = −.3 (.594 vs .583) and c = −.4 (.450 vs .383), driven by the odd terms.
**Verdict.** "Every higher cumulant helps decay" is false as a global statement, so the perturbative horizon d ~ c^{−4} cannot be removed by a sign argument. Near-Clifford perturbation theory is now exhausted as a route to the full statement: it gives decay up to the horizon and no further. The remaining wall is genuinely non-perturbative, i.e. a mixing/contraction statement for the 4-replica (and, for F, 2-replica-pair) dynamics at fixed generic h.

## Randomization: which version is meaningful (2026-12-08)
**Time-random h is a dodge.** With h_t i.i.d. in time there is no Floquet operator and no eigenstates. Mixing of a random circuit says nothing about ETH. Rejected.
**Static spatial disorder h_j is the meaningful version.** The circuit stays Floquet and dual-unitary for every h_j (fields are diagonal one-site gates). In the space–time dual picture, site j is a *dual time step*, so static spatial disorder becomes **i.i.d. randomness along dual time**. This is exactly the Bertini–Kos–Prosen setting (CMP 2021, SFF of disordered self-dual KIM, fixed t, L → ∞).
**Key reframing, which applies to the clean model too.** The eigenstate bound |⟨n|Z_c|n⟩| ≤ ‖A_T(Z)‖ holds for **any** T < L/2, not just T ≈ L/2. So *ETH-diagonal → 0* only needs ‖A_T‖ → 0 as T → ∞ on the **infinite chain**, at fixed T independent of L. There is no Heisenberg time in this route. The difficulty is purely **uniformity of constants in T** (the operator norm of a time-average on the infinite chain), equivalently unique ergodicity of τ.
**With static uniform disorder (h_j ~ U[0,2π)), `code/momd.c`, 4 realizations:**
| T | m4·T² (x-normalized) | m6·T³ |
|---|---|---|
| 4 | 1.34–1.51 | 2.1–2.5 |
| 6 | 1.40–1.49 | 2.3–2.7 |
| 8 | 1.62–1.75 | 3.1–3.5 |
These are below Kesten (1.875 at T = 8) and below semicircle, close to the clean h = 1.1 values (1.51, 2.88), with realization spread ~5–10%. Disorder makes the moments self-averaging but doesn't change their behaviour.
**What disorder buys for a proof.** E_dis[m_{2k}] is the matrix element of a product of i.i.d. averaged 4-replica (more generally 2k-replica) **dual** transfer maps over the 2T+3 sites. The average projects onto Z-charge-balanced replica configurations at every site (random-phase mechanism, cf. Chan–De Luca–Chalker 2018 and BKP 2021). For each fixed T this averaged dual map is a finite object, and BKP-type methods give its gap. **Uniformity in T** (the dual "Hilbert space" is 2^{2T}-dimensional per replica) is the same open point as in the clean model, now in a setting with genuine averaging. Then the Moment Lemma in expectation plus Markov plus a union bound over sites would give: for typical disorder, every eigenstate has |⟨n|Z_c|n⟩| ≲ T^{−1/2} for all c, with T → ∞.

## Averaged 4-replica dual transfer: gap closes ~1/t (2026-12-08, `code/dual4.py`)
Setup: uniform static disorder h_j ~ U[0,2π). The dual transfer for one site acts on 4 replicas of a periodic time ring of t sites: E[W̃⊗W̃*⊗W̃⊗W̃*] = P_bal·(V⊗V*⊗V⊗V*), with V = K·e^{−iπ/4ΣZZ} and P_bal the projector onto Q₁ − Q₂ + Q₃ − Q₄ = 0 (Q = ΣZ). This is the exact random-phase average.
| t | # unimodular | next |λ| | 1 − |λ| |
|---|---|---|---|
| 2 | 14 | .5000 | .500 |
| 3 | 59 | .7071 = 2^{−1/2} | .293 |
| 4 | ≥ 27 (Arnoldi, k = 140) | .7834 | .217 |
(t = 2, 3 dense and exact. For t = 4 the unimodular count may be undercounted by the Krylov window, but the subleading value is robust.)
**Reading.** The subleading eigenvalue approaches 1, with gap ≈ 0.6–1/t: the averaged dual transfer has **no uniform gap**. Moments of A_T involve ~2T dual steps across a time window of width ~T, so the off-pairing sector is suppressed only by λ_T^{2T} ≈ e^{−O(1)}, an O(1) factor rather than a small one. Disorder averaging alone does **not** deliver the uniform-in-T Moment Lemma. The slow modes (gap ∝ 1/t) look like hydrodynamic / domain-wall modes in the time direction, the same structure that forces BKP to take L → ∞ at fixed t.
**Status of the randomized route.** Exactly as hard as the clean one at the decisive point. The obstruction is now explicit: a 1/t-closing gap of a concrete averaged transfer operator. A proof would have to show that the slow modes don't couple to the crossing insertions (Z on replicas 1, 3), i.e. a **selection rule** rather than a gap. That's a well-posed spectral question to check next: the overlap of the insertion vectors with the slow eigenvectors.

## Selection-rule test: fails for the crossing insertion (2026-12-08, `code/sel.py`)
Exact eigendecomposition at t = 2, 3. I computed the matrix elements ⟨slow-left | D | fixed-right⟩ for insertion vectors D = Z on dual site 0 on the replicas marked 1:
| t | pattern | slow ← D ← fixed (max) | fixed ← D ← fixed |
|---|---|---|---|
| 2 | (1,0,1,0) crossing | 1.06 | .67 |
| 3 | (1,0,1,0) crossing | 4.9 | .35 |
| 3 | (1,1,0,0) | 5.6 | .33 |
| 3 | (1,0,0,1) | 4.6 | .34 |
| 3 | (1,1,1,1) | **1.5e−12** | .34 |
(Magnitudes depend on the eigenvector normalization in degenerate non-normal blocks. Zero vs non-zero is robust: 1e−12 against O(1).)
**Verdict.** The crossing insertion (1,0,1,0) couples the pairing fixed points to the slow (λ₂ = 2^{−1/2}) sector at O(1), so **there is no selection rule**. Only the all-replica insertion is decoupled, and that's the trivial one. The disorder-averaged route therefore fails at its decisive point for the same reason as the clean one: slow time-direction modes with gap ~1/t that the crossing insertions excite.
**Overall conclusion of tonight's chain.** Every route to the uniform-in-T Moment Lemma (cluster expansion, free cumulants, near-Clifford perturbation, sign-definiteness, disorder averaging, selection rules) reduces to, and is blocked at, the same object: **slow modes of the multi-replica dynamics in the time direction, which the crossing insertions excite**. Their existence is now explicit (dual gap ∝ 1/t, coupling O(1)). A proof of ETH by this route would need to show that their *net* contribution to m_{2k} cancels to order T^{−k}, a cancellation phenomenon with no positivity structure (see the sign test). The numerics say it happens (moments ≤ free through T = 8–11), but no mechanism has been found.

## Alternating-sign (domain-wall) cancellation test: no (2026-12-08)
The slow-mode contribution to m_{2k} on the infinite chain is carried by the long-gap tails of the crossing weights themselves. So the faithful test is the signs of the actual weights, which are already measured at h = 1.1:
- 2-crossing F(d), d = 1..7: −1, −.31, −.15, −.53, +.05, −.10, +.03. Mostly negative, no alternation in d (the anticommutation F(1) = −1 does not propagate to a (−1)^d pattern).
- Genuine 3-crossings G(gaps): (2,3) +.26, (4,3) +.10, (3,4) +.10, (2,4) +.09, (3,3) −.04, (5,1) −.10. Mostly positive, no alternation in either gap.
- The 6th-order genuine sum G_T is positive and ≈ 3T² (earlier section): the contributions *add coherently* at order 6, they don't cancel.
**Verdict.** There's no domain-wall sign alternation. At order 4 the crossing sum is net negative (moments below free); at order 6 the genuine part is net positive with T² scaling. Smallness relative to free comes from **decay in the gaps** (T² vs T³), not from cancellation. That's good for the Moment Lemma at fixed order, but it puts the full weight back on the uniform-in-order decay of j-gap crossing kernels, i.e. (Gap), which every method tonight has failed to prove beyond the near-Clifford horizon.
**One structural point to check before declaring the route closed.** In dual-unitary circuits the time-boundary pairing state is an *exact* fixed point of the dual transfer (dual unitarity). On the infinite chain, all insertions of m_{2k} sit at the single spatial site c, so the slow modes may never be excited from the spatial boundaries: they enter only through the light-cone edges. If correct, the earlier "λ^{2T} = O(1)" estimate overcounts. The precise question: is the 2k-replica open-time-boundary state at the light-cone edges exactly fixed, and if so, what non-trivial transfer remains between c and the edges? This is the Claeys–Lamacraft edge-transfer structure, and it's the place to look next.

## Edge transfer: no leverage at the centre (2026-12-08)
In dual-unitary circuits the boundary pairing states are exact fixed points, and a correlator is reduced to a transfer along the light-cone direction. The width of that transfer equals the distance of the insertion from the light-cone edge, i.e. a light-cone coordinate (Claeys–Lamacraft; Bertini–Kos–Prosen). Insertions at distance O(1) from the edge give a fixed-dimension (16 for 4 replicas) edge channel, whose single-site eigenvalue sets exact exponential decay along the edge. All insertions of m_{2k} sit at the **centre** c, which is distance ~d from both edges, so the reduced transfer has width ∝ d and dimension 2^{Θ(d)}. This matches the observed blow-up of the exact F(d) polynomials (2, 12, 108, 1260, ~15k strings). So the edge structure only re-expresses the problem. The slow modes are exactly the width-d interior transfer. **Route closed.**
**What is realistically provable from tonight's material (new target).** Near the Clifford point (ε = h − π/4 small), the crossing weights are ±1-like for gaps ≲ 1/ε and decay like exp(−cε²N(d)), N ≳ d^{1.5}, up to the horizon d ~ ε^{−4}, where the perturbative expansion is controlled. In the window 1/ε ≪ T ≪ ε^{−4} this should give ‖A_T‖ ≲ (εT)^{−1/2}, hence, with T = ε^{−4},
  **|⟨n|Z_c|n⟩| ≲ ε^{3/2} for every eigenstate, every L > 2ε^{−4}** (heuristic exponent).
This is an ETH-type bound with an explicit small constant in a near-Clifford window, not → 0. It needs (i) the Pauli-path cluster expansion made rigorous up to the horizon, (ii) its 4-replica / 2k-replica version for the crossing words, (iii) the doubling-lemma inputs for N(d). All three are perturbative and finite-horizon, so none hits the wall.

## Retraction: the near-Clifford horizon is ~1/ε, not ε^{−4} (2026-12-08)
I tried to bound the k-deviation terms of the Pauli-path expansion rigorously.
- **ℓ¹ (amplitude) bound.** Each deviation carries |c| = |sin 2ε|, and there are ≤ d² branch events (string length ≤ 2t+1 at step t). So the k-deviation amplitude mass is ≤ (d²|c|)^k/k!. This is useful only for d ≲ ε^{−1/2}.
- **ℓ² (Duhamel, Hilbert–Schmidt) bound.** ‖Z(d) − Z_Cliff(d)‖₂ ≲ ε·√W(d) ≈ εd, so it's useful for d ≲ 1/ε.
- **Cluster expansion.** Polymers = deviations, and two deviations are incompatible when their forward light cones overlap. At time d every deviation's light cone covers the whole string, so the incompatibility degree is ~W(d) ~ d². The Kotecký–Preiss condition needs c²·W ≲ 1, i.e. **d ≲ 1/ε**. The earlier "horizon ε^{−4}" came from comparing the second cumulant with the first (c²W vs N). That is not a convergence criterion, and it is withdrawn.
**Consequence.** Decay of F sets in at d ~ 1/ε (|F| ≈ exp(−8ε²N), N ≍ d^{1.5–2}). That is exactly where every rigorous perturbative control stops. The ε = .1 exponentiation agreement holds for εd ≤ .8, and at ε = .2 it fails qualitatively once εd ≳ 1, consistent with this. **Perturbation theory around the Clifford point never certifies decay**, and the proposed partial theorem |⟨n|Z|n⟩| ≲ ε^{3/2} is withdrawn. The near-Clifford route is closed.

## New idea: exact algebra on invariant states (2026-12-08)
**Theorem (universal 1/√2 bound).** For every h, every L ≥ 3 (periodic chain), every eigenvector |n⟩ of U, and every site c:
  **|⟨n|Z_c|n⟩| ≤ 1/√2.**
*Proof.* ⟨n|Z_c(1)|n⟩ = ⟨n|Z_c|n⟩ =: m since U|n⟩ = e^{iθ}|n⟩. By Lemma A (it needs only the sites c−1, c, c+1 to be distinct, hence L ≥ 3), Z_c and Z_c(1) are anticommuting involutions. So W = (Z_c + Z_c(1))/√2 satisfies W² = 1, ‖W‖ = 1, and |⟨n|W|n⟩| = √2|m| ≤ 1. ∎
The same holds for any observable O with O, τ(O) anticommuting involutions. It is h-independent and holds at the Clifford point too, so it is a nontrivial but **fixed-constant** bound.
**Optimizing the idea recovers the old route.** Over all x = Σ c_t Z(t), the best bound |m| ≤ ‖x‖/|Σc_t| at fixed T is λ_max(A_T). The anticommutation bound is the exact T = 2 case. Larger T needs the norms ‖A_T‖, i.e. the Moment Lemma again.
**Space–time averages (for joint U/translation eigenvectors).** ω(Z_j(t)) = m for all j, t, so |m| ≤ ‖S_{T,R}‖/(TR) with S = Σ_{t<T, r<R} Z_{c+r}(t). Power iteration at h = 1.1 (`code/st.c`), where power iteration gives a lower estimate of the norm:
| T | R=1 | R=2 | R=4 | R=8 | free 2/√(TR) at R=4 |
|---|---|---|---|---|---|
| 4 | .692 | .571 | .487 | .452 | .500 |
| 6 | .676 | .499 | .409 | | .408 |
Spatial averaging helps (at R = 4 it is close to free), but at fixed T it **saturates** as R grows (.487 → .452 for R = 4 → 8, far above 2/√(TR) = .354). States can align classically in space, so the R → ∞ limit is the sup over translation-invariant states of ω(A_T). Space–time averaging improves constants, not the T-dependence. It reduces to unique ergodicity among translation-invariant states, which is the same wall restricted to a smaller class.

## Exact light-cone algebra: three lemmas and a counting theorem (2026-12-08)
**Lemma E (edge structure, all h).** In every Pauli string of Z_c(t), t ≥ 1, the outermost sites c ± t carry exactly Z, and the sites c ± (t−1) carry an in-plane Pauli (X or Y).
*Proof (induction via Lemma A rules).* The outermost Z at c+t−1 maps to an in-plane Pauli at c+t−1 times Z at c+t (and Z at c+t−2). The only other contribution at site c+t−1 is an optional Z from the N-factor of site c+t−2, and in-plane·Z is in-plane. Site c+t is reached only through that N-factor, so it carries Z. ∎ (Exact anticommutation sets checked symbolically for t ≤ 4: Z_0(t) anticommutes exactly with Z_r iff |r| = t−1, and with no other site.)
**Corollary (light-cone anticommutation).** Z_c(t) and Z_{c±(t−1)} anticommute exactly. Together with time/translation covariance, the space–time points (r,t), (r′,t′) give exactly anticommuting pairs iff |Δr| = |Δt| − 1.
**Lemma F (cliques have size ≤ 2).** Three points with t₁ < t₂ < t₃ would need |Δr₁₃| = Δt₁₂ + Δt₂₃ − 1 > (Δt₁₂ − 1) + (Δt₂₃ − 1) ≥ |Δr₁₂| + |Δr₂₃|, which violates the triangle inequality. So the exact-anticommutation mechanism provably cannot beat the 1/√2 bound of the previous section.
**Lemma G (edge parity rule).** For any word ⟨Z(t₁)⋯Z(t_m)⟩ (infinite chain, or periodic chain without wrap): if the largest time appears an odd number of times, the word vanishes. (Site c + t_max is touched only by the copies of Z(t_max), each contributing exactly Z there, so the product is traceless. Time reversal gives the same for the smallest time.) In particular ⟨Z(s)Z(t)⟩ = δ_{st}, which **proves m₂ = 1/T** directly. Interior letters with odd multiplicity do **not** force vanishing: ⟨Z₀Z₁Z₃Z₀Z₂Z₃⟩ = −.45 and ⟨Z₀Z₂Z₄Z₀Z₁Z₄⟩ = +.48 at h = 1.1. So no Wick-type bound m_{2k} ≤ (2k−1)!!T^{−k} follows, and the exponential large-deviation weak ETH is not available this way.
**Theorem (weak ETH, unconditional, all h).** For a periodic chain of length L and any T < L/2: (1/2^L)·#{n : |⟨n|Z_c|n⟩| > δ} ≤ 1/(Tδ²) (eigenbasis chosen arbitrarily within degenerate quasi-energy spaces).
*Proof.* ⟨n|Z_c|n⟩ = ⟨n|A_T|n⟩, and by Cauchy–Schwarz ⟨n|A_T|n⟩² ≤ ⟨n|A_T²|n⟩. Summing over an orthonormal eigenbasis gives Σ_n ⟨n|Z_c|n⟩² ≤ Tr A_T² = 2^L/T (Lemma G). Then Chebyshev. ∎
With T = ⌊(L−1)/2⌋, all but a fraction ~2/(Lδ²) of eigenstates have |⟨Z_c⟩| ≤ δ. Combined with the 1/√2 theorem, the exceptional states are still capped at .707.

## NEW IDEA: coboundary bootstrap (2026-12-08, `code/boot.py`, `code/at.py`)
**Principle.** For every τ-invariant state ω (in particular every eigenvector of U on any periodic chain longer than the window) and every operator B, ω(Z) = ω(Z + τ(B) − B) ≤ λ_max(Z + τ(B) − B). So
  b_w := min over B supported on [−w,w] of λ_max(Z_0 + τ(B) − B)
is a **rigorous upper bound on ⟨n|Z_0|n⟩ for every eigenstate**, and any B the optimizer finds certifies a bound. The old route is the special choice B = B_T giving Z + τB − B = A_T. Unique ergodicity ⟺ b_w → 0. This is a convex problem (an SDP, the dual of maximizing ω(Z) over window-states satisfying all local invariance constraints), i.e. a quantum-bootstrap relaxation of the set of invariant states.
**Results at h = 1.1** (lower sign identical by symmetry of the optimum; support = 2w+3 sites):
| support | bootstrap b_w | λ_max(A_T), same support |
|---|---|---|
| 3 | .6653 | .7071 (T=2) |
| 5 | .6653 | .6813 (T=3) |
| 7 | .6054 | .6920 (T=4) |
| 9 | ≤ .5495 (not fully converged) | .6654 (T=5) |
The bootstrap beats the time average at every support. At 7 sites it is already below the 9-site time average, and the gap widens.
**Clifford control (h = π/4):** b_w = .5774 = 1/√3 at w = 0, 1, 2, **flat**. There Z, Z(1), Z(2) are mutually anticommuting (F(1) = F(2) = −1), so 1/√3 is the exact value of the anticommutation bound, and the plateau reflects the known non-tracial invariant state. The bootstrap stalls where ergodicity genuinely fails, and keeps decreasing at generic h.
**Why this is the right object.** The moment route forced a *fixed* B (time averaging), whose quality is governed by crossing-pattern cancellations. The bootstrap optimizes B over the whole local algebra, so it can exploit any exact local structure (Lemmas A, E, G, anticommutation) automatically. The wall is now a concrete convex-geometry question: **does the optimal local coboundary correction drive λ_max(Z + τB − B) to 0 as the window grows**, and at what rate? Equivalently, by duality: are there window-states satisfying all local invariance constraints with ω(Z) bounded away from 0, for every window? A proof of b_w → 0 is a proof of strong ETH for Z (every eigenstate, every L > 2w+3), with an explicit certificate at each w.

## Structure of the optimal coboundary, and a closed-form theorem (2026-12-08)
**Symmetries of the optimizer (w = 2, 808 Pauli terms).** Two exact patterns:
(i) **reflection**: every string pairs with its mirror image, with equal coefficient;
(ii) **Y↔Z duality with sign (−1)^{#X}**, i.e. invariance under conjugation by G = Π_j (Y_j + Z_j)/√2 (Y ↔ Z, X → −X). Examples: IIYII/IIZII = +.469/+.469, IYXYI/IZXZI = +.268/−.268, ZXZXZ/YXYXY = −.083/−.083.
Dominant terms: .469(Y₀ + Z₀), then 3-site strings (Y/Z)X(Y/Z) and (Y/Z)(Y/Z)(Y/Z), then 5-site strings at ~.1.
**Theorem (w = 0, closed form, all h).** For every eigenvector of U (periodic chain, L ≥ 3) and every site c, with κ = |cos 2h|:
  **|⟨n|Z_c|n⟩| ≤ √((1+κ)/(3+κ))**  (≤ 1/√2; equals 1/√3 at the Clifford point h = π/4; equals .6653 at h = 1.1).
*Proof.* Take B = a(Y_c + Z_c). By Lemma A, τ(Y) = −Z and τ(Z) = Z(1) = −(cY + sX)Z_{c−1}Z_{c+1}, so Z + τB − B = (1−2a)Z − aY + aZ(1). On each eigenspace of Z_{c−1}Z_{c+1} = ±1 this is a single-qubit operator v·σ with |v|² = (1−2a)² + a²(1 ± c)² + a²s² ≤ (1−2a)² + 2a²(1+κ). Choosing a = 1/(3+κ) gives |v|² = (1+κ)/(3+κ), and ω(Z) = ω(Z + τB − B) ≤ ‖·‖. The same argument with −Z gives the lower bound. ∎
This matches the numerical w = 0 optimum exactly (.6653), so the single-site bootstrap is solved in closed form. At h = π/4 it is sharp (Z, Z(1), Z(2) mutually anticommute).
**Scaling.** Dense optimization costs 4^{2w+1} parameters with 2^{2w+3}-dimensional eigendecompositions, so w = 3 (9 sites) is the practical limit (≈8 min). Reaching larger windows needs the symmetry-reduced basis ((i)+(ii) cut the parameters ~4×) plus restriction to the dominant string families seen above, i.e. an *ansatz* for B. Any ansatz still yields rigorous bounds, since every B is a valid certificate.

## Scaling the bootstrap: what carries the gain (2026-12-08, `code/wavg.c`, `code/cob.c`)
**Weighted Z-orbit averages plateau.** The w = 0 certificate is the weighted average aZ(−1) + (1−2a)Z(0) + aZ(1). Optimizing general windows Σ_t c_t Z(t) (Σc_t = 1) with matrix-free Lanczos at h = 1.1 gives:
| T (support) | uniform | optimized weights |
|---|---|---|
| 3 (5) | .688 | .668 |
| 4 (7) | .697 | .676 |
| 5 (9) | .665 | .665 |
| 6 (11) | .676 | .665 |
Within the Z-orbit the best value is stuck at ≈ .665, the closed-form single-site value, up to support 11. So **the bootstrap's improvement (.605 at 7 sites, .550 at 9) comes entirely from operators outside the Z-orbit**, the YXY/ZXZ/ZZZ-type strings found in the optimal B. Time-averaging Z, in any weighting, does not improve in this range. This explains why the moment route looked hopeless at accessible T: it was optimizing inside the wrong family.
**Ansatz with evolved 3-site strings (`cob.c`): not working yet.** B ∈ span{τ^t(P) : P a 3-site Pauli string, t ≤ T}. Two problems:
(i) The top eigenvalue is degenerate, so single-Ritz-vector (sub)gradient steps never decrease λ_max. This needs a smoothed objective (log-sum-exp over a Krylov block) or a proper SDP solver.
(ii) A τ vs τ⁻¹ convention mismatch in the initial certificate (start .676 instead of .665). Both choices are valid certificates, but the closed-form initialization assumed τ.
Next: block Lanczos with soft-max gradient, plus the reflection and G = Π(Y+Z)/√2 symmetries.

## Which strings carry the bootstrap gain (2026-12-09, `code/b3.py`)
7-site window, h = 1.1, B restricted to symmetry families (reflection + G-pairs) of the dominant strings found in the dense optimum:
| families in B | bound |
|---|---|
| (Y+Z)₀ only | .6653 (= closed form) |
| + 3-site (YXY−ZXZ), (ZYZ+YZY) | .6653 (no gain) |
| + 5-site (ZXZYZ…), (YZZZY+ZYYYZ), (ZXZXZ+YXYXY) | **.6199** |
| dense optimum (808 terms) | .6054 |
**Readings.** The 3-site strings give **zero** improvement, consistent with the dense result that w = 1 equals w = 0 (.6653). The entire first gain comes from **5-site** strings of light-cone shape, Z/Y at the ends and in-plane/Z alternating inside, with only 6 parameters capturing 75% of it. The gain appears in steps of two sites (w = 0 → 1 flat, 1 → 2 drop, 2 → 3 drop), matching the period-2 alternation of in-plane/Z layers in Lemma E's edge structure.
**Scaling attempts.** (a) Matrix-free gradient descent on λ_max (`cob2.c`, soft-max over 8 Ritz vectors) fails to converge: it reaches .833 at T = 1, where the true optimum is .6653. The top of the spectrum is highly degenerate, so first-order methods on a Lanczos estimate are unreliable. (b) The dense 11-site run (262k parameters, 2048-dim eigendecompositions) did not finish within 28 min and produced no output. **The bootstrap needs a proper SDP formulation** (dual: window states satisfying local invariance constraints), or a recursive ansatz built from the 5-site families, to reach 11+ sites.

## Recursive ansatz "evolve small seeds": no gain (2026-12-09, `code/rec.py`)
B ∈ span{τ^t(P)}, with seeds P ∈ {X, Y, Z single-site} ∪ {all 3-site strings with non-identity ends}, and t chosen so the support stays inside the window. h = 1.1:
| support | evolved-seed ansatz | dense optimum |
|---|---|---|
| 5 | .6653 | .6653 |
| 7 | .6653 | .6054 |
| 9 | .6653 | ≤ .5495 |
**Reading.** For a seed P, the coboundary family {τ^{t+1}P − τ^tP} spans exactly the zero-sum combinations Σ_t d_t τ^t(P). So this ansatz is "weighted orbit averages of small seeds", and like the Z-orbit alone it is stuck at the closed-form value. The 5-site strings that carry the gain are **not** time-evolved small operators: they are genuinely new local operators, and they must enter B as seeds themselves. So there is no recursion of the form B_{w+1} = B_w + evolved copies. Any recursion has to be spatial (building 2k+1-site families from 2k−1-site ones by attaching layers), not dynamical.
**Implication for the wall.** Time evolution of small observables (the substrate of every moment / OTOC / time-average method) cannot by itself certify better than ≈ .665 at accessible sizes. Improvement needs operators chosen *against* the dynamics, i.e. approximate local conservation-law candidates whose coboundary nearly cancels Z. This links b_w → 0 to the **absence of local quasi-conserved operators overlapping Z**: if some local Q had τ(Q) − Q small and ⟨Q,Z⟩ ≠ 0, b_w could not go to 0. The bootstrap is effectively a search for an "anti-conservation-law" certificate.

## Most-conserved local operators: exact cosine spectrum, h-independent (2026-12-09, `code/qc.py`)
I maximized Re⟨Q, Π_W τ(Q)⟩_HS over traceless Q supported on an m-site window W (eigenproblem of the Hermitian part of Π_W τ Π_W; leakage ‖τQ − Q‖²_HS/2 = 1 − λ).
| m | top eigenvalues | = | |⟨Q₁,Z⟩| |
|---|---|---|---|
| 3 | .80902, .70711, .5 (×5), .30902 | cos π/5, cos π/4, cos π/3, cos 2π/5 | .60 |
| 5 | .90097, .86603, .80902 (×2), .70711 (×2), .62349 | cos π/7, cos π/6, cos π/5, cos π/4, cos 2π/7 | .52 |
| 7 | .93969, .92388, .90097, .86603, .80902, .76604 | cos π/9, cos π/8, cos π/7, cos π/6, cos π/5, cos 2π/9 | .46 |
**Identical to 5 digits at h = 0.3, 1.1 and π/4 (Clifford).**
**Conjecture (verified m = 3, 5, 7).** For the self-dual KIM at any h, the windowed symmetrized Heisenberg map has top non-trivial eigenvalue **cos(π/(m+2))**, and its spectrum consists of path-graph values cos(πk/(m′+2)) for sub-windows. The most-conserved operator has leakage ≈ π²/(2m²) and Z-overlap decaying ≈ m^{−1/2}.
**Interpretation.** These are ballistic **light-cone movers**, the operator fronts of dual-unitary dynamics. A window of m sites holds a front for ~m steps, giving free-particle-in-a-box modes. They exist for every h, including the non-ergodic Clifford point, so **Hilbert–Schmidt quasi-conservation cannot distinguish ergodic from non-ergodic h.** The Clifford obstruction (b_w stuck at 1/√3) is invisible in HS norm and lives entirely in the **operator norm / positivity**.
**Consequence.** This settles which tools can work. Any HS/L² method (moments with HS norms, OTOC averages, the m₂ = 1/T weak-ETH theorem) is blind to the h-dependence that decides ergodicity. Strong ETH needs operator-norm information, which the coboundary bootstrap (an SDP, with positivity built in) provides. So the bootstrap is the right framework, and the wall is the operator-norm rate of b_w → 0.

## Option 2: operator norm of the most-conserved modes, Clifford vs generic (2026-12-09)
Top HS-mode Q₁ (HS-normalized), ratio ‖Q₁‖_op/‖Q₁‖_HS (1 for a Pauli string, ~2 for random):
| m | h = π/4 (Clifford) | h = .3 | h = .6 | h = 1.1 |
|---|---|---|---|---|
| 3 | 1.130 | | | 1.307 |
| 5 | 1.354 | 1.505 | 1.460 | 1.560 |
| 7 | 1.546 | | | 1.690 |
**Readings.**
1. There is a contrast in the expected direction (Clifford modes are more Pauli-like), but it is only ~10–15% and **does not widen** with m. Both columns grow together toward ~2.
2. The best approximately-invariant state such a mode can generate, ω = (1 + εQ₁)/dim with ε ≤ 1/‖Q₁‖_op, has ω(Z) ≈ ⟨Q₁,Z⟩/‖Q₁‖_op: .300 (Clifford) vs .275 (h = 1.1) at m = 7. **Both decay ~ m^{−1/2}.** So the ballistic modes are not the Clifford obstruction. The Clifford plateau b_w = 1/√3 is not produced by these modes at all.
**Verdict: the hypothesis of Option 2 fails.** The Clifford obstruction is **algebraic, not spectral**: it is the exact anticommuting triple {Z, Z(1), Z(2)} (with F(1) = F(2) = −1), which forces 1/√3 exactly and is realized by a stabilizer-type invariant state. At generic h only the pair {Z, Z(1)} anticommutes exactly (Lemma F: no exact triples), and the bootstrap value at small windows sits at the pair-plus-correction value √((1+κ)/(3+κ)).
**Refined picture of the wall.** b_w at generic h is governed by **approximately anticommuting families with a common invariant expectation**: operators O₁…O_k (built from evolved and new local strings) with ω(O_i) tied to ω(Z) and ‖{O_i,O_j}‖ small. An exactly anticommuting family of size k gives 1/√k. Lemma F caps exact families at 2, and the bootstrap's gains at 7 and 9 sites come from 5-site strings forming *approximate* larger families. b_w → 0 ⟺ such approximate families of unbounded size exist, with anticommutator defects summable in operator norm. That's a concrete combinatorial-algebraic target that the bootstrap optimizer is implicitly solving.

## Anatomy of the optimal 7-site certificate: water-filling, not anticommutation (2026-12-09, `code/anal.py`)
M = Z + τB − B for the w = 2 optimum (upper side), h = 1.1:
- λ_max = .6054, λ_min = −1.209. The one-sided optimum pushes weight to the negative side.
- 26.6% of all eigenvalues lie within 5% of λ_max. |e|/λ_max quantiles (5/25/50/75/95%): .08, .39, .77, .95, 1.79.
- ‖M² − c·1‖_op / c = 3.95 with c = Tr M²/dim = .295.
**Reading.** M is far from a sum of anticommuting pieces (that would make M² ≈ scalar). The "approximate anticommuting clique" picture from the previous section is **not** what the optimum does. The mechanism is **water-filling**: the coboundary shifts spectral weight so that a large plateau (≈ 1/4 of the space) sits exactly at the top value, and the excess goes into a heavy negative tail. By complementary slackness, the dual optimal "window state" is supported on that ≈ 26% top eigenspace. So the bound is limited by the **largest subspace on which every local invariance constraint can be satisfied while keeping ⟨Z⟩ high**.
**Consequence for the wall (dual form).** b_w ↓ 0 ⟺ for large windows, no window state that satisfies all local τ-invariance constraints can keep ⟨Z⟩ ≥ δ. The obstruction states are those supported on top plateaus, and their dimension fraction (≈ .27 at 7 sites) is the quantity to track. Whether it shrinks with w is the cleanest next numerical question. It needs only the w = 3 optimum's spectrum (≈ 8 min) and no new code.

## 9-site optimum vs 7-site: nesting and growth (2026-12-09)
w = 3 optimum at h = 1.1: **b₃ = .5488** (7904 Pauli terms). Comparison with w = 2:
| | w = 2 (7 sites) | w = 3 (9 sites) |
|---|---|---|
| bound | .6054 | .5488 |
| (Y+Z)₀ coefficient | .4687 | .4683 |
| YXY/−ZXZ | .2675 | .3117 |
| ZYZ+YZY | .2089 | .2147 |
| 5-site strings (YZZZY…, ZXZXZ…) | .05–.10 | .06–.11 |
| ‖B‖_op | 1.404 | 1.644 |
| ‖B‖_HS | .905 | .997 |
| top plateau fraction (e ≥ .95λ_max) | .070 | .166 |
| HS² of M | .295 | .239 |
**Readings.**
1. **Nesting.** The optimal B at 9 sites contains the 7-site optimum's strings with nearly the same coefficients (single-site identical to 3 digits, 3-site within ~15%), plus a new outer layer of 7-site strings. The certificates look like truncations of a single limiting object B_∞, which is the spatial recursion anticipated earlier.
2. **‖B‖ grows** (1.40 → 1.64 op, .905 → .997 HS). For unique ergodicity the coboundary solving Z ≈ B − τB must be unbounded (a bounded exact solution would make Z an exact coboundary, which fails for a non-trivial invariant mean). Growth is the expected signature of b_w → 0, not of a plateau.
3. **The plateau thickens** (7% → 17% of the spectrum at the top) and the HS² of M falls (.295 → .239). The optimizer is flattening the top more effectively with more room, i.e. the water-filling continues.
**Two-point extrapolation** (crude): b drops .056 per added pair of sites, with ‖B‖ growing ~.24 per pair. Linear extrapolation is meaningless with two points. Both fits b ∝ w^{−1/2} and b → b_∞ ≈ .3–.4 are compatible. The next data point (11 sites) needs an SDP/structured solver (the dense run did not finish in 28 min).

## Frozen-core test at 11 sites: no gain from the outer layer (2026-12-09, `code/layer.py`)
Setup: B = (9-site optimum B₃, frozen) + Σ c_k O_k, where the O_k are symmetry orbits (reflection + G) of the 9-site strings with Y/Z at both ends and no identities inside (2241 parameters). M lives on 11 sites (2048-dim).
- Frozen core alone: λ_max = .5488 (= b₃, as it must be).
- After 120 L-BFGS steps on the β = 60 soft-max objective (415 s): λ_max = .5501, i.e. **no improvement**. The β = 600 stage did not finish within the 28-min limit.
**Reading (inconclusive but informative).** At this budget, adding a full-width outer layer of light-cone-shaped strings to a frozen 9-site certificate does not lower the bound. Either (a) the gain from w = 2 → 3 required *re-optimizing the core* (consistent with the 3-site coefficients shifting ~15% between w = 2 and w = 3, so the nesting is approximate, not exact), or (b) the useful new strings contain identities (shorter strings placed off-centre), which this layer excluded. So the strict frozen-core recursion is **not** supported. A recursion, if any, must let inner coefficients relax.
**Computational status.** 11 sites is beyond what the dense / L-BFGS approach can do in reasonable time (≥ 30 min per attempt). Pushing the bootstrap further requires a first-order SDP solver exploiting the Pauli structure, or a cluster-style ansatz (sums of translated short strings with relaxed coefficients).

## Lower side: exact maximum over eigenstates (2026-12-09, `code/eigmax.py`)
The exact max over all eigenvectors of the periodic chain, including arbitrary vectors in degenerate quasi-energy spaces (λ_max of PZ₀P per eigenspace), at h = 1.1:
| L | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|
| max |⟨Z₀⟩| | .394 | .289 | .321 | .192 | .254 |
(L = 13 did not finish in the time limit.)
**Readings.**
1. Eigenstates of chains with L ≥ 2w+3 are feasible points of the bootstrap's dual, so b_w ≥ max over those L of this quantity. The current certificate b₃ = .549 (9-site window) sits **well above** the true eigenstate maximum (≤ .32 for L ≥ 10). The relaxation is loose by a factor ≳ 2 at this size, so there is plenty of room for b_w to keep falling.
2. The true worst-case eigenstate value **decreases with L**: even L gives .394 → .321 → .254 (≈ L^{−1.1}), and odd L gives .289 → .192. That is consistent with strong ETH for Z at a rate at least L^{−1/2}, with an even/odd effect (odd L is more ergodic).
3. Combined picture at h = 1.1. Rigorous: every eigenstate has |⟨Z⟩| ≤ .6653 (closed form) and ≤ .549 (9-site certificate, valid for all L ≥ 10, pending a rigorous re-verification of the numerical certificate). Actual worst case: ≈ .25 at L = 12 and falling. The gap between certified and true is the relaxation gap of the bootstrap at small windows.

## 11-site bootstrap certificate (2026-12-09, `code/bootp.py`)
Full B on 9 sites (reflection-symmetrized, block-diagonalized by spatial parity; the symmetrization loses nothing at w = 2, still .6054). One L-BFGS stage at β = 60 (150 iterations, ≈ 50 min) gives **b₄ ≤ .5321** at h = 1.1. The value is the exact λ_max of the certificate found, hence a valid bound. The β = 600 refinement hit the time limit, so the true b₄ is lower.
**Bootstrap sequence (support 3, 5, 7, 9, 11):** .6653, .6653, .6054, .5488, ≤ .5321 (unconverged).
**Exact worst eigenstate (L = 8 … 12):** .394, .289, .321, .192, .254.
The certified upper bound keeps decreasing. The last decrement (≥ .017) is an underestimate, given the truncated optimization.

## h-dependence of the bootstrap at 7 and 9 sites (2026-12-09)
7-site b₂(h): h = 0: **.7071** | .2: .6357 | .4: .5836 | .6: .5902 | π/4: **.5774** (flat) | 1.0: .6081 | 1.1: .6054 | 1.3: .6101.
9-site: h = .4 gives **.5274**, h = 1.1 gives .5488, and π/4 stays at .5774.
**Readings.**
- h = 0 is also a Clifford point (U = K·e^{−iπ/4ΣZZ}). There Z and Z(1) anticommute but F(2) = +1, and the bootstrap sits at the anticommuting-pair value 1/√2, as expected.
- At 7 sites the Clifford value 1/√3 is still *below* the generic values (.58–.61). At 9 sites the generic h cross below it (.527 at h = .4, .549 at h = 1.1). So the ergodic/non-ergodic distinction becomes visible only from 9 sites on: **generic h keep dropping, Clifford points stay flat.**
- The step ratio b₃/b₂ is ≈ .90–.91 for both h = .4 and h = 1.1 (.5274/.5836 = .904, .5488/.6054 = .906). The decrease looks universal across generic h at these sizes.

## 11-site certificate refined: b₄ ≤ .5181 (2026-12-09)
β = 600 stage (≈ 2 h total), h = 1.1: **b₄ ≤ .5181**, the exact λ_max of the stored certificate (`code/cert_w4_h1.1.npy`, B on 9 sites).
**Sequence (support 3…11):** .6653, .6653, .6054, .5488, .5181. Step ratios: 1, .910, .906, .944.
Worst eigenstate (exact, L = 8…12): .394, .289, .321, .192, .254.
**Reading.** The decrease continues, but the step ratio rose to .944 at the last step. That's partly because the β = 3000 refinement was not reached, and partly the expected slowdown: b_w must stay above the true worst-eigenstate value (~c/L), so geometric decay cannot persist. A fit b_w ≈ A·(2w+3)^{−α} to supports 7, 9, 11 gives **α ≈ .35** (A ≈ 1.18): slower than the L^{−1/2} heuristic, and it would reach the true worst-eigenstate level (~.25) only at ~85 sites. A slow power law and convergence to a positive limit both fit. Three points are not a proof of the exponent.

## The certificate lives in the algebra generated by the Z-orbit (2026-12-09, `code/alg.py`)
**Observation (structural, exact).** A_Z := C*(Z(t) : t ∈ ℤ) is a τ-invariant subalgebra, and every τ-invariant state restricts to a τ-invariant state on A_Z. So the ETH question for Z is **unique ergodicity of τ on A_Z**, and the bootstrap may take B ∈ A_Z without loss of generality *in the limit*.
**Numerics, h = 1.1.** B restricted to Hermitian parts of words in the orbit elements whose support fits the window (7 sites: Z(t), t = −3…2; inverse-time elements are shorter, e.g. Z(−1) = −Y₀):
| window | words ≤ 1 (orbit span) | words ≤ 2 | words ≤ 3 | dense (all B) |
|---|---|---|---|---|
| 7 sites | .6653 | .6076 (31 dirs) | **.6038** (83 dirs) | .6054 |
| 9 sites | .6653 | .5804 (57 dirs) | out of memory | .5488 |
At 7 sites, **83 algebra directions reproduce (and slightly beat) the 1024-parameter dense optimum**, which was not fully converged. At 9 sites, length-2 words get halfway (.580 vs .549), and length 3 is needed.
**Meaning.** The "new 5-site strings" in the optimal B are **products of time-evolved spins**: quadratic and cubic polynomials in the Z(t). The linear orbit fails (the .665 cap) only because the coboundaries of *products* are missing. So the certificate has a closed algebraic description:
  B = Σ_{words W in Z(t₁)⋯Z(t_k)} β_W·Herm(W),
and the bootstrap is a problem about the **relations of the generators Z(t)**: involutions, adjacent anticommutation (exact), and the other pair relations encoded by F(d) and the higher crossing weights.
**Next idea this suggests.** Compare with the *universal* model: involutions u_t with u_t u_{t+1} = −u_{t+1} u_t and no other relations (free otherwise), with the shift automorphism. That model is uniquely ergodic (free shift), and its bootstrap can be computed purely from the relations. The KIM orbit algebra is a deformation of it by the measured correlations F(d), G(·). If the bootstrap of the universal model decays and the KIM one tracks it, the wall becomes a stability statement: unique ergodicity persists under the summable deformation by crossing weights.

## Universal comparison model: the KIM certificate is (almost) relation-determined (2026-12-09, `code/univ2.py`)
**Universal model.** H = ℂ² ⊗ ℂ^{N/2}, u₀ = σ_z ⊗ 1, and R = (e^{−iπ/4σ_y} ⊗ 1)(W₊ ⊕ W₋) with W± Haar-random. So R = "kick" × "random unitary commuting with u₀", the exact analogue of KIM's U = K·D with D diagonal (commuting with every Z). With u_t := R^{−t}u₀R^{t}: u_t² = 1 and {u_t, u_{t+1}} = 0 exactly (checked to 1e−15), and all other pairs are generic ({u₀, u₂} has norm 2, i.e. κ = 1).
**Bootstrap with the same word sets as the KIM run** (times −3…2):
| word length | universal N = 128 | 256 | 512 | KIM (7-site window) |
|---|---|---|---|---|
| ≤ 1 (times −1..1) | .686 | | | .665 |
| ≤ 2 | .586 | .601 | **.6046** | **.6076** |
| ≤ 3 | | | **.6011** | **.6038** |
**Reading.** At word lengths 2 and 3, the KIM bound and the universal (random) model bound agree to **≈ .003**, and the universal values are still converging upward with N toward the KIM ones. Only the linear (length-1) certificate sees the model-specific κ = |cos 2h|. Beyond that, the certificate is essentially **determined by the abstract relations**: involutions, exact adjacent anticommutation, and otherwise generic, i.e. the KIM orbit algebra behaves like the universal one at these orders.
**Consequence for the wall.** This splits the problem into two pieces:
1. **Universal model.** Show its bootstrap → 0 as the word length / time window grows, i.e. unique ergodicity of the shift on the algebra of "adjacent-anticommuting, otherwise free" involutions. This is a free-probability statement about a concrete, model-independent C*-dynamical system (the shift on a graph product of ℤ₂'s with ε-commutation along a path), where free-probability tools apply directly.
2. **Stability.** Show the KIM orbit algebra's certificate tracks the universal one with errors controlled by the crossing weights (F(d) for d ≥ 2, the genuine triple weights, …), which decay.
Piece 1 looks like a genuinely tractable theorem. Piece 2 is where the original difficulty now sits, in a sharper form: a *perturbative* statement around a known uniquely ergodic system, instead of an absolute one.

## Piece 1 (universal model) via Abadie–Dykema + RD for graph products (2026-12-09)
**Identification.** The universal model (involutions u_t, u_t u_{t+1} = −u_{t+1}u_t, otherwise free, tracial) is the reduced **twisted group C*-algebra** C*_r(W, σ) of the right-angled Coxeter group W = W_Γ on the bi-infinite path Γ (generators g_t, g_t² = e, g_t g_{t+1} = g_{t+1} g_t), with the 2-cocycle σ that turns adjacent commutation into anticommutation. The dynamics is the graph automorphism β: g_t ↦ g_{t+1}, which preserves σ and the word length.
**Tools from the literature.**
- Abadie–Dykema (J. Operator Theory 61 (2009); arXiv:math/0608227), Prop. 3.5: if G has property (RD) for a length L and β is an L-preserving automorphism whose orbits are singletons or infinite, then the induced automorphism of C*_r(G) is uniquely ergodic relative to C*_r(Fix β).
- Ciobanu–Holt–Rees (arXiv:1110.6831): RD is preserved by graph products over finite simplicial graphs. ℤ₂ has RD, so every finite-path RACG has RD (they are also hyperbolic: no induced squares).
**Application.** Every non-identity w ∈ W has infinite β-orbit (its support shifts), so Fix β = {e}. Twisting by a unimodular cocycle does not change Haagerup-type ℓ² estimates (|λ_σ(f)ξ| ≤ λ(|f|)|ξ| pointwise), so the A–D argument should go through for C*_r(W, σ).
**Proposition (conditional on one check).** If W_Γ (infinite path) has RD with respect to word length, uniformly (in particular if the CHR polynomial for finite paths is bounded independently of the path length, as their clique-based construction suggests), then the shift on the universal model is **uniquely ergodic**: ‖(1/T)Σ_{t<T} u_t‖ → 0, and the coboundary bootstrap of the universal model → 0. **That is Piece 1.** The remaining check is the uniformity of the CHR RD polynomial over finite sub-paths, a finite reading of their proof.
**The wall after Piece 1: Piece 2 (stability).** The KIM orbit algebra A_Z is generated by involutions with the same exact relations (adjacent anticommutation), but the non-adjacent pairs are *not* free: their joint moments are the crossing weights F(d), G(·), …, which decay but are nonzero. The KIM tracial state on A_Z restricts the universal relations' trace by these corrections. Piece 2 needs: (i) A_Z is a quotient of the universal C*-algebra (true: the universal *full* C*-algebra on these relations maps onto A_Z), and (ii) the τ-invariant states of A_Z pull back to shift-invariant states of the full algebra that are trace-like. Unique ergodicity of the **reduced** algebra does not transfer to quotients of the **full** algebra in general. So Piece 2 is exactly the question whether the KIM orbit representation is **weakly contained in the regular representation of (W, σ)**, i.e. whether the KIM orbit is "reduced-free enough". The bootstrap agreement to .003 at word length ≤ 3 is numerical evidence for approximate weak containment at short words.

**Correction: Piece 2 as weak containment is FALSE.** Suppose the KIM orbit representation u_t ↦ Z(t) were weakly contained in λ_σ. Then A_Z would be a shift-equivariant quotient of C*_r(W, σ), and every τ-invariant state on A_Z would pull back to a shift-invariant state of C*_r(W, σ), hence (Piece 1) to the canonical trace. But the infinite-temperature trace of the KIM, restricted to A_Z, is τ-invariant and gives ⟨Z₀Z₂Z₀Z₂⟩ = F(2) = cos 4h ≠ 0, while the canonical trace gives τ(u₀u₂u₀u₂) = 0 (a reduced word). Contradiction. So **for cos 4h ≠ 0 the KIM orbit algebra is not a quotient of the reduced universal algebra**: the non-adjacent pairs carry genuine relations (in law), not freeness. The universal model is the right reference only *to leading order* (the .003 bootstrap agreement at short words), not as an exact quotient. A correct Piece 2 must compare with a reference that has the KIM's own two-point crossing weights, e.g. a graph product with the measured pair laws (ε-/Λ-freeness with "partial commutation" weights), and must prove unique ergodicity for *that* reference. That's no longer a pure-literature step.

## Option (b): the Dykema–Fidaleo mechanism and its KIM analogue (2026-12-09)
**Dykema–Fidaleo (arXiv:0806.2033), unique mixing of the shift on q-CCR / q-Gaussian C*-algebras, |q| < 1.** This is ergodicity despite nonzero correlations (q-Gaussians are not free for q ≠ 0). Mechanism:
1. Lemma 1: for orthonormal f_j, ‖Σ_j a⁺(f_j)ξ_j‖ ≤ √(n/(1−|q|))·max‖ξ_j‖, i.e. creation operators on *orthogonal first letters* add in quadrature.
2. Prop. 2: for any Wick word X and shifts k₁ < … < k_n, ‖Σ_l α^{k_l}(X)‖ ≤ √n·(1−|q|)^{−(i+j)/2}. Shifted words create orthogonal letters, giving **√n growth** instead of n.
3. Unique mixing follows: (1/n)‖Σ α^{k_l}(X)‖ → 0 for mean-zero X. The constants blow up as |q| → 1 (bosons/fermions excluded).
**KIM analogue (the structural match).** Lemma E: Z(t) carries **exactly Z at its outermost sites c ± t**, i.e. each time step "creates a new letter" at a new site. In the Hilbert–Schmidt GNS space of the trace, left multiplication by Z(t) on an operator Ψ supported strictly inside (c−t, c+t) creates a Z at the fresh sites c ± t. For distinct t_l these created letters sit at distinct sites, so they are **orthogonal**, the exact analogue of Lemma 1's orthonormal first letters. The edge parity rule (Lemma G) is the analogue of the vacuum property.
**Where it must break (consistency check).** At the Clifford point the shift is *not* uniquely ergodic (b_w stuck at 1/√3), so any KIM version of Prop. 2 must use h. The edge-creation channel is identical at all h, so the obstruction must sit in the **annihilation/exchange channels**: Ψ already carrying a Pauli at c ± t (Z·Z = I annihilates, Z·X ∝ Y exchanges), and the in-plane Pauli one site inside the edge. At π/4 these channels add coherently along the exactly anticommuting triple. The q-analogue is the factor (1−|q|)^{−1}: KIM's effective "q" must be < 1 in modulus at generic h and → 1 at the Clifford points.
**Precise conjecture (KIM Dykema–Fidaleo estimate).** For generic h there is C(h) < ∞ with ‖Σ_{l=1}^n Z(k_l)‖ ≤ C(h)√n for all k₁ < … < k_n, and the analogous bound for every mean-zero word in A_Z. This implies unique mixing of τ on A_Z, hence strong ETH for Z at rate L^{−1/2}. Numerically the consecutive case holds: ‖Σ_{t<T} Z(t)‖ = T·λ_max(A_T) ≈ 1.8√T at h = 1.1 up to T = 11. The proof template: a creation/annihilation/exchange decomposition of left multiplication by Z(t) relative to its light-cone edge, with the exchange channel controlled by an effective |q(h)| < 1.
**Concrete next computation.** Test sparse shifts, ‖Σ_l Z(l·s)‖ vs n for spacing s = 2, 3, at h = 1.1 vs π/4, and extract an effective q(h) from the ratio to 2√n. If q(π/4) = 1 and q(h) < 1 otherwise, the analogy is quantitative.
**Sparse-shift test (`code/sparse.c`), ‖Σ_{l<n} Z(2l)‖ (Lanczos):**
| n | 2 | 3 | 4 | 5 | 2√n |
|---|---|---|---|---|---|
| h = 1.1 | 1.782 | 2.407 | 3.065 | 3.604 | 2.83, 3.46, 4.00, 4.47 |
| h = π/4 | 1.415 | 1.768 | 2.450 | 3.000 | |
Ratio to √n: 1.26, 1.39, 1.53, 1.61 (h = 1.1); 1.00, 1.02, 1.22, 1.34 (Clifford). **The test does not separate the two regimes** at these n. The Clifford sums are *smaller*, because there Z(0), Z(2), Z(4) are partially mutually anticommuting (F(2) = F(4) = −1), and at h = 1.1 the growth over n ≤ 5 is faster than √n (≈ n^{0.8}), still pre-asymptotic. The effective-q(h) extraction fails at this size. The Clifford non-ergodicity lives in specific word families (the anticommuting triple, consecutive orbits), not in generic sparse sums. The D–F-type estimate, if true, is asymptotic and not visible at n ≤ 5.

## Create/annihilate/exchange decomposition for Z(1), Z(2) (2026-12-09)
Left multiplication by a Pauli string permutes the Pauli basis of the HS space (with phases). Per site, left multiplication by Z acts as: I → Z (**create**), Z → I (**annihilate**), X ↔ Y up to phase (**exchange**). The in-plane Pauli σ_θ = cY + sX (c = cos2h, s = sin2h) acts as a superposition of two such permutations with amplitudes c and s.
**Z(1) = −(cY + sX)₀ Z₋₁Z₁.** Edge sites ±1 carry pure Z (create/annihilate/exchange on the letter already there). The centre is a **two-branch superposition** of the permutations by Y₀ and X₀, with amplitudes c and s.
**Z(2) = −σ₀(1)·Z₋₁(1)Z₁(1)** with σ₀(1) = −cZ₀ − s(cX − sY)₀Z₋₁Z₁ and Z_{±1}(1) = −σ_{±1}Z Z. Edge sites ±2 carry pure Z. Sites ±1 carry an in-plane σ in every branch (Lemma E). The centre carries Z (amplitude c) or in-plane (amplitude s·(c,s)). So there are **three** orthogonal Pauli branches at the centre, with weights c², s²c², s⁴.
**Where coherence enters.** At a Clifford point (c = 0 or s = 0) every Z(t) is a *single* Pauli string, so sums Σ Z(k_l) are sums of signed permutations, and partial anticommutations can align them coherently (the anticommuting triple at π/4, the pair at h = 0). At generic h each Z(t) spreads over ~2^{Θ(t)} branches, with amplitudes products of c and s. Two shifted copies overlap coherently only on common branches, with total weight Σ_branches |amp|²·|amp′|² ≲ max(c², s²)^{#branch points}.
**Candidate effective q(h).** q(h) = max(|cos 2h|, |sin 2h|), equal to 1 exactly at the Clifford points h ∈ (π/4)ℤ, with minimum 1/√2 at h = π/8 + kπ/4. The 7-site bootstrap scan is minimal near h = .4 (≈ π/8 = .393): .5836, against .59–.64 elsewhere, consistent with the prediction. But h = .6 (q = .93) is an outlier at .590, so the correlation is only partial at this size. A D–F-type Lemma 1 for the KIM would read: ‖Σ_l Z(k_l)Ψ_l‖² ≤ (Σ_l‖Ψ_l‖²)·C/(1 − q(h)^{2r}) for words whose branch points are ≥ r. This is the statement to prove. It degenerates exactly at the Clifford points, as it must.
**Test of q(h) against λ_max(A_8) (h-scan, 14 values):**
h: .05 .15 .25 .393 .5 .6 .7 .75 .85 1.0 1.1 1.2 1.3 1.45
q: .995 .955 .878 .707 .841 .932 .985 .997 .992 .909 .808 .737 .857 .971
λ_max(A_8): .701 .668 .639 .604 .584 .608 .606 **.597** .603 .623 .623 .617 .657 .697
**Verdict: q(h) = max(|cos 2h|, |sin 2h|) is not a predictor.** λ_max(A_8) is large near h = 0, π/2 (.70) but *small* near π/4 (.597, approaching the Clifford asymptote 1/√3 from above). The minimum sits near h = .5, not at π/8. Near π/4 the anticommuting triple *lowers* finite-T norms, and the non-ergodicity shows only as a floor (1/√3) that generic h eventually cross. At T = 8 they have not yet crossed. So no pre-asymptotic norm at these sizes can extract an effective q. The h = 0 side behaves as predicted (q → 1 gives the largest norms) and the π/4 side does not, so a single q(h) cannot describe both Clifford points. **Hypothesis killed.** The D–F template stays as a proof *structure* (create/annihilate/exchange with a contraction on the exchange channel), but the contraction constant is not max(|c|,|s|), and it is not identifiable from the data available.

## Piece 1 settled: the universal model is uniquely ergodic (2026-12-09)
**Uniformity check.** Ciobanu–Holt–Rees do *not* give uniform constants: their RD polynomial's degree is controlled by |V| (Lemma 3.1, F_k^l(J) ≤ (k+1)^{|V|}(|J|+1)^{|J|}), so it is useless for the infinite path. **Instead use Chatterji–Ruane** (GAFA 15 (2005); arXiv:math/0310356), Thm 0.4: groups acting properly, cellularly, with uniformly bounded stabilizers on a finite-dimensional CAT(0) cube complex have RD for the orbit length ℓ(γ) = d(x, γx), with polynomial degree = dimension, and constant depending on the stabilizer bound. The proof uses neither finite generation, local finiteness, nor cocompactness.
**Theorem (Piece 1).** Let W be the right-angled Coxeter group of the bi-infinite path, σ the 2-cocycle making adjacent generators anticommute, and β the shift g_t ↦ g_{t+1}. Then the automorphism of C*_r(W, σ) induced by β is uniquely ergodic, with the canonical trace as the unique invariant state. Quantitatively, for every w ≠ e,
  ‖(1/n)Σ_{k<n} λ_σ(β^k w)‖ ≤ P(|w|)/√n, deg P = 2.
*Proof.*
(1) W acts on its Davis complex, a CAT(0) cube complex of dimension 2 (maximal cliques of the path are edges), properly and cellularly, with vertex stabilizers conjugate to spherical subgroups of order ≤ 4. Its 1-skeleton is the Cayley graph, so ℓ is the word length. By Chatterji–Ruane, W has RD: ‖λ(f)‖ ≤ P(r)‖f‖₂ for f supported in the r-ball, deg P = 2.
(2) Twisting by a unimodular cocycle: |⟨λ_σ(f)ξ, η⟩| ≤ ⟨λ(|f|)|ξ|, |η|⟩, so ‖λ_σ(f)‖ ≤ ‖λ(|f|)‖ ≤ P(r)‖f‖₂.
(3) For w ≠ e, the elements β^k w (k < n) are distinct (the support shifts) and have length |w|. Then f = Σ_k δ_{β^k w} has ‖f‖₂ = √n, so ‖Σ_k λ_σ(β^k w)‖ ≤ P(|w|)√n, up to unimodular phases from σ, which (2) absorbs.
(4) Hence the ergodic averages of every finitely supported element converge in norm to its trace, and by density for every element. That is unique ergodicity (Abadie–Dykema, Thm 3.2 / Prop 3.5 argument). ∎
(Caveat: Chatterji–Ruane's counting step is a sketch in places; the statement is widely cited.)

## Piece 2: the natural reference, and why it is still not the KIM
**Candidate reference: mixed q_{ij}-Gaussians** (Bożejko–Speicher). Generators x_t with a_s a_t^* − q_{st} a_t^* a_s = δ_{st}, and q_{st} = F(|s−t|). Their crossing 4-point function is exactly ⟨x_s x_t x_s x_t⟩ = q_{st}, so this reference **matches every pairwise crossing weight of the KIM**: adjacent q = −1 (fermionic, = exact anticommutation), and |q_{st}| = |F(d)| < 1 for d ≥ 2 at generic h. A Dykema–Fidaleo-type √n estimate should extend to it when sup_{d≥2}|F(d)| < 1, with the adjacent fermionic pairs handled by grouping into Clifford pairs. Plausible, but not checked.
**Why the KIM is not this reference.** In any q_{ij}-Gaussian, multi-crossing weights *factorize* into products of pairwise q's (Wick formula with crossing weights). We measured the KIM triple crossings ⟨abcabc⟩ ≈ .04–.26 against products of pairwise F's ≈ .002 (section "Cluster expansion test"). So the KIM orbit is **not** Gaussian at the triple level: it carries genuine non-factorizing higher correlations. Piece 2 therefore needs either (i) a non-Gaussian reference that matches triple (and higher) crossings, or (ii) a stability theorem for unique ergodicity under non-Gaussian perturbations of a mixed q-Gaussian shift. Neither exists in the literature as far as I can find. This is now the precise location of the wall.

## Stability attempt: a Dykema–Fidaleo-type edge decomposition for the KIM (2026-12-09)
**Setting.** H = L²(quasi-local algebra, normalized trace) with orthonormal basis the finite Pauli strings P. The trace is faithful, so left multiplication L_X is an isometric representation: ‖L_X‖ = ‖X‖. For a Pauli string P let r(P) = rightmost and s(P) = leftmost non-identity site. Let H_j = span{P : r(P) = j}, with projection Π_j (Π_{<j}, Π_{>j} similarly).
**Lemma H (right-edge decomposition).** Let X = Z_c(k), with right edge e = c + k. By Lemma E every Pauli branch of X carries exactly Z at e and nothing to the right. Then:
(a) L_X maps H_{<e} into H_e (**creation**: Z is placed at the empty site e);
(b) L_X maps H_e into H_{≤e} (Z·Z = I **annihilates**; Z·X, Z·Y **exchange** and keep r = e);
(c) L_X maps H_j into H_j for every j > e (**internal**: r is untouched).
*Proof.* Site e of XP equals Z·P_e, and sites > e of XP equal those of P. ∎
**Proposition (√n for the edge channels).** Let S = Σ_{l=1}^n L_{Z(k_l)} with k₁ < … < k_n, so the edges e_l = c + k_l are distinct. Split L_{Z(k_l)} = C_l + B_l + I_l, with C_l = L Π_{<e_l} (creation), B_l = L Π_{e_l} (annihilation/exchange), and I_l = L Π_{>e_l} (internal). Then
  ‖Σ_l C_l‖ ≤ √n,  ‖Σ_l B_l‖ ≤ √n.
*Proof.* The ranges of the C_l lie in the mutually orthogonal H_{e_l}, so ‖Σ C_lΨ‖² = Σ‖C_lΨ‖² ≤ n‖Ψ‖². For the B_l, ‖Σ B_lΨ‖ ≤ Σ_l ‖Π_{e_l}Ψ‖ ≤ √n·(Σ_l‖Π_{e_l}Ψ‖²)^{1/2} ≤ √n‖Ψ‖. ∎
Applying the same decomposition at the **left** edges c − k_l (also exactly Z, by Lemma E) to the internal part gives
  **‖Σ_l Z(k_l)‖ ≤ 4√n + ‖S_deep‖,**
where S_deep = Σ_l L_{Z(k_l)} restricted to the **deep sector**: Pauli strings P with s(P) < c − k_l and r(P) > c + k_l, i.e. P's support strictly contains the whole light cone of Z(k_l).
**Meaning.** This is the exact analogue of Dykema–Fidaleo's Lemma 1 / Prop. 2 for every channel in which a summand touches an edge of the operator it acts on. It is unconditional, for all h, and holds at the Clifford points too. **All possible non-ergodicity is confined to the deep sector:** time-evolved spins acting strictly inside a wider operator, where no fresh letters are created and orthogonality is lost. In the free / q-Fock case annihilators act only on the *first* letter, so the deep sector is empty. That is precisely the freeness the KIM lacks. At the Clifford points the deep sector is a sum of signed permutations, which can add coherently (the anticommuting triple lives there).
**Reduced wall.** Prove ‖S_deep‖ = o(n) at generic h. In the deep sector each Z(k_l) acts through its interior branches (in-plane Paulis one site inside the edge, Lemma E, and the c/s branching of Lemma A), and the next step is to apply the same edge/creation bookkeeping to the **in-plane layer** at c ± (k_l − 1), whose letters are the exchange-type objects at generic h.

## Inward iteration into the deep sector: what holds and where it stops (2026-12-09)
**Lemma I (single-string orthogonality, all h).** For every Pauli string P and distinct times k₁, …, k_n, the vectors Z(k_l)P are orthonormal in H. *Proof.* ⟨Z(k_l)P, Z(k_m)P⟩ = τ(P*Z(k_l)Z(k_m)P) = τ(Z(k_l)Z(k_m)) = δ_{lm} by the edge parity rule (Lemma G), since P is unitary. ∎ So S = Σ L_{Z(k_l)} has ‖SP‖ = √n on **every basis vector**, deep or not. Any growth faster than √n requires **coherent superpositions** Ψ = Σ α_P P whose images interfere constructively. ‖SΨ‖² = n‖Ψ‖² + Σ_{l≠m} Σ_{P,Q} ᾱ_Q α_P τ(Q*Z(k_m)Z(k_l)P), and the cross terms are crossing-type correlators τ(Q*Z_m Z_l P) with P ≠ Q.
**Why the in-plane layer gives no orthogonality by itself.** At its first interior layer (sites c ± (k−1)) Z(k) carries a rotated in-plane Pauli σ_θ, a unitary involution locally conjugate to X. On a deep string (already occupied there) left multiplication by σ_θ is again a signed-permutation-type map in the rotated basis. The h-dependence does not create orthogonality locally. It enters only through **mismatched rotation angles across branches and summands**: the θ's carried by different Z(k_l) at a common interior site differ, and the branch amplitudes are products of c, s. At a Clifford point every Z(k) is a single string and S on each deep (s,r)-block is a sum of n signed permutations, i.e. the adjacency operator of a Cayley-type graph of the group generated by n Pauli strings, whose norm is n whenever that group has a common eigenvector (the stabilizer state behind the 1/√3 plateau). At generic h it is a sum of *superpositions* of permutations, and the question is whether these superpositions destroy the common approximate eigenvectors.
**Status.** The inward iteration does not close. Lemma H confines non-ergodicity to the deep sector, and Lemma I shows each basis vector is spread with √n. The remaining statement is: **no coherent superposition in the deep sector is an approximate common eigenvector of the Z(k_l)** at generic h. That is again a spectral-gap / anti-concentration statement, now localized and sharply posed, but still unproven. Every tool so far (moments, bootstrap, free-probability references, edge orthogonality) has reduced the problem to this one coherent-superposition statement.

## NEW IDEA: the self-dual (time + space) bootstrap (2026-12-09, `code/bootts.py`, `code/eigmom.py`)
**Principle.** On a periodic chain, eigenvectors of U can be chosen as joint eigenvectors of U and the translation T (momentum eigenstates). For those, ω(B) = ω(τB) **and** ω(C) = ω(σC), so
  b_w^{τσ} := min_{B,C} λ_max(Z + τ(B) − B + σ(C) − C)
bounds ⟨n|Z_c|n⟩ for **every momentum eigenstate** of every chain with L larger than the window. In the self-dual KIM, τ and σ play symmetric roles under space–time duality, so this is the natural self-dual relaxation. The τ-only bootstrap ignored half the symmetry.
**Results** (B on 2w+1 sites, C on 2w sites with σC its one-site shift, M on 2w+3 sites):
| support | τ only, h = 1.1 | **τ+σ, h = 1.1** | τ+σ, h = π/4 |
|---|---|---|---|
| 5 | .6653 | **.4086** | |
| 7 | .6054 | **.3181** | .3312 |
| 9 | .5488 | **.2579** | .2753 |
The τ+σ sequence falls like ≈ (support)^{−0.78} (5 → 9: .409 → .258), against (support)^{−0.35} for τ only. At 9 sites it is already **within a factor 2 of the exact worst momentum eigenstate**:
| L | 8 | 9 | 10 |
|---|---|---|---|
| worst momentum eigenstate, h = 1.1 | .1663 | .1488 | .1329 |
| worst momentum eigenstate, h = π/4 | .2402 | .1376 | .1576 |
(Compare: the worst *general* eigenvector, including (k, −k) superpositions, is .39 / .29 / .32.)
**Readings.**
1. Joint invariance is a **dramatically stronger constraint**. A translation-invariant state cannot use the classical-alignment trick (all spins up is translation-invariant but not τ-invariant), and a τ-invariant state cannot use the local-staggering tricks that σ kills. The water-filling now has far less room.
2. **The Clifford point is not a control here.** Its momentum eigenstates also have small ⟨Z⟩ at L ≤ 10, and its τ+σ bootstrap falls in parallel. The Clifford non-ergodic invariant state (the 1/√3 plateau) is evidently **not** a limit of momentum eigenstates; it lives in superpositions across momenta / degenerate spaces. So for momentum eigenstates the h-dependence may not even matter at these scales.
3. **Reformulated wall (cleaner and probably more tractable):** prove b_w^{τσ} → 0, i.e. the only state invariant under **both** the time step and the spatial shift is the trace (on A_Z, or on the quasi-local algebra). For the self-dual KIM this is a **ℤ²-action unique-ergodicity** problem, and space–time duality is a symmetry of that ℤ² action. ℤ²-actions on quasi-local algebras with a light-cone (DU) structure are much more rigid than single automorphisms. Note the strong ETH being targeted is now the standard physics statement (in the momentum eigenbasis).

## Structure of the joint (τ+σ) certificate (2026-12-09)
**Optimal terms at 5 sites** (bound .4086 at h = 1.1; .4444 at π/4; .4953 at h = .4):
- C (2 sites): dominant **a(Z₁ − Z₀)** with a ≈ .21–.27, so σC − C = a(Z_{x+2} − 2Z_{x+1} + Z_x), a **discrete Laplacian of Z**. The translation coboundary lets M smear Z over space. Secondary two-site terms: (ZX − XZ), (XY − YX).
- B (3 sites): ≈ .25 Z₀ + .19–.24 Y₀ (the single-site (Y+Z) structure of the τ-only optimum, now with unequal weights), plus 3-site strings (YZY, ZYZ, YXY, ZXZ, XYX) and their off-centre pieces.
**Linear space–time smearing alone is not enough.** I optimized M = Σ_{r,t} c_{r,t} Z_r(t) over all r in the window and t ∈ {−1, 0, 1} (Z_r(−1) = −Y_r), with Σc = 1. Weights come out bell-shaped in space and nearly equal across the three time slices, and the bound **saturates**: .5215 (5 sites), .5153 (7), .5141 (9), the classical-alignment ceiling of linear averages. The joint bootstrap's values (.409, .318, .258) are far below. So the gain comes from **nonlinear (product) terms in B, enabled by spatial smearing**: products of time-evolved spins become effective only once σ lets the certificate spread Z's weight over many sites. Neither ingredient alone works: τ-only nonlinear gives .605, and joint linear gives .515.
**Duality step, honestly.** I have not found a way to turn space–time duality into a constraint the bootstrap does not already use. The dual of a jointly invariant state is a functional on the dual circuit's algebra but not, in general, a positive state, so duality does not transport positivity. The edge (light-cone) channel of the self-dual KIM is completely depolarizing on traceless single-site operators (τ(Z_x), τ(X_x), τ(Y_x) all have zero partial trace onto site x+1), which is the "no gliders" property. But that controls only the trace inner product (L²), which we showed cannot see ergodicity. **Status:** the joint bootstrap is the strongest certificate so far (.258 at 9 sites, within ~2× of the exact worst momentum eigenstate). Its structure is "spatially smeared polynomial in time-evolved spins". A proof that its value → 0 is the remaining wall in this formulation.

## Merged `lightcone-strong-eth` (princeanand099) and the combined bootstrap (2026-12-09)
Merged (e9e66c4). All three of his verification scripts pass. Key results now in the repo (`notes/lightcone_strong_eth.tex`): exact anticommuting light-cone rays S_h^k(σ), S_h = T⁻¹τ_h, for σ ∈ {X₀, Z₀Z₁, Y₀Y₁} at **every h**, giving strong ETH at rate L^{−1/2} for these observables in every joint (U,T)-eigenstate. Also: the sharp TI bound |ω(Z₀)| ≤ 1/2; at π/4, the Frobenius idempotent, the Cantor-set proof of ω(Z₀) = 0, and the explicit TI non-tracial scar (⟨X₀X₁⟩ = −1/4); near-Clifford |ω(Z₀)| ≤ 2.82|δ|^{1/9}.
**Combined bootstrap (`code/boot_joint_zeros.py`)**: τ-coboundaries (B on n−2 sites) + σ-coboundaries (C on n−1 sites, his convention) + free coefficients on the exact zeros X_r, Z_rZ_{r+1}, Y_rY_{r+1}. At h = 1.1:
| support n | his TI boot | my τ+σ (small C) | my τ+σ + zeros (small C) | **combined (C on n−1 sites) + zeros** |
|---|---|---|---|---|
| 5 | .3270 | .4086 | .3389 | **.3270** (reproduces his) |
| 7 | | .3181 | .2961 | **.2747** |
| 9 | | .2579 | | (running) |
Exact worst momentum eigenstate: .166 (L = 8), .149 (9), .133 (10).

## Glider exclusion: first pass (2026-12-09)
Setting: ω is (T,τ_h)-invariant; Φ = T⁻¹τ_h; Q₋ = wlim Cesàro of π(Φ^t(Z₀)), as in the collaborator's GNS theorem.
**Lemma J (string form, all h).** Let A₁ := Φ(Z₀)Z₀ = −Z₋₂σ₋₁(h), with σ(h) = sin2h·X + cos2h·Y, a unitary supported on [−2, −1]. Then for t ≥ 1,
  Φ^t(Z₀) = V_t Z₀,  V_t := Φ^{t−1}(A₁)⋯Φ(A₁)A₁,
a **unitary supported on [−2t, −1]**, since each Φ^k(A₁) lives on [−2k−2, −1] and commutes with Z₀. Hence Q₋ = π(Z₀)R₋ with R₋ = wlim Cesàro of the light-cone strings V_t, and ω(Z₀) = ⟨Ω, π(Z₀)R₋Ω⟩.
**Observation (no free lunch).** ω(Z₀V_t) = ω(Φ^t(Z₀)) = ω(Z₀) identically, so "R₋ ≠ 0 ⟺ ω(Z₀) ≠ 0" is a tautology. The glider picture is **equivalent** to the problem, not easier, unless the extra structure is used: R₋ commutes with π(A_{[0,∞)}), Q₋ anticommutes with X₀, Y₀, and Q₋ is invariant under W = Ad(Φ).
**Forced grading.** From Q₋ ∈ π(Φ^n(A_{[1,∞)}))' for all n: Φ(Y₁) = −Z₀ (commutes, consistent) and Φ(Z₁) = −Z₋₁σ₀Z₁. Since Q₋ anticommutes with every in-plane σ₀, it must **anticommute with Z₋₁**. At level 2, Φ²(Z₁) splits into a cos2h-branch Z₋₃σ₋₂Z₋₁σ₀Z₁ and a sin2h-branch Z₋₃(ip)₋₂(ip)₋₁(ip)₀Z₁. The two branches carry different Pauli types at site −1 (Z vs in-plane), so the constraint "Q₋ commutes with the sum" couples undetermined signs at sites −1, −2, −3 and forces **no contradiction yet**.
**Mechanism to pursue.** At h ∈ (π/2)ℤ there is a single branch (σ a fixed Pauli), the forced grading is consistent at every level, and it is realized by a Jordan–Wigner-type string, which is exactly the free-fermion glider behind the h = 0, π/2 scars. At generic h every level has two branches with different Pauli types on the same sites. **Conjecture:** for sin2h·cos2h ≠ 0 the branch-mismatch constraints become inconsistent at some finite level unless Q₋ = 0. Test: encode "Q₋ commutes with Φ^n(P) for all P ∈ A_{[1,∞)} with support ≤ k" as a linear problem for Q₋ restricted to a finite left window [−m, 0], and check whether the solution space consistent with {Q₋, X₀} = {Q₋, Y₀} = 0 is {0} at generic h but nonzero at h = 0, π/2 (the π/4 case also has ω(Z₀) = 0).

## Glider exclusion, structural (pen-and-paper, 2026-12-09)
**Lemma K (one-qubit light-cone growth, h-independent).** With Φ = T⁻¹τ_h and A_{≥1} the right half-line algebra,
  Φ(A_{≥1}) = A_{≥1} ∨ D₁,  D₁ := ⟨Z₀, Z₋₁X₀, Z₋₁Y₀⟩ ≅ M₂.
*Proof.* Φ(Y_j) = −Z_{j−1}, Φ(Z_j) = −Z_{j−2}σ_{j−1}Z_j, Φ(X_j) = −Z_{j−2}σ′_{j−1}Z_j, with (σ, σ′) the rotated in-plane pair. For j ≥ 2 these generate Z_{≥1} and both in-plane Paulis at every site ≥ 1, i.e. all of A_{≥1}. Φ(Y₁) = −Z₀, and Φ(Z₁), Φ(X₁) give Z₋₁σ₀Z₁, Z₋₁σ′₀Z₁, hence Z₋₁σ₀, Z₋₁σ′₀. Since (σ, σ′) spans the in-plane Paulis for every h, D₁ = ⟨Z₀, Z₋₁X₀, Z₋₁Y₀⟩: three mutually anticommuting unitaries generating M₂. ∎
Iterating, Φⁿ(A_{≥1}) = A_{≥1} ∨ D₁ ∨ Φ(D₁) ∨ ⋯ ∨ Φ^{n−1}(D₁): **exactly one new qubit per light-cone step** (the GNVW index-1 structure of a Floquet circuit), inside a region that gains two sites per step.
**Where the glider lives.** Q₋ commutes with A_{≥1} and is Φ-invariant, so it commutes with every Φⁿ(A_{≥1}). Hence Q₋ ∈ π(𝓛)″-type commutant, where 𝓛 := (⋁_n Φⁿ(A_{≥1}))′ is the **left-moving complementary channel**, a Φ-invariant algebra (Φ maps the increasing union into itself). It also carries one qubit of room per step.
**Fermionic structure.** Natural local generators of the complement at the first step are Z₋₁ and X₋₁Z₀ (they commute with D₁). Their Φ-images do *not* commute with them: Φ(Z₋₁) = −Z₋₃σ₋₂Z₋₁ anticommutes with X₋₁Z₀. So the complementary channel is not a tensor-product shift. Consecutive generators anticommute, and the channel is naturally a **CAR/Majorana chain**. At h ∈ (π/2)ℤ, Φ acts on it as a Majorana shift (Bogoliubov), whose invariant parity strings are exactly the free-fermion gliders behind the h = 0, π/2 scars.
**Reduction.** ⟨Z₀⟩ ≠ 0 ⟹ there is a nonzero Φ-invariant element in the weak closure of the left-moving Majorana-type channel, with prescribed anticommutation with X₀, Y₀. At generic h, Φ acts on this channel as an **interacting (non-Bogoliubov)** endomorphism: the cos2h/sin2h branching mixes even and odd Majorana monomials. **Target lemma:** an interacting endomorphism of this type admits no nonzero invariant odd element in any invariant GNS closure. This is precisely the statement that fails at the free-fermion points (Bogoliubov shifts preserve parity strings) and at π/4 (Clifford: a Majorana permutation with extra conserved structure), and it is where sin2h·cos2h ≠ 0 must enter.

## Glider = non-central tail of the light-cone filtration (2026-12-09)
**Lemma L.** Φ = T⁻¹τ_h maps A_{≤0} into itself (τ spreads by one site, then the shift moves it back), so B_t := Φ^t(A_{≤0}) is a decreasing filtration. Its relative commutant in A is Φ^t(A_{≥1}), an increasing family (Lemma K).
**Proposition (tail form of the glider).** Let ω be (T,τ_h)-invariant with GNS π. Then Q₋ = wlim (1/N)Σ π(Φ^t(Z₀)) satisfies
  Q₋ ∈ 𝒯 := ⋂_t π(B_t)″  (the **tail algebra** of the light-cone filtration),
  Q₋ ∈ π(⋃_t Φ^t(A_{≥1}))′,  and Q₋π(X₀) = −π(X₀)Q₋.
*Proof.* Φ^s(Z₀) ∈ B_s ⊆ B_t for s ≥ t (Z₀ ∈ A_{≤0}), so the Cesàro tail lies in π(B_t)″ for every t. Z₀ commutes with A_{≥1}, so Φ^s(Z₀) commutes with Φ^s(A_{≥1}) ⊇ Φ^t(A_{≥1}) for s ≥ t. Φ^s(Z₀) carries Z at site 0 (edge lemma), so it anticommutes with X₀. Weak limits preserve all three. ∎
**Corollary (0–1 law criterion).** If the tail 𝒯 is contained in the **centre** of π(A)″, then Q₋ is central, so it commutes with π(X₀). Together with anticommutation this gives Q₋ = 0, hence **ω(Z₀) = 0**. So
  *single-site strong ETH for Z₀ (momentum eigenstates, generic h) ⟸ a Kolmogorov 0–1 law: the tail of the light-cone filtration Φ^t(A_{≤0}) is central in every (T,τ_h)-invariant GNS representation.*
**Why it is not automatic, and where h enters.** For the ordinary spatial filtration A_{≤−t}, the tail is always central, because ⋃A_{>−t} is dense in A. Here ⋃_tΦ^t(A_{≥1}) is **not** dense: by Lemma K it gains one qubit per step while the region gains two. The missing half is the left-moving channel 𝓛 = ⋂_t Φ^t(A_{≤0}), on which Φ acts as an automorphism. The tail can be non-central only through 𝓛. At h = 0, π/2 the channel is a free Majorana chain and the parity string is a non-central tail element (the scars). **The remaining statement is: at sin2h·cos2h ≠ 0, Φ|_𝓛 admits no non-central invariant tail element anticommuting with X₀.**

## Left-moving channel generators: they are not local (2026-12-09)
**Inverse one-step rules** (from τ(Y) = −Z and σ = sX + cY, σ′ = cX − sY): τ⁻¹(Z_j) = −Y_j, τ⁻¹(Y_j) = −Y_{j−1}(cZ_j − sX_j)Y_{j+1}, τ⁻¹(σ_j) = −Y_{j−1}Z_jY_{j+1}, τ⁻¹(σ′_j) = −Y_{j−1}X_jY_{j+1}.
**Lemma M (edge monotonicity).** Under Φ⁻¹ = τ⁻¹T, a local operator with support [a, b] maps to support [a′, b′] with a′ ≥ a and b′ ≥ b. The right edge grows by 2 generically, by 1 if τ⁻¹ does not spread it, and by 0 only if τ⁻¹ **contracts** the right edge (e.g. Y_{j−1}Z_jY_{j+1} ↦ σ_j).
**Consequence.** A local a lies in 𝓛 = ⋂_t Φ^t(A_{≤0}) iff Φ^{−t}(a) ⊂ A_{≤0} for all t. By monotonicity both edges are non-decreasing and the right edge is bounded, so eventually the support is a fixed interval I with Φ⁻¹(A_I ∩ orbit) ⊂ A_I: an **exact local soliton** (a finite-dimensional algebra mapped into itself by T⁻¹τ). Dual-unitary circuits without solitons have none, and for the self-dual KIM local solitons occur only at fine-tuned points. Hence at generic h, **𝓛 ∩ A_loc = ℂ**, and the norm-closed channel carries no local generators.
**What this means for the 0–1 law.** The non-central tail element (the glider) can only live in the **weak closure**: 𝒯 = ⋂_t π(B_t)″ can be strictly larger than (⋂_t B_t)″ = ℂ. That is exactly what happens at h = 0, π/2: the Jordan–Wigner Majoranas are non-local strings and exist only as weak limits in the scar's GNS space. So there is no finite set of explicit Majorana generators to compute with. The 0–1 law is genuinely a statement about **commuting tail with weak closure** (⋂_t π(B_t)″ vs π(⋂_t B_t)″), a classical difficulty (cf. the "exchange of intersection and supremum" problem for σ-algebras). The algebraic part (no local solitons ⟹ trivial norm-tail) is easy. The analytic part (the weak tail is also trivial modulo the centre) is where all the difficulty now sits, and it is state-dependent.

## Attacking the weak tail directly: the glider field (2026-12-09)
Let Q^{(k)} := V^kQ₋V^{−k} (V implements T). Equivalently Q^{(k)} = wlim Cesàro π(Φ^t(Z_k)), since T commutes with Φ.
**Lemma N (exact glider-field relations, all h).**
(i) **Gliders commute:** [Q^{(j)}, Q^{(k)}] = 0. *Proof.* For j < k, Z_k ∈ A_{≥j+1}, so every Φ^t(Z_k) ∈ Φ^t(A_{≥j+1}) commutes with Q^{(j)}. Commutation with a fixed operator survives weak limits.
(ii) **τ shifts the field:** U Q^{(k)} U* = Q^{(k+1)} (from W Q₋ W* = Q₋, W = V⁻¹U).
(iii) Q^{(k)} anticommutes with X_k, Y_k and **Z_{k−1}**, and commutes with Z_k and A_{≥k+1}. The Z_{k−1} part follows from commutation with Z_{k−1}X_k ∈ D₁ (Lemma K, shifted).
(iv) Hence Q^{(k)} and Z_{k−1} are an **exactly anticommuting pair with equal expectation m = ω(Z₀)**. This alone gives only |m| ≤ 1/√2.
So a glider is a **commuting, τ- and T-covariant field** {Q^{(k)}} with these sign relations. Its existence is equivalent to ω(Z₀) ≠ 0 (a classical stationary structure inside the quantum GNS).
**Level-1 branch test, done exactly.** Factor B(H) = π(M₂)_{site 0} ⊗ π(M₂)′. Q^{(1)} anticommutes with Z₀, so Q^{(1)} = X₀q_X + Y₀q_Y with q's in the site-0 commutant. The constraints from (ii)/(iii) (Q^{(1)} anticommutes with τ(X₀) = −Z₋₁σ′₀Z₁ and commutes with τ(Z₋₁) ∝ Z₋₂σ₋₁Z₀, …) reduce, after the Pauli algebra XY = iZ, to
  u := sq_X + cq_Y commutes with Z₋₁,  v := cq_X − sq_Y anticommutes with Z₋₁.
The second constraint is identical to the first. **No contradiction:** a glider simply uses the *rotated* in-plane frame (u, v) at site 0. The naive "branch mismatch" contradiction appears only if one assumes Q has definite parity with X₀, Y₀, Z₋₁ separately (then εX = εY = εZ and εZεX = −1 clash when s·c ≠ 0), and a general Q need not. So the obstruction, if any, must come from the **infinite** propagation of rotated frames, where each level rotates by 2h relative to the previous one. **Status:** that is the precise remaining mechanism, the frame-rotation analogue of an irrational-rotation argument, and it is not yet a proof.

## Exact frame recursion for the glider (2026-12-09)
Write Q₋ = Z₀R, with R commuting with A_{≥0}, and W = Ad(Φ).
**Step 1.** Q₋ anticommutes with Z₋₁ and Z₀ commutes with Z₋₁, so R anticommutes with Z₋₁. Hence R = X₋₁r_X + Y₋₁r_Y with r_X, r_Y ∈ π(A_{≥−1})′.
**Step 2.** R′ := WRW* commutes with Φ(A_{≥0}) = A_{≥0} ∨ ⟨Z₋₁, Z₋₂X₋₁, Z₋₂Y₋₁⟩ (Lemma K, shifted). So R′ = a + Z₋₁b with [a, Z₋₂] = 0 and {b, Z₋₂} = 0. The glider recursion R = −Z₋₂σ₋₁R′ and σZ = iσ′ give R = σ₋₁α + σ′₋₁β with α = −Z₋₂a, β = −iZ₋₂b.
**Step 3.** Computing R′ = W(X₋₁r_X + Y₋₁r_Y)W* directly, with Φ(Y₋₁) = −Z₋₂ and Φ(X₋₁) = −Z₋₃σ′₋₂Z₋₁, and matching (using Zσ′ = iσ):
  **α = W r_Y W*,  β = A·W r_X W*,  A := −Z₋₃σ₋₂ = Φ(Z₋₁)Z₋₁ (unitary).**
**Frame recursion (exact, all h).** With s = sin2h, c = cos2h,
  (r_X, r_Y) = 𝓡(r_X, r_Y) := ( s·Wr_YW* + c·A Wr_XW*,  c·Wr_YW* − s·A Wr_XW* ),
i.e. **swap, twist by A, then rotate by the angle 2h.** Gliders correspond exactly to fixed points of 𝓡 (in the commutant / weak-closure setting) with ⟨Ω, Z₀(X₋₁r_X + Y₋₁r_Y)Ω⟩ = m.
**Consistency with the known points.**
- s = 0 (h ∈ (π/2)ℤ): r_X = ±A Wr_XW* closes on r_X alone, a single twisted invariance solved by Jordan–Wigner strings (the free-fermion gliders/scars).
- c = 0 (h = π/4 mod π/2): r_X = ±Wr_YW*, r_Y = ∓A Wr_XW* closes after two steps (the Clifford period structure).
- Generic s·c ≠ 0: 𝓡 genuinely mixes the two components at every step, with a relative 2h rotation.
**Gram-matrix check.** Let G_{ij} = ⟨r_iΩ, r_jΩ⟩. Ω is W-invariant and A is unitary, so the norms of (α, β) equal those of (r_Y, r_X). The recursion then forces only Re⟨r_YΩ, W*A W r_XΩ⟩ = ½tan2h·(G_XX − G_YY), a consistent constraint with no contradiction.
**The wall in its final concrete form.** Show that the twisted-rotation operator 𝓡 has **no nonzero fixed point** (of the required commutant type) when sin2h·cos2h ≠ 0. This is a spectral statement about one explicit linear map on pairs of operators. A natural route is to iterate 𝓡ⁿ, which produces sums over binary branch words with amplitudes products of s, c and ordered products of W-conjugated twists A. A fixed point would have to be invariant under all of them, so one needs a decorrelation (cancellation) estimate for these branch sums. This is the same coherent-superposition problem as before, but now on a two-component linear recursion with explicit coefficients.

## Candidate new idea: the wall as a cocycle/coboundary problem (2026-12-09)
**Observation.** The glider field {Q^{(k)}} generates an **abelian** von Neumann algebra 𝒞 (Lemma N(i)), on which τ and T act as the *same* shift S (Lemma N(ii)). So a glider produces a classical stationary system (𝒞, S, ω). The frame recursion says the in-plane frame of R at the light-cone edge rotates by the fixed angle 2h each step and is twisted by A. If the frame can be written as a function over (𝒞, S), a fixed point of 𝓡 is a solution of a **twisted coboundary equation**
  f∘S = e^{±2ih}·(twist)·f
over the classical glider system: the structure of an **Anzai skew product** (circle extension of S by the rotation e^{2ih}).
**Why it is promising.**
- Skew products over a base have well-developed unique-ergodicity theory: classically Furstenberg's cocycle criterion; noncommutatively Del Vecchio–Fidaleo–Rossi (arXiv:2108.11938), who answered Abadie–Dykema's question for Anzai skew products. An invariant frame exists iff the cocycle is a coboundary, which forces e^{2ih} (or a power) into the **point spectrum** of the base system.
- It **explains all known scars** as point-spectrum coincidences: h = 0 (eigenvalue 1, always present), h = π/2 (e^{iπ} = −1, the period-2 structure behind the period-4 scar), h = π/4 (e^{iπ/2} = i, the Clifford period-4/3 structures, where in fact ω(Z₀) = 0 but other scars live).
- It converts "no glider at generic h" into "**the classical glider system has no eigenvalue matching the rotation**", the kind of statement ergodic theory can prove (e.g. via weak mixing of the base, or rigidity of eigenvalues).
**Quick consistency test of a naive version** (exact worst momentum eigenstate ⟨Z⟩): h = π/6: .235 (L = 8), .184 (10); h = π/3: .198, .107; generic h = .5: .261, .167; h = .9: .254, .203. **No anomaly at rational h/π = 1/6, 1/3.** So the obstruction is not "h rational"; it must be the coincidence of e^{2ih} with the *base system's* spectrum, which is only known to contain the Clifford-point values. This is consistent with the cocycle picture, which predicts scars only when the base has matching point spectrum.
**What is needed to make it a proof.**
(1) Show the frame components (r_X, r_Y) are affiliated with 𝒞 ⋊ (site-local Paulis), i.e. that the frame is a measurable function over the glider system. This is the hard technical step: R is not obviously in 𝒞″.
(2) Identify the base system (𝒞, S) and show it is weakly mixing (no nontrivial point spectrum) at generic h, so no coboundary solution exists.
(3) Conclude Q₋ = 0, hence ω(Z₀) = 0.
Step (2) is plausible because the base is itself generated by the dynamics. Step (1) is the new technical lemma required.

## Step 1 examined: the literal cocycle reduction fails; refined form (2026-12-09)
**Why "frame = function over the glider field" is false in general.** In a scar GNS (e.g. h = 0, component state of ω₀) the representation is a type-I factor with trivial centre, and Q₋ ≠ 0 acts non-centrally (it must anticommute with X₀). The frame components r_X, r_Y of R = Z₀Q₋ involve the edge Paulis at site −1 and do not commute with the gliders Q^{(k)} in general (e.g. R^{(−1)} *anticommutes* with Q^{(0)}, from [Q^{(0)}, Q^{(−1)}] = 0 and {Q^{(0)}, Z₋₁} = 0). So the frame is **not** affiliated with the abelian glider algebra 𝒞, and the classical Anzai reduction does not apply verbatim.
**Refined (noncommutative) form.** The right object is the algebra 𝒮 generated by the glider field {Q^{(k)}} **together with the edge Pauli algebras** {X_k, Y_k, Z_{k−1}} (a copy of M₂ at each light-cone edge). Lemma N gives its exact commutation table: gliders commute among themselves; Q^{(k)} anticommutes with its own edge Paulis and with Z_{k−1}; Q^{(k)} commutes with everything to its right. The dynamics acts on 𝒮 as
  **the shift S on the base 𝒞 × the rotation Ad(e^{ihZ}) by angle 2h on each edge fibre M₂, twisted by A**,
which is a **noncommutative Anzai skew product** with M₂ fibres and a U(1) rotation cocycle. The frame recursion (r_X, r_Y) ↦ Rot_{2h}(…) is exactly the fibre part of this action.
**Refined programme.**
(1′) Prove the commutation table generates 𝒮 as a skew-product (crossed-product-type) algebra over 𝒞 with M₂ fibres (algebraic, from Lemma N plus the edge lemma).
(2′) Apply/extend Del Vecchio–Fidaleo–Rossi (unique ergodicity of noncommutative Anzai skew products ⟺ uniqueness of the invariant conditional expectation): invariant elements of 𝒮 that are odd under the fibre (gliders) exist only if the rotation cocycle e^{2ih} is cohomologous to the twist over (𝒞, S).
(3′) Show that cohomology fails at generic h, via weak mixing of (𝒞, S) or a rigidity argument; it must hold at h ∈ (π/4)ℤ, matching the scars.
**Assessment.** The literal version is killed. The refined version is coherent, is consistent with every known scar, and connects to an existing theorem (DFR 2021) whose hypotheses are the right shape. The new work is (1′) and the cohomology computation (3′). Neither is done.

## Step (1′) checked: the skew-product structure does not exist (killed, 2026-12-09)
A skew product over the glider base needs fibres whose relations with **every** base generator are fixed (commute, or a fixed automorphism). Lemma N fixes only half the table:
- Q_j vs site-k Paulis for **j < k**: commute (site k ∈ A_{≥j+1}).
- Q_k vs its own edge (X_k, Y_k): anticommute; vs Z_k: commute; vs Z_{k−1}: anticommute.
- Q_j vs site-k Paulis for **j > k**: **undetermined.** Q_j = wlim Cesàro π(Φ^t(Z_j)), and Φ^t(Z_j) is supported on [j−2t, j], carrying arbitrary (branch-superposed) Paulis at every site k < j. Its relation with X_k, Y_k, Z_k is not a sign and not an automorphism. It is a genuinely entangled operator relation.
So the "fibres" (edge Pauli algebras) are **entangled with the gliders to their right**, and the algebra generated by the glider field and the edge Paulis is not a crossed product / skew product over 𝒞. Additionally the Q_k are contractions, not unitaries, so 𝒞 is only a von Neumann algebra of commuting contractions, not generated by a unitary representation of a shift on a group. Del Vecchio–Fidaleo–Rossi does not apply.
**Constraint logged (gkc).** Any successful reduction of the glider problem to a classical or skew-product cocycle must handle the leftward non-locality of gliders: each Q_j acts nontrivially on every site to its left. The only exactly controlled relations are the *right-ward* commutations and the edge signs. That one-sidedness is exactly the light-cone asymmetry of Φ, and it is what blocks every "factorize into base × fibre" idea. A viable idea must work with one-sided (half-line) structures intrinsically, e.g. a Haagerup-type inequality for one-sided light-cone strings, not with a product decomposition.

## gkc round: candidate new ideas for the wall (2026-12-09)
**C1. Mixed-observable anticommuting families** (Z and Y translates, light-cone images). *Killed:* Y_k = −τ⁻¹(Z_k), so every such family lies in the single (T,τ)-orbit of Z₀. Exact anticommutation there happens only on |Δx| = |Δt| − 1, and Lemma F's triangle inequality caps cliques at 2. **Constraint:** Z₀ alone has no growing exact anticommuting families. Any proof must use inexact (norm-defect) families or positivity beyond pairs.
**C2. Analyticity / semicontinuity in h.** f(h) := sup_ω ω(Z₀) over TI τ_h-invariant states is upper semicontinuous (weak-* compactness), f(±π/4) = 0, and f(π/4 + δ) ≤ 2.82|δ|^{1/9}. *Killed as a route to f ≡ 0:* f is a supremum, not analytic. Usc gives continuity only at zeros, and propagation of zeros needs analyticity, which fails (f(0) = 1/2).
**C3. Light-cone averages are commuting → symbolic dynamics.** *New exact fact:* the family {Φ^t(Z₀)}_{t≥0} **pairwise commutes**: Φ^{−s} maps the pair to (Z₀, Φ^{t−s}(Z₀)), which share only site 0, where both carry Z. So they generate an **abelian** C*-algebra C(X_h), with X_h ⊂ {±1}^ℕ a **shift-invariant subshift** (the joint spectrum), on which Φ acts as the shift. Every Φ-invariant state restricts to a shift-invariant measure μ on X_h with ∫x₀ dμ = ω(Z₀). If X_h had all invariant measures with mean 0 (e.g. uniquely ergodic with mean 0), single-site ETH would follow **state-independently**. *Killed as stated:* the Φ^t(Z₀) are (superpositions of) independent Pauli strings, so every sign pattern has a nonzero joint eigenprojection, i.e. X_h is the **full shift** for every h (e.g. δ_{+1…} is an invariant measure). The family alone gives no constraint, and all the content is in which measures **extend** to (T,τ)-invariant states on A.
**C4. Extension obstruction (survivor, speculative).** Combine the left light-cone subshift (Φ₋^t(Z₀) commuting, Z at site 0, in-plane at −1) and the right one (Φ₊^t(Z₀), in-plane at +1). Both are commuting families sharing the coordinate x₀ = Z₀. The left family anticommutes with X₀, Y₀ and with Z₋₁, the right family with Z₊₁. Their **cross relations** are where h enters (rotated frames at sites ±1). An invariant state with ω(Z₀) = m ≠ 0 must give two shift-invariant measures with the same mean m that are *jointly realizable* under the cross relations. **Test of viability:** compute the cross relation between Φ₋(Z₀) = −Z₋₂σ₋₁Z₀ and Φ₊(Z₀) = −Z₀σ₁Z₂. They overlap only at site 0 (Z with Z), so they commute, and so on up the light cones. If *all* cross pairs commute, the joint family is abelian, its joint spectrum is again a (2D) full shift, and C4 dies too. If some cross pairs carry h-dependent non-commutation, C4 survives. **First pen-and-paper check:** Φ₋^s(Z₀) and Φ₊^t(Z₀) have supports [−2s, 0] and [0, 2t], overlapping only at site 0 (Z with Z), so **they commute for all s, t**. ⟹ C4 dies: the two-sided light-cone family is abelian, and its joint spectrum is a full 2D shift.
**Logged constraint.** The two light-cone families of Z₀ generate an abelian algebra whose joint spectrum is unconstrained (full shift). So every obstruction to ω(Z₀) ≠ 0 must come from operators **off the light cones** (interior of the cone, where the h-dependent branching lives), not from light-cone combinatorics. Combined with the one-sidedness constraint, a viable idea must control interior operators in operator norm, which is the original wall. **No surviving idea this round.**
**C5. Spectral many-lines criterion.** For the Bochner measure μ̃ of Z₀ (collaborator's Thm 4.2): every direction (a,b) along which Re ω(Z₀·T^{na}τ^{nb}Z₀) = 0 exactly yields a line through the origin on which the negative-cos mass is ≥ m². Distinct lines meet only at the origin, so K such directions give K·m² ≤ 1. *Killed:* exact Re-zeros come only from exact anticommutation, which for the Z₀ orbit occurs only on the two light cones (K = 2 ⇒ |m| ≤ 1/√2). Commuting pairs (outside the cone) give only Im-zeros, which carry no atom information.

## Handle hunt (2026-12-09)
**H1. h → h+π/2 symmetry.** U_{h+π/2} = (phase)·K·D_h·P with P = ΠZ, so τ_{h+π/2} = Ad(P)∘τ_h. But Ad(P) does **not** commute with τ_h (Ad(P)τ_h(Y) = −Z while τ_h(Ad(P)Y) = +Z), so τ_{h+π/2}² ≠ τ_h². *Killed:* no shared invariant-state structure between h and h+π/2.
**H2. Cooley–Tukey RG / "Clifford continued fractions"** (clifford_cooley_tukey.md). One RG step gives τ_h² = coarse KIM(h) ⊗ Clifford env + couplings of strength h, but the RG does not close (J moves off π/4), and the nearest Clifford approximant of τ_h is at O(1) distance for generic h. So the collaborator's drift-transfer (|δ|^{1/9}) cannot be iterated. *Weak; logged.*
**H3. Exact linear identity** Z₀ ∈ span{τB − B, σC − C, ray zeros}. *Killed at ≤ 7 sites:* the joint SDP includes this span and returns .27 > 0. Trend suggests no finite identity.
**H4. Fixed-field rigidity of conserved charges (strongest generic-h input in the repo).** rigidity_conserved_charges.tex, Thm "Fixed-field rigidity": for h outside a countable set E (e^{2ih} algebraic), τ_h has **no nontrivial finite-range TI conserved charge**. Every known scar coincides with a *local invariant structure*: h = 0, π/2 have free-fermion local charges, and π/4 has the τ²-invariant local stabilizer group ⟨a_m, b_m⟩. **Handle:** prove a *localization lemma*: a non-central glider (tail element) forces a finite-range invariant structure (a conserved charge, or an invariant finite-range stabilizer/positive structure), and then invoke rigidity. **Caution:** "no local charges ⇒ no scars" is false in general (PXP-type scars exist in non-integrable models), so the localization lemma must use the dual-unitary light-cone structure (edge lemma, Lemma K), not generic arguments. **Status:** the most promising handle found. It plugs the one proved generic-h theorem we have into the glider reduction. Open: the localization lemma, and extending rigidity from charges to the weaker invariant structures that the π/4 scar shows are needed.

## Localization lemma: first attempt (2026-12-09)
**Mechanism (from h = 0).** At the free-fermion points the gliders are Jordan–Wigner Majoranas: non-local strings whose **adjacent products are local**, and Σ_k γ_kγ_{k+1} is a local conserved charge. The glider field reproduces the invariance part exactly: by Lemma N the Q^{(k)} commute, and τ and T both act as k ↦ k+1, so Σ_k Q^{(k)}Q^{(k+d)} is formally τ- and T-invariant for each d. **Localization lemma (target):** Q^{(0)}Q^{(1)} (or some fixed-d product) is quasi-local. Fixed-field rigidity would then make Σ_k Q^{(k)}Q^{(k+1)} scalar.
**Exact facts obtained.**
(a) Since Φ = T⁻¹τ_h is the collaborator's ray map S_h and Z₀Z₁ is a ray observable, ‖(1/N)Σ_{t<N} Φ^t(Z₀Z₁)‖ = N^{−1/2} → 0. Also Φ^t(Z₀)Φ^t(Z₁) = Φ^t(Z₀Z₁). So the **diagonal** product average of the two glider sequences vanishes in norm.
(b) In GNS: QΩ = P_W π(Z₀)Ω strongly (mean ergodic theorem, P_W the projection onto W-invariant vectors), and P_W π(Z₀Z₁)Ω = 0 by (a).
(c) Q^{(0)}Q^{(1)} = wlim_N (1/N)Σ_s W^s(Q^{(0)}π(Z₁))W^{−s}, using left-multiplication continuity and W-invariance of Q^{(0)}. So the glider product is the Cesàro average of the Φ-orbit of Q^{(0)}Z₁, **not** of Z₀Z₁.
**The gap.** Localization (and Q^{(0)}Q^{(1)} = 0 via (a)) would follow from **diagonal multiplicativity**, Q^{(0)}Q^{(1)} = wlim avg_t Φ^t(Z₀)Φ^t(Z₁), i.e. the off-diagonal terms Φ^s(Z₀)Φ^t(Z₁), s ≠ t, averaging out. That is an asymptotic-abelianness/independence property of the light-cone orbits: precisely what holds for Majoranas at h = 0 (where it makes the product local, not zero) and what must be decided at generic h. Note the tension: at h = 0, (a) would force Q^{(0)}Q^{(1)} = 0 if multiplicativity held, but the scar has Q ≠ 0 with local nonzero bilinears. So **diagonal multiplicativity fails at h = 0**, and the lemma must use generic h through exactly this point. **Status:** reduction to one asymptotic-independence statement for the light-cone orbits of Z₀ and Z₁; not proved.

## Off-diagonal analysis and the entropy handle (2026-12-09)
**Off-diagonal terms.** For s < t, Φ^s(Z₀)Φ^t(Z₁) = Φ^s(O_d) with O_d := Z₀Φ^d(Z₁), d = t − s. Double Cesàro averaging gives, heuristically, Q^{(0)}Q^{(1)} ≈ avg_d 𝒬[O_d] (plus the mirror terms), with 𝒬[O] := wlim avg_s Φ^s(O).
- d = 0: O₀ = Z₀Z₁ is a ray observable, so 𝒬[O₀] = 0 (norm).
- d ≥ 1: O_d is supported on [1−2d, 1] with Z at 1 and in-plane at 0, the same edge structure as Φ^d(Z₁). Φ preserves this edge structure, so Φ^k(O_d) and O_d share the deterministic edge layers. But they overlap on the **deep** sites [1−2d, −1], where the Pauli content is branch-dependent, so the {O_d, Φ^k(O_d)} signs are not determined. **O_d is not a ray observable for d ≥ 1**, and 𝒬[O_d] need not vanish.
So asymptotic independence ⟺ avg_d 𝒬[Z₀Φ^d(Z₁)] → 0: again a statement about deep (cone-interior) content. Consistent with the cone-interior constraint. **Not closed.**
**Entropy handle (H5).** Mean entropy s(ω) is invariant under the QCA τ_h, and the trace is the **unique** TI state of maximal mean entropy log 2. So strong ETH (momentum eigenstates, all local observables at once) ⟺ every weak-* limit of momentum eigenstates has s(ω) = log 2, i.e. maximal ("Page") volume-law entanglement of eigenstates. The known scars are all zero-entropy (product/stabilizer coset averages), so the handle separates them cleanly. *Assessment:* dual unitarity gives maximal entanglement *growth* only from solvable (product-like) initial states. An eigenstate is stationary, so growth bounds give nothing, and a lower bound on eigenstate mean entropy is equivalent to the problem. It is useful as a reformulation (it predicts any counterexample must be a low-entropy invariant state), not as a proof route. **Logged.**

## Remaining pieces: multi-site observables and ray classification (2026-12-09)
**(a) Linear relations do not reduce everything to Z₀** (`code/quot.py`, h = 1.1). On a window of n sites, quotient the traceless observables by span{τB − B, σC − C, ray zeros X_r, Z_rZ_{r+1}, Y_rY_{r+1}}:
| n | traceless dim | rank of relations | quotient dim |
|---|---|---|---|
| 3 | 63 | 21 | 42 |
| 4 | 255 | 77 | 178 |
The quotient stays ≈ 70% of the space, and essentially every Pauli string survives individually. So for multi-site observables, linear invariance plus the exact zeros leave a huge undetermined space. **Single-site ETH (the Z₀ wall) would NOT imply ETH for all local observables by linear algebra.** The reduction "everything ⟸ Z₀" must use positivity (or a structural argument), and multi-site strong ETH is a genuinely separate piece.
**(b) Classification of exact Pauli-string rays** (`code/rays.py`). I searched all Pauli strings of width ≤ 3 (non-identity ends) for exact anticommuting rays under Φ₋ = T⁻¹τ_h and Φ₊ = Tτ_h (d = 1..3) at h = 1.1. Found exactly **X, ZZ, YY** (both directions), the collaborator's list. **No width-3 rays.** This matches the structural reason: exact ray anticommutation needs the overlap with Φ^d(σ) to lie inside the two deterministic light-cone edge layers (Z at the edge, in-plane one step in), which forces width ≤ 2, and among width ≤ 2 only X, ZZ, YY have odd overlap parity. **So exact-ray strong ETH is complete at {X, ZZ, YY} (and translates). Every other observable needs a non-ray mechanism.**

## Exact anticommutation map for all width ≤ 2 strings (2026-12-09, `code/dset.py`)
D(σ) := {(x,t) : {σ, T^xτ^t σ} = 0 exactly (all branches)}, computed for t ≤ 4 at h = 1.1:
- X, YY, ZZ: D = {x = ±t} (offset c = 0) ⟹ infinite rays (the collaborator's theorem).
- Z, Y: D = {x = ±(t−1)} (c = −1, plus (0,1)).
- XX: {x = ±(t+1)}; XY, ZX: {x = −(t+1)}; XZ, YX: {x = t+1}; YZ, ZY: one-sided c = ±1 lines plus (0,1).
**Structure theorem (empirical through t = 4, mechanism = edge lemma).** Every exact self-anticommutation of a width ≤ 2 string lies on a shifted light-cone line x = ±(t + c_σ). Cliques along a single line exist iff c_σ = 0, which is exactly X, YY, ZZ. For c_σ ≠ 0 the triangle inequality (as in Lemma F) caps cliques at 2.
**Mixed families.** Using several observables σ_i with equal |ω(σ_i)|, a pair is anticommuting iff it lies on x′ − x = ±(t′ − t + c(σ_i, σ_j)). Large cliques need additive offsets c(σ_i, σ_j) = g(σ_j) − g(σ_i) **and infinitely many distinct observables with exactly equal expectations**. For Z₀ the only such family is its own (T,τ)-orbit (Y = −τ⁻¹Z), which is back to Lemma F. Finitely many observables give finite cliques, i.e. constant bounds |m| ≤ K^{−1/2}, which the bootstrap already dominates.
**Conclusion.** Exact-anticommutation mechanisms are now **fully exhausted**: they give strong ETH exactly for the orbits of X, ZZ, YY and nothing else. Every remaining observable (Z₀, Y₀, and the ~70% of multi-site observables left undetermined by linear relations) needs a non-exact, mixing-type input. That single input would have to deliver all remaining pieces at once (unique ergodicity of the (T,τ) action).

## New partial result: clustering of ray observables (2026-12-09)
**Theorem (ray clustering, all h).** Let ω be any (T,τ_h)-invariant state, k ≥ 1, and S := Φ = T⁻¹τ_h. Then
  |ω(X₀Z_k)| ≤ (⌊(k−1)/2⌋ + 1)^{−1/2},  |ω(X₀Y_k)| ≤ (⌊(k−1)/2⌋ + 1)^{−1/2},
and by reflection (S₊ = Tτ_h) the same holds for X₀Z_{−k} and X₀Y_{−k}. The same statements hold with X₀ replaced by Z₀Z₁ or Y₀Y₁ (k counted from the far end of the pair). The finite-ring version holds for every joint (U_h,T)-eigenstate with L > 2k.
*Proof.* Let A = X₀O with O ∈ {Z_k, Y_k}. For 1 ≤ d ≤ D := ⌊(k−1)/2⌋:
- S^d(X₀) is supported on [−2d, 0] with Z at 0 (ray lemma), so it anticommutes with X₀ and commutes with O (disjoint support).
- S^d(Z_k) = T^{−d}τ^d(Z_k) is supported on [k−2d, k] with Z at k (edge lemma), so it commutes with Z_k, and with X₀ because k − 2d ≥ 1. For Y_k: S(Y_k) = −Z_{k−1} and S^d(Y_k) = −S^{d−1}(Z_{k−1}) is supported on [k−2d+1, k−1], disjoint from both Y_k and X₀.
Hence exactly one of the four factor pairs anticommutes, so {A, S^d(A)} = 0 for 1 ≤ d ≤ D. Applying the automorphism S^{−d}, the elements S^d(A) (0 ≤ d ≤ D) pairwise anticommute (differences ≤ D). They are Hermitian involutions with ω(S^d(A)) = ω(A), so |ω(A)| ≤ ‖(D+1)^{−1}Σ_d S^d(A)‖ = (D+1)^{−1/2}. ∎
**Meaning.** In **every** invariant state (and every momentum eigenstate) the connected correlation of the ray observable X₀ with a distant Z or Y decays at least like (k/2)^{−1/2}, uniformly in h. It is a genuine clustering statement for a two-site family, unconditional, and the first decay statement for correlators involving Z.
**Limits.** The spectator O must commute with its own S-images and with S^d(R). Among single-site operators that allows exactly Z and Y. Multi-site spectators reach the undetermined deep layers (e.g. Z_kZ_{k+1} is itself a ray, which flips the sign). So this gives decay in separation, not vanishing at fixed k.

## Theorem (glider orthogonality ⇒ |ω(Z₀)| ≤ 1/2 for all h) — reconciles f2d927c with Lemma N(i)

Both statements are correct, and together they say more than either does alone.
- Lemma N(i): Q₋ lies in π(Φⁿ(A_{≥1}))′ for all n ≥ 0, and T(Q₋) is the Cesàro limit of Φᵗ(Z₁) ∈ Φᵗ(A_{≥1}). Hence [Q₋, T(Q₋)] = 0.
- Collaborator, Thm glider-anti: {Q₋, T⁻¹(Q₋)} = 0. Apply T to get {T(Q₋), Q₋} = 0. I checked the proof: the factorization X₀ = Φⁿ(Y₀)Φⁿ(W_n) and the WOT passage are both fine.
- Together these give **Q₋·T(Q₋) = 0**. Both operators are self-adjoint with norm ≤ 1, so their support projections P₀ and P₁ = T(P₀) are orthogonal.
- Let ω be (T,τ)-invariant, with GNS vector Ω. Then ω(Z₀) = ⟨Ω, Q₋Ω⟩, and since |Q₋| ≤ P₀,
  |ω(Z₀)| ≤ ‖P₀Ω‖². By T-invariance ‖P₀Ω‖ = ‖P₁Ω‖, and P₀ ⊥ P₁, so 2‖P₀Ω‖² ≤ 1.
- **Result: |ω(Z₀)| ≤ 1/2 for every (T,τ_h)-invariant state and every h.** This is sharp: the h = 0 scar has ⟨Z⟩ = 1/2.
- This improves the 1/√2 theorem and needs no computation. The joint-spectrum version gives the same constant: the T^kQ₋ commute, adjacent products vanish, and the Cesàro sum has norm ≤ ⌈N/2⌉.
- What it means for the wall: getting below 1/2 at generic h needs h-dependent input. The orthogonality is h-independent and is saturated at the Clifford point.

## Theorem (glider is central in the wedge; the wall = factoriality of ω on B₊)

Setup: B₊ = ∪ₙ Φⁿ(A_{≥1}) (norm closure). By f2d927c, B₊ = (⊗_{k≥0} C_k) ⊗ A_{≥1}, and Φ(C_k) = C_{k+1}.
Let ω be (T,τ)-invariant, with GNS triple (π, H, Ω).

1. **Q₋ ∈ π(B₊)''.** Φᵗ(Z₀) = −Φ^{t+1}(Y₁) lies in Φ^{t+1}(A_{≥1}) ⊂ B₊. So each Cesàro average lies in π(B₊), and so does its WOT limit, in the weak closure.
2. **Q₋ ∈ π(B₊)'.** Q₋ ∈ π(A_{≥1})' (Lemma L), and Q₋ is fixed by the unitary implementing Φ. So Q₋ commutes with π(Φⁿ(A_{≥1})) for every n, and therefore with all of π(B₊).
3. Hence **Q₋ ∈ 𝒵(π(B₊)'')**: the glider is central.
4. **Corollary.** If ω|_{B₊} is a factor state, then Q₋ = q·1. Because {Q₋, π(X₀)} = 0 and π(X₀) is unitary, q = 0, so **ω(Z₀) = 0**.
   By Φ-covariance the same holds for every T^kQ₋, and so for ω(Z_k).
5. Consistency check: the h = 0 scar has ω(Z₀) = 1/2, so its restriction to B₊ must be a non-factor. It is: ω(Z₀) = ⟨Ω, Q₋Ω⟩ ≠ 0.

Reformulation of the wall: strong ETH for Z₀ ⇔ every (T,τ_h)-invariant state with h ∉ E restricts to a factor state on the chiral wedge B₊. Equivalently, Q₋ is trivial in the central decomposition.
The tail of the chiral chain ⊗C_k (k → ∞) is where Q₋ lives. So "factor on B₊" can be weakened to "trivial asymptotic tail of ω on ⊗_{k≥n} C_k". That is a K-property for the chiral Bernoulli shift Φ|_{⊗C_k}.

The h-dependent input is the only place T couples chiral sites:
 T(Z̃₁) = −(sin2h X̃₀ + cos2h Ỹ₀), T²(Ỹ₁) = sin2h X̃₀ + cos2h Ỹ₀ (both ∈ C₀).
At the Clifford points (sin2h·cos2h = 0) this coupling becomes a Pauli permutation, and nontrivial tails survive (the scars). For generic h it is an irrational rotation inside C₀.
Target: show that this rotation, combined with T-invariance of ω, forces a trivial tail.

## Lemma O (the h-rotation pins the shifted glider's C₀-component)

Setup: in the GNS representation, π(C₀)'' ≅ M₂, so H = ℂ² ⊗ K, and every operator splits as Σ_a σ̃_a ⊗ A_a with A_a ∈ π(C₀)'.
Notation: c = cos2h, s = sin2h, and R_h = sX̃₀ + cỸ₀ = −T(Φ(Z₀)).

**Claims about T(Q₋):**
- T(Q₋) commutes with R_h. Reason: Q₋ commutes with Φ(Z₀) ∈ Φ²(A_{≥1}), and T is applied to both.
- T(Q₋) anticommutes with Z̃₀ = Z₀ = T(Z₋₁). Reason: f2d927c Thm 2(2) with k = 0.

**Lemma O.** The unique Pauli direction that commutes with r = (s, c, 0) and anticommutes with ẑ is r⊥ = (c, −s, 0). Hence
  T(Q₋) = (cX̃₀ − sỸ₀) ⊗ A₁, with A₁ = A₁* ∈ π(C₀)' and ‖A₁‖ ≤ 1.
- Note cX̃₀ − sỸ₀ = −Φ(X₁)Z₁ (f2d927c).
- Q₋ is central in π(B₊)'' ⊃ π(C₀)'', so Q₋ = 1 ⊗ Q.
- Q₋·T(Q₋) = 0 then gives Q·A₁ = 0.
- Consequence: ω(Z₀) = ω(Z₁) = ⟨Ω, (cX̃₀ − sỸ₀) A₁ Ω⟩.

**How h now enters:** the C₀-direction of the shifted glider is rotated by 2h. Applying T⁻¹ gives Q₋'s own component on T⁻¹C₀ = alg(Z₋₂X₋₁, Z₋₂Y₋₁, Z₋₁). On that algebra it carries the same direction r⊥, while Q₋ commutes with all of C₀.
At Clifford points r⊥ is a Pauli axis (X̃₀ or Ỹ₀), compatible with the scars. At generic h it is an irrational direction.

**Next step:** iterate Lemma O along T^k. The goal is to show that the C₀-components of T^kQ₋ (k ≥ 1) have to rotate by 2hk while staying consistent with centrality, and that an irrational rotation forces A_k → 0 in ω-L².

## Iterating Lemma O: what it gives and what it doesn't (gkc)

Notation: σ^k := Φ^k(cX̃₀ − sỸ₀) = cX̃_k − sỸ_k ∈ C_k. These commute pairwise.

**Propagation (proved).** Φ fixes T(Q₋), so applying Φ^k to Lemma O gives
 T(Q₋) = σ^k ⊗ Φ^k(A₁) for every k ≥ 0, with Φ^k(A₁) ∈ π(C_k)'.
It follows that:
- A₁ = σ⁰σ^k Φ^k(A₁) for all k;
- T(Q₋) commutes with every Φ^k(R_h);
- T(Q₋) anticommutes with every Z̃_k = Φ^k(Z₀).

**Killed: "the rotation accumulates as 2hk."**
- Averaging the anticommutation over k only gives back {T(Q₋), Q₋} = 0, which we already had.
- The direction is the same r⊥ in every C_k. Φ carries C_k to C_{k+1} with no rotation, and the rotation happens only between C_k and its T-image.
- So iterating along Φ is pure consistency. It cannot shrink A₁.
- Constraint: the contraction has to come from T⁻¹, i.e. by comparing Q₋ = T⁻¹(σ⁰)·T⁻¹(A₁) against the centrality of Q₋ on C₀, A_{≥1} and every C_k.
- T⁻¹(C_k) for k ≥ 1 does not lie in B₊, since T⁻¹Φ(A_{≥1}) ∋ X₀. So the comparison has to pass through the opposite wedge.

**Remaining handle (H6).** Find the opposite-chirality wedge B₋. It is built from Φ₊ = Tτ, presumably with algebras C⁻_k and directions σ_-^k. Then:
1. show that Q₋ restricted to B₋ has a forced direction, rotated by 2h relative to σ;
2. combine that with centrality in B₊.
Two non-parallel direction constraints on one qubit would force A = 0 at generic h. At the Clifford points the two directions can coincide, which is where the scars live.
**H6, naive form: killed.**
- Mirror symmetry gives C⁻₀ = alg(Z₁X₀, Z₁Y₀, Z₀).
- Q₋ anticommutes with X₀ and Y₀ and commutes with Z₀, Z₁. Here {Q₋, Y₀} = 0 follows from [Q₋, Z₋₁Y₀] = 0 together with {Q₋, Z₋₁} = 0.
- Hence Q₋ = Z₀ ⊗ B, with B commuting with site 0. The direction is ẑ, independent of h. On the opposite wedge, Q₋ is just "Z₀ times the commutant", so it supplies no second rotated constraint.
- Constraint: the second h-direction must come from comparing T(Q₋)'s r⊥ on C₀ with Q₋'s ẑ on site 0. These live on different, overlapping qubits: C₀ ∩ site-0 algebra = alg(Z₀). So a single-qubit argument is impossible. The obstruction has to be a genuinely two-site (sites −1, 0) statement about the pair (Q₋, T(Q₋)) with Q₋T(Q₋) = 0.

## Gauge lemma: purely algebraic glider relations cannot see h (kills the two-site route)

Let u_θ = exp(iθZ₀), where Z₀ = Z̃₀ ∈ C₀.
- Q₋ commutes with C₀ ∋ Z₀, so u_θ Q₋ u_θ* = Q₋.
- A₁ ∈ π(C₀)', so u_θ A₁ u_θ* = A₁.
- On C₀, Ad u_θ rotates the (X̃₀, Ỹ₀) plane about Z̃₀. So u_θ T(Q₋) u_θ* = σ_{h+θ} A₁ for every θ, where σ_h := cos2h·X̃₀ − sin2h·Ỹ₀ is the direction from Lemma O.
- Ad u_θ also preserves everything else derived so far about the pair:
  - Q₋·T(Q₋) = 0;
  - centrality of Q₋ on C₀;
  - the anticommutation of Q₋ with Z₋₁ and with X₀, Y₀ (as a set; Ad u_θ only mixes X₀ and Y₀);
  - the commutant D = alg(Z₋₁, X₋₁Z₀, Y₋₁Z₀).

**Conclusion.** Every operator identity we have among (Q₋, T(Q₋), Paulis on sites −1, 0) at field h is unitarily equivalent, by a local unitary, to the same identity at any other h. The Clifford configuration (h = 0, scar ⟨Z⟩ = 1/2) is among them.
**Kill:** no two-site operator statement can separate generic h from the Clifford points.

**Constraint.** The h-dependent input has to come from the **state**, not the algebra. The state ω is T- and τ_h-invariant, but not u_θ-invariant. The local field enters τ_h exactly as Ad exp(−ih Σ Z_j). So the next object is a state-dependent quantity built from ω and the field rotation, for example
 ⟨Ω, Q₋ π(Z₀) Ω⟩, ⟨Ω, T(Q₋) π(e^{iθZ₀}) Ω⟩,
or the spectral measure of the implementing unitary on span{π(B)Q₋Ω}.
Strong ETH has to enter through how ω interacts with the field. It cannot come from glider algebra alone.

## State-level attempt (spectral): status

**Spectral form.** Let W implement τ_h with WΩ = Ω, and set ψ_k := T^k(Q₋)Ω. Then:
- Wψ_k = ψ_{k+1}, and Φ fixes ψ_0;
- ⟨ψ_0, ψ_1⟩ = 0, by glider orthogonality;
- ⟨Ω, ψ_k⟩ = ω(Z₀) for all k.

So |ω(Z₀)|² ≤ ‖N⁻¹Σ_{k<N} ψ_k‖² → μ_{ψ_0}({0}), the mass at 0 of the spectral measure of T (equivalently W) on ψ_0.
**Wall, state form:** μ_{ψ_0} has no atom at 0 for h ∉ E.
- With g(1) = 0, the correlation g(m) = ⟨Ω, Q₋T^m(Q₋)Ω⟩ alone gives only ≤ 1/2. That is the bound we already had, and it is attained at h = 0.

**Near-miss (recorded so it isn't repeated).** Lemma O and Q₋ = Z₀B seemed to combine into T(B) = iρ¹Φ(A₁) being anti-self-adjoint. That would force Q₋ = 0 for all h, including Clifford, which is impossible. The error was identifying Z̃₁ = Φ(Z₀) = −Z₋₂(sX₋₁ + cY₋₁) with the site Pauli Z₁. The chiral Paulis of C_k (k ≥ 1) are not site Paulis. Any further combination of Lemma O with site-local facts must track this.

**Assessment.** After the gauge lemma, the wall is exactly this: no atom at 0 in μ_{ψ_0}. This is a K-/mixing-type property of the invariant state restricted to the chiral chain. None of the exact identities we have (rays, Lemma O, the factorizations) forces it. The new input would have to be an ergodic statement about all (T,τ_h)-invariant states. That is the same core as unique ergodicity of the (T,τ) action, which was identified earlier.

## Ergodic input: averaged-glider attempt (killed) and honest status

**Setup.** G := WOT-lim N⁻¹Σ_{k<N} T^k(Q₋), taken along a subsequence. Then:
- G is (T,τ)-invariant;
- ω(Z₀) = ⟨Ω, GΩ⟩;
- an atom at 0 of μ_ψ ⇔ GΩ ≠ 0.

**Attempt.** Show G ∈ π(A)'. G would then be an invariant central element, and the anticommutation with X_k would force G = 0.

**Fails.** T^k(Q₋) commutes with T^k(B₊) only. On the left of site k it misses the complement of B₊ (the X₀/Y₀ directions; X₀ ⊥ B₊ by f2d927c Thm 2(1)). That complement is exactly where the Lemma-O direction σ_h lives.
[G, X_j] = lim N⁻¹Σ_{k>j}[T^k(Q₋), X_j] is not controlled by anything proved. It is again a statement about invariant states, so the argument is circular.

**Status (honest).** Every route now ends at the same statement:
 (UE) for h ∉ E, the vector μ_ψ has no atom at 0
   ⇔ every (T,τ_h)-invariant state restricts to the chiral wedge with trivial tail
   ⇔ (for Z₀) unique-ergodicity-type control of the (T,τ_h) action.
No exact identity we have implies (UE). It is a genuinely new ergodic theorem for a non-integrable Floquet circuit, of the same difficulty as the original problem.

**Strong ETH status so far:**
- Proved, all h, with rates:
  - the ray observables X₀, ZZ, YY and their clustering;
  - |ω(Z₀)| ≤ 1/2 for every invariant state (sharp);
  - factor-on-wedge ⇒ ω(Z₀) = 0.
- Certified at one h only: |ω(Z₀)| < 0.2395 near h = 1.1 (W=8, from the collaborator).
- Open: (UE); multi-site observables outside the rays.

## (UE) head-on, round 1: literature constraint + scar-mechanism exclusion

**Constraint L1.** Logarić et al., arXiv:2307.06755, build dual-unitary circuits that are "maximally chaotic", ergodic and mixing in the Kos–Prosen sense, and still carry exact many-body scars.
So dual-unitarity together with infinite-temperature mixing does **not** imply (UE) or strong ETH. Any proof of (UE) for SD-KIM has to use more than dual-unitarity and light-cone mixing. It needs gate-specific input. The only gate-specific inputs we hold are:
- the h-rotation, through Lemma O and the gauge lemma;
- the countable exceptional set E, through analytic rigidity.

**Lemma P (no product-type scar subspace, every h).** No single-site state |v⟩ makes |v⟩^{⊗L} invariant under τ_h, even up to phase.
- e^{-i(π/4)ΣZZ} keeps a product state a product state only if v is a Z-eigenstate.
- The kick then sends a Z-eigenstate to a Y-eigenstate, (|↑⟩ − i|↓⟩)/√2.
- That Y-eigenstate is not a Z-eigenstate, so the next ZZ layer entangles it.

A period-p product orbit fails at the same step. So the embedding mechanism of L1, which uses a local product subspace invariant under the gate, is absent in SD-KIM at every h, Clifford included. Hence the Clifford scars are of a different, F₂-linear (stabilizer) type. This matches the Borsi–Pozsgay finite-field revival mechanism (arXiv:2201.07768).

**Refined target.** The only scar mechanism that can exist is F₂-linear/stabilizer. So (UE) at generic h would follow from:
 (UE') every non-tracial (T,τ_h)-invariant state is "stabilizer-supported", i.e. it lives on the F₂-structure that exists only at Clifford h.
Approach: show that the analytic rigidity theorem for charges, which forces h ∈ E, extends from finite-range charges to the commutant data that an invariant non-tracial state generates. The candidate object is the support projection of Q₋ in the central decomposition (Theorem: glider is central). That projection is a generalized charge for (T,τ_h) in the GNS representation.

## (UE') round 2: glider as a generalized charge — killed

**Formal charge.** Φ(Q₋) = Q₋ and τ(Q₋) = T(Q₋). So 𝒬 := Σ_k T^k(Q₋) is formally (T,τ)-invariant, with density Q₋. This is the natural candidate for a "generalized charge".

Why analytic rigidity does not extend:
1. The rigidity theorem, giving h ∈ E, uses a norm-quasi-local density. Q₋ exists only as a WOT limit in π_ω(A)''. Each Φ^t(Z₀) = V_t Z₀ carries a string V_t of length ~2t, so the norm Cesàro averages do not converge.
2. In the tracial L² the Cesàro averages of Φ^t(Z₀) go to 0. The reason: the light-cone correlation ⟨Φ^t Z₀, Φ^s Z₀⟩_tr = C(t−s) → 0 for ergodic h (Kos–Prosen / Bertini–Kos–Prosen light-cone channel). So Q₋ = 0 in the tracial representation.
   Q₋ is nonzero only in the GNS space of a non-tracial ω. Its L² approximations by local densities live in L²(ω), which is exactly the unknown.
3. So "rigidity for the generalized charge" is equivalent to (UE) itself. Circular.

**Kill:** UE' via analytic rigidity of the glider charge.
**Constraint:** any (UE) proof needs a norm-quasi-local handle on the invariant state. Possibilities:
 (a) a quasi-local approximation of Q₋ that is uniform in ω; or
 (b) a variational / entropy argument that works directly on states, e.g. mean-entropy production or a Gibbs-variational principle for QCAs; or
 (c) structure specific to eigenstate limits beyond invariance.
None of (a)–(c) is supplied by the exact algebra we have.

## (UE) round 3: entropy/variational route (b) and eigenstate route (c) — killed

**(b) Entropy.** Mean entropy s(ω) is affine and upper semicontinuous on states, and invariant under any QCA. So invariance gives no information about s(ω).
- The local constraints from τ-invariance plus strong subadditivity reduce to S_ℓ ≥ S_{ℓ+2} − 2 (in bits), because τ spreads an interval by one site on each side. This holds for every state.
- Dual-unitarity controls entropy growth only for solvable initial states (Piroli–Bertini–Cirac–Prosen, arXiv:1911.11175). It says nothing about fixed points.
- Showing that eigenstate limits have s = 1 is itself strong ETH (volume law at full density). Circular.

**(c) Eigenstate-specific structure.** For a finite-ring eigenstate, U_L = U_X U_Z is a product of commuting local unitaries in each layer, so ⟨ψ|U_X U_Z|ψ⟩ = e^{iθ} has modulus 1.
- This is a statement about a global product. It has no infinite-volume meaning for local observables: for any state with decaying correlations, |⟨∏_j u_j⟩| → 0.
- Momentum and Floquet eigenvalue phases are already used in the joint bootstrap. Nothing more of a local nature is available.

**(a) A uniform norm-local glider.** Impossible as stated. In the tracial representation Q₋ = 0, while in a scar representation (h = 0) it is nonzero. So no norm-local density can be uniform in ω.

**Conclusion for the head-on attack.** All three handles are killed. (UE) is not reachable with anything currently on the table. It needs a genuinely new ergodic theorem for invariant states of a non-integrable QCA, and no such theorem is known for any non-integrable model (the literature proves mixing only in the tracial state).

## Other strong-ETH items: inventory + Chiral Reduction Theorem

**Inventory.**
- **Rates:** strong ETH holds at rate L^{-1/2} for the three rays X₀, Z₀Z₁, Y₀Y₁ and their translates, and τ-images. Ray clustering gives |ω(X₀Z_k)|, |ω(X₀Y_k)| ≲ k^{-1/2}.
- **Linear closure:** the (T,τ)-closure of the ray zeros covers about 30% of Pauli strings on small windows. The rest is open.
- **Classification:** among Pauli strings, the Φ-rays are exactly X, ZZ, YY. No new single-generator rays exist.

**Theorem (Chiral reduction).** Set 𝒞 := alg(C_k : k ≥ 0), the chiral chain. Let A ∈ 𝒞 be finitely supported, i.e. A ∈ alg(C_0, …, C_m). Then the Cesàro WOT limit Q_A of π(Φ^t A) along a subsequence lies in 𝒵(π(B₊)''), and ω(A) = ⟨Ω, Q_A Ω⟩.

*Proof.*
1. Φ^t(A) ∈ alg(C_t, …, C_{t+m}) ⊂ B₊, so Q_A ∈ π(B₊)''.
2. C₀ commutes with A_{≥1}, by f2d927c. Hence C_j = Φ^j(C₀) commutes with Φ^j(A_{≥1}) ⊃ A_{≥1}. So every Φ^t(A) commutes with A_{≥1}, and Q_A ∈ π(A_{≥1})'.
3. Φ(Q_A) = Q_A, because ‖Φ(C_N) − C_N‖ ≤ 2‖A‖/N.
4. From 2 and 3, Q_A commutes with π(Φ^n A_{≥1}) for every n, so Q_A ∈ π(B₊)'.
5. Since ω is Φ-invariant, ⟨Ω, π(Φ^t A)Ω⟩ = ω(A) for every t, and this passes to the Cesàro limit. ∎

**Corollaries.**
- **(i) Unification.** A single condition, factoriality of ω|_{B₊}, controls every chiral observable at once, not only Z₀. If ω|_{B₊} is a factor state then Q_A = ω(A)·1 for all A ∈ 𝒞. Hence N⁻¹Σ_t ω(B Φ^t(A)) → ω(B)ω(A) for every B ∈ A, i.e. Cesàro clustering of chiral observables against everything.
- **(ii) Witness criterion.** Suppose a unitary u ∈ A satisfies u Φ^t(A) u* = −Φ^t(A) for all t ≥ t₀. Then {u, Q_A} = 0, and factoriality gives ω(A) = 0.
  - Z₀ has the witness u = X₀.
  - Products such as Z̃₀Z̃₁ = Z₀Φ(Z₀) need a witness anticommuting with exactly one of Φ^t(Z₀), Φ^{t+1}(Z₀) for all large t. None is known yet.

**Next items (multi-site).**
- (M1) Witness search for chiral strings, analytically, using the ray structure. A ray element anticommuting with Φ^t(Z₀) for one parity of t is a candidate.
- (M2) Describe the non-chiral complement 𝒞' ∩ B₊ (it contains A_{≥1}), and prove strong ETH there via the rays plus τ-covariance.

## M1: Witness-parity lemma — odd Z̃-strings done (given factoriality); even strings need non-local input

**Lemma Q (eventual sign constancy).** Let u ∈ A_{≥0} be a unitary that, for each t ≥ 0, either commutes or anticommutes with Z̃_t = Φ^t(Z₀). Then the sign ε_t is constant for t ≥ 1.

*Proof.* Note that u and Z̃_t (anti)commute exactly when Φ^{-t}(u) and Z₀ do. Write u = Σ_a σ⁰_a ⊗ u_a, with σ⁰_a ∈ {1, X₀, Y₀, Z₀} and u_a ∈ A_{≥1}. By f2d927c:
- Φ⁻¹(A_{≥1}) ⊂ A_{≥1};
- Φ⁻¹(Z₀) = −Y₁ ∈ A_{≥1};
- Φ⁻¹(X₀), Φ⁻¹(Y₀) ∈ Y₀ ⊗ A_{≥1}.

So Φ⁻¹(u) = 1⊗a + Y₀⊗b, with a, b ∈ A_{≥1}. Applying Φ⁻¹ again keeps each sector in its own sector: Φ⁻¹(Y₀⊗b) = Y₀W̃₁Φ⁻¹(b), and Φ⁻¹(A_{≥1}) ⊂ A_{≥1}. Hence Φ^{-t}(u) = 1⊗a_t + Y₀⊗b_t for t ≥ 1, with a_t = 0 for all t if a = 0, and b_t = 0 for all t if b = 0.
A definite sign at t = 1 means exactly one of a, b is nonzero, and that choice persists. ∎

**Theorem (odd chiral strings).** Let A = Z̃_{i₁}⋯Z̃_{i_k}, with 0 ≤ i₁ < … < i_k and k odd. Then u = X₀ is a witness: {X₀, Φ^t(A)} = 0 for all t ≥ 0. Consequently Q_A is central and anticommutes with π(X₀), so **factoriality of ω|_{B₊} ⇒ ω(A) = 0**.

**No-go (even strings).** For k even, Lemma Q shows that no unitary u ∈ A_{≥0} is a witness. The product of k equal eventual signs is +1.
This case is not empty: by f2d927c, ω(Z̃₀Z̃₁) = −ω(Ỹ₀) = −ω(Z₋₁Y₀). So the next unresolved observable is the single chiral Pauli Ỹ₀ (equivalently the even string Z̃₀Z̃₁).
A witness for it would need either support on sites < 0, where Φ⁻¹ does not move the left edge and Lemma Q fails, or a GNS-weak element.

**Next (M1').** Treat Ỹ₀ through the T-coupling instead of a witness. We have T²(Ỹ₁) = sX̃₀ + cỸ₀ and T(Z̃₁) = −(sX̃₀ + cỸ₀). So ω(Ỹ₀) is tied to ω(X̃₀) and to ω(Z̃₁) = ω(Z₀) by T-invariance. Fix the sign conventions, then solve for ω(Ỹ₀) in terms of ray zeros and ω(Z₀).

## M1' done + correction to Lemma O's justification

**Correction.** Z̃₁ = Φ(Z₀) = −(cY₋₁ + sX₋₁)Z₋₂Z₀. It contains a factor Z₀, so T(Z̃₁) is **not** in C₀. The correct identity (f2d927c) is
 T(Z̃₀Z̃₁) = −(sX̃₀ + cỸ₀) = −R_h.
- Lemma O still holds with the corrected reason: Z̃₀Z̃₁ is chiral, hence commutes with the central Q₋, so T(Q₋) commutes with T(Z̃₀Z̃₁) = −R_h. The other input, anticommutation with Z₀, is unchanged.
- The statement "T(Z̃₁) = −(…)" in the earlier section on the glider being central in the wedge is wrong as written. Read it as T(Z̃₀Z̃₁).

**Theorem (even string reduces to a two-site observable).** For every (T,τ_h)-invariant ω, two relations hold:
- T-invariance with the corrected identity gives ω(Z̃₀Z̃₁) = −s·ω(X̃₀) − c·ω(Ỹ₀);
- f2d927c gives ω(Z̃₀Z̃₁) = −ω(Ỹ₀).

Subtracting gives (1 − c)ω(Ỹ₀) = s·ω(X̃₀). Since 1 − cos2h = 2sin²h and sin2h = 2 sinh cosh, for h ∉ πℤ:
 **ω(Z₋₁Y₀) = cot h · ω(Z₋₁X₀), ω(Z̃₀Z̃₁) = −cot h · ω(Z₋₁X₀).**
So the first even chiral string is governed entirely by the two-site non-chiral observable Z₋₁X₀ = X̃₀.

Remaining for M1: show ω(Z₋₁X₀) = 0.
- It is the k = 1 case of X₀Z_k clustering (mirrored), where ray clustering is trivial at k = 1.
- Next attack: decompose X̃₀ against the X-ray orbit Φ^n(X₀), which is pairwise anticommuting, using Φ(X₁)Z₁ = −cX̃₀ + sỸ₀.

## Theorem (nearest-neighbour two-site sector reduces to two numbers)

Let ω be (T,τ_h)-invariant, h ∉ (π/2)ℤ. Put a := ω(X₀Y₁) and b := ω(Y₀X₁). Then:

| observable | value |
|---|---|
| X₀Y₁ | a |
| Y₀X₁ | b |
| Z₀X₁ | −a |
| X₀Z₁ | −b |
| Z₀Y₁ | −a·cot h |
| Y₀Z₁ | −b·cot h |
| Z₀Z₁, Y₀Y₁ | 0 (rays) |

**Proof.**
1. Φ(X₁)Z₁ = −cX̃₀ + sỸ₀ (f2d927c), and Φ⁻¹(Z₁) = τ⁻¹(Z₂) = −Y₂. So Φ(X₁)Z₁ = −Φ(X₁Y₂), and Φ-invariance gives
   −c·ω(Z₋₁X₀) + s·ω(Z₋₁Y₀) = −a.
2. The previous section gives ω(Z₋₁Y₀) = cot h·ω(Z₋₁X₀). Also −c + s·cot h = −cos2h + 2cos²h = 1. So ω(Z₋₁X₀) = −a, hence ω(Z₀X₁) = −a and ω(Z₀Y₁) = −a·cot h.
3. Consistency check: τ⁻¹(Z₋₁X₀) = (cX₀ + sZ₀)Y₁ and τ⁻¹(Z₀Y₁) = (cZ₁ − sX₁)Y₂ reproduce the same relations.
4. Reflection maps invariant states to invariant states, so the mirrored identities also hold for ω. They give the b-column. Check: τ⁻¹(X₀Z₁) = Y₋₁(cX₀ + sZ₀) gives ω(X₀Z₁) = cb − s·cot h·b = −b. ✓ ∎

**Consequences.**
- Strong ETH for the six non-ray nearest-neighbour Paulis, and for Ỹ₀ and Z̃₀Z̃₁, is equivalent to **a = b = 0**.
- X₀X₁ is the only nearest-neighbour Pauli outside the table. Its τ⁻¹-image is a four-site observable.
- For R-symmetric states (e.g. parity-even momentum eigenstates) a = b, so a single number controls the whole sector.
- At the Clifford points h ∈ (π/2)ℤ the relation in step 2 degenerates (cot h is undefined or 0). This is consistent with the scars.

Next: find one more relation for (a, b). Candidates: the three-site τ-images of X₀Y₁; the joint bootstrap's exact zeros (Lemma G parity rule); and glider orthogonality applied to the vector π(X₀Y₁)Ω.

## a is the Lemma-O direction, and |a|, |b| ≤ 2/π for all h

**Identity.** τ(X₀Y₁) = [−(cX₀ − sY₀)Z₋₁Z₁]·[−Z₁] = Z₋₁(cX₀ − sY₀) = σ⁰, the Lemma-O direction. So
 a = ω(X₀Y₁) = ω(σ⁰).
- This agrees with the table: cω(X̃₀) − sω(Ỹ₀) = a(−c + s·cot h) = a.
- Consequence: the glider direction in C₀ and the two-site sector are one and the same object.

**Dead end.** The Φ-orbit of X₀Y₁ is not a ray. For n ≥ 1, Φⁿ(X₀Y₁) = −Φⁿ(X₀)·Z̃_{n−1}, and these commute pairwise: the two cross pairs contribute signs (−)(−) and (+)(+).

**Theorem (|a| ≤ 2/π).** Let σ_m := T^m(σ⁰) = Z_{m−1}(cX_m − sY_m). These are self-adjoint unitaries; σ_m and σ_{m+1} anticommute (the single overlap is (cX_m − sY_m) against Z_m), and |m − m'| ≥ 2 gives commuting pairs.
- The relations u_i² = 1 for i ≤ N, {u_i, u_{i+1}} = 0, and [u_i, u_j] = 0 for |i − j| ≥ 2 define a twisted group algebra of ℤ₂^N.
- For N even the commutation form is the adjacency matrix of the path P_N, which is nonsingular over F₂. So the algebra has a unique irrep: the open critical transverse-field Ising chain with N alternating unit terms.
- Its Jordan–Wigner single-particle energies are 2cos(πk/(N+1)), so ‖Σ_{m<N} u_m‖ = Σ_{k ≤ N/2} 2cos(πk/(N+1)) = (2/π)(N+1) + O(1).
- T-invariance gives N·a = ω(Σ_{m<N} σ_m). Hence |a| ≤ (2/π)(1 + O(1/N)), and letting N → ∞, **|a| ≤ 2/π**.
- The mirror argument gives |b| ≤ 2/π.

Via the table, every non-ray nearest-neighbour Pauli satisfies |ω| ≤ (2/π)·max(1, |cot h|).

**Next.** Strengthen this using the two-parameter family σ^k_m := T^m Φ^k(σ⁰), all of which have ω = a. If the commutation graph on the (k, m) grid is a 2D free-fermion pattern with no flat band at 0, the norm per term → 0 and **a = 0** follows. The step to do is to compute the commutation signs ε((k,m), (k',m')) analytically.

## Grid family σ_{j,n} := T^nΦ^j(σ⁰): commutation signs (code/grid_signs.py, h = 1.1, under 1 s)

Exact Pauli-sum check, for Δj = 0..3 and Δn = −8..8:
- Δj = 0: anticommute at Δn = ±1, commute otherwise.
- Δj ≥ 1:
  - Δn ≤ 0 or Δn ≥ 2Δj + 2: commute;
  - Δn = 2Δj + 1: anticommute (the light-cone edge);
  - 1 ≤ Δn ≤ 2Δj: **indefinite**. Neither the commutator nor the anticommutator vanishes, because h-dependent Pauli sums mix.

**Consequences.**
- Every family with only definite signs has a path-like or sparser anticommutation graph. Example: σ_{j,3j}, where consecutive pairs anticommute (Δn = 3 = 2·1 + 1) and all other pairs commute. Such families again give 2/π. A complete anticommutation graph, the ray case that gives the N^{-1/2} rate, is impossible: it would need Δn = 2Δj + 1 for every pair.
- **Kill:** a twisted-group-algebra bound below 2/π from the grid. The indefinite band is exactly the light-cone interior, where the field h acts. Getting past 2/π needs norm estimates for operators that are only approximately anticommuting, i.e. bounds on ‖{A,B}‖ inside the band. That is the same h-dependent input as the Z₀ wall.

**Status of the nearest-neighbour two-site sector.** It reduces to the two numbers (a, b), with the rigorous universal bound |a|, |b| ≤ 2/π. a = 0 is open and is tied to the glider direction σ⁰.

## Tool T1: rotated path families, giving |a|, |b| ≤ (2/π)|sin h|

**Killed first: approximate anticommutation.** For pairs in the light-cone band (code/band_fraction.py), the Hilbert–Schmidt fraction of {σ⁰, T^nΦ^jσ⁰} stays between 0.35 and 0.85 for j ≤ 3. It does not tend to 1, so the band pairs are not approximately anticommuting, even at infinite temperature.
Also killed: using the τ-orbit with the ω-weighted inequality. That only reproduces the no-atom statement (UE).

**The tool.** Combine the exact relations from the two-site table with path families whose directions are rotated. For a unit vector (α, β), let P_m := Z_m(αX_{m+1} + βY_{m+1}).
- P_m is a self-adjoint unitary, since (αX + βY)² = 1.
- P_m and P_{m+1} anticommute: the only overlapping factors are (αX + βY)_{m+1} and Z_{m+1}.
- P_m and P_{m'} commute when |m − m'| ≥ 2.
- So ‖Σ_{m<N} P_m‖ = (2/π)N + O(1), by the unique-irrep (open critical TFIM) argument used for |a| ≤ 2/π.
- From the table, ω(P_m) = −a(α + β·cot h).

Hence |a|·|α + β·cot h| ≤ 2/π for every unit (α, β). Maximizing over (α, β) gives |α + β·cot h| = √(1 + cot²h) = 1/|sin h|, so

  **|a| ≤ (2/π)|sin h|**, and by mirror symmetry **|b| ≤ (2/π)|sin h|**, for all h and all invariant states.

**Consequences.**
- Through the table: |ω(Z₀Y₁)|, |ω(Y₀Z₁)| ≤ (2/π)|cos h|, and |ω(Z₀X₁)|, |ω(X₀Z₁)|, |ω(X₀Y₁)|, |ω(Y₀X₁)| ≤ (2/π)|sin h|. This beats 2/π everywhere except at sin h = ±1.
- As h → 0 the whole nearest-neighbour sector (and ω(σ⁰)) goes to 0 like h. At h = π/2 the bound is 2/π, consistent with that Clifford point.

**How to extend.** For any observable A whose (T,τ)-orbit contains elements X_θ whose ω-values are linear in ω(A) with h-dependent coefficients:
1. Embed the X_θ in a path family, or any graph with a unique irrep and a known free-fermion norm.
2. Optimize the rotation angle.
More generally, any free-fermion (Majorana-quadratic) family whose ω-values reduce to (a, b) gives a bound equal to its energy density. With the X-string Jordan–Wigner map, the quadratic set includes X_m, Z_mZ_{m+1}, Y_mY_{m+1}, Z_mY_{m+1} and Y_mZ_{m+1}.
Next, apply T1 to Z₀ and to X₀X₁ using the relations available for them.

## T1 applied to Z₀: no gain (gkc)

**Available relations, with z := ω(Z₀):**
- ω(Y₀) = −z, from τ⁻¹(Z₀) = −Y₀; ω(X₀) = 0 (ray).
- K₀ := τ(Z₀) = −(cY₀ + sX₀)Z₋₁Z₁ and L₀ := τ⁻²(Z₀) = Y₋₁(cZ₀ − sX₀)Y₁, both with value z.
- The single-site direction n·σ has value z(n_z − n_y), at most √2·z, which gives back the old 1/√2 bound.

**Families tried.**
1. {Z_m, K_m}: Z_m anticommutes only with K_m (a perfect matching), and the pairs commute with each other. Norm N√2, so |z| ≤ 1/√2.
2. {−Y_m, L_m}: the same matching structure, same bound.
3. Combining 1 and 2: K_m against −Y_m, L_m against Z_m, and K_m against L_m are all **indefinite**. Each has a (cY + sX) or (cZ − sX) factor against a fixed Pauli on the same site.
4. Rotating the single-site direction n ⟂ (s, c, 0) to make it definite against K_m forces an x-component, which is then indefinite against Z_m ∈ K_{m±1}. Taking p = 0 gives back family 1.
5. Adding zero-valued ray helpers (Y_mY_{m+1}, Z_mZ_{m+1}, X_m) only increases the norm. For the TFIM, e(1, v) ≥ 1 by Jensen.

**Kill:** T1 for Z₀. Every family that mixes different τ-images of Z runs into an indefinite pair at the site where the h-rotation acts. This is the same obstruction as the grid band.
**Constraint:** to improve on 1/2 for Z₀ we need norms of sums containing indefinite pairs. That is a genuine SDP, i.e. the coboundary bootstrap. Its analytic, h-uniform version is the open tool. It is not achievable with twisted-group (Pauli-graph) families.
T1 worked for the two-site sector only because the rotation there acts on one site that no other term in the family touches.

## Reading the collaborator's certificate: structure in h (code/cert_structure_scan.py, W=5, about 1 min)

λ_max(W=5) by h: 0.3 → 0.371, 0.7 → 0.318, 1.1 → 0.305, 1.4 → 0.310.

Pauli content of the optimal coboundary generators A0 and A1:
- **Leading part, h-independent:** single-site Y with weight about −1/(4W) in the bulk (−0.051 at W=5) and −0.065 at the ends. A1 carries the matching edge Y and Z terms. Since τ(Y) = −Z, the coboundary A − U*AU equals −(1/4W)Σ(Y_j + Z_j). This piece only implements the identity ω(Y) = −ω(Z), i.e. the single-site (Z, −Y) rotation behind the old √2-type bounds.
- **Subleading part, h-dependent:** three-site terms Y_{j−1}X_jY_{j+1} and Y_{j−1}Z_jY_{j+1}. These are the components of L_j = τ⁻²(Z_j) = Y_{j−1}(cZ_j − sX_j)Y_{j+1}, with sizes up to about 0.05. They are what pushes λ_max below the single-site value, and their mix of X and Z tracks (c, s).

**Consequence for a closed form.** The certificate is essentially a variational ansatz on the span {Z_j, Y_j, L_j} (plus K_j = τ(Z_j)). That span is not quadratic under any Jordan–Wigner map at generic h: a three-site term is quadratic only if its middle Pauli is the string Pauli, which forces s = 0. So no free-fermion closed form exists. This matches the T1 kill.

**Route to an analytic certificate for all h (next).** Use a local-positivity ansatz.
- Pick a density m_j = pZ_j − qY_j + r·L_j + (coboundary corrections) with ω(m_j) = (p + q + r)z.
- Bound λ_max(Σ m_j) ≤ N·max_block λ_max(block operator) on a 3- to 5-site block.
- The eigenvalues of a 3-site block are those of an 8×8 matrix in (c, s, p, q, r), which can be done by hand with symmetry reductions.
- Optimizing (p, q, r) in closed form gives an explicit function bound(h) < 1/2 for all generic h, including its behaviour near the Clifford points.

## 3-site block ansatz: exact reduction, and it saturates at the old closed form

**Density.** m = pZ₀ − qY₀ + r·L₀ + k·K₀, where
- L₀ = τ⁻²(Z₀) = Y₋₁(cZ₀ − sX₀)Y₁;
- K₀ = τ(Z₀) = −Z₋₁(cY₀ + sX₀)Z₁.

Each term has ω-value z, so ω(m) = (p + q + r + k)z.

**Exact reduction.** Y₋₁Y₁ and Z₋₁Z₁ commute with each other and with everything on site 0, so they can be replaced by simultaneous signs ε, η = ±1. Then m becomes a single-qubit operator v_{εη}·σ₀ with
 v = (−rεs − kηs, −q − kηc, p + rεc), and ‖m‖ = max_{ε,η} |v_{εη}|.

**Closed form (k = 0).**
- ‖m‖² = p² + q² + r² + 2|prc|.
- Maximizing (p + q + r)² / ‖m‖² gives 1ᵀG⁻¹1 = (3 + |c|)/(1 + |c|).
- Hence |z| ≤ √((1 + |cos2h|)/(3 + |cos2h|)). This is exactly the earlier closed form √((1+κ)/(3+κ)).

**Adding K₀ gives no gain.** Numerical optimization over (p, q, r, k) (code/block_ansatz.py) reproduces the same value to 5 digits for h from 0.1 to 1.5. This is a kill.

**Constraint.** The gap from 0.67 (single block) down to about 0.30 (collaborator, W=5) comes entirely from coboundary terms that couple neighbouring blocks (A − τ*Aτ with A on two or more sites). Single-site-centred blocks reduce to one qubit and cannot see them.
**Next.** Use a two-site central block (sites 0, 1) with edge Paulis reduced to signs, so a 4×4 matrix. Include the coboundary of A = Σ_j α·Y_jY_{j+1} + β·Z_jX_{j+1} + …, the lowest two-site generators that appear in A1. Then optimize the 4×4 top eigenvalue analytically.

## Smallest neighbour-coupled certificate (code/block2_coboundary.py, about 1 min)

**Ansatz.** M = Z₂ + Σ_A x_A(A − τ(A)) + Σ_G y_G(G − T(G)), where
- A runs over all two-site Paulis on (2, 3), so τ(A) lives on sites 1–4;
- G runs over all three-site Paulis on (1, 2, 3) (translation gauge);
- the window is 6 sites, and the open-boundary unitary agrees with τ on interior supports.

ω(M) = z for every invariant state. Since λ_max is subadditive, λ_max(Σ_j T^j M) ≤ N·λ_max(M). Hence **z ≤ λ_max(M)** is rigorous at each h. The bound for −z follows from the same construction with −Z₂.

| h | λ_max | single-block closed form |
|---|---|---|
| 0.3 | 0.585 | 0.691 |
| 0.7 | 0.483 | 0.608 |
| 1.1 | 0.460 | 0.665 |
| 1.4 | 0.469 | 0.703 |

- This is the first local certificate below the universal glider bound 1/2. It has support 5 and only two-site generators, at generic h (h ≳ 0.6). Near the Clifford point h = 0 it stays above 1/2, as it must.
- The h = 0.3 value is the optimizer's output; it is consistent with 1/2 being sharp only at h = 0.
- Upgrading to a statement for all h: each certificate has Lipschitz constant ≲ 2·(‖x‖₁ + ‖y‖₁) in h, so a finite h-grid covers compact intervals away from the Clifford points. To be done with certified rounding, exactly as in the collaborator's W=8 script.
- Next: sparsify the optimal (x, y) by thresholding and re-optimizing to find the few generators that carry the bound. If they form an h-covariant pattern, the eigenvalue problem becomes small enough for a closed form.

## Sparsifying the 2-site certificate (h = 1.1, and h = 0.7 for comparison)

λ_max against the number k of kept generators (re-optimized after each cut), at h = 1.1:

| k | 2 | 4 | 6 | 8 | 12 | 20 | all (78) |
|---|---|---|---|---|---|---|---|
| λ_max | 0.708 | 0.639 | 0.634 | 0.614 | 0.512 | 0.463 | 0.460 |

**Structure of the optimum.**
- **Backbone (h-independent):** A on site 2 with Y and Z at about −0.29 each, plus single-site gauge on site 2 (Z at about −0.30, Y at about +0.10). This is the single-site (Z, −Y) rotation again.
- **h-dependent part:** reflection-symmetric two-site A, with XY = YX and XZ = ZX at 0.122 for h = 0.7 and 0.053 for h = 1.1, and YY, ZZ switching on at h = 1.1. Gauge terms come in reflection-antisymmetric pairs (ZXI/−IXZ, ZYI/−IYZ, ZZI/−IZZ).
- Getting below 1/2 needs about 12 or more generators.

**Assessment.**
- Under reflection symmetry about 10 independent parameters remain, and they vary nonlinearly with h. A closed-form bound(h) at this size is not realistic; the optimum is a genuine SDP vertex.
- The realistic rigorous product is a **certified covering**: run the 78-parameter certificate on an h-grid, then use exact Lipschitz control in h (‖∂_h(A − τA)‖ ≤ 2W‖A‖ from ∂_hU = −iUH_Z, as in the collaborator's script). That gives the theorem "|ω(Z₀)| < 1/2 − δ for all h ∈ [h₁, h₂]" for compact intervals away from the Clifford points.
- Each grid point costs about 15 s.

# ROUTE 2 (collaborator's program): FUP (Stage I) + directional-entropy rigidity (Stage II)

## R2.1 The chiral chain has half density
Φ = T⁻¹τ maps A_{[a,b]} into A_{[a−2, b]}: T⁻¹ moves one site left and τ spreads one site each way. With C₀ ⊂ A_{[−1,0]} this gives C_k = Φ^k(C₀) ⊂ A_{[−1−2k, 0]}. So
 𝒞_n := alg(C_0, …, C_{n−1}) ≅ M_{2^n} sits inside A_{[−2n+1, 0]} ≅ M_{2^{2n}}.
The chiral chain carries **one qubit per two sites**. Its relative commutant 𝒟_n := 𝒞_n' ∩ A_{[−2n+1,0]} ≅ M_{2^n} is the other half. This is consistent with the dual-unitary light-cone picture A ≈ 𝒞 ⊗ 𝒟, and it explains why the X₀/Y₀ directions are missing from B₊.

## R2.2 Directional entropy along Φ
Φ acts on 𝒞_ℤ = ⊗_{k∈ℤ}C_k (with C_k for k < 0 inside A_{≥1}) as the bilateral shift. For a Φ-invariant ω, set
 s_Φ(ω) := lim_n S(ω|_{𝒞_n})/n ∈ [0, 1] (bits per chiral qubit).
The limit exists by strong subadditivity, as for any shift-invariant state on a chain.

**Lemma R1 (comparison with ordinary mean entropy).** s_Φ(ω) ≥ 2s(ω) − 1, where s is the mean entropy per site in bits.
*Proof.* A_{[−2n+1,0]} = 𝒞_n ⊗ 𝒟_n. Subadditivity gives S_{2n} ≤ S(ω|𝒞_n) + S(ω|𝒟_n) ≤ S(ω|𝒞_n) + n. Divide by n and let n → ∞. ∎

**Lemma R2 (maximal directional entropy kills the chiral sector).** If s_Φ(ω) = 1, then ω restricted to 𝒞_ℤ is the trace.
- In particular ω(Z₀) = ω(Z̃₀) = 0, and ω(A) = tr(A) for every chiral observable.
- This covers the odd strings, Ỹ₀, Z̃₀Z̃₁, hence a = b = 0, and the whole nearest-neighbour sector via the earlier table.
*Proof.* On a shift-invariant UHF chain, mean entropy log d is attained only by the trace (strict concavity plus subadditivity). ∎

So Stage II can be stated without factoriality:
 **(II-max)** every (T,τ_h)-invariant ω with s_Φ(ω) ≥ s₀ > 0 has s_Φ(ω) = 1, for h ∉ E.
This is the quantum analogue of Rudolph/Host/Einsiedler–Lindenstrauss rigidity: positive entropy in one direction forces full entropy. T supplies the second, transverse direction. It does not preserve 𝒞; it rotates C₀ by 2h via Lemma O / R_h. That is the "non-algebraic" input. At Clifford h this coupling is an F₂-linear map (the algebraic case), and the scars are the analogue of the zero-entropy and algebraic invariant measures.

## R2.3 What Stage I must deliver
- Stage I must give an **entropy lower bound**: s_Φ(ω) ≥ s₀ > 0 for every eigenstate limit, uniformly in L, at Ehrenfest times t ≥ L. Full support alone is not enough. Without it, Stage II sits in the zero-entropy (Furstenberg-type) regime, which is open even classically.
- By Lemma R1, any eigenstate bound s(ω) > 1/2 would already give s_Φ > 0.
- Anantharaman's template: for an eigenstate ψ of U_L, U_L^t ψ = e^{itθ}ψ. So the "partition" generated by the chiral qubits at times 0, …, t has to be compatible with ψ being stationary. An entropic uncertainty principle (Maassen–Uffink type) between 𝒞_n and its image under U^t, with overlap constant c(t) ≤ 2^{−γt} from dual-unitary scrambling, would give S ≥ γt.

**Next concrete step (Stage I, t = 1, 2).** Compute the Maassen–Uffink overlap
 c_t := max |⟨e_i | U^t | f_j⟩|²
between product bases of the chiral qubits and their Φ^t-images inside a finite window, analytically from the gate. Then check whether c_t decays geometrically for generic h. A bound c_t ≤ 2^{−γt} with γ > 0 gives a positive entropy rate, which is the input Stage II needs.

## R2.4 Theorem (Stage I for the chiral Ỹ-process: entropic uncertainty, every invariant state)

**Setup.**
- The Ỹ_k = Φ^k(Ỹ₀) ∈ C_k commute, so ω restricted to alg(Ỹ_k : k ∈ ℤ) is a Φ-shift-invariant probability measure μ_Ỹ on {±1}^ℤ.
- Similarly R_h^{(k)} := sX̃_k + cỸ_k = Φ^k(R_h) defines μ_R.

**Key identity.** T²(Ỹ₁) = R_h (f2d927c), and T commutes with Φ, so
 T²(Ỹ_{k+1}) = Φ^k T²(Ỹ₁) = R_h^{(k)} for all k.
T² is a *-isomorphism taking alg(Ỹ_1, …, Ỹ_n) onto alg(R^{(0)}, …, R^{(n−1)}). With T- and Φ-invariance of ω this gives
 μ_R on C_0, …, C_{n−1} equals μ_Ỹ on C_1, …, C_n, and that equals μ_Ỹ on C_0, …, C_{n−1}.

**Uncertainty.** On each qubit C_k the directions ŷ and (s, c, 0) satisfy cos θ = c. The single-qubit eigenbasis overlap is max|⟨e|f⟩|² = (1 + |c|)/2, and for the product bases on n qubits it is ((1 + |c|)/2)^n. The Maassen–Uffink inequality holds for any state, mixed included:
 H(Ỹ on C_{0..n−1}) + H(R on C_{0..n−1}) ≥ n·log₂(2/(1 + |cos 2h|)).
The two terms are equal, so

 **h(μ_Ỹ) ≥ ½·log₂(2/(1 + |cos 2h|)) > 0 for all h ∉ (π/2)ℤ, for every (T,τ_h)-invariant state.**

- At h = π/4 this is ½ bit per chiral qubit.
- At the Clifford points (cos 2h = ±1) the bound degenerates to 0, which is consistent with the scars.
- It holds for every invariant state, not only eigenstate limits. It is uniform and exact, with no L-dependence.

**Caveat.** This is a lower bound on the *measured* (classical) entropy rate of the Ỹ-process. Since H_meas ≥ S_vN, it does not by itself bound s_Φ(ω) from below.
So Stage II should be run on the **classical** joint system: μ_Ỹ, shift-invariant under Φ, together with the T²-relation that maps the Ỹ-process onto the rotated R-process. Classical positive-entropy rigidity (Rudolph/Host/EL style) is the right tool there. The target is μ_Ỹ = Bernoulli(1/2), which gives ω(Ỹ-strings) = 0, hence a = b = 0 and ω(Z̃₀Z̃₁) = 0.

**Next.**
(i) Find the second relation that closes the classical system. That means T²(X̃₁), or an equivalent, so that the R-process is again expressed through Ỹ- and X̃-processes. This would give a genuine ℤ²-action on a finite-alphabet process, i.e. measurement statistics in two rotated bases.
(ii) Look for an iterated uncertainty bound along T^{2m}: if the T^{2m}-images keep rotating by 2h, the overlap per qubit gives an entropy rate going to 1, provided 2h/π is irrational.

## R2.5 Second relation: T²(X̃₁), and the iterated uncertainty bound

**Computation.** Use Φ(Z_j) = −(cY_{j−1} + sX_{j−1})Z_{j−2}Z_j and Φ(X_j) = −(cX_{j−1} − sY_{j−1})Z_{j−2}Z_j. Then
 X̃₁ = Φ(Z₋₁)Φ(X₀) = −Z₋₃(cX₋₂ − sY₋₂)(cY₋₁ + sX₋₁)Z₀,
 **T²(X̃₁) = −σ⁰ ⊗ W**, where σ⁰ = Z₋₁(cX₀ − sY₀) ∈ C₀ is the Lemma-O direction and W := (cY₁ + sX₁)Z₂ ∈ A_{≥1}.
- Check: the same computation gives Ỹ₁ = Z₋₃(cY₋₂ + sX₋₂), and T²(Ỹ₁) = R_h, as in f2d927c.
- W is a self-adjoint unitary that commutes with C₀. Its value is ω(W) = cω(Y₁Z₂) + sω(X₁Z₂) = −b·cot h (two-site table).

So T² maps the xy-plane of C₁ into the xy-plane of C₀, but **tagged by W**: X̃₁ ↦ −σ⁰W and Ỹ₁ ↦ R_h. The classical system does not close on the chiral qubits alone. The tag W lives in the right half-line.

**Iterating once.** T⁴(Ỹ₂) = T²(R^{(1)}) = cR_h − sσ⁰W. In the sector W = w:
- w = −1: the direction is (sin 4h, cos 4h), i.e. rotated by a further 2h (total 4h from ŷ);
- w = +1: the direction is (0, 1), i.e. **back to ŷ**, with overlap 1 and no uncertainty.

**Kill:** the naive iterated bound with entropy rate → 1. In the W = +1 sector the rotation is undone, so the effective rotation is not 2hm.

**What survives.** A conditional Maassen–Uffink bound, H(A|W) + H(B|W) ≥ Σ_w p_w·log(1/c_w), gains only on the W = −1 sector, with p_− = (1 + b·cot h)/2. Two obstacles:
- Making this multi-qubit requires the tags W^{(k)} = Φ^k(W) to commute with the measured chiral qubits. Φ^k(W) ∈ Φ^k(A_{≥1}) contains C_0, …, C_{k−1}, so this is not automatic.
- The structure is a **skew product**: a chiral process driven by the tag process W^{(k)}. So Stage II has to be a rigidity theorem for a skew product over the tag process, not for a single ℤ²-action on one alphabet.

**Status of route 2.**
- Stage I: a positive measured-entropy rate for μ_Ỹ, every invariant state, every non-Clifford h (R2.4). Proved.
- Stage II: needs positive-entropy rigidity for the skew product (μ_Ỹ, tags W, T²-rotation by ±2h). Open. This is where the collaborator's "asymptotic leg independence ι(ω) = 0" plausibly enters: independence of the chiral leg from the tag leg would collapse the skew product to a pure rotation, and then the iterated bound goes through.

## R2.6 Exact form of T² on a chiral qubit: a W-controlled twisted rotation

**Third relation.** Z̃₁ = Φ(Z₀) = −(cY₋₁ + sX₋₁)Z₋₂Z₀, so
 T²(Z̃₁) = −(cY₁ + sX₁)Z₀Z₂ = **−Z̃₀ ⊗ W**.

So T² restricted to C₁ is
 X̃₁ ↦ −σ⁰W, Ỹ₁ ↦ R_h, Z̃₁ ↦ −Z̃₀W,
where (σ⁰, R_h) is the C₀ frame rotated by 2h about Z̃₀, and W ∈ π(C₀)' is a ±1 unitary.

**Structure.** T²|_{C₁} = Ad(K_W) ∘ ρ_{2h} ∘ (C₁ → C₀). Here:
- ρ_{2h} is a rotation by 2h about Z̃;
- K_W := ½(1 + W) + ½(1 − W)·Ỹ₀ is a **controlled-Ỹ gate with control W**. In the sector W = −1 it flips X̃ and Z̃; in W = +1 it does nothing.

The signs are absorbed into the frame convention. Check: Ad K_W sends X̃ ↦ X̃W, Z̃ ↦ Z̃W, Ỹ ↦ Ỹ.
So the transverse ℤ-action T² on the chiral chain is a **skew product**: a rotation by 2h on each chiral qubit, twisted by a ±1 cocycle W^{(k)}.

**What the tag is.** From the third relation, W = −Z̃₀·T²(Z̃₁). So
 ω(W) = −ω(Z̃₀ T²Φ(Z₀)).
The tag is the correlation between the Z-glider and its own T²-image. Hence "leg independence" (the chiral leg independent of the tag leg, the collaborator's ι(ω) = 0) is a decorrelation statement for the Z̃-process against its T²-translate. It is a weak form of the same trivial-tail / Z₀ statement as route 1.

**Precise Stage II target.** Let μ be the joint law of (Ỹ_k, W^{(k)}) (measured process). Show:
 (positive entropy of μ_Ỹ, proved in R2.4) + (skew-product invariance under T² with rotation 2h ∉ πℚ) ⇒ μ_Ỹ is Bernoulli(½).
Classical analogue: rigidity of invariant measures for a ℤ²-action of the form (Bernoulli shift) × (circle rotation twisted by a ±1 cocycle). For an irrational angle and a cocycle that is not a coboundary, positive-entropy rigidity results exist in the abelian setting (Rudolph–Host type). The non-commutative issue is that X̃ and Ỹ cannot be measured jointly.

**Concrete next lemma (direction fixed).** We want the twist to be removable. So the goal is to show that W **is** a coboundary in ω-measure, or that it asymptotically decouples, which is exactly ι(ω) = 0. If W is a coboundary, W^{(k)} = f_k f_{k+1} with f_k in the chiral algebra, then conjugating by ⊗f_k would remove the twist. The iterated uncertainty bound would then give entropy → 1, hence a = b = ω(Z₀) = 0.

## R2.7 The tag is the second light-cone leg, and the angle performs a random walk

**Identification.** T²Φ = T·τ = Φ₊, the other light-cone shift. So the third relation reads
 T²(Z̃₁) = Φ₊(Z₀), i.e. **W = −Z₀·Φ₊(Z₀)**.
- The "twist" is not a defect of the chiral chain. It records that T²(C₁) = alg(R_h, σ⁰W, Z̃₀W) is a different qubit algebra from C₀. The two share exactly one axis, R_h. The other axes carry a Φ₊-leg factor.
- So the tags W^{(k)} = Φ^k(W) = −Z̃_k·Φ^kΦ₊(Z₀) are built from the **anti-chiral leg** (Φ₊-orbit of Z₀).
- Kill: "W is an algebraic coboundary along the chain". It is a coboundary only along Φ₊, which does not untwist the Φ-chain.
- This makes the collaborator's legs concrete: **leg 1 = Φ-chain (chiral)** and **leg 2 = Φ₊-chain (anti-chiral)**. ι(ω) = 0 means the two legs asymptotically factorize in ω.

**Angle walk.** Write ε_j := W-sector signs along the T²-iteration. In the sector with signs (ε_1, …, ε_m), the T^{2m}-image of Ỹ is the C₀-direction at angle θ_m = 2h·Σ_j ε'_j, with ε'_j = ±1 determined by the ε's. (Each W = −1 step conjugates by Ỹ, which reverses the sense of rotation about Z̃.) The m = 2 check matches R2.5: one sector gives 4h, the other gives 0.

Under ι(ω) = 0, the signs become asymptotically independent of the chiral leg. θ_m is then a ±2h walk on the circle, and its lattice 2hℤ mod 2π is dense when h/π ∉ ℚ. The Maassen–Uffink bound then holds against a dense set of rotated bases, all with the same statistics as Ỹ (by T-invariance). This gives a multi-basis uncertainty bound. The per-qubit entropy constant from a full great circle of bases is strictly below 1 bit, so this alone still does **not** give Bernoulli(½). It does give an h-independent lower bound on the measured entropy rate, uniform as h moves away from πℚ.

**Remaining for route 2.**
(A) **Leg independence** ι(ω) = 0. This is asymptotic factorization of the Φ- and Φ₊-legs in every invariant state. It is a weak (two-leg) cousin of the trivial-tail statement. At infinite temperature it holds by dual-unitarity; for general ω it is open.
(B) **Rigidity**: a quantum (non-jointly-measurable) version of positive-entropy rigidity for the ℤ²-action (Φ-shift, T² skew rotation). Its conclusion is that the measured entropy must be maximal.
Both are genuine new theorems. Stage I is the only part of route 2 that is now proved.

## Referee: collaborator's 9fe7e11 (chiral_odd_witness_and_pi4_instability)

Script: all checks pass (run here, under 100 s).

**Theorem 1 (odd-n_XZ witness).** Correct.
- Step 1 is fine: Ỹ_k ∈ A_{≤−1} and Z̃_k, X̃_k ∈ A_{≤−1} ⊗ Z₀ for k ≥ 1. Φ preserves A_{≤−1}, since the right edge never moves.
- Step 2 is fine: Φ^{-t}(X₀) = Y₀W_t, and C_k ⊂ A_{≤0} commutes with W_t.
- It strictly extends our Lemma Q / odd-Z̃ theorem, from Z̃-strings to all strings with an odd number of X̃ or Z̃ factors. It is consistent with our even-string no-go.
- Part 3 agrees with our R2.5 formula for T²(X̃₁).

**Corollary 1.** Correct.
- Its hypothesis is "T₊ central in π_ω(A)''". This is a different packaging of our "factor on B₊" hypothesis. Both close the argument, because Q_P lies in T₊ ∩ π(B₊)' and anticommutes with π(X₀).
- It gives a = 0 directly via X̃₀ = Z₋₁X₀ (n_XZ = 1). Our relation ω(Ỹ₀) = cot h·ω(X̃₀) then yields Ỹ₀, Z̃₀Z̃₁ = 0 as well, and the mirror gives b = 0.
- It matches our 2-site table (8 of 9, with X₀X₁ left over).

**Theorem 2 (O(ε²) drift at h = π/4).** The expansion is correct:
- τ_{h+ε} = Ad(e^{iεΣZ})∘τ_h;
- the ordering H^{(k)} = τ^k(ΣZ) is right;
- the second-order bookkeeping −2Σ_{cosets}(Ση)² is right.

One gap to fix: the sign η is well defined only when gR is Hermitian, i.e. [g, R] = 0. Two N_T-elements in the same S-coset can anticommute (P_iP_j = ±i g). Such a pair contributes 0, but the formula assigns it η_iη_j. Fix: partition each coset into commuting classes, or prove that anticommuting pairs never occur in N_T. The statevector match (T ≤ 8) supports the table, but T = 10 and 12 have no independent check.

Minor: T is used both for the shift and for the number of time steps.

**Scope.** As the author states, Theorem 2 rules out persistence of the unperturbed π/4 scar, not perturbed or non-perturbative invariant states.

## R2.8 The two leg gliders commute, and leg independence equals light-cone Cesàro decorrelation of Z

Notation: Q₊ := Cesàro WOT-lim Φ₊^s(Z₀), the mirror glider; Z̃⁻_s := Φ₊^s(Z₀).

**Lemma S1.** [Φ^t(Z₀), T^k Φ₊^s(Z₀)] = 0 for all t, s ≥ 0 and k ≥ 0. Hence [Q₋, T^kQ₊] = 0 for k ≥ 0.
*Proof.*
- By 9fe7e11 Step 1, Z̃_t = A_t ⊗ Z₀ with A_t ∈ A_{≤−1}.
- By its mirror image, Z̃⁻_s = Z₀ ⊗ B_s with B_s ∈ A_{≥1}.
- k = 0: the two operators overlap only at site 0, both as Z₀, so they commute.
- k ≥ 1: T^kZ̃⁻_s ∈ A_{≥1}, which commutes with A_t ⊗ Z₀ ⊂ A_{≤0}.
- The WOT limits inherit the commutation. ∎

For k = −1, −2 the commutation was also checked exactly (code/leg_signs.py) for t, s ≤ 3, but it is not proved. Note also that T^kQ₋ commute among themselves: |k| ≥ 2 by Lemma N, and k = ±1 because the product is 0.
**Consequence:** {T^kQ₋, T^kQ₊} is an essentially commuting family, with adjacent products zero within each leg. There is no new orthogonality between the legs (kill: a leg-version of glider orthogonality).

**Lemma S2 (formula for leg correlation).** Φ^{−t}Φ₊^s = T^{t+s}τ^{s−t}. So
 ω(Φ^t(Z₀)Φ₊^s(Z₀)) = ω(Z₀ · T^{t+s}τ^{s−t}(Z₀)),
and therefore
 ⟨Ω, Q₋Q₊Ω⟩ = lim (double Cesàro over t, s) of C(a, b), where C(a, b) := ω(Z₀ T^a τ^b Z₀), a = t + s, b = s − t.
The average runs over the **interior of the forward light cone** |b| ≤ a. In particular, t = s gives the pure spatial correlation ω(Z₀ Z_{2t}).

**So leg independence for Z amounts to**
 ⟨Q₋Q₊⟩ = z²  ⇔  the light-cone Cesàro mean of the spacetime Z–Z correlation C(a, b) equals z².
This is a **two-point** mixing statement. It is strictly weaker than trivial tail (UE), which needs all multipoint tail events.
At infinite temperature it holds: dual-unitarity makes C(a, b) = 0 off the light-cone edges, and the edge values decay for ergodic h (Bertini–Kos–Prosen).

**Candidate attack on S2.** Use the glider structure to show z² ≤ ⟨Q₋Q₊⟩ ≤ something. Combined with the entropy bound R2.4 and the uncertainty on (Ỹ, R_h), the hope is to force z = 0 whenever the two-point light-cone mean factorizes. Open.

## R2.9 First, a kill: leg independence alone cannot force z = 0
Classical model: random variables q_k, p_k ∈ {0, 1} with q_k q_{k+1} = 0 and p_k p_{k+1} = 0, the two legs independent, and z = P(q = 1) ≤ 1/2. It satisfies every constraint listed in R2.8: commuting legs, adjacent products zero, ⟨Q₋Q₊⟩ = z². So any proof of z = 0 needs h-dependent input.

## R2.10 Theorem (the Z-glider process is the integral of the Ỹ-process)

**Identity.** From f2d927c, Ỹ₁ = −T⁻¹(Z̃₀Z̃₁). Applying Φ^k, which commutes with T:
 Z̃_k Z̃_{k+1} = −T(Ỹ_{k+1}) for all k ≥ 0.
All Z̃'s commute, so multiplying telescopically:
 **Z̃₀ Z̃_k = (−1)^k · T(Ỹ₁Ỹ₂⋯Ỹ_k).**
Hence, using T- and Φ-invariance,
 g(k) := ω(Z̃₀Z̃_k) = (−1)^k · ω(Ỹ₀Ỹ₁⋯Ỹ_{k−1}).
In words: the classical Z-glider process ζ_k = Z̃_k has domain walls ζ_kζ_{k+1}, and these are distributed exactly as the chiral Ỹ-process μ_Ỹ (up to the sign −1 and the T-transport).

**Corollary 1 (positive entropy of the Z-glider process).** The Ỹ-process is a factor of the ζ-process (it is the domain walls). So, by R2.4, for h ∉ (π/2)ℤ and every invariant state,
 h(ζ) ≥ h(μ_Ỹ) ≥ ½·log₂(2/(1 + |cos 2h|)) > 0.

**Corollary 2 (Z₀ reduced to the Ỹ-process alone).** Let C_N = N⁻¹Σ_{t<N} π(Z̃_t). Then:
- ‖C_NΩ‖² = N⁻²Σ_{j,k} g(|j − k|);
- Q₋ is the WOT limit of C_N, and weak lower semicontinuity gives ‖Q₋Ω‖ ≤ liminf‖C_NΩ‖;
- z = ⟨Ω, Q₋Ω⟩.

Together:
 **|ω(Z₀)|² ≤ liminf_N Fejér_N[ (−1)^k · E_{μ_Ỹ}(y₀y₁⋯y_{k−1}) ].**

So the Z₀ wall is implied by a statement about **one classical stationary ±1 process**, μ_Ỹ: the Fejér (Cesàro) means of the alternating block products (−1)^k E[y₀⋯y_{k−1}] go to 0. Equivalently, the "integrated" process ζ has no spectral atom at 0.
- If μ_Ỹ is Bernoulli(½) (the Stage II target), then E[y₀⋯y_{k−1}] = 0 for k ≥ 1, and z = 0 follows immediately.
- Much less suffices: Cesàro decay of the block products is enough. Neither the full Bernoulli property nor leg independence is needed.
- Consistency check: at the h = 0 scar, z = 1/2 ≠ 0, so there the block products must fail to decay. Since cos 2h = 1, R2.4 gives no entropy there, so this is consistent.

**New single target (replaces Stage II for Z₀).** For h ∉ E and every (T,τ_h)-invariant ω:
 Fejér_N[(−1)^k E_{μ_Ỹ}(y₀⋯y_{k−1})] → 0.
Available constraints on μ_Ỹ:
 (i) positive entropy (R2.4);
 (ii) the law of Ỹ equals the law of R_h = sX̃ + cỸ under T² (so mixed X̃/Ỹ strings are constrained);
 (iii) the odd-n_XZ witness theorem (9fe7e11) for the X̃ parts.

## R2.11 Attacking the Ỹ-block target: the system does not close on μ_Ỹ alone (gkc)

Write B_k := ω(Ỹ₀⋯Ỹ_{k−1}).

**1. T²-relation on strings.** B_k = ω(R₀⋯R_{k−1}) = Σ_{S⊂[k]} s^{|S|}c^{k−|S|}·ω(X̃_S Ỹ_{[k]∖S}).
- The |S| = 0 term gives (1 − c^k)B_k = Σ_{|S|≥1}(…).
- New unknowns appear: the mixed X̃/Ỹ strings. Their own T²-relations bring in T²(X̃₁) = −σ⁰W, which carries the anti-chiral tags W^{(j)}.
- So the closed system is the joint (chiral, tag) process. That is exactly the skew product of R2.6.
- **Kill:** closing on μ_Ỹ alone.

**2. Norm bound on ½(Ỹ_{[k]} + R_{[k]}).** Here ỸR = c − isZ̃ on each qubit, so the product of the two strings is ⊗_j e^{−iφZ̃_j}, with φ = 2h. Then
 ‖Ỹ_{[k]} + R_{[k]}‖² = 2 + 2·max_m |cos(φ(k − 2m))| = 4 for k even (take m = k/2).
- Kill: the bound is trivial.

**3. Under the factoriality hypothesis (9fe7e11, Cor. 1),** strings with an odd number of X̃ factors vanish, so only even |S| survive in item 1:
 (1 − c^k)B_k = Σ_{|S| even, ≥2} s^{|S|}c^{k−|S|}·ω(X̃_S Ỹ_{S^c}).
- This is still not closed. It is consistent with B_k ≠ 0 unless further even-string control is added.

**4. Glider form.** T²(Q₋) = −Cesàro-lim Z̃_t W^{(t)}, with W^{(t)} = Φ^t(W). If the tags W^{(t)} have a Cesàro tail value w that is independent of Z̃_t (this is leg independence), then T²(Q₋) = −w·Q₋.
- Since ⟨T²Q₋⟩ = ⟨Q₋⟩ = z, either w = −1 or z = 0.
- Now w is the Cesàro tail of W = (cY₁ + sX₁)Z₂, a non-chiral two-site observable, with ω(W) = −b·cot h. And w = −1 would mean ⟨W⟩ = −1 in the tail, i.e. b·cot h = 1.
- But T1 gives |b| ≤ (2/π)|sin h|, so |b·cot h| ≤ (2/π)|cos h| < 1. **So w ≠ −1.**
- **Hence: leg independence (tail form) together with T1 implies z = 0, for every h.** At the Clifford point h = 0, leg independence must therefore fail for the scar.

**Conditional theorem (R2.11).** Suppose that for an invariant ω and h ∉ (π/2)ℤ two things hold:
 (a) Cesàro W^{(t)} → w·1 (WOT), i.e. the tag tail is scalar;
 (b) Cesàro Z̃_tW^{(t)} → w·Q₋ (WOT), i.e. it factorizes against the Z-glider. Then ω(Z₀) = 0.
*Proof.*
- ⟨Ω, T²(Q₋)Ω⟩ = z by T-invariance.
- The left side equals −wz.
- By (a) and Φ-invariance, w = Cesàro ⟨W^{(t)}⟩ = ⟨W⟩ = −b·cot h. (Hypothesis (a) is needed for this step; (b) alone does not identify w.)
- T1 gives |w| ≤ (2/π)|cos h| < 1, so w ≠ −1.
- Hence z(1 + w) = 0 forces z = 0. ∎

This is the sharpest form of route 2 so far. **ι(ω) = 0, in the specific sense "the tag tail factorizes against the Z-glider", implies strong ETH for Z₀.** The hypothesis is one WOT-factorization statement about the pair (Z̃_t, W^{(t)}).

## R2.12 Making R2.11 unconditional: what reduces to what

**Reduction 1 (hypothesis (b) is tautological).** Φ^t(W) = −Z̃_t·Φ^tΦ₊(Z₀), so Z̃_tW^{(t)} = −Φ^t(Φ₊(Z₀)) = −Φ^{t−1}(T²Z̃₁) = −T²Z̃_{t−1}·(…), and
 Cesàro Z̃_tW^{(t)} = −T²(Q₋).
So hypothesis (b) of R2.11 is exactly the statement T²(Q₋) = λQ₋ with λ = −w.
Since U_T fixes Ω and is unitary, ‖T²(Q₋)Ω‖ = ‖Q₋Ω‖. Hence λ ∈ {±1}, or Q₋Ω = 0.
- λ = −1 gives z = −z, so z = 0.
- λ = +1 means Q₋ is T²-invariant. That is the scar scenario, and the T1 bound excludes it at generic h via w = −λ = −1.
The content of R2.11 is therefore **"T²Q₋ ∝ Q₋"**: the glider field is an eigen-operator of the two-site shift. This is a rigidity statement for the glider field.

**Lemma U (no-fluctuation ⇒ z = 0, unconditional).** If Q₋Ω ∈ ℂΩ, then ω(Z₀) = 0.
*Proof.* Write Q₋Ω = zΩ.
- Fix n ≥ 1 and set B := Φ^n(W_n) ∈ B₊ (f2d927c Thm 3.1), so that π(X₀)π(B) = π(Φ^n(Y₀)). Let v := π(B*)Ω.
- Q₋ commutes with π(B), so Q₋v = zv.
- ⟨Ω, X₀v⟩ = ω(X₀B*) = ω(Φ^n Y₀) = ω(Y₀) = −z.
- Computing ⟨Ω, X₀Q₋v⟩ directly gives z·(−z) = −z².
- Computing it with {X₀, Q₋} = 0 gives −⟨Q₋Ω, X₀v⟩ = −z·(−z) = +z².
- So z² = 0. ∎

**General identity (no hypothesis).** Write Q₋Ω = zΩ + ξ with ξ ⊥ Ω and repeat the computation. Cesàro-averaging over n, with Φ^n(Y₀) → −T⁻¹(Q₋) weakly, gives
 2z² = −2Re⟨T⁻¹(Q₋)Ω, ξ⟩.
Glider orthogonality gives ⟨T⁻¹Q₋Ω, Q₋Ω⟩ = 0, so the right side equals 2z². The identity is consistent, but it carries no new information.

**Consequences.**
- z ≠ 0 forces the glider to **fluctuate**: ‖Q₋Ω‖² = ⟨Q₋²⟩ > z². By R2.10, ⟨Q₋²⟩ ≤ Fejér-lim g(k), the Ỹ-block products.
- For an **extremal** invariant ω, the (T,τ)-action is asymptotically abelian in the T-direction (Lieb–Robinson), so the jointly invariant vectors are ℂΩ. Hence Q₋Ω ∈ ℂΩ ⇔ Q₋Ω is T-invariant ⇔ ψ₁ = ψ₀ in R2.9's notation, which glider orthogonality forbids unless ψ₀ = 0.
- So for extremal ω with z ≠ 0, the T-orbit ψ_k = T^kQ₋Ω is non-constant, has adjacent members orthogonal, and has invariant part exactly zΩ.

**What UE needs, in its sharpest form so far.** For extremal invariant ω and h ∉ E:
 the T-action on the Φ-invariant subspace span{ψ_k} has **no invariant vector other than multiples of Ω**,
 and the component of ψ₀ along Ω vanishes.
Lemma U shows that the first condition alone, applied to the single vector ψ₀ (no fluctuation), already gives z = 0. What remains is to rule out fluctuating gliders. A fluctuating glider is a nontrivial Φ-invariant, non-T-invariant observable in the GNS space of an extremal state, i.e. a "Φ-ergodic-decomposition" component. So the target is **ergodicity of Φ alone** (not just of the ℤ² action) for extremal (T,τ)-invariant states. That is a single-automorphism statement and the concrete form of the UE core.

## R2.13 Attacking Φ-ergodicity: the obstruction, and the closest literature

**Why the standard argument fails.**
- "Ergodic ℤ²-action + asymptotic abelianness ⇒ each direction ergodic" needs asymptotic abelianness along Φ. Φ is **not** asymptotically abelian. Φ(A_{[a,b]}) ⊂ A_{[a−2,b]}, so the right edge is pinned, and Φ^t(Z₀) = A_t ⊗ Z₀ never commutes away from X₀.
- The pinned edge is exactly what produces the gliders. So Φ-ergodicity is not a soft consequence; it must use the dynamics at the light-cone edge.
- Kill: soft ergodic-theory route.
- Classical sanity check: an ergodic ℤ²-action can have a non-ergodic generator (for example a rotation × identity). The statement is model-specific.

**Literature: Ampelogiannis–Doyon, arXiv:2112.12730.** For factor invariant states of short-range quantum lattice dynamics, averages along spacetime rays of **almost every speed** inside the Lieb–Robinson cone converge (SOT) to ω(A)·1. Outside the cone the conclusion comes from asymptotic abelianness.
- Their "almost every speed" leaves out a null set of speeds. For a dual-unitary circuit the LR cone is the exact light cone, and Φ (speed exactly 1, the edge) is the ray their result does not cover.
- Our problem is precisely **edge-ray ergodicity**: SOT-convergence of Cesàro averages along the exact light-cone edge for factor or extremal states.

**What the interior result gives us.** Assume an A–D-type theorem for this QCA (discrete time, exact cone).
- Then for a.e. interior speed v, ray averages of Z₀ → z·1 (SOT).
- The 2D Cesàro average over the sector between the edge ray and the spatial axis, i.e. avg_k T^k(Q₋), is an average over interior speeds, so it → z·1. (Interchanging limits needs uniformity; plausible by dominated convergence of SOT on bounded sets.)
- This only gives avg_k ψ_k = zΩ, which is consistent and adds nothing new. The edge carries the information, and interior ergodicity does not reach it.

**Concrete new-math target (E).** For extremal (T,τ_h)-invariant ω and h ∉ E:
 N⁻¹Σ_t π(Φ^t(Z₀))Ω → zΩ in norm (edge-ray mean ergodic convergence for the one vector Z₀Ω).
By Lemma U, (E) gives z = 0.

The specific structure available at the edge, beyond A–D:
 (1) The edge dynamics on the chiral chain is a pure shift (f2d927c).
 (2) The transverse T² acts on each chiral qubit as a 2h-rotation twisted by the anti-chiral tag (R2.6).
 (3) The Ỹ edge process has positive entropy (R2.4).
An edge version of A–D would have to use (2): the edge is ergodic because T² keeps rotating the edge qubit by an irrational angle. At the Clifford points that fails (the rotation is a Pauli permutation), and the scars survive.

## R2.14 What carries over from Ampelogiannis–Doyon (2112.12730)

**Their mechanism.**
- Mean ergodic theorem: a ray average equals the projection P_v onto the invariant subspace for that spacetime direction.
- Space-like ergodicity for factor states, from asymptotic abelianness: P = |Ω⟩⟨Ω| outside the cone.
- Their Lemma 5.2: the invariant subspaces of different directions, with Ω removed, are mutually orthogonal.
- Separability then gives at most countably many exceptional speeds.

For our QCA all directions are lattice directions, so "almost every" carries no information about one fixed direction such as the edge Φ.

**What does transfer: cross-direction orthogonality.**

**Theorem L (two-point leg independence, unconditional for factor states).** Let ω be a (T,τ_h)-invariant factor state. Then ⟨Ω, Q₋Q₊Ω⟩ = ω(Z₀)².
*Proof.*
- U_Φ and U_{Φ₊} commute, so P_Φ P_{Φ₊} is the projection onto vectors invariant under G' = ⟨Φ, Φ₊⟩, which has index 2 in ℤ².
- A G'-invariant vector ξ satisfies U_{T²}ξ = ξ, since T² = Φ₊Φ⁻¹ ∈ G'.
- For a factor state, T² is asymptotically abelian, which gives space-like clustering (A–D Thms 4.2–4.3, whose proof goes through verbatim for a QCA with strict light cone). Hence H_{T²} = ℂΩ, and so P_ΦP_{Φ₊} = |Ω⟩⟨Ω|.
- Q₋Ω ∈ H_Φ and Q₊Ω ∈ H_{Φ₊}. Q₋ and Q₊ are self-adjoint and commute (Lemma S1).
- Therefore ⟨Q₋Q₊⟩ = ⟨Q₋Ω, P_ΦP_{Φ₊}Q₊Ω⟩ = z·z. ∎

By Lemma S2 this is the light-cone Cesàro decorrelation of Z–Z, now **proved** for factor invariant states. As R2.9 showed, it does not by itself force z = 0.

**Strategy now available: the orthogonality trick for z = 0.** Generalize Lemma U. For any unitary B with [Q₋, B] = 0, write Q₋Ω = zΩ + ξ with ξ ∈ H_Φ ⊖ ℂΩ. Computing ⟨Ω, X₀Q₋B*Ω⟩ in two ways gives
 2z·ω(X₀B*) = −⟨BX₀Ω, ξ⟩* − ⟨ξ, X₀B*Ω⟩.
Now take a sequence B_n of such unitaries for which the vectors X₀B_n*Ω Cesàro-converge into H_v ⊖ ℂΩ for a **different** direction v ≠ Φ (for example Φ₊, or an interior ray). Then the ξ-terms vanish by cross-direction orthogonality, and
 **z·lim ω(X₀B_n*) = 0.**
If additionally ω(X₀B_n*) → c·z with c ≠ 0, then z = 0.
- Lemma U used B_n = Φ^n(W_n), for which X₀B_n* = Φ^n(Y₀) averages back into H_Φ (the same direction). That is exactly why it became a tautology.
- The new math needed is a **wedge unitary B ∈ B₊ (so [Q₋, B] = 0) whose product X₀B* evolves along a direction other than the edge Φ**, with ω(X₀B*) ∝ z.
- Candidate sources: the mirror backward factorization X₀ = Φ₊^n(Y₀)·Φ₊^n(W'_n) with W'_n ∈ A_{≤−1}. Its tail lies in the mirror wedge, not B₊, so [Q₋, ·] must be checked. Alternatively, products of chiral and A_{≥1} elements that realise τ^m-orbits of Y₀ (time direction, v = 0).
**Refinement of the trick (sharp criterion).** The ξ-terms see only the projection P_Φ(X₀B*Ω), i.e. the Φ-glider of A := X₀B*. So:
 2z·ω(A) = −2Re⟨ξ, (P_Φ − |Ω⟩⟨Ω|)AΩ⟩ for every A ∈ X₀·U(B₊).
(Here B ranges over unitaries in B₊, so it commutes with Q₋.)
- **Criterion:** if some A = X₀B*, with B ∈ B₊ unitary, has a **trivial Φ-glider** (P_ΦAΩ = ω(A)Ω) and ω(A) ∝ z with a nonzero constant, then z = 0.
- Checked candidates:
  - A = Y₀ (B* = iZ₀): the glider is −T⁻¹Q₋, nontrivial. Tautology.
  - A = X₀ (B = 1): trivial glider (X-ray), but ω = 0. No information.
  - A = X₀Y₁, X₀Z₁, X₀X₁ (B* ∈ A_{≥1}): ω = a, −b, x, none of them ∝ z. They give |z·a| ≤ ‖ξ‖·‖glider(X₀Y₁)Ω‖ and similar, which tie the two-site sector to the glider norms.
- Anticommuting B gives no information. Checked: the z-terms cancel identically.

**Caveat on Theorem L.** It uses A–D's space-like clustering for factor states, adapted to a QCA with a strict light cone. The adaptation is routine (Lieb–Robinson is exact here), but I have not written it out.

## R2.15 Building the missing observable A = X₀B* (trivial Φ-glider, ω(A) ∝ z): gkc round

1. **Rays.** A ray A has a trivial glider (‖Cesàro‖ ≤ N^{−1/2}), but then ω(A) = 0 automatically. If ω(A) = cz with c ≠ 0, this would be the ray method itself.
   The odd-sector rays are only X₀ (and ZZ, YY in the even sector). Linear combinations with a Z-component have glider Q₋ ≠ 0.
   Kill.
2. **Far-translated products** A_n = Y₀·T^n(C), C ∈ A_{≥1} (so B_n* = iZ₀T^n(C) ∈ B₊).
   - Space-like clustering (factor state) gives ω(A_n) → −z·ω(C).
   - But P_Φ(A_nΩ) → P_Φ(Y₀Ω)·ω(C) = −ω(C)·T⁻¹Q₋Ω. That is the Y₀ tautology scaled by ω(C).
   Kill.
3. **Spectral unitaries of Q₋** (B = 2P − 1, with P a spectral projection of the central Q₋ ∈ π(B₊)'').
   - X₀PX₀ = P', the reflected projection. But ω(X₀PX₀) ≠ ω(P') in general, since ω is not X₀-invariant.
   - What we do get: supp Q₋ ⊥ T(supp Q₋). Hence ω(supp Q₋) ≤ ½, which is the old bound again.
   Kill.
4. **Symmetry route.** Look for an (anti)automorphism θ with θ(Z₀) = −Z₀ that maps (T,τ_h)-invariant states to (T,τ_h)-invariant states.
   - The global flip ΠX sends τ_h to τ_{−h}.
   - Reflection R fixes Z₀.
   - Time reversal (complex conjugation together with τ ↦ τ⁻¹) fixes Z₀ up to an h-dependent relabelling.
   - None of these flips Z₀ at fixed h, and even if one did, it would only give ω∘θ invariant, not ω = ω∘θ.
   Kill.

**Constraint (sharp).** Every choice of B ∈ B₊ found so far makes P_Φ(X₀B*Ω) lie in span{T⁻¹Q₋Ω, Ω} up to scalars. Equivalently, the odd-sector Φ-invariant vectors that we can reach are generated by the single glider T⁻¹Q₋.
So the missing object is equivalent to showing that **the odd-sector Φ-invariant subspace is orthogonal to T⁻¹Q₋Ω**, i.e. ⟨Q₋, T⁻¹Q₋⟩-type overlaps vanish beyond what orthogonality already gives. This is the edge-ray rank problem (E) again. It is not reducible further with the present tools.

**Status.** The new math needed is an **edge-ray mean ergodic theorem for dual-unitary QCAs** (an extension of A–D to the exact light-cone edge). Every concrete construction attempted reduces to it.

## R2.16 Attacking (E) head on: central decomposition and the X₀-flip symmetry

**Lemma V1 (the chain tail is central).** Let 𝒯_C := ∩_n π(alg(C_k : k ≥ n))''. Then 𝒯_C ⊂ 𝒵(π(B₊)'').
*Proof.*
- Each C_k with k ≥ 0 lies in A_{≤0}, so it commutes with A_{≥1}.
- A tail element commutes with C_0, …, C_{n−1} for every n.
- Φ^n(A_{≥1}) = C_{n−1} ⊗ ⋯ ⊗ C_0 ⊗ A_{≥1}, so the tail element commutes with all of B₊. ∎

Every Φ-glider of a chiral observable lies in 𝒯_C. So in the central decomposition ω|_{B₊} = ∫ω_ξ dμ(ξ), each fibre has trivial tail, and the glider is a scalar q(ξ) on it. Hence z = ∫q dμ.

**Lemma V2 (X₀ normalizes the wedge).** Ad X₀ maps B₊ onto B₊.
*Proof.* Write X₀ = Φ^n(Y₀W_n), with W_n ∈ A_{≥1}. For A ∈ A_{≥1}:
- X₀Φ^n(A)X₀ = Φ^n(Y₀W_nAW_n*Y₀);
- Y₀ commutes with A_{≥1}, so this equals Φ^n(W_nAW_n*) ∈ Φ^n(A_{≥1}). ∎

So α := Ad X₀ is an automorphism of π(B₊)'' and permutes the central fibres. On gliders it acts by α(Q_P) = (−1)^{n_XZ(P)}Q_P (9fe7e11, Theorem 1). In particular q ∘ α = −q.

**Reformulation of (E).**
 ω(Z₀) = ∫q dμ, and ∫q d(α_*μ) = −ω(Z₀).
So **z = 0 ⇔ ∫q dμ = ∫q d(α_*μ)**. A sufficient condition is that the central measure μ of ω|_{B₊} is invariant under the X₀-flip α.

**What fails.** Computing ω(X₀cX₀) for central c through the backward factorization gives back −ω(c), which is just α(c) = −c. Tautology; kill.
The X₀-symmetry of μ is not a consequence of invariance. It is exactly the content of (E).

**At the Clifford scar (h = 0).** μ is concentrated on fibres with q = +½, and α_*μ on fibres with q = −½. These are distinct, and both are invariant states (ω and ω∘Ad X₀ restricted to B₊). So at h = 0, ω∘Ad X₀ cannot be extended to a (T,τ)-invariant state equal to ω. The mechanism that must work at generic h is this: the transverse T² rotation (R2.6) mixes the fibres q and −q. A Ỹ-flip conjugation enters through the tag W, as K_W = controlled-Ỹ, and a Ỹ-flip conjugation reverses the sign of Z̃.
**Concrete next lemma.** Show that the tag-controlled Ỹ in T² acts on the central fibres as α on the W = −1 sector. Then T²-invariance of ω would give μ = p·μ + (1 − p)·α_*μ, where p = P(W = +1) < 1 by T1. That forces μ = α_*μ, and hence z = 0.

## R2.17 Theorem L made fully rigorous (no A–D needed), plus the k-shifted family

**Theorem L′.** Let ω be a (T,τ_h)-invariant **factor** state, h arbitrary. Then for every k ∈ ℤ,
 ⟨Ω, Q₋·T^k(Q₊)Ω⟩ = ω(Z₀)².
For k ≥ 0 this is ⟨Q₋T^kQ₊⟩ = z² with the two factors commuting (Lemma S1).

*Proof.*
1. **Clustering.** A factor state on the quasi-local algebra has the cluster property: |ω(AB) − ω(A)ω(B)| → 0 as supp B → ∞ with A fixed (Bratteli–Robinson I, Thm 2.6.5). With T-invariance this gives ω(A·T^{2n}B) → ω(A)ω(B).
2. **Invariant vectors of T².** Hence P_{T²}π(B)Ω = ω(B)Ω for every local B. By the mean ergodic theorem, for local A:
   ⟨π(A)Ω, P_{T²}π(B)Ω⟩ = lim_N N⁻¹Σ_n ω(A*T^{2n}B) = ω(A*)ω(B).
   Local vectors are dense, so P_{T²} = |Ω⟩⟨Ω|.
3. **Projections.** Q₋Ω ∈ H_Φ, and T^kQ₊Ω ∈ H_{Φ₊}, since T commutes with Φ₊. U_Φ and U_{Φ₊} commute, so P_ΦP_{Φ₊} projects onto the vectors invariant under the group ⟨Φ, Φ₊⟩ ∋ T² = Φ₊Φ⁻¹. These are T²-invariant, so P_ΦP_{Φ₊} = |Ω⟩⟨Ω| by step 2.
4. Therefore ⟨Q₋Ω, T^kQ₊Ω⟩ = ⟨Q₋Ω, P_ΦP_{Φ₊}T^kQ₊Ω⟩ = z·z. ∎

**Remarks.**
- No asymptotic-abelianness lemma from A–D is needed; factoriality plus locality is enough. The caveat recorded in R2.14 is removed.
- For non-factor invariant ω, decompose into factor components. Theorem L′ holds componentwise, which gives ⟨Q₋Q₊⟩ = ∫z(ξ)² dν(ξ) over the factor decomposition.
- **Corollary (Cauchy–Schwarz).** ⟨Q₋²⟩ ≥ z⁴/⟨Q₊²⟩. This only constrains the size of the fluctuations; it is not a kill.
- **What this rules out.** In a factor state, the two leg gliders cannot be "positively locked": ⟨Q₋Q₊⟩ = z² exactly. So any nonzero z must be carried by the **independent** fluctuations of each leg separately. Together with Lemma U (no fluctuation ⇒ z = 0), a counterexample to strong ETH for Z₀ in a factor state needs two independently fluctuating leg gliders, each with mean z.

## R2.18 X₀X₁ is the chiral–tag correlator
**Identity** (exact, every h; checked symbolically in code/xx_identity.py): Φ(X₁X₂) = R_h·W, where R_h = sX̃₀ + cỸ₀ and W = (cY₁ + sX₁)Z₂.
Hence x := ω(X₀X₁) = ω(R_hW). From the two-site table, ω(R_h) = −a·cot h and ω(W) = −b·cot h.
So under factoriality (a = b = 0) together with R_h/W decorrelation, x = 0, and all 9 nearest-neighbour Paulis vanish.
Every remaining nearest-neighbour unknown is a chiral-C₀ / anti-chiral-tag correlator.

## Referee: collaborator's 098a62b
**Thm (no local chiral eigenoperators, sin 2h ≠ 0).**
- Step 1 (left-edge structure), the inductive step for (i), and the irrational-2h/π case of (ii) are correct.
- The trace factorization tr(e^{2ikhZ_{a−1}}Q'^k) = cos(2kh)·tr(Q'^k) holds because Q' ∈ A_{[a,b]} does not act on site a − 1.
- **Gap:** the rational case 2h/π = p/2^m in (ii). The step "repeating the P(N)(i) derivation on U produces U' with Φ(U') = −e^{2ihZ_a}U'" is asserted, not shown. U satisfies Φ(U) = Z_{a−1}Y_aU, which is a different equation from the one handled in (i). This needs to be written out. The irrational case is enough for all h ∉ πℚ.
- **Relevance:** this excludes norm-local gliders only. The weak GNS gliders Q₋ are untouched (see R2.2(a)).
- The M₂ spectrum lying inside the unit disk is consistent with a uniform edge gap. Whether it stays uniform for M_n with n ≥ 3 is the key open question.

**Thm (abelian two-sided glider algebra).** Correct. It agrees with our Lemma N, glider orthogonality, and Lemma S1, and extends S1 to all k (we had k ≥ 0 proved). The claim Q₋² ∈ 𝒵(π(T⁻¹B₊)'') is new and plausible.

**Shift-mismatch / single-sided h-independence.** This is the analogue of our gauge lemma (§ gauge). Consistent.

**New zeros: ω(Y₀I₁Z₂) = ω(Z₀I₁Y₂) = 0 for all h.** A genuine new strong-ETH observable: a ray with t₀ = 2. The dressed families 𝒬_k and 𝒪_k are new as well.
The relations ω(Y₀X₁Y₂) = sin2h·ω(Y₀) and similar express three-site Paulis through z (since ω(Y₀) = −z). Useful.

**Bochner–Riesz theorem: overclaim in the abstract.**
- What is proved: ∫_{k−θ=u₀} e^{ik} dμ̃ = 0, i.e. a **weighted** line integral vanishes. That is not "zero point mass along the light-cone diagonals".
- On the line k − θ = 0, the weight e^{ik} is the T-eigenvalue. So the u₀ = 0 statement is exactly ⟨Q₋Ω, U_TQ₋Ω⟩ = 0: glider orthogonality, already known.
- Unweighted zero mass on the diagonal would be ‖Q₋Ω‖² = 0, i.e. (E), which is not proved.
- Also, μ̃ is the even, real-part measure, so complex-phase information is lost.
- Suggest rewording to "zero e^{ik}-weighted mass (equivalent to nearest-neighbour glider orthogonality)".

## R2.19 Uniform edge gap? Spectral radius of the collaborator's compressions M_n(h)

Setup:
- M_n := E_{L_n^anti} ∘ Φ|_{L_n^anti}, the Hilbert–Schmidt compression of Φ to the X₀/Y₀-odd part of the chiral relative commutant 𝒟_n ⊂ A_{[−2n+1,0]}, with dim L_n^anti = 2·4^{n−1}.
- Computed exactly in code/edge_compression_Mn.py: the twirl over the chiral qubit groups gives 𝒟_n, followed by an odd projection, then the compression.
- Checks: n = 1 gives spectral radius |c| (= 0.8253 at h = 0.3), matching M₁. n = 2 matches the collaborator's characteristic polynomial (0.9174 at h = 0.3, 0.5885 at h = 1.1).

| n | dim L_n | ρ(M_n), h = 0.3 | ρ(M_n), h = 1.1 |
|---|---|---|---|
| 1 | 2 | 0.8253 | 0.5885 |
| 2 | 8 | 0.9174 | 0.5885 |
| 3 | 32 | 0.9384 | 0.5885 |

**Reading.**
- At h = 1.1 the spectral radius is pinned at |cos 2h| = 0.5885 through n = 3. This is consistent with a uniform edge gap, with the leading mode being the single-qubit one.
- At h = 0.3 it increases: 0.825 → 0.917 → 0.938. The increments are 0.092 and 0.021, which looks like saturation somewhere around 0.94–0.95, but n = 3 cannot exclude convergence to 1.
- n = 4 has dim 128 on a 12-site window, which is too heavy for this session as written.

**Caveat (why this is not yet (E)).** These are Hilbert–Schmidt (tracial) compressions. (E) needs contraction of Φ on the odd sector in the GNS space of an arbitrary invariant ω. Turning an HS gap into an ω-gap is exactly the "upgrade HS to ω using h_β > 0" step identified in lightcone_filtration.md.
- A uniform HS gap is necessary for the mechanism but not sufficient.
- The upgrade would need the edge channels to be **completely** contractive in a norm that controls every state. The HS spectral radius is not such a norm.

## R2.20 Finite-ring diagnostic for (E) (code/edge_weight_finite.py, L = 8, 10, under 2 min)

**Quantity.** For a joint (U, T) eigenstate ψ, Φ-Cesàro means of Z₀ψ converge to the projection of Z₀ψ onto the Φ-phase eigenspace of ψ. The finite-L stand-in for "no fluctuating glider" is therefore the **off-diagonal weight of Z₀ψ near ψ's Φ-phase**:
 W_ψ(δ) = Σ_{n ≠ ψ, |φ_n − φ_ψ| < δ} |⟨n|Z₀|ψ⟩|².
(E) predicts that W_ψ(δ) is comparable to the uniform share δ/π·(1 − z²), with no eigenstate concentrating weight near its own Φ-phase.

| L | h | δ | max_ψ W | mean W | max_ψ \|z_ψ\| |
|---|---|---|---|---|---|
| 8 | 0.3 | 0.196 | 0.283 | 0.073 | 0.343 |
| 10 | 0.3 | 0.061 | 0.175 | 0.027 | 0.282 |
| 8 | 1.1 | 0.196 | 0.119 | 0.056 | 0.166 |
| 10 | 1.1 | 0.061 | 0.042 | 0.019 | 0.133 |

**Reading.**
- The mean weight tracks the uniform share, as ETH predicts.
- At h = 1.1 the maximum is within about 2× of the mean, consistent with (E).
- At h = 0.3 some eigenstates carry 5–6× excess weight near their own Φ-phase, matching the slower HS edge gap seen in R2.19 (ρ(M_n) → 0.94).
- max|z_ψ| decreases with L in both cases.
- Only two sizes, so this is weak evidence. The small-h regime is where (E) is most delicate, consistent with β_K → 0 near the glider fields.
- No proof progress from this round. It identifies small h as the regime where any proof of (E) has to be quantitatively sharp.

## R2.21 Two small results while the collaborator works on ergodicity

**(1) The dyadic gap in "no local chiral eigenoperators" is a writing gap, not a counterexample.**
- code/locglide.py computes the largest Φ-invariant subspace of A_{[0,w−1]} exactly (Pauli basis, iterated preimage).
- Result: it is ℂ·1 for w ≤ 4 at h = π/8, π/4, 3π/8 (the dyadic cases m = 1, 2) and at h = 0.3 and 1.1.
- Sanity check at h = 0: dimensions 2, 4, 8, which are the Clifford gliders.
- So the theorem is numerically true in the dyadic case. Only the step "repeat the (i)-derivation on U" in the rational-h part of (ii) needs writing out.
- Spectral reformulation of (ii) for the write-up: the trace-spectral measure ρ of Q′ satisfies ρ = ½(R_{α+2h}ρ + R_{α−2h}ρ). In Fourier, ρ̂(k)(1 − e^{ikα}cos 2kh) = 0, so ρ̂ is supported on 2^mℤ. This recovers the equal-multiplicity step. The remaining content is the V/U reduction, which must be written explicitly.

**(2) Kill: "X₀ acts as a local flip on the glider field."** (code/xk.py)
- Φ^t(Z₀) against X_{−k}, Y_{−k}: the relation is indefinite at k = 1 for every t, and indefinite for most (k, t) with t ≥ 2.
- So T^kQ₋ against X₀ is not a definite sign for k ≥ 1. Ad X₀ does not act on the abelian glider algebra 𝒢_ω as "flip q₀, fix q_k".
- Z_{−1} anticommutes with all Φ^t(Z₀) (known). Z_{−k} gives a definite commutation only for small t.
- Constraint: the flip symmetry (R2.16) acts on the central measure of the wedge, not site by site on 𝒢_ω. A proof of (E) via the flip must work at the level of the wedge center.

## R2.22 Exact size of the linear wall at width ≤ 3 (code/linear_closure_w3.py, h = 1.1)

**Inputs.**
- All relations ω(A) = ω(τ^{±1}A) for Pauli strings A of width ≤ W.
- T-invariance, by canonical left-justification.
- Every all-h ray zero known so far: X, ZZ, YY, and the collaborator's YIZ and ZIY.

**Output.**
- 48 TI classes of width ≤ 3.
- 5 are forced to zero: exactly the rays.
- The other 43 span a space of **24 free directions**.
- The count is the same for W = 3 and W = 4. Adding wider relations brings in new variables at the same rate, so linear invariance is exhausted already at W = 3.

**Meaning.**
- With the zeros known today, strong ETH on width ≤ 3 is equivalent to 24 linear functionals of ω vanishing.
- The nearest-neighbour table (z; a, b; x; ω(Y) = −z; three-site relations through z) accounts for part of this space.
- Factoriality together with the odd-n_XZ witness kills every functional that is the ω-value of an odd chiral string.
- Next bookkeeping step: express each of the 24 directions as (chiral odd), (chiral even) or (non-chiral). The first class dies under factoriality, so this tells us exactly how much of width-3 strong ETH a proof of (E) would deliver.
**With factoriality on both legs** (code/linear_closure_w3_fact.py). Add, as extra zeros, every odd-n_XZ string in C₀⊗C₁ and in its mirror (the content of 9fe7e11, Cor. 1, applied on both sides). Then:
- The width ≤ 3 zeros go from 5 to **23**. They now include Z, Y and every nearest-neighbour Pauli except XX.
- The residual drops from 24 to **17** directions, the same for W = 3 and W = 4.
- Residual strings: XX, XIX, XIY, XIZ, the XAB family, YIX, YIY, YXX, YYX, YYY, YZX, ZIX, ZIZ, ZXX, ZYX, ZZX, ZZZ.

So a proof of (E) plus its mirror delivers 18 of the 43 nontrivial width ≤ 3 classes, but leaves a 17-dimensional linear residual. XX is in that residual, consistent with R2.18: it needs chiral/tag decorrelation, not just factoriality.
Longer chiral strings (C₀⊗C₁⊗C₂) were not included yet and may reduce the residual further.

## R2.23 (E): left-localization of the glider and uniform clustering (kills)

**Lemma W (left-localized glider cofactor).** Φ^t(Z₀) = A_t·Z₀ with A_t = Φ^t(Z₀)Z₀ ∈ A_{[−2t,−1]}. A_t is a self-adjoint unitary that commutes with Z₀. Hence
 Q₋ = Q_A·π(Z₀), where Q_A := WOT-lim N⁻¹Σ_{t<N} π(A_t) ∈ π(A_{≤−1})''.
Properties:
- Q_A commutes with everything at sites ≥ 0.
- [Q_A, X₀] = 0 and {Q_A, Z₋₁} = 0.
- By R2.10, A_t = (−1)^t·T(Ỹ₁⋯Ỹ_t), so Q_A is the T-image of the alternating Ỹ-block Cesàro limit.
- ⟨Q_A⟩ = ‖Q₋Ω‖² =: G ≥ z².

**Uniform clustering (factor ω, Bratteli–Robinson 2.6.5, uniform form).** Fix a local C at site n. Then sup over B ∈ A_{≤−1} with ‖B‖ ≤ 1 of |ω(BC) − ω(B)ω(C)| → 0 as n → ∞. Applied to the families A_t and Φ^t(Z₀), uniformly in t:
 (I) ⟨Q₋·Z_n⟩ → z², (II) ⟨Q_A·Z_n⟩ = ⟨Q₋Z₀Z_n⟩ → G·z.
Both are consistent for every pair (z, G) with G ≥ z². Kill: clustering between the left-localized cofactor and the right.

**Rewriting z through Φ^{±1} and T.**
- Φ⁻¹(Q_A) = −Q₋Y₁ gives z = z.
- T⁻¹ moves the pair (Q_A, Z₀) to (T⁻¹Q_A, Z₋₁), which gives no constraint.
Kill.

**Assessment.** The glider splits as (left half-line weak operator) × (site-0 Pauli). Every exact identity available relates z to G = ‖Q₋Ω‖² only through inequalities of the form z² ≤ G. The missing ingredient is anything that forces G = z², i.e. no fluctuation (Lemma U). That is (E) itself. I have no further mechanism beyond those already logged. The constructions in R2.11–R2.23 all reduce to the chiral/tag decoupling.

## R2.24 Attacking the 17-direction residual

**1. Search for pure-Pauli rays on the residual** (code/raysearch2.py, h = 1.1).
- For each of the 25 residual strings A, I tested every direction g = T^aτ^b with b ∈ {1, 2} and |a| ≤ b + 2: does {A, g^nA} = 0 hold for n = 1..3 (b = 1) or n = 1..2 (b = 2)?
- **None found.** No residual Pauli is a ray in any of these directions.

**2. Collaborator's dressed families** 𝒬_k = Φ₊^{−k}(Y₀)Y₁ and 𝒪_k = Φ₊^{−k}(Y₀)Z₂, for k = 1, 2, together with their mirrors, added as zeros (code/close3d.py):
- The width ≤ 3 unconditional residual is still **24**.
- The dressed zeros live at width ≥ 4 and do not feed back to width 3 through linear invariance. Kill, as a width-3 tool.

**3. What leg factorization would deliver** (code/close3L2.py). Hypothesis (LF): for commuting pairs (A, B) with A in the chiral block alg(C₀, C₁) and B in the mirror block alg(D₀, D₁) shifted right by 1–3 sites,
 ω(AB) = ω(A)ω(B).
Combined with (E) on both legs (odd strings vanish), (LF) gives ω(AB) = 0 whenever either factor is odd.
- Added as zeros, the width ≤ 3 residual falls from **17 to 5**.
- X₀X₁ dies, consistent with R2.18.
- Survivors: **XIY, YIX, XXX, XYX, XZX**.

So the 17-direction residual is mostly a consequence of multi-point leg independence. Theorem L′ proved only the two-point (Z-glider) case.
The 5 survivors need genuinely new zeros:
- XIY and YIX are a mirror pair;
- XAX, with A ∈ {X, Y, Z}, is a reflection-symmetric family. Its middle Pauli sits on the light-cone apex shared by both legs, which is why leg factorization cannot reach it.

## Referee: collaborator's aa09b9c (rotated KW) and 204b8d3 (edge compression)
The rotated-KW verification script passes. The edge-compression script exceeded 150 s and was not run to completion.

**Rotated Kramers–Wannier reduction Ψ_h.** Correct.
- The two generating identities (T(Ỹ₁) = −Z̃₀Z̃₁, T(Z̃₀Z̃₁) = −R_h) are from f2d927c.
- The Π_Y-even algebra is generated by {Ỹ_k, Z̃_kZ̃_{k+1}}, and its image is generated by {Z̃Z̃, R}, which is the Π_R-even algebra.
- This supersedes the tag bookkeeping of my R2.5–R2.7 on the even sector. Tags appear only for odd elements (X̃, Z̃ individually).

**Entropy corollary.** Correct. The Frank–Lieb / BCCRR form H(A) + H(B) ≥ log(1/c) + S(ρ) holds for mixed states. This improves my R2.4 by ½·s(ω|_C).

**Separable rigidity (1), (2).** Correct as stated. Part (2) uses Birkhoff on log|r_k|.

**(3) Φ-ergodic ⇒ ω(Z₀) = 0.** Correct. It is our Lemma U argument (R2.12), routed through orthogonality; worth a cross-reference.
**But the claim "in particular every injective TI MPS" is unjustified.** The chiral qubits C_k are spread over [−2k−1, 0], so the restriction of a spatial MPS to the chiral chain is not automatically a Φ-primitive finitely correlated state. Either prove that ω|_C inherits finite correlation from a spatial MPS, or drop the "in particular".

**O(2) cocycle.** The identities check, given Φ(X_j), Φ(Y_j), Φ(Z_j). The commutator cocycle K = (−R)Φ(K) is correct.

**Glider-variance theorem.** Correct as far as I can see. Checked points:
- (1) Φ(G_R)·a = θ_R(a)·Φ(G_R) for a ∈ C_{≥1}. Reflecting ŷ across the R_h axis gives a rotation by 4h, so G_{4h} is right. The polar-decomposition step is fine.
- (2) E_ε is central in π(C_{≥1})'' and Φ-invariant, so ρ_ε is a Φ-invariant state.
  - The skew-product entropy bound needs the components to have mean ±m. This holds because an ergodic skew product with m > 0 would contradict Cesàro s̃ = η·G_Y. One sentence should say this.
  - Maassen–Uffink is applied to measured processes. Correct.
- The π/4 case (m_even, m_odd ∈ [−1, 1]) is correct.
- (3) The inclusion P_Z + TP_Z + T²P_Z − P_ZT²P_Z ≤ I uses commuting gliders (true) and orthogonality. The piecewise-linear optimisation is correct.
- **Assessment.** This is the first unconditional bound on the glider second moment G = ω(Q₋²) < ½. It is directly relevant to (E): by Lemma U, z ≠ 0 forces G > z².
- The |ω(Z₀)| bound (0.445 at h = 1.1) is weaker than the rank-one bound (0.359) and W=8 (0.2395) away from π/8 and π/4. The paper should say so.

**Edge compression (204b8d3).**
- The partial-trace formula is correct.
- Spectral nesting is correct: Φ preserves A_{(−∞,−2k]}, so tr_{[−2n+1,−2k]} intertwines. This matches my R2.19 numerics (monotone in n).
- Nilpotency at π/4 via the no-local-glider theorem is correct.
- Consequence: ρ(M_n(h)) is non-decreasing. So a uniform HS edge gap at small h (my 0.825 → 0.917 → 0.938 at h = 0.3) holds iff the limit stays below 1. It cannot be rescued by non-monotonicity.

## R2.25 Self-duality route (lightcone_filtration (b)): killed, with reason

**Hope.** Space–time self-duality of the KIM swaps the two light-cone filtrations. It might therefore turn into an entropy identity relating h_β, h_γ, s and ι for an invariant state.

**Why it fails.**
1. Self-duality is a symmetry of the **spacetime tensor network** (the rotated circuit is again a KIM), not an automorphism of the quasi-local algebra A. It therefore does not act on the state space of A.
2. An invariant state ω enters correlation functions ω(A·T^xτ^tB) as a boundary condition at t → −∞. After a 90° rotation it becomes a boundary condition at x → −∞, i.e. an **influence functional** on the temporal chain. That is not a (T,τ)-invariant state of the dual model.
   - At infinite temperature the influence functional is the perfect dephaser, which is exactly why dual-unitary computations close.
   - For a general non-tracial ω, there is no canonical dual invariant state to compare with.
3. A 90° rotation maps the light-cone lines x = ±t to x = ∓t. So it permutes the legs {β, γ} (equivalently, it is reflection R up to time reversal). For a fixed ω this only gives h_β(ω) = h_γ(ω∘θ) for an anti-automorphism θ. That relates two different states and gives no identity for ω itself.

**Constraint.** Self-duality controls quantities linear in the tracial state (dual-unitary correlations, spectral form factor). It cannot see the non-tracial boundary data where gliders live, so any use for (E) or ι would need a separate theorem identifying the dual influence functional of ω. Kill.

**Global status after R2.1–R2.25.** Every route — glider algebra, central decomposition, symmetry, entropy and uncertainty, cross-direction orthogonality, clustering, edge spectra, linear closure, rays, self-duality — reduces the remaining strong-ETH content to:
 (i) (E) / the chiral–tag decoupling, i.e. no fluctuating edge glider in non-tracial invariant states;
 (ii) the 5 apex directions (XIY, YIX, XAX).
The new unconditional tools available for (i) are the collaborator's Ψ_h (tag-free on the even sector), the glider-variance bound G < ½, and Lemma U + Theorem L′.

## R2.26 Structure inside the width-3 residual (code/residual_pairs.py)

**Exact proportionalities**, independent of h (checked at h = 0.7 and 1.1). They follow from τ⁻¹(Z_j) = −Y_j and its neighbours:
 YIY = ZIZ, XXY = −ZXX, ZYY = −ZZY, ZYX = XZY, XXZ = −YXX, YZZ = −YYZ, YZX = XYZ, YYY = −ZZZ.
The pairs in the unconditional space are:
 (ZXZ, ZYZ, YXY, YZY, Y, Z) all ∝ z;
 (XY, ZX, ZY) ∝ a;
 (XZ, YX, YZ) ∝ b.
This matches the two-site table and the collaborator's three-site relations.

**T1 on the residual.**
- For the distance-2 X-family, P_m = X_m(n·σ)_{m+2} with n ⊥ x̂ is a path family in two interleaved chains, giving
 ω(XIY)² + ω(XIZ)² ≤ (2/π)².
- Similarly |ω(YIX)| ≤ 2/π, using YIZ = 0, and |ω(ZIX)| ≤ 2/π, using ZIY = 0.
- The relations above are h-independent ±1 identities, so they cannot be used to rotate into a smaller h-dependent bound, as they did for the nearest-neighbour sector (where cot h appeared).
- For the apex family XAX, no definite-sign path family was found: X_mA_{m+1}X_{m+2} against its translate by 2 overlaps in X vs X (commute), and against its translate by 1 overlaps in two indefinite pairs.

**Status.** The width-3 residual now has explicit bounds (≤ 2/π) on the distance-2 family, plus a clean proportionality structure. Zeros for the apex family still need new input.

## R2.27 Numerical coboundary bounds for apex observables (code/apex_certificate.py, h = 1.1)

**Ansatz.** Target on sites 2–4, coboundaries from all three-site Paulis on (2, 3, 4), translation gauge from all four-site Paulis on (1, …, 4), 6-site window.
- With only two-site generators the bound is the trivial 1.0 for XXX, XYX, XZX and XIY.
- With three-site generators:
 |ω(XXX)| ≤ 0.723, |ω(XIY)| ≤ 0.644 (both signs).
- XIY is not better than the T1 bound 2/π = 0.637 (R2.26).
- XYX and XZX were not run within the time budget.

These are floating-point optima, not certified with rounding and Lipschitz control. They show that the apex family is not saturated (|ω| < 1), but they are far from 0. Small-window coboundary relaxations are weak for observables sitting on the shared apex of both legs.

## R2.28 Literature search for the missing tool (2026-12-09)

**Quantum side.**
- No theorem classifies the invariant states of a non-Clifford QCA. Even for Clifford QCAs, the literature (Schlingemann–Vogts–Werner arXiv:0804.4447; Gütschow–Uphoff–Werner–Zimborás arXiv:0906.3195) describes invariant stabilizer and quasifree states and glider and fractal classes, but gives no uniqueness theorem.
- Dual-unitary ETH work (Fritzsch–Prosen arXiv:2103.11694; Alves–Fritzsch–Claeys, Quantum 2025) gives statistics of matrix elements and spectral functions, not every-eigenstate statements.
- Vikram arXiv:2503.07729 proves thermalization in **almost all** states over finite times in dual-unitary circuits. That is typicality, not "all eigenstates".
- Ampelogiannis–Doyon arXiv:2112.12730: ray ergodicity for almost every speed (R2.13–R2.14).
- **Conclusion:** no existing quantum result supplies (E) or leg decoupling.

**Classical rigidity for cellular automata (closest templates).**
1. Host–Maass–Martínez: for a linear CA Φ with a (σ,Φ)-invariant measure, positive Φ-entropy plus ergodicity (for σ or the ℤ² action) implies Haar. This is the template for our P4 / Stage II. It is algebraic only.
2. Pivato arXiv:0707.1408: for a linear CA, a Φ-invariant measure that is multiply σ-mixing must be Haar. The proof is "harmonic mixing" in Fourier: Φ^n spreads every character to large rank, and multiple mixing kills characters of large rank.
3. Einsiedler: in the algebraic setting there are (σ₁,σ₂)-invariant measures with every intermediate directional entropy. So positive entropy alone is not enough even classically. This matches our Clifford scars.
4. Sablik arXiv:math/0510564: rigidity for algebraic bipermutative CA. Bipermutativity is the classical shadow of dual-unitarity.

**Most promising transplant: Pivato's mixing route (quantum version).**
- The hypothesis maps well. A factor invariant state is multiply T-mixing: uniform clustering iterates to k-point clustering for local observables at mutually large separations. This is exactly "multiply σ-mixing".
- The mechanism partly maps. Φ^t spreads Z₀ to strings of growing support, the analogue of Φ^n(χ) having growing rank. At the Clifford gliders it fails, and that is where the scars are.
- **Obstruction.** Classically, Φ^n(χ) is a single character. Quantumly, Φ^t(Z₀) = Σ_Q c_Q Q is a superposition with Σ|c_Q| growing exponentially in t (stabilizer ℓ¹-norm, i.e. magic). Then |ω(Φ^tZ₀)| ≤ Σ|c_Q||ω(Q)| needs ω(Q) to decay faster than that growth. Factor clustering gives no rate. So the quantum Pivato argument needs a **quantitative trade-off between operator magic (ℓ¹ growth of the Pauli expansion along the light-cone edge) and the clustering rate of ω**.
- At the Clifford points, ℓ¹ = 1 but the rank stays bounded (gliders). At generic h the rank grows but so does ℓ¹. The theorem needed is that the two cannot both be balanced against a non-tracial factor state.
- This is a concrete new target: **(P-Q) a quantum harmonic-mixing lemma for the light-cone edge.** It is not in the literature.

## R2.29 Quantum-Pivato (P-Q) in chiral coordinates: the magic disappears, and so does the spreading

**Observation.** In chiral coordinates Φ is the bilateral shift on ⊗C_k: Φ^t(Z₀) = Z̃_t is a single chiral Pauli, with ℓ¹ = 1. The exponential ℓ¹ growth in R2.28 is an artefact of writing chiral Paulis in site Paulis.
So the honest quantum analogue of Pivato's pair (σ, linear CA) is the pair (Φ = chiral shift, T) acting on 𝒞_ℤ.

**How T acts in chiral coordinates** (collaborator's Ψ_h, plus R2.6):
- On the even sector, T = Rot_Z(2h)∘KW. Composing twice, T² maps Ỹ_{k+1} ↦ R_h^{(k)}: an on-site rotation by 2h about Z̃, with **no spatial spreading**.
- On odd elements, T² is the same rotation twisted by the anti-chiral tag W (controlled-Ỹ).

**Consequence: kill of P-Q as harmonic mixing.**
- Pivato's mechanism needs the second map to spread characters to large rank. Here neither Φ (a shift) nor T² (an on-site rotation, apart from tags) spreads chiral Paulis.
- The only non-algebraic input is the irrational rotation angle 2h, together with the tag twist. These are exactly the uncertainty and entropy route (R2.4, the collaborator's Cor. 2) and the skew-product Stage II (R2.6–R2.7).

**A sharper statement of what rotation invariance alone gives.** Suppose ω were exactly invariant under the global on-site rotation Rot_Z(2h) on the whole chiral chain. For 2h/π irrational this would make ω invariant under all Z̃-rotations (U(1)). That kills every ω-value carrying net X̃/Ỹ "charge" (for example ω(Ỹ₀) and a, b), but **leaves every Z̃-string unconstrained, including z**.
So even a perfect, tag-free rotation symmetry would not give ω(Z₀) = 0. The Z₀ wall needs the **tags**, i.e. coupling to the anti-chiral leg, in an essential way.
This is the cleanest explanation so far of why every chiral-only argument (Stage I entropy, Ψ_h, rotation invariance) stops short of z.

**Constraint for any future proof of (E).** It must use the anti-chiral leg, i.e. the tag W = −Z₀Φ₊(Z₀), non-trivially. Arguments confined to the chiral chain with (Φ, Ψ_h) cannot reach Z̃-strings.

## R2.30 Unified picture: everything is the light-cone Z-field F(k, m)

**Definition.** F(k, m) := Φ^kΦ₊^m(Z₀) = T^{m−k}τ^{k+m}(Z₀), for k, m ∈ ℤ. This is the spacetime Z-field written in light-cone coordinates.
- F(k, 0) = Z̃_k is the chiral leg and F(0, m) = Z̃⁻_m is the mirror leg.
- Φ shifts k, Φ₊ shifts m, and T² = Φ₊Φ⁻¹ shifts (k, m) ↦ (k − 1, m + 1).

**Every object so far is a statement about F.**
- **Tag.** W = −Z₀Φ₊(Z₀) = −F(0,0)F(0,1), so W^{(k)} = −F(k,0)F(k,1). The anti-chiral tag is the mirror-leg domain wall, transported along the chiral leg.
- **R2.6.** T²(Z̃_{k+1}) = −Z̃_kW^{(k)} is just T²F(k+1, 0) = F(k, 1).
- **R2.10, KW.** Chiral domain walls F(k,0)F(k+1,0) = −T(Ỹ_{k+1}); mirror domain walls are the tags.
- **Gliders.** Q₋ = Cesàro_k F(k, 0) and Q₊ = Cesàro_m F(0, m).
- **Theorem L′.** ⟨Q₋·Q₊⟩ = z².
- **Glider orthogonality.** Q₋·T(Q₋) = 0.
- **Commutation.** F(k, ·) is commutative along each light-cone line. F(k, 0) and F(0, m) commute (Lemma S1). Inside the cone, i.e. for pairs not on a common light-cone line, the commutation is indefinite: this is the band of R2.x.

**(E) in this language.** For a factor invariant state, the Cesàro mean of the field F along a light-cone line has no fluctuation:
 ‖Cesàro_k F(k, 0)Ω − zΩ‖ → 0.
By R2.29, any proof must use the transverse coupling. The relation F(k,1) = T²F(k+1,0) ties neighbouring light-cone lines, and in the chiral frame it is exactly the tag. Statistics along a single line cannot suffice.

**Why this is the right object for the collaborator's ergodicity work.** It removes all the bookkeeping: chiral qubits, tags, Ψ_h, Ỹ-blocks. What remains is a two-parameter field on ℤ² with:
 (a) translation invariance in both light-cone directions;
 (b) exact commutativity along each light-cone line;
 (c) indefinite commutation inside the cone, controlled by h;
 (d) the KIM's algebraic relations, e.g. domain walls in one direction equal rotated (Ỹ/R) operators.
(E) is mean ergodicity of (a) along one axis. A classical field satisfying (a), (b), (d) without (c) can violate (E), as at the Clifford points. So the proof must use (c) **quantitatively**: the non-commutativity inside the cone at generic h has to obstruct fluctuating line-means.

## Proofreading pass on the collaborator's latest notes (2026-12-09)

**Fixed since the last referee pass, and checked.**
- Dyadic case of "no local chiral eigenoperators" (edge_compression md, Prop 3). The algebra is correct:
  Φ(U′) = (V₀ − iU₁) + Z_a(V₁ − iU₀) = −cU′ − isZ_aU′ = −e^{2ihZ_a}U′.
  P(N−1)(ii) applies to [a+1, b] with edge factor Z_a. The theorem now holds for every h with sin 2h ≠ 0.
- Bochner–Riesz abstract now says "e^{∓ik}-weighted". Prop 4 correctly identifies the u₀ = 0 statement with glider orthogonality, and gives the h = 0 scar as the counterexample to unweighted zero mass.

**Still open in rotated_kw_reduction_and_glider_variance_bounds.tex.**
1. The claim "in particular every pure injective TI MPS of arbitrary bond dimension" appears in the abstract (l.36), the theorem (l.100) and the proof (l.126), and is still unjustified. The chiral qubits C_k are spread over [−2k−1, 0], so a spatial MPS need not restrict to a Φ-primitive finitely correlated state on the chiral chain. Either prove the inheritance or delete the clause. Bond dimension χ = 2 is separately covered in clifford_phase_portrait…tex.
2. Glider-variance proof, step (2): add one sentence stating that for m(ν) > 0 the ℤ₂ skew product is non-ergodic, because ergodicity would force Cesàro s̃ → E s̃ = 0, contradicting Cesàro s̃ = η·G_Y with |G_Y| = m. So every ergodic component has |E s̃₁| = m.
3. Add a remark that the resulting |ω(Z₀)| bound (0.445 at h = 1.1) is weaker than the rank-one bound (0.359) and the W=8/9 certificates except near h = π/8 and π/4. The new content is the bound on the second moment ω(Q₋²).

**edge_compression_and_dyadic_closure.md, Theorem 2(1).**
- "‖M_n(h)‖ = 1 for every n" is proved only for n = 1, and checked numerically for n ≤ 3. Either give the general argument or label it numerical.
- The general argument is easy: L_1^anti embeds into L_n^anti as Y_{−1}Z₀ ⊗ (identity on the rest of the commutant), and has zero leakage.

**Quick pass on the two notes not yet refereed.**
- clifford_phase_portrait_and_mps_rigidity.tex
  - Chiral involution ΣU_hΣ = (−i)^L U_h† on even rings is consistent. The ZZ term maps to YY with the opposite sign, and e^{−iπ/2Σ_jY_jY_{j+1}} = (−i)^L on a ring of even length, since ΠY_j² = 1.
  - Not yet checked: the sign of the field term under the π/2 X-rotation.
  - The exact sup at h = π/2 being ¼ agrees with our scar table.
- wide_band_subquarter_and_analytical_certificates.tex
  - The h-factorization M_W(h) = M_const + e^{ihH_Z}Ke^{−ihH_Z} follows from U_h = U_X·U_ZZ·e^{−ihH_Z}.
  - The band certificate |ω(Z₀)| ≤ 0.2499 on [0.899, 1.337] is the strongest numerical result in the repo.
  - The near-Clifford analytic bound applies only for |sin 2h| ≤ 0.034 and sits above the exact π/2 value ¼, as it must.
  - Not re-run here.

## R2.31 Theorem: edge ergodicity on both legs ⇒ strong ETH for every observable of width ≤ 3

**Hypothesis (E_gen).** ω is a factor (T,τ_h)-invariant state, and U_Φ and U_{Φ₊} have no invariant vectors other than ℂΩ, i.e. P_Φ = P_{Φ₊} = |Ω⟩⟨Ω|.
(E_gen) contains (E), and it is the natural "edge-ray ergodicity" on both light-cone legs.

**Lemma (pinned-edge sector).**
- Φ(A_{≤−1}) ⊆ A_{≤−1}.
- Φ(X₀), Φ(Z₀) ∈ A_{≤−1}⊗Z₀ and Φ(Y₀) = −Z₋₁ ∈ A_{≤−1}.
- Φ(Y₁) = −Z₀.

Hence, if B ∈ A_{≤1} has Φ(B) ∈ A_{≤−1}⊗Z₀ (the "Z₀ sector"), then Φ^t(B) ∈ A_{≤−1}⊗Z₀ for all t ≥ 1. If moreover A ∈ A_{≥0} has its site-0 Pauli in {X, Y}, then
 {A, Φ^t(B)} = 0 for all t ≥ 1,
since the only overlap is at site 0, where X or Y meets Z₀. The mirror statement holds for Φ₊ with the left edge pinned.

**Theorem R2.31.** Assume (E_gen). Then ω(A) = 0 for every Pauli string A of width ≤ 3. Hence strong ETH holds for all observables supported on 3 consecutive sites.

*Proof.*
1. Take a Pauli string A and choose j (and a leg) so that B := T^jA satisfies the lemma. A and Φ^tB are self-adjoint and anticommute, so ω(A·Φ^tB) is purely imaginary.
2. By (E_gen) and the mean ergodic theorem, N⁻¹Σ_t ω(A·Φ^tB) = N⁻¹Σ_t⟨π(A)Ω, U_Φ^t π(B)Ω⟩ → ⟨π(A)Ω, Ω⟩⟨Ω, π(B)Ω⟩ = ω(A)ω(B) = ω(A)², using T-invariance. ω(A)² is real.
3. A real limit of purely imaginary numbers is 0, so ω(A) = 0.

Coverage (code/egen4.py checks the structural condition of the lemma, so the anticommutation holds for **all** t, not just numerically):
- 40 of the 48 width ≤ 3 classes satisfy the lemma directly, for Φ or Φ₊.
- The remaining 8 are Z, ZZ, ZIZ, ZZZ, YXY, YZY, ZXZ, ZYZ. They follow from proven relations:
  - ZZ is a ray;
  - ω(Z) = −ω(Y);
  - ZIZ = YIY;
  - ZZZ = −YYY;
  - (YXY, YZY, ZXZ, ZYZ) ∝ z.
- Numerically (code/egen3.py, t = 1, 2, 3) the witness pairs exist for all of these as well. ∎

**General-width criterion (from the lemma).** A string A = σ₀⋯σ_{w−1} is killed by (E_gen) through the Φ-leg if
 σ₀ ∈ {X, Y}, and either σ_{w−1} ∈ {X, Z}, or σ_{w−1} = Y and σ_{w−2} ∈ {I, Y}.
The mirror condition through the Φ₊-leg swaps the roles of the two ends.
The strings missed by both legs, e.g. Z⋯Z ends, must be reduced by exact τ^{±1}-relations, as at width 3. A general-width induction is the remaining step.

**Consequence for the map of remaining work.** The 24 → 17 → 5 residual cascade (R2.22–R2.24) collapses. Leg factorization and the apex family are **not** separate problems: all of width ≤ 3 strong ETH is implied by the single statement (E_gen), edge ergodicity on both light-cone legs for factor invariant states. The open problems are now:
 (i) (E_gen);
 (ii) the general-width reduction (induction on support using the criterion plus τ-relations).

## R2.32 (E_gen) ⇒ strong ETH up to width 5 (linear closure; code/closure_under_Egen.py)

**Inputs.**
- Every Pauli string satisfying the pinned-edge criterion of R2.31, on either leg, is set to zero:
 Φ-leg: σ₀ ∈ {X,Y} and (σ_last ∈ {X,Z}, or σ_last = Y with σ_{last−1} ∈ {I,Y});
 Φ₊-leg: the mirror condition.
- Single-site X and Y are covered: B = X₀ and B = Y₁ respectively.
- Plus the exact relations ω(A) = ω(τ^{±1}A), T-invariance, and the ray ZZ.

**Result.** The linear system has **zero free directions**: every Pauli class of width ≤ W is forced to zero.

| h | W | classes forced to 0 | free directions |
|---|---|---|---|
| 1.1 | 3 | 48 / 48 | 0 |
| 1.1 | 4 | 192 / 192 | 0 |
| 1.1 | 5 | 768 / 768 | 0 |
| 0.3 | 4 | 192 / 192 | 0 |

**Which strings the criterion misses, and how the τ-relations reach them.** The strings missed by both legs are exactly two families:
 (a) Z ⋯ Z (both ends Z);
 (b) Y(X|Z) ⋯ (X|Z)Y.
The exact relations τ⁻¹(Z_j) = −Y_j and τ⁻¹(X_j), τ⁻¹(Y_j) ∈ Y_{j−1}·(rotated Pauli)·Y_{j+1} rewrite each of them as a combination of killed strings. That is what the closure is doing.

**Status.** "(E_gen) ⇒ strong ETH" is now verified for every observable supported on ≤ 5 consecutive sites, at h = 1.1 (and ≤ 4 at h = 0.3).
- The computation uses floating-point SVD rank. A rigorous version would redo the rank computation in exact arithmetic over ℚ(cos 2h, sin 2h), or symbolically in (c, s).
- The general-width statement is conjectured, with the proof route above: induction on support using families (a) and (b) and τ⁻¹.

**Conclusion.** Modulo the general-width induction, **strong ETH for the self-dual KIM is equivalent in strength to (E_gen)**: edge-ray ergodicity, no Φ- or Φ₊-invariant vectors beyond Ω, in factor invariant states. **Correction to the hypothesis.** The proof uses only P_Φ = P_{Φ₊} = |Ω⟩⟨Ω|, not factoriality. The right formulation of (E_gen) is therefore: for every **extremal** (T,τ_h)-invariant state, U_Φ and U_{Φ₊} have no invariant vectors beyond ℂΩ.
- Every invariant state is a barycentre of extremal ones (ergodic decomposition for the amenable ℤ²-action on a separable C*-algebra), and ω(A) = 0 is preserved under barycentres.
- Factor components of the central decomposition are not needed, and need not be invariant (they can be permuted by T).

## R2.33 THEOREM: (E_gen) ⇒ every invariant state is tracial (full strong ETH). General-width induction done.

**Notation.** For a Pauli string A = σ₀σ₁⋯σ_{w−1} (σ₀, σ_{w−1} ≠ I), write f = σ₀, f₂ = σ₁, l = σ_{w−1}, l₂ = σ_{w−2}.

**Kill criterion (R2.31 lemma).** Assume (E_gen) holds for ω. Then ω(A) = 0 whenever
 (Φ-leg) f ∈ {X,Y} and [l ∈ {X,Z}, or (l = Y and l₂ ∈ {I,Y})], or
 (Φ₊-leg) l ∈ {X,Y} and [f ∈ {X,Z}, or (f = Y and f₂ ∈ {I,Y})].
For w = 1 this covers X and Y. Witnesses: B = X₀, and B = T(Y₀) = Y₁ with Φ(Y₁) = −Z₀.

**Missed strings.** A string fails both legs iff it is in one of two families:
 (a) f = l = Z;
 (b) f = l = Y with f₂, l₂ ∈ {X, Z}.

**Theorem R2.33.** Let ω be an extremal (T,τ_h)-invariant state satisfying (E_gen). Then ω(A) = 0 for every non-identity Pauli string A. Hence ω is the tracial state ω_∞.

*Proof (strong induction on the width w).* Assume ω(P) = 0 for all P of width < w, and let A have width w. If A satisfies the kill criterion, we are done. Otherwise A is in family (a) or (b).

**Family (a): apply τ⁻¹.** We use τ⁻¹(Z_j) = −Y_j (no spreading) and τ⁻¹(X_j), τ⁻¹(Y_j) ∈ Y_{j−1}·span{X_j, Z_j}·Y_{j+1}. So τ⁻¹ never enlarges the support of a Z⋯Z string, and it acts on the ends as follows.
- If f₂ ∈ {I, Z}: site 0 becomes Y. Site 1 becomes I or Y, possibly times the Y spread from site 2, so it is I or Y.
- If f₂ ∈ {X, Y}: the Y spread onto site 0 cancels −Y₀, so the string starts at site 1. There the Pauli lies in span{X, Z}, possibly multiplied by a spread Y, which keeps it in span{X, Z}.
- The right end behaves symmetrically.

Hence every Pauli term of τ⁻¹(A) is of one of these types:
 - (Y, …, Y) with f₂, l₂ ∈ {I,Y}: killed (Φ₊-leg with f = Y, f₂ ∈ {I,Y});
 - (Y, …, X|Z): killed (Φ-leg);
 - (X|Z, …, Y): killed (Φ₊-leg);
 - (X, …, X|Z) or (X|Z, …, X): killed (Φ-leg or Φ₊-leg);
 - (Z, …, Z): both ends moved inward, so the width is < w and it vanishes by induction.
Since ω(A) = ω(τ⁻¹A), we get ω(A) = 0.

**Family (b): apply τ.** We use τ(Y_j) = −Z_j (no spreading) and τ(X_j), τ(Z_j) ∈ Z_{j−1}·span{X_j, Y_j}·Z_{j+1}.
- σ₁ ∈ {X, Z} spreads Z₀, which cancels τ(Y₀) = −Z₀, so site 0 becomes I.
- At site 1 the Pauli lies in span{X, Y}, possibly times the Z spread from site 2, which keeps it in span{X, Y}.
- Nothing reaches site −1. The right end is symmetric.
So every term of τ(A) has width ≤ w − 2 and vanishes by induction. Hence ω(A) = ω(τA) = 0.

**Base case.** Width 1: X and Y are killed, and Z is family (a) with τ⁻¹(Z₀) = −Y₀. ∎

This proof is consistent with the closure computations of R2.32 (no free directions up to width 5).

**Corollary (the main reduction).** For the self-dual KIM at field h:
 every (T,τ_h)-invariant state is tracial (strong ETH, in the uniquely ergodic form)
 ⇔ (E_gen): for every extremal (T,τ_h)-invariant state, U_Φ and U_{Φ₊} have no invariant vectors beyond ℂΩ.
- (⇐) is Theorem R2.33 together with the ergodic decomposition.
- (⇒) holds because in the tracial GNS space the Φ-invariant vectors are the constants (Φ is a QCA with nonzero index; the tracial edge correlations vanish).

So the entire strong-ETH problem for the self-dual KIM is **exactly** edge-ray ergodicity on both light-cone legs.
The exceptional set E is precisely where (E_gen) fails. It contains (π/4)ℤ, where the explicit scars live.
*Precision on (⇒).* If all invariant states are tracial, the only extremal state is ω_∞, and (E_gen) for ω_∞ means that Φ is ergodic on L²(A, tr). This holds when the dual-unitary edge correlations tr(P·Φ^tQ) Cesàro-vanish for all local P and Q. That is true for h off a countable set (edge channels mixing, lightcone_filtration P1), and it fails at the Clifford gliders. So the equivalence holds verbatim for h outside the countable set where the tracial edge channels have unimodular eigenvalues. The direction that matters, (⇐), holds at every h.

## R2.34 Hostile re-check of R2.33, and whether one leg suffices

**Re-check of the induction (line by line).**
- *Family (a), support.* τ⁻¹ cannot enlarge the support of a Z⋯Z string. The ends do not spread, and interior sites 1..w−2 spread only to their neighbours, which lie in [0, w−1].
- *Family (a), case f₂ ∈ {I, Z}.* Site 0 receives only −Y₀, since site 1 does not spread. Site 1 is a product of {I, −Y₁} with the possible Y₁ spread from site 2, so it lies in {I, Y}.
- *Family (a), case f₂ ∈ {X, Y}.* The Y₀ spread from site 1 cancels −Y₀. Site 1 is a rotated Pauli in span{X, Z}, possibly times Y, and Y·span{X,Z} ⊆ span{X,Z}. It is never zero.
- *Family (a), end combinations.* All six end-type combinations were checked against the kill criterion. Only (Z, Z) survives, and it has width < w.
- *Family (b).* τ(Y₀) = −Z₀ does not spread, and the Z₀ spread from σ₁ ∈ {X, Z} cancels it. Site 1 lies in span{X, Y}·{I, Z} ⊆ span{X, Y}. The right end is symmetric, so the width drops by 2. For w = 3 the single middle site cancels both ends.
- *Witnesses for general w.* Φ-leg: B = T^{−(w−1)}A when l ∈ {X, Z}, or B = T^{−(w−2)}A when l = Y and l₂ ∈ {I, Y}. Φ₊-leg: the mirror, using Φ₊(Z₀), Φ₊(X₀) ∈ Z₀⊗A_{≥1} and Φ₊(Y₋₁) = −Z₀.
- **No gap found.**

**One leg is not enough** (code/closure_one_leg.py, h = 1.1, W = 4). With only the Φ-leg kills:
- 31 free directions remain;
- Z₀ is still killed, consistent with (E) ⇒ z = 0;
- strings such as ZX, ZY, XY, ZIX survive.
So both Φ- and Φ₊-ergodicity are needed for general states. For reflection-invariant states, (E_gen) for Φ implies it for Φ₊ = RΦR (up to time reversal), so one leg suffices there.

**Final shape of the problem.** Strong ETH ⇔ ergodicity of the two light-cone shifts in the GNS space of every extremal invariant state. Nothing on the observable side remains open.

## R2.35 Pinning the mechanism of (E_gen)

**1. Exact formulation as a pair of commuting isometries (proved).**
- Φ(A_{≤0}) ⊂ A_{≤0} and Φ₊⁻¹(A_{≤0}) ⊂ A_{≤0}, with Φ·Φ₊⁻¹ = T⁻². So on H_L := [π(A_{≤0})Ω] we have commuting isometries A = U_Φ, B = U_{Φ₊}⁻¹, with AB = S = U_T⁻².
- Every Φ-invariant vector is a T-translate of one in H_L (P_Φ commutes with T; local B can be translated into A_{≤0}). So (E_gen)_Φ ⇔ the isometry A on H_L has no fixed vector except Ω. Fixed vectors lie in the unitary part ∩_t A^t H_L of the Wold decomposition (the vector form of the light-cone tail).
- The fixed space F is U_T-invariant, and B = S on F. In a factor state U_T is mixing, so F ⊖ ℂΩ is either 0 or infinite-dimensional: **a single non-scalar glider vector forces an infinite, T-homogeneous family of them** (a "glider field", as at h = 0 where F is the Fock space of local gliders).
- Each leg alone is an index-4 shift endomorphism of the half-line; such shifts have many invariant states with non-trivial tail. Ergodicity can only come from the other leg: the pair (A, B) with AB = S.

**2. Physical mechanism (heuristic, consistent with every exact result).**
A Φ-invariant vector is a right-edge glider that survives forever in the background ω. It propagates through the opposite-leg degrees of freedom (the tags W = −Z₀Φ₊(Z₀)). It decays unless (i) the background has no scatterers on the other leg, or (ii) scattering is non-dissipative.
 (i) is excluded for sin 2h ≠ 0: Stage I gives positive entropy on the chiral chain in **every** invariant state (R2.4, aa09b9c), and Lemma P excludes product backgrounds.
 (ii) is the Clifford case: scattering is a Pauli permutation. This is why the collaborator's variance bound runs on the 4h-rotation and degenerates exactly at sin 4h = 0, i.e. h ∈ (π/4)ℤ, where scars exist.
So: E_gen = "positive scatterer entropy (have) + dissipative scattering (sin 4h ≠ 0) ⇒ gliders decay". The variance theorem is one scattering event (contraction factor β(h) < 1 on the overlap support). A proof needs infinitely many independent events, i.e. the contraction iterated along T. That iteration is where the tags must be controlled.

**3. Numerical check of the mechanism** (code/edge_autocorr_eigenstates.py, L = 10, exact joint eigenstates). C_ψ(t) = ⟨ψ|Z₀Φ^t(Z₀)|ψ⟩, t = 1..4; a non-fluctuating glider would give C = z², a persistent one C = G > z².

| h | state | z² | C(1..4) |
|---|---|---|---|
| 0.3 | max-\|z\| | 0.079 | 0.280, 0.222, 0.209, 0.152 |
| 0.3 | top-40 mean | 0.024 | 0.069, 0.148, 0.074, 0.071 |
| 1.1 | max-\|z\| | 0.018 | 0.000, 0.052, 0.004, 0.047 |
| 1.1 | top-40 mean | 0.012 | 0.011, 0.021, 0.008, 0.025 |

- At h = 0.3 the eigenstates with the largest ⟨Z₀⟩ carry a glider with C ≫ z² that decays slowly, at roughly 0.8–0.9 per step — the same scale as the tracial edge rate (|cos 2h| = 0.825, ρ(M_n) → 0.94).
- At h = 1.1 there is no glider at all: C is at the z² scale from t = 1.
- So finite-size ⟨Z₀⟩ is carried by a decaying glider, as Lemma U says it must be, and the decay rate in eigenstates tracks the tracial edge spectrum. Only t ≤ 4 at one size: indicative, not conclusive.

**4. Proof route this suggests.** Show a state-independent contraction: for extremal invariant ω and B in the Z₀ sector,
 ‖P_F π(B)Ω‖² ≤ θ(h)·‖P_F π(B′)Ω‖² for some B′ of the same type, with θ(h) < 1 when sin 4h ≠ 0,
by generalising the collaborator's support-overlap identity (P_R G_{4h}² = P_R G_Y²) from one T²-step to all, using B = S on F to transport it. Then F ⊖ ℂΩ = 0. The single missing estimate is the uniformity of θ over the glider field — equivalently, that conditioning on the tags does not undo the 4h rotation (the W = +1 sector of R2.5).

## R2.36 Iterating the support-overlap identity: what the second step is, and why it does not contract

**Step 1 (collaborator, aa09b9c).** T(Q₋) = (−R⁰)Φ(G_R)Z₁, where Φ(G_R) is a Cesàro limit of *products* ∏(−R^{(j)}). A product of R's is a unitary, so it conjugates the chiral chain by the automorphism θ_R (reflection of ŷ across R_h, a 4h rotation). Commuting it past G_Y² gives P_R G_Y² = P_R G_{4h}², and Maassen–Uffink gives β(h) < 1.

**Step 2.** T²(Q₋) = A_W·W + B_W·W̃ (O(2) cocycle), with
 (A_W, B_W) = Cesàro_k [ −Z̃_{k−1}·(a_k(R), b_k(R)) ],
where (a_k, b_k) = (1 0)·M(R^{(k−2)})⋯M(R^{(0)}) is a **unit vector** depending on the R-configuration: each R^{(j)} = ±1 applies a rotation or a reflection by 2h (det M(ε) = −ε). This is the angle walk of R2.7 in exact form.
- New exact identities: the glider algebra is abelian and W, W̃ are independent over π(𝒞)'', so [G_Y², A_W] = [G_Y², B_W] = 0. Also T²(Q₋)² = A_W² + B_W² − K·Z₁ with K = i[A_W, B_W].
- **Why it does not contract.** A_W and B_W are Cesàro limits of *sums* (functions a_k(R), b_k(R) of the commuting R's), not of unitary products. They do not implement an automorphism of the chain, so commuting them past G_Y² yields no rotated copy G_{θ} of the glider and no second uncertainty pair. The 4h rotation of step 1 is replaced by multiplication by the walk coordinates.
- What step 2 does give: T²(Q₋) is the Z̃-glider weighted by the angle-walk vector. If the walk equidistributes on the circle in the ω-law of the R-process (true for an i.i.d. fair R-process when 2h/π ∉ ℚ), then Cesàro Z̃_{k−1}a_k and Z̃_{k−1}b_k see a glider multiplied by an asymptotically independent, mean-zero phase, and A_W = B_W = 0, hence T²(Q₋) = 0 and z = 0.

**The missing estimate, in final form.** Decorrelation of the Z̃-glider from the angle walk driven by the R-process:
 Cesàro_k ω( X · Z̃_{k−1} · e^{iθ_k(R)} ) → 0 for X in the glider algebra,
where θ_k is the ±2h walk with rotation/reflection steps set by R^{(j)}. This fails at the Clifford points (walk on a 4-point orbit) and is a statement about one explicit classical cocycle over the chiral shift. Positive entropy of the R-process (Stage I) makes the walk non-degenerate but does not by itself give equidistribution relative to the Z̃-glider, since Z̃ and R do not commute on the same qubit.

## R2.37 The angle walk solved exactly: its angle is 2h × the partial sums of the glider string

**Computation.** With M(ε) = [[c, −εs], [−s, −εc]] and a row vector v = (cos θ, sin θ):
 v·M(ε) = (cos(θ+2h), −ε·sin(θ+2h)), i.e. θ ↦ σ·(θ + 2h) with σ := −ε.
So ε = −1 is a rotation by 2h and ε = +1 is a rotation followed by a reflection. Iterating from θ = 0 along R^{(k−2)}, …, R^{(0)} (relabel so the first applied is index 0):
 θ_k = 2h·(σ_k + σ_kσ_{k−1} + ⋯ + σ_k⋯σ_1) = 2h·S_k, S_k := Σ_{j=1}^{k} s_j, s_j := ∏_{i<j}(−R^{(i)}).
The s_j are exactly the strings whose Cesàro mean is the collaborator's G_R, with T(Q₋) = G_R·Z₁.

**Theorem (exact form of T²Q₋).**
 T²(Q₋) = −Cesàro_k Z̃_{k−1}·[cos(2h·S_{k−1})·W + sin(2h·S_{k−1})·W̃],
where S is the partial-sum process of the R-string and Z̃_{k−1} commutes with S_{k−1}.

**Consequences for the mechanism.**
1. *Ballistic sector.* Where the shifted glider is non-zero (G_R = g ≠ 0), S_k = gk + o(k): the phase rotates at frequency 2hg. This sector is already dead: T(Q₋)·T²(Q₋) = 0 and Q₋·T(Q₋) = 0, so both Q₋ and T²(Q₋) vanish where g ≠ 0.
2. *Sub-ballistic sector* (g = 0), the only place T²(Q₋), hence z, can live. There S_k = o(k), and there is a dichotomy:
 - **S_k unbounded** (recurrent/diffusive partial sums). Then e^{2ihS_k} takes infinitely many values when 2h/π ∉ ℚ, and the natural expectation is equidistribution relative to Z̃, giving T²(Q₋) = 0.
 - **S_k bounded**, i.e. the string s_j is a coboundary: the ±1 walk S is confined to a strip {0, …, m}. Then the phase takes finitely many values and nothing forces decay. This is compatible with positive entropy when m ≥ 2, so Stage I does not exclude it. At h = 0 the phase is trivially 1 for every S.
3. So a counterexample to (E) for Z₀ must have, on the support of T²(Q₋): shifted glider G_R = 0 **and** (generically) a strip-confined R-string walk, correlated with the Z̃-sequence. By T-invariance the same must hold for the Ỹ-string of T⁻¹Q₋ and every translate.

**Sharpened target.** Exclude strip-confined string walks: show that for sin 4h ≠ 0 no (T,τ_h)-invariant state has an R-string (equivalently Ỹ- or Z̃-string, by the equal-law property of Ψ_h) whose partial sums stay bounded on a set of positive measure — or that when they do, Z̃_{k−1} decorrelates from S_{k−1} mod (π/h). A bounded walk in strip width m has measured entropy ≤ log₂(2cos(π/(m+2))) < 1, and Maassen–Uffink between the Ỹ- and R-strings requires the two entropies to sum to ≥ log₂(2/(1+|cos 2h|)); this bounds m from below but does not exclude it.

## R2.38 The mechanism as an exact transverse recursion for the light-cone Z-field

**Identification of the walk.** The collaborator's string formula T(Z̃_k) = (∏_{j<k}(−R^{(j)}))·Z₁ says s_k = Z₁·T(Z̃_k). Hence the walk of R2.37 is
 S_k = Z₁·T(N_k), N_k := Σ_{j=1}^{k} Z̃_j,
the **counting process of the Z̃-sequence itself, on the neighbouring light-cone line**. No auxiliary R-process is needed.

**Exact recursion (all h).** Write ζ^{(n)}_k := T^n(Z̃_k) for the Z-field on line n and N^{(n)}_k for its partial sums. Then, from T²(Z̃_{k+1}) = −Z̃_k·Φ^k(W) and Φ^k(W) = cos(2hS_k)W + sin(2hS_k)W̃,
 ζ^{(2)}_{k+1} = −ζ^{(0)}_k · [cos(2h·N^{(1)}_k)·W + sin(2h·N^{(1)}_k)·Z₁W̃],
and its T-translates. Line n+2 equals line n multiplied by a rotation whose angle is 2h × the running count on line n+1. This is a second-order (wave-type) recursion in the transverse direction; the field h enters only as the coupling 2h between a line and the count on its neighbour. (Index conventions as in R2.37; hand-derived, not yet machine-checked.)

**Reading off the mechanism.**
- Glider on line n+2 = Cesàro mean of [line n × phase(2h·count of line n+1)].
- If line n+1 carries a glider (mean g ≠ 0), the phase winds at rate 2hg and lines n, n+2 must have none — this *is* glider orthogonality, now with its cause visible.
- If line n+1 has mean 0 with unbounded count, the phase scrambles (2h/π ∉ ℚ) and line n+2 inherits nothing from line n: gliders cannot propagate transversally. T-invariance then forces z = 0.
- The only way a glider propagates from line n to line n+2 is a **bounded count on line n+1**: the Z̃-sequence there is a bounded coboundary under Φ (e.g. period-2 alternation, a Φ-eigenvalue −1 glider). Clifford scars realise this trivially (phase ≡ 1 or a 4-point orbit).

**(E) for Z₀ is therefore implied by:**
 (C1) no invariant state at sin 4h ≠ 0 has a Z̃-sequence that is a bounded Φ-coboundary on a set of positive measure, and
 (C2) for unbounded zero-mean counts, Cesàro_k ζ^{(0)}_k·e^{2ih N^{(1)}_k} = 0.
The collaborator's theorem excluding local Φ-eigenoperators for all unimodular eigenvalues (including −1) is the local shadow of (C1).

## R2.39 Recursion machine-checked; what eigenstate two-point data can and cannot test

**Checked exactly** (code/walk_recursion_check.py, Pauli-sum algebra, h = 1.1, residuals 0):
- s_j = ∏_{i<j}(−R^{(i)}) = Z₁·T(Z̃_j) for j = 1, 2, 3;
- Φ^k(W) = cos(2hS_k)W + sin(2hS_k)W̃ with S_k = s₁ + ⋯ + s_k, for k = 2, 3 (k = 1 is the O(2) step);
- T²(Z̃₂) = −Z̃₁Φ(W).
So the transverse recursion of R2.38 holds with the stated conventions.

**Caveat on testing (C1) numerically.** By T-invariance every light-cone line has the same law, so unconditional statistics of the count (e.g. ⟨N_k²⟩ = k + 2Σ_t (k−t)C_ψ(t) from R2.35) cannot distinguish "bounded count on line 1 where line 0 carries the glider" from anything else: the dichotomy is conditional on the glider supports, which are orthogonal operator supports (Q₋·TQ₋ = 0), not events in a single eigenstate's two-point data. A real test needs the four-point object ω(Z̃_a Z̃_b · T(Z̃_c)T(Z̃_d)) (count variance on line 1 weighted by the line-0 glider), which is the next computation if wanted.

## R2.40 Four-point test of (C1): the neighbouring count is diffusive, not trapped (code/glider_weighted_count.py, L = 10)

Quantity: ⟨(N¹_k)²⟩ for the count N¹_k = Σ_{j≤k} T(Z̃_j) on line 1, in an eigenstate ψ ("plain") and in the glider-weighted state G_Kψ/‖G_Kψ‖ with G_K = K⁻¹Σ_{a≤K} Z̃_a on line 0 (K = 4).

| h | state | plain, k = 1..4 | glider-weighted, k = 1..4 |
|---|---|---|---|
| 0.3 | max \|z\| = 0.282 | 1, 2.56, 4.56, 6.99 | 1, 2.08, 3.16, 4.21 |
| 0.3 | typical | 1, 2.22, 3.48, 4.67 | 1, 1.92, 2.93, 3.96 |
| 1.1 | max \|z\| = 0.133 | 1, 2.00, 3.10, 4.21 | 1, 2.05, 3.05, 4.00 |

- Plain count in the large-z state at h = 0.3 is super-diffusive (the line's own glider: ballistic part).
- Conditioned on the line-0 glider, the line-1 count has variance ≈ k: the ballistic part is removed (glider orthogonality) and what remains is an **uncorrelated ±1 walk**. A trapped count would saturate (alternation gives 1, 0, 1, 0). No sign of trapping, so (C1)-type states are not what carries finite-size magnetization.
- **Quantitative consistency.** For an uncorrelated ±1 count, E[e^{2ihN_k}] = (cos 2h)^k. So the recursion of R2.38 predicts that a glider is damped by |cos 2h| per step by phase scrambling. This is exactly the leading tracial edge eigenvalue (spec M₁ = {0, cos 2h}) and matches the eigenstate glider decay observed in R2.35 (≈ 0.8–0.9 per step at h = 0.3, cos 0.6 = 0.825).

**Mechanism, pinned.** Gliders on one light-cone line are dephased by the Z-count on the neighbouring line through the phase e^{2ih·count}. With an uncorrelated count the damping is |cos 2h| per step; at h ∈ (π/2)ℤ there is no dephasing (scars), and structured counts (Clifford) can refocus. (E) for Z₀ = "the neighbouring count cannot stay phase-coherent with the glider".
Caveats: K = k ≤ 4 at one size; G_K is a crude glider proxy; indicative only.

## R2.41 Theorem (exact dephasing identity for the edge two-point function)

Let ω be (T,τ_h)-invariant, C(t) := ω(Z̃₀Z̃_t) the edge autocorrelation (so ‖Q₋Ω‖² = Fejér-lim C), and T(N_t) := Σ_{j=1}^{t} T(Z̃_j) the count on the neighbouring line. Then for every t ≥ 1 and every h,
 **C(t) = ω( Z̃₀ Z̃_t · e^{−2ih·T(N_t)} ).**

*Proof.* T²-invariance: C(t) = ω(T²(Z̃₁Z̃_{t+1})) = ω(Z̃₀W·Z̃_tΦ^t(W)) (R2.38, two minus signs). W commutes with the chain, Φ^t(W) = cos(2hS_t)W + sin(2hS_t)W̃, W² = 1, WW̃ = −iZ₁, and S_t = Z₁T(N_t) gives sin(2hS_t) = Z₁ sin(2hT(N_t)). Hence W·Φ^t(W) = cos(2hT(N_t)) − i sin(2hT(N_t)). ∎
(The operator is self-adjoint: Z̃_t commutes with T(N_t) and Z₀ anticommutes with it.)

*Numerical check* (code/dephasing_identity_check.py, L = 10, h = 1.1, three eigenstates, t = 1..4): both sides agree to 4 digits; the opposite sign of the phase does not.

**Consequences.**
1. Equivalent form: ω(Z̃₀Z̃_t·(1 − e^{−2ihT(N_t)})) = 0. The edge two-point function is a fixed point of dephasing by the neighbouring count.
2. *Independence ⇒ no glider.* If the pair-observable Z̃₀Z̃_t on line 0 were independent of the line-1 count with uncorrelated ±1 steps, the identity reads C(t) = C(t)·(cos 2h)^t, so C(t) = 0 for all t ≥ 1 whenever sin 2h ≠ 0; then ‖Q₋Ω‖ = 0 and z = 0. Any surviving edge correlation must be exactly compensated by correlation between line 0 and the phase of the line-1 count.
3. The same derivation gives a family: for any finite index set, ω(∏_a Z̃_{a+1}) = ω(∏_a (−Z̃_a Φ^a(W))), i.e. every Z̃-correlator on a line equals the correlator one step back dressed by neighbouring-count phases. This is the complete set of T²-constraints on the edge process, in closed form.

**Mechanism, final form.** (E) for Z₀ ⇔ the fixed-point equations of consequence 3 have only the trivial solution C ≡ 0 among (T,τ_h)-invariant states. The non-trivial solutions at Clifford h are those where e^{−2ihT(N)} is ±1/±i-valued and can be absorbed by signs.

## R2.42 What one dephasing identity can and cannot bound; the route through all transverse orders

**Sector analysis of R2.41.** Put Y := Z̃₀Z̃_t (self-adjoint unitary) and θ := 2h·T(N_t). Then Yθ = −θY (Z₀ anticommutes with every T(Z̃_j), Z̃_t commutes), so on each sector |θ| = φ the pair (θ, Y) is (φσ_z, σ_x) and the identity ω(Y(1 − e^{−iθ})) = 0 reads
 Σ_φ p_φ·sin(φ/2)·⟨ sin(φ/2)σ_x + cos(φ/2)σ_y ⟩_φ = 0, while C(t) = Σ_φ p_φ⟨σ_x⟩_φ.
- t = 1: θ = ±2h always, so |C(1)| ≤ |cos h|. (Weaker than the T1 bound (2/π)|cos h|; a consistency check.)
- General t: one linear constraint cannot bound C(t) unless the distribution p_φ of the count is controlled; mass at count 0 (t even) is unconstrained. So a single identity reproduces the trapping loophole (C1) and nothing more. **Kill:** bounding C(t) from R2.41 alone.

**Route (not yet proved): use all transverse orders with clustering.**
- Applying T^{2m}-invariance instead of T² dresses Z̃₀Z̃_t with count phases from lines 1, 3, …, 2m−1: from T⁴(Z̃_{k+2}) = Z̃_k·Φ^k(W)·T²(Φ^{k+1}W) and T²(Φ^jW) = cos(2hT²S_j)T²W + sin(2hT²S_j)T²W̃, the m-th identity has the form
 C(t) = ω( Z̃₀Z̃_t · 𝒟^{(1)}𝒟^{(3)}⋯𝒟^{(2m−1)} ), 𝒟^{(n)} a phase of the line-n count
 (exact operator ordering and index shifts for m ≥ 2 still to be derived and machine-checked).
- In an extremal state that is T-clustering, lines far from line 0 are asymptotically independent of Z̃₀Z̃_t. So C(t) is controlled by the conditional expectation of a product of ~m phases given the near lines. If that product has conditional mean → 0 as m → ∞ (no phase-locking across infinitely many lines), then C(t) = 0 for every t ≥ 1, hence ‖Q₋Ω‖ = 0 and z = 0.
- This converts (E) for Z₀ into a **transverse** statement: the count-phase field e^{−2ih·count} on successive light-cone lines is not a multiplicative coboundary in the T-direction. Transverse (spatial) clustering is exactly what extremal/factor invariant states provide for free, which is why this is the first route where the available soft input points in the right direction.
- Clifford check: at h ∈ (π/4)ℤ the phases are 4th roots of unity and can telescope across lines; the scars are such coboundaries.

Next: derive the m = 2 identity exactly (ordering of W-type operators on overlapping sites), verify on eigenstates, then attempt the conditional-mean estimate.

## R2.43 RETRACTION of the R2.42 "all transverse orders + clustering" route

Deriving the m = 2 identity exposed that the route is vacuous.
- Exact: T⁴(Z̃_{k+2}) = Z̃_k·Φ^k(W)·T²(Φ^{k+1}W), so C(t) = ω(Z̃₀Z̃_t·W·T²(ΦW)·Φ^t(W)·T²(Φ^{t+1}W)).
- But T^{2m}Φ^m = Φ₊^m, so the m-th identity is nothing but **Φ₊-invariance of ω applied to Y := Z̃₀Z̃_t**: C(t) = ω(Φ₊^m(Y)). It is a one-point function, constant in m; there is no correlation to decay and clustering has nothing to act on.
- The "product of independent far-line phases" picture is also wrong at the operator level: the line-3 phases are not functions of a commuting count. Example: T²(R^{(1)}) = R^{(0)}·e^{2ih·Z₀W}, which does not commute with W̃. The dressing operator Y·Φ₊^m(Y) is nested, overlaps the near region for every m, and does not factor into near × far.
- **Kill:** R2.42 route. **Constraint:** T^{2m}-identities for Z̃-correlators are Φ₊-invariance in disguise; they add nothing beyond m = 1 combined with (E_gen) for the other leg.

What survives from this thread (all exact and checked): the angle-walk solution θ_k = 2h·S_k (R2.37), the transverse recursion (R2.38–39), the dephasing identity (R2.41), its sector form and |C(1)| ≤ |cos h| (R2.42 first half), and the numerical picture that the glider-conditioned neighbouring count is diffusive with damping |cos 2h| per step (R2.40).

One honest by-product: with V_m := Y·Φ₊^m(Y), ω(Y·V_m) = C(t) for all m while Cesàro_m ω(V_m) = ‖P_{Φ₊}YΩ‖² (= C(t)² if Φ₊ is ergodic). So "Y independent of its own Φ₊-dressing" would force C ∈ {0, ±1}; the content of (E) is again a decoupling between the two legs, here between Y and Φ₊^m(Y)Y.

## R2.44 Symmetries of the invariant-state class: one leg suffices; infinite-volume time reversal

**Reflection.** R(A_j) = A_{−j} satisfies RTR = T⁻¹, RτR = τ, hence RΦR = Φ₊. ω ↦ ω∘R preserves (extremal) (T,τ_h)-invariance and U_R intertwines the GNS spaces, so
 (E_gen)_{Φ₊} for ω ⇔ (E_gen)_Φ for ω∘R.
**Corollary.** The hypothesis of Theorem R2.33 over the whole class reduces to a single leg:
 strong ETH ⇐ for every extremal (T,τ_h)-invariant state, U_Φ has no invariant vector beyond ℂΩ.
(R2.34's "one leg is not enough" is a statement about a single state; over the class, one leg is enough.)

**Time reversal (new in infinite volume).** σ := Ad ⊗_j (Y_j+Z_j)/√2, i.e. X ↦ −X, Y ↔ Z. Then στσ = τ⁻¹ and σT = Tσ (machine-checked on X, Y, Z and a 4-site string: code/time_reversal_check.py; this is the infinite-volume form of the collaborator's ring identity ΣUΣ ∝ U†). Consequences:
- σΦσ = Φ₊⁻¹; with θ := σR: θΦθ = Φ⁻¹, θΦ₊θ = Φ₊⁻¹, θTθ = T⁻¹, θτθ = τ⁻¹ (a PT symmetry).
- ω ↦ ω∘σ and ω ↦ ω∘θ preserve the class of extremal invariant states; (ω∘σ)(Z₀) = ω(Y₀) = −ω(Z₀).
- The exceptional set and all bounds are symmetric under these maps; in particular a counterexample state comes in a quadruple {ω, ω∘R, ω∘σ, ω∘θ}.

No kill follows from the symmetries alone (they permute invariant states rather than fixing one), but they cut the remaining problem to: **edge ergodicity of the single automorphism Φ in every extremal invariant state.**

## R2.45 Head-on attempt at (E_gen): what was tried, and one unconditional by-product

**Attempts (all fail to close).**
1. *Modular/standard-subspace form of the pinned-edge anticommutation.* Re⟨π(X₀C)Ω, ξ_B⟩ = 0 for all self-adjoint C ∈ A_{≥1} says X₀ξ_B ∈ i·cl(N′_sa Ω) with N = π(A_{≥1})″. But X₀Q_B is already an anti-self-adjoint element of N′, so this is automatic. Kill.
2. *Local-perturbation argument.* ω(X₀Φ^t(C)X₀) = ω(Φ^{−t}(X₀)CΦ^{−t}(X₀)) with Φ^{−t}(X₀) = Y₀W_t; for C ∈ A_{≤−1} this is ω(C), for C in the Z₀ sector it is −ω(C). Only reproduces the anticommutation. Kill.
3. *Split/MPS structure.* For pure finitely correlated states the glider lies in π(A_{≤0})″ ∩ π(A_{≥1})′ and nothing in the Schmidt structure forbids it; the half-chain spectrum condition under the cut gate e^{−iπ/4 Z₀Z₁} is a non-trivial constraint but not a contradiction I can derive. No proof of the MPS case at general bond dimension.
4. *Extra anticommuting partners for (A, Q_B).* Gliders from the other leg sit on a disjoint half-line and commute with Q_B; T^{±1}-gliders commute with A. No third mutually anticommuting element with expectation ∝ ω(A). Kill.

**By-product: quantitative Lemma U (unconditional, every h, every invariant ω).** Let A be a Pauli string satisfying the pinned-edge criterion with witness B = T^jA, and Q_B a glider (WOT-Cesàro limit of π(Φ^tB), t ≥ 1). Then {π(A), Q_B} = 0, A² = 1, ω(Q_B) = ω(A) =: x, and with G_B := ω(Q_B²) ≤ 1:
 (αA + βQ_B)² = α² + β²Q_B² ⇒ (α+β)²x² ≤ α² + β²G_B for all real α, β ⇒ **x² ≤ G_B/(1 + G_B)**.
Consequences:
- G_B ≥ x²/(1 − x²): a non-zero expectation forces the glider second moment strictly above x² (Lemma U with a margin).
- **|ω(A)| ≤ 1/√2 for every Pauli string satisfying the criterion, at every width** — in particular for the apex family XXX, XYX, XZX (previous best: ≈ 0.72 numerical at one h) and for Y₀/Z₀ (recovering the old 1/√2).
- For Z₀ (A = Y₀, B = Z₀): z² ≤ G/(1+G) with G = ω(Q₋²); with the collaborator's G ≤ ⅓ band this gives |z| ≤ ½, no improvement.

**Status.** No proof of (E_gen). The statement is unique ergodicity of the (T,τ_h)-action in disguise (R2.33), and none of the available exact structure forces it.

## R2.46 Exact commutation between light-cone lines; the two-line algebra is the Ising order/disorder pair

**Sign rule (proved for neighbouring lines; machine-checked a, j ≤ 3 in code/line_signs.py).**
T(Z̃_j) = s_j·Z₁ with s_j = ∏_{i<j}(−R^{(i)}), and Z̃_a anticommutes with R^{(a)} only. Hence
 Z̃_a and T(Z̃_j) **anticommute iff j > a**, commute iff j ≤ a. (All h.)
Two lines apart: commute if j ≤ a + 1, otherwise indefinite (h-dependent); three apart: commute if j ≤ a + 2 (checked), then mixed.

**Two-line algebra.** With u_a := Z̃_a (line 0) and v_j := T(Z̃_j) (line 1), the relations are those of
 v_j = σ^z_j, u_a = ∏_{i>a} σ^x_i,
i.e. an Ising spin and its disorder string. So ‖Σ_{a≤N}u_a + Σ_{j≤N}v_j‖ ≥ N (x-polarise the first m sites, z-polarise the rest), and the two-line average has norm ≥ ½ for every h.
- This is the exact algebraic reason the universal bound |ω(Z₀)| ≤ ½ is sharp and h-independent: **two adjacent lines carry no h-dependence at all.** Glider orthogonality Q₋T(Q₋) = 0 is "order and disorder parameters cannot both be non-zero".
- **Constraint.** Any proof of (E) must use at least three lines (x = 0, 1, 2), where the first h-dependent, indefinite commutators appear — exactly the pairs (a, j) with j ≥ a + 2 at distance two.

**By-product.** For B_t := Z̃₀Z̃_t (t ≥ 1): {B_t, T(B_t)} = 0 (three commuting pairs, one anticommuting). Hence C(t)² + C(t)² ≤ 1, i.e. **|ω(Z̃₀Z̃_t)| ≤ 1/√2 for every t ≥ 1**, every h, every invariant state — the first unconditional bound on the whole edge autocorrelation (equivalently on all Ỹ-block expectations ω(Ỹ₁⋯Ỹ_t)).

## R2.47 The three-line algebra made explicit; why no finite number of lines can prove (E)

**Explicit model.** Lines 0, 1, 2 generate (up to a parity at chiral site 0) the algebra chain ⊗ M₂(tag), where the chain is ⊗_{k≥0}C_k with r_i := R^{(i)} diagonal, and the tag qubit is spanned by (W, W̃, Z₁) (W, W̃ anticommute, WW̃ = −iZ₁, all commute with the chain):
 line 0: ζ⁰_a = Z̃_a (flips r_a);
 line 1: ζ¹_j = s_j(r)·Z₁, s_j = ∏_{i<j}(−r_i);
 line 2: ζ²_{k+1} = −Z̃_k·W(2h·S_k(r)), W(θ) := cos θ·W + sin θ·W̃, S_k = Σ_{j≤k}s_j.
Checks: (line 1, line 2) satisfy the same Ising order/disorder relation as (line 0, line 1) (anticommute iff j ≤ k), as T-covariance requires.

**(E) as a marginal problem.** T maps alg(lines 0,1) isomorphically onto alg(lines 1,2). A (T,τ_h)-invariant state restricts to a Φ-invariant state μ on the Ising-pair algebra whose copies on (0,1), (1,2), (2,3), … are marginals of one state on all lines. So:
 (E) ⇔ every Φ-invariant Ising-pair state μ that extends to a T-invariant state on the infinite stack of lines, with twist 2h between next-nearest lines, has zero order parameter.
This is a quantum marginal (monogamy) problem; its n-line truncations are exactly the width-W SDP relaxations already computed.

**Correction to R2.46's closing suggestion.** A finite number of lines cannot prove (E): the collaborator's certified values are strictly positive at every finite width (≈ 0.31 at W = 5, 0.24 at W = 8, 0.227 at W = 9 for h = 1.1, decaying only like W^{−0.5}), and his Anderson-lifting obstruction shows |ω(Z₀)| → 0 needs unbounded range. Three lines are *necessary* for any h-dependence, not sufficient. A proof must be a genuinely infinite-stack (thermodynamic) argument.

**Heuristic transport rule from the explicit model (not a theorem).** For unimodular λ let Q^x_λ := Cesàro_k λ^{−k}ζ^x_k (twisted glider on line x; λ = 1 is the glider). On a sector where line 1 has glider value g and bounded fluctuation (S_k = gk + O(1)), the line-2 formula gives
 Q²_λ ≈ −[dressed Q⁰ at frequencies λ·e^{±2ihg}]·(tag),
i.e. **a glider of value g on the middle line shifts the Φ-frequency by ±2hg between the outer lines**; with g = 0 and unbounded fluctuation the dressed field has no point spectrum and nothing is transmitted. For irrational hg/π a persistent configuration would need weight on infinitely many frequencies with total weight ≤ 1. Making this rigorous requires controlling S_k − gk, which is the same count-fluctuation problem as (C1)/(C2).

## R2.48 Extending the variance theorem across many lines: structurally cannot give zero

**Attempt.** Accumulate entropy/uncertainty constraints across lines of the same parity (the lines whose gliders can be simultaneously non-zero), generalising the collaborator's one-step bound β(h) < 1.

**Why it cannot prove (E), even in principle.**
1. *Uncertainty relations only cap.* A glider of magnitude m on a set caps the measured string entropy there by H₂((1+m)/2); Maassen–Uffink-type inequalities bound sums of such entropies from below. With k equatorial bases the optimal constraint is of the form H₂((1+m)/2) ≥ c_k with c_k bounded away from 1 (a qubit polarised along the rotation axis has full entropy in every equatorial basis). So any number of lines yields m ≤ m_k(h) with m_k bounded below by a positive constant (≈ ½ in the many-basis limit). Entropy/uncertainty can never force m = 0. **Kill** (for exact zeros; caps remain valid).
2. *Only the first step is tag-free.* The identity P_R G_Y² = P_R G_{4h}² uses that T^{±1}(Q₋) are pure Ỹ- and R-strings. Lines ±3 involve the tag-dressed fields of R2.38, so there is no 8h-rotated string basis to feed into a further uncertainty relation.
3. *U(1) cannot reach the neutral sector.* The exact relation ω(Ỹ₁⋯Ỹ_t) = ω(R⁰⋯R^{t−1}) is a single 2h-rotation equality B_t(0) = B_t(2h), not invariance under the rotation group; and even full U(1)-invariance would kill only odd-t strings (even-t strings have a neutral hopping component, e.g. ½(Ỹ₁Ỹ₂ + X̃₁X̃₂)).

**Constraint (for the collaborator's Stage II as well).** Exact vanishing needs a *rigidity* mechanism (uniqueness/equality case), not an inequality: either an unbounded anticommuting family (rays), an ergodic theorem plus the X₀-flip (Lemma U), or a Rudolph-type argument producing invariance under a group that moves Z̃. Uncertainty-based entropy bounds are a valid source of caps and of Stage I, nothing more.

**Summary of the proof effort (R2.35–R2.48).** Established exactly: the reduction strong ETH ⇐ edge ergodicity of Φ in extremal states (R2.33, R2.44); the transverse recursion and dephasing identity (R2.37–R2.41); the inter-line sign rule and Ising-pair structure (R2.46); the infinite-stack marginal formulation (R2.47); quantitative Lemma U and the 1/√2 bounds (R2.45–R2.46). Ruled out as proof routes: single-identity bounds, higher transverse orders, finite numbers of lines, entropy accumulation, U(1) symmetry, self-duality, soft ergodic theory. Not found: the rigidity mechanism itself.

## R2.49 WARNING — possible counterexample at generic h: the chiral-index eigenspace carries non-thermal X₀X₁

Looking for a rigidity mechanism I re-read the collaborator's chiral-involution theorem (clifford_phase_portrait…tex, Thm chiral-inv): for even L, ΣU_hΣ = (−i)^L U_h† forces an exactly degenerate eigenspace 𝒦 = ker(U_h − λ±) of dimension ≥ 2^{L/2−2}, **for every h**. His table caption remarks that X₀X₁ "saturates" inside it. I tested this directly (code/chiral_index_subspace_xx.py): extreme eigenvalues of P_𝒦·(L⁻¹Σ_j X_jX_{j+1})·P_𝒦. The operator is T-invariant and 𝒦 is T-invariant, so the extreme value is attained on a joint (U_h, T)-eigenvector.

| L | h | λ | dim 𝒦_λ | max \|⟨X₀X₁⟩\| | random-subspace scale 2√(d/(L·2^L)) |
|---|---|---|---|---|---|
| 6 | 1.1 | ±i | 4, 8 | 0.333, 0.382 | 0.20, 0.29 |
| 8 | 1.1 | ±1 | 10, 20 | 0.379, 0.329 | 0.14, 0.20 |
| 10 | 1.1 | ±i | 40, 16 | 0.335, 0.299 | 0.125, 0.079 |
| 12 | 1.1 | ±1 | 84, 36 | 0.311, 0.325 | 0.083, 0.054 |
| 10 | 0.3 | ±i | 40, 16 | 0.482, 0.444 | |
| 10 | 0.7 | ±i | 40, 16 | 0.363, 0.198 | |

(⟨Z₀⟩ = ⟨X₀⟩ = 0 exactly in 𝒦, as his theorem says. At h = 1.1 the extreme values are negative, ≈ −0.3, the same sign as the h = π/4 stabilizer scar's −¼; only a few vectors per eigenspace are extreme.)

**Reading.** At h = 1.1 the maximal |⟨X₀X₁⟩| over exact joint eigenvectors is ≈ 0.31–0.38 for L = 6, 8, 10, 12 with no visible decay, while the scale expected for a structureless subspace of that dimension falls from 0.2 to 0.05–0.08. If this persists as L → ∞ along even L:
- strong ETH in the literal "every eigenvector" form **fails for X₀X₁ at generic h** (the failure sits in an exactly degenerate, index-protected eigenspace, so it is a statement about eigenvectors chosen inside that eigenspace);
- weak limits give a (T,τ_h)-invariant state with ω(X₀X₁) ≠ 0, so unique ergodicity and (E_gen) are **false** at generic h, and the "exceptional set" is not countable. This would also explain why no rigidity mechanism could be found.
- Consistent with every proven result: X₀X₁ is not a ray observable; R2.18 gives ω(X₀X₁) = ω(R_hW) with no bound; ⟨Z₀⟩ = 0 in 𝒦, in line with Z₀ decaying like L^{−0.9} on rings; the reduction R2.33 is unaffected (it is an implication).

**Caveats.** L ≤ 12 only; four sizes. Not a proof. The values could still decay slowly. Odd L has no such eigenspace (Tr Σ = 0), so an "odd-L" or "non-degenerate eigenvector" form of strong ETH may survive.

**What decides it.** (i) L = 14, 16 for 𝒦 (needs a filtered/Krylov projector onto ker(U − λ±), not dense diagonalisation); (ii) an analytic lower bound on ‖P_𝒦 X₀X₁ P_𝒦‖ from the index structure (Σ and RΣ fix X_jX_{j+1}-densities, so a twisted-trace identity may give it); (iii) by R2.33/R2.31 such a state must carry a persistent Φ-glider for the witness X₋₁X₀ — checkable in these eigenvectors.

## R2.50 CORRECTION to R2.49: the counterexample evidence does not hold up

**1. The comparison scale in R2.49 was wrong.** 𝒦 lies entirely in the momentum sectors k ∈ {0, π} (collaborator's theorem). Inside a fixed momentum sector the translation-averaged density L⁻¹ΣX_jX_{j+1} has the same normalised Hilbert–Schmidt size as a single X₀X₁ (no 1/√L reduction), and the sector has dimension 2^L/L. The correct structureless-subspace scale is 2√(d_k/2^L) with d_k ≈ dim 𝒦/2:

| L | observed max \|⟨X₀X₁⟩\| (h = 1.1) | corrected random scale |
|---|---|---|
| 6 | 0.33, 0.38 | 0.61 |
| 8 | 0.38, 0.33 | 0.48 |
| 10 | 0.34, 0.30 | 0.33 |
| 12 | 0.31, 0.33 | 0.24 |

At these sizes 𝒦 fills 18–47% of its momentum sectors; the observed values are at or below the random scale up to L = 10 and only mildly above it at L = 12. **This is not evidence of non-thermal eigenvectors.** The asymptotic prediction 2·2^{−L/4}-type decay only separates from a plateau at L ≳ 16.

**2. The index does not protect X₀X₁.** Exact identity (V := phase·U_h with Σ′VΣ′ = V†, Σ′ = R′Σ a fixed-point-free reflection times Σ, Tr Σ′ = 2^{L/2}):
 Tr_𝒦(Σ′A) = lim Cesàro_t Tr(Σ′·V^{−2t}A), and Tr(Σ′B) = ±2^{L/2} or 0 for Pauli strings (non-zero iff B_{R′j} = ±σ(B_j)).
Numerically (code/twisted_trace_xx.py, h = 1.1), for A = X_jX_{j′} across a fold bond, K(t) := Tr(Σ′V^{−2t}A)/2^{L/2} is −1 at t = 0, **exactly 0 for 1 ≤ t < L/2** (dual-unitary light cone), and small and erratic after wrap-around; its Cesàro mean over t ≤ 40 is −0.14 (L = 8), −0.06 (L = 10), dominated by the t = 0 term. So the Σ′-twisted trace of X₀X₁ on 𝒦 is not bounded away from zero; no index-type lower bound exists by this route.

**Status of the disproof attempt.** No analytic or numerical support for a generic-h counterexample. R2.49's "WARNING" is withdrawn; what remains true is only that 𝒦 is an exactly degenerate eigenspace of dimension ≳ 2^{L/2} at every h, in which "every eigenvector" strong ETH must be read as a statement about ‖P_𝒦AP_𝒦‖, expected to decay like 2^{−L/4}. Deciding it numerically needs L ≥ 16.

## R2.51 REINSTATED, with stronger evidence: an area-law scar at generic h inside the chiral-index eigenspace

**Retraction of R2.50 item 1.** My "corrected scale" there was itself wrong: restricted to a momentum sector, X₀X₁ *is* the translation average and has normalised Hilbert–Schmidt size L^{−1/2}; the structureless-subspace scale is 2√(d_k/2^L) with d_k the eigenspace dimension **in that sector** (= 2^{L/2−2} exactly for k = 0, π and each λ±). R2.50 item 2 (twisted trace not protected) stands but does not bear on a single outlier vector.

**Momentum-resolved computation** (code/chiral_scar_momentum_sector.py; exact diagonalisation of U_h in the k = 0 sector, h = 1.1). Spectrum of P_𝒦 X₀X₁ P_𝒦 in each (k = 0, λ±) eigenspace:

| L | d_k | lowest three eigenvalues (λ₊ / λ₋) | highest | random scale |
|---|---|---|---|---|
| 12 | 16 | −0.275, −0.13, −0.09 / −0.304, −0.13, −0.10 | 0.15 | 0.124 |
| 14 | 32 | −0.291, −0.10, −0.08 / −0.300, −0.17, −0.10 | 0.11–0.14 | 0.088 |
| 16 | 64 | **−0.301**, −0.08, −0.08 / **−0.297**, −0.09, −0.09 | 0.08–0.10 | 0.062 |

- There is **one isolated outlier per sector at ⟨X₀X₁⟩ ≈ −0.30**, stable from L = 12 to 16, while the rest of the spectrum shrinks with the random scale. (k = π at L = 12, 14 shows the same.)
- **Entanglement** (code/chiral_scar_entanglement.py): the outlier's half-chain entropy is 3.07–3.14 bits at L = 12 and 3.10–3.18 bits at L = 14 — not growing — versus 5.1–5.2 and 6.1–6.3 bits (near Page) for a typical vector of the same eigenspace. It is an **area-law eigenvector**.
- Consistency with proven results: in the outlier ⟨Z₀Z₁⟩ = ⟨Y₀Y₁⟩ ≈ 0 (rays) and ⟨Z₀⟩ = ⟨X₀⟩ = 0.
- h-scan at L = 12 (k = 0): an isolated negative outlier is present at h = 0.2, 0.5, 0.9, 1.0, 1.1, 1.3 and at π/4 (values −0.19 to −0.43, finite-size scatter ≈ 0.05).

**Conclusion (numerical, L ≤ 16).** At h = 1.1 the self-dual KIM on even rings has exact joint (U_h, T) eigenvectors with ⟨X₀X₁⟩ ≈ −0.30 and area-law entanglement, located in the index-protected eigenspace ker(U_h − λ±). If this persists — and the stability plus area law make that likely — then:
- strong ETH in the "every eigenvector" form is false for X₀X₁ at generic h on even rings;
- the weak limit is a non-tracial (T,τ_h)-invariant state, so unique ergodicity and (E_gen) fail at generic h. The search for a rigidity proof (R2.35–R2.48) was aimed at a false statement.
- What survives: all unconditional theorems (rays, bounds, reduction R2.33 as an implication), and possibly strong ETH for Z₀ and for odd L / non-degenerate eigenvectors.

**Next (constructive disproof).** The outlier is area-law, so it should be an exact finitely-correlated state. Extract its MPS (bond dimension from the Schmidt spectrum, which shows degenerate pairs/quadruplets), identify the closed form — the natural guess is a deformation of the h = π/4 stabilizer scar (⟨X₀X₁⟩ = −¼) protected by Σ — and prove U_h-invariance analytically.

## R2.52 Anatomy of the generic-h scar (L = 12; code/chiral_scar_structure.py)

**Four-dimensional scar multiplet.** The outliers in (k = 0, π) × (λ₊, λ₋) span a 4-dimensional space. Diagonalising the single-bond X₀X₁ inside it gives states that are (automatically) T²- and U_h²-invariant but not T- or U_h-invariant:

| h | ⟨X₀X₁⟩ eigenvalues in the span | cos 2h |
|---|---|---|
| 1.10 | −0.575, −0.570, −0.045, −0.026 | −0.589 |
| 1.25 | −0.796, −0.794, −0.015, −0.007 | −0.801 |
| 1.40 | −0.932, −0.927, −0.030, −0.016 | −0.942 |

- **Dimerised, period 2:** ⟨X_jX_{j+1}⟩ ≈ cos 2h on every other bond and ≈ 0 on the rest; T exchanges the two patterns. Hence the translation-averaged value ω(X₀X₁) ≈ ½cos 2h (−0.294 at h = 1.1, matching the L = 16 outliers −0.297/−0.301).
- **Entanglement:** ≈ 1 bit across a weak bond (two nearly equal Schmidt weights 0.49, 0.49), ≈ 3 bits across a strong bond (eight nearly equal weights ≈ 0.125). Block entropies S(1 site) = 1.000, S(strong dimer) = 1.06, S(two dimers) = 1.21, S(three dimers) = 1.26: close to a two-component cat of products of dimers, with small dressing (dimer density-matrix tail ≈ 0.006 at h = 1.1, 0.0016 at h = 1.25).
- Strong-bond two-site Paulis (h = 1.1): XX = −0.575, XY = YX = −0.396, XZ = ZX = 0.396, YZ = ZY = 0.201; single-site expectations vanish.
- For h between π/4 and ≈ 1 the picture at L = 12 is less clean (several competing outliers; a second family attached to the π/4 stabilizer scar is likely), so the clean identification is for h ∈ [1.1, 1.4]; the family connects to h = π/2 as cos 2h → −1.

**Exact product-of-dimers ansatz: fails, but shows the mechanism.** Write a dimer as e^{+iπ/4 ZZ}(u ⊗ v). One Floquet step maps a product of such dimers on even bonds to a product on odd bonds iff the two-site gate SWAP·e^{iπ/4 XX}·(k ⊗ k) (k = e^{−iπ/4 X}) acting on (e^{−ihZ}v) ⊗ (e^{−ihZ}u) gives a product, i.e. iff one input is an X-eigenstate. Choosing v = e^{ihZ}|+⟩, u = e^{2ihZ}|−⟩ keeps the state a product of dimers for exactly three steps and then fails (the required X-eigenstate condition would need a further e^{ihZ}). So no exact dimer-product state is U_h²-invariant at generic h; the true scar is a dressed version (finite but larger bond dimension), consistent with the small non-zero tails above.

**Status.** Numerically established (L ≤ 16): an area-law, period-2 dimerised scar multiplet at generic h in [1.1, 1.4] with ω(X₀X₁) ≈ ½cos 2h. Not yet in closed form. Next: extract the MPS tensors of one T²-invariant member at L = 14/16 and fit the exact bond dimension.

## R2.53 THEOREM — exact period-2 dimer scar at every h: unique ergodicity and "every-eigenvector" strong ETH fail for all h

(Corrects R2.52: the dimer-product ansatz does work; I had followed the wrong sign branch.)

**Notation.** k := e^{−iπ/4 X}, F := e^{−ihZ}, D := e^{−iπ/4 Z⊗Z}, |−⟩ the X = −1 eigenvector. U_h = k^{⊗L}·∏_j D_{j,j+1}·F^{⊗L} (ring of even length L, or the infinite chain). For single-site vectors u, v put A(u,v) := D†(u ⊗ v) and
 Ψ_even(u,v) := ⊗_m A(u,v)_{(2m,2m+1)}, Ψ_odd(u,v) := ⊗_m A(u,v)_{(2m+1,2m+2)}.

**Two-site identity.** (k⊗k)D(k⊗k)† = e^{−iπ/4 Y⊗Y} and e^{−iπ/4(YY+ZZ)} = e^{−iπ/4}·SWAP·e^{iπ/4 XX}, hence
 D·(k⊗k)·D = e^{−iπ/4}·SWAP·e^{iπ/4 X⊗X}·(k⊗k).

**One step.** In U_hΨ_even(u,v) the intra-dimer D's cancel the D† in A, leaving on each odd bond (sites 2m+1, 2m+2) the vector (k⊗k)D(Fv ⊗ Fu) = D†·[D(k⊗k)D](Fv ⊗ Fu) ∝ D†·SWAP·e^{iπ/4 XX}(kFv ⊗ kFu). So if e^{iπ/4XX}(kFv ⊗ kFu) = a ⊗ b is a product, U_hΨ_even(u,v) ∝ Ψ_odd(b, a).

**Theorem.** Let Ψ_h := Ψ_even(|−⟩, F†|−⟩). For every h ∈ ℝ:
 U_hΨ_h ∝ Ψ_odd(F†|−⟩, |−⟩) and U_h²Ψ_h = c·Ψ_h with |c| = 1.
*Proof.* Step 1: kFv = k|−⟩ ∝ |−⟩, so e^{iπ/4XX}(|−⟩ ⊗ kFu) = |−⟩ ⊗ e^{−iπ/4X}kF|−⟩ = |−⟩ ⊗ (−iX)F|−⟩ ∝ |−⟩ ⊗ F†|−⟩ (XF = F†X). After SWAP: (F†|−⟩, |−⟩) on (2m+1, 2m+2). Step 2: now the inter-dimer pair is (v′, u′) = (|−⟩, F†|−⟩) on (2m+2, 2m+3); kFu′ = k|−⟩ ∝ |−⟩, so e^{iπ/4XX}(kF|−⟩ ⊗ |−⟩) = e^{−iπ/4X}kF|−⟩ ⊗ |−⟩ ∝ F†|−⟩ ⊗ |−⟩; after SWAP: (|−⟩, F†|−⟩) on (2m+2, 2m+3), which is Ψ_h. ∎
*Machine check* (code/exact_dimer_scar_all_h.py): ‖U_h²Ψ − cΨ‖ ≤ 2·10⁻¹⁵ for (L,h) = (8,1.1), (8,0.37), (10,1.1), (12,0.9), (6,2.0).

**Observables in Ψ_h.** X⊗X and X⊗Y commute with Z⊗Z, so on a dimer bond
 ⟨X_{2m}X_{2m+1}⟩ = ⟨−|X|−⟩⟨−|F X F†|−⟩ = **cos 2h**, |⟨X_{2m}Y_{2m+1}⟩| = |sin 2h|,
and ⟨X_{2m+1}X_{2m+2}⟩ = 0 across dimers; all single-site expectations vanish. (Numerics: cos 2h to 6 digits.)

**Corollary 1 (unique ergodicity fails for every h).** On the infinite chain Ψ_h is a pure product-of-dimers state ψ_h with ψ_h∘τ_h² = ψ_h and ψ_h∘T² = ψ_h. Hence
 ω_h := ¼(ψ_h + ψ_h∘T + ψ_h∘τ_h + ψ_h∘Tτ_h)
is (T,τ_h)-invariant, with ω_h(X₀X₁) = ½cos 2h and |ω_h(X₀Y₁)| = ¼|sin 2h|. These never vanish together, so ω_h is non-tracial for **every** h. (E_gen) is false at every h; the "exceptional set" is all of ℝ.

**Corollary 2 (eigenvectors).** On every even ring, Ψ_h ± c^{−1/2}U_hΨ_h are exact U_h-eigenvectors (|⟨Ψ_h|U_hΨ_h⟩| = 2^{1−L/2}), and with T-symmetrisation joint (U_h,T)-eigenvectors, with ⟨X₀X₁⟩ → ½cos 2h and area-law entanglement. Strong ETH in the "every eigenvector" form fails for X₀X₁ (and X₀Y₁) at every h on even rings. This is the isolated outlier of R2.51 (−0.297/−0.301 at h = 1.1 vs ½cos 2.2 = −0.294).

**Consistency with everything proved.** ω_h(Z₀) = ω_h(X₀) = ω_h(Z₀Z₁) = ω_h(Y₀Y₁) = 0 (rays); a = ω_h(X₀Y₁) satisfies |a| = ¼|sin 2h| ≤ (2/π)|sin h| (T1) and the two-site table (numerically ZX = −XY, YZ = −a·cot h in the L = 12 scar); ω_h(X₀X₁) = ω(R_hW) is unconstrained (R2.18); the reduction R2.33 is an implication and stands — in ω_h the light-cone shift Φ is simply not ergodic.

**What is now true about strong ETH for this model.**
- False as "every invariant state is tracial" and as "every eigenvector thermalises all local observables", at every h.
- Still open, and now the right questions: (i) strong ETH for Z₀ (ω_h(Z₀) = 0 here; all known scars at generic h have z = 0); (ii) strong ETH restricted to odd L or to non-degenerate eigenvectors; (iii) classification of all scars (is the dimer family, with its T/τ/σ/R images, the only one at generic h?).

## R2.54 Pushing the disproof: stabilizer form, symmetry closure, and what is left of strong ETH

**Stabilizer description (exact, all h).** With B_j(h) := sin 2h·X_j + cos 2h·Y_j, the dimer D†(|−⟩ ⊗ F†|−⟩) on (2m, 2m+1) is the joint +1 eigenvector of the commuting self-adjoint unitaries
 g_m := Y_{2m}Z_{2m+1}, r_m := Z_{2m}B_{2m+1}(h)
(from D†X_aD = −Y_aZ_b and D†(F†X_bF)D = −Z_aB_b). So ψ_h is the unique state with ψ_h(g_m) = ψ_h(r_m) = 1 for all m. Note r_m = T^{2m+1}(R_h) is a translate of the chiral operator R_h and g_m is a translate of the mirror chiral Ỹ: **the scar is the state in which a chiral R-string and a mirror Ỹ-string are simultaneously frozen at +1**. Every expectation is explicit: ψ_h(P) = product over dimers of the coefficient of P in the group algebra of ⟨g_m, r_m⟩, e.g. g_mr_m ∝ X_{2m}(cos 2h·X − sin 2h·Y)_{2m+1}, giving ψ_h(X_{2m}X_{2m+1}) = cos 2h.

**Symmetry closure** (code/dimer_scar_symmetry_closure.py, L = 8, h = 1.1). span{Ψ, TΨ, UΨ, TUΨ} has dimension 4 and contains RΨ, ΣΨ and RΣΨ; all 16 images under ⟨T, U, R, Σ⟩ span the same 4-dimensional space. Among the eight sign/branch variants (|±⟩, F^{±†}|±⟩) of the dimer, only (|−⟩, F†|−⟩) is U²-invariant. So the dimer scar is a **single 4-dimensional multiplet**, giving one extremal non-tracial invariant state ω_h (the uniform mixture of four distinct pure product states).

**No other area-law eigenvectors at L = 12** (code/eigenvector_entropy_scan.py, h = 1.1, all momentum sectors k = 0..6). Among the 2308 non-degenerate joint eigenvectors the half-chain entropy ranges over [4.67, 5.35] bits (Page value ≈ 5.28): no low-entanglement outlier. The largest |⟨Z₀⟩| among them is 0.14. Inside the degenerate eigenspaces the X₀X₁ spectrum has exactly one outlier per sector (R2.51), i.e. the multiplet above.

**Refined conjecture (replaces unique ergodicity).** For h ∉ (π/4)ℤ the (T,τ_h)-invariant states are exactly the segment {(1−p)·tr + p·ω_h : 0 ≤ p ≤ 1}. Equivalently, strong ETH holds for every observable A with ω_h(A) = tr(A) — in particular for Z₀ and all single-site observables, the rays, and every Pauli string not in the dimer stabilizer algebras — and for every eigenvector orthogonal to the 4-dimensional multiplet. In GNS terms: the Φ-invariant vectors are spanned by Ω and the dimer-stabilizer gliders, so the reduction R2.33 should be re-run with "ergodic modulo the multiplet".

**Statements in the repo that must be revised.** Any claim or working hypothesis of unique ergodicity / trivial chiral tail / factoriality on B₊ "for h outside a countable set" (STATUS wall section, lightcone_filtration P-programme, the collaborator's Stage II target and Corollary "Φ-ergodic ⇒ ω(Z₀) = 0" as a route to full strong ETH). Unaffected: all unconditional identities and bounds, fixed-field rigidity of conserved charges (ω_h is a state, not a charge), the χ = 2 one-site-unit-cell MPS rigidity (ψ_h has a two-site unit cell), and every certified bound on ω(Z₀).

## R2.55 Why the scar exists (brickwork picture), uniqueness among dressed product states, and the finite-ring statement

**Dressed frame.** Put 𝒟_e := ∏_{even bonds}D, 𝒟_o := ∏_{odd bonds}D. For any vector χ,
 U_h·𝒟_e†χ = 𝒟_o†·[∏_{odd bonds} G]·χ, U_h·𝒟_o†χ = 𝒟_e†·[∏_{even bonds} G]·χ, G := D(k⊗k)D·(F⊗F) ∝ SWAP·e^{iπ/4 X⊗X}·(kF ⊗ kF).
So in the alternately dressed frame the self-dual KIM is a brickwork circuit of the gate G: every qubit gets the local unitary kF, neighbours interact by the X-diagonal phase e^{iπ/4XX}, and the SWAP makes the two sublattices counter-propagate.

**Mechanism.** e^{iπ/4XX}(|s⟩ ⊗ w) = |s⟩ ⊗ e^{isπ/4X}w: a qubit that is in an X-eigenstate at a crossing ("control") passes through and only applies a local rotation to its partner ("target"). In Ψ_h the two sublattices alternate as controls: a qubit in F†|−⟩ becomes |−⟩ after kF (control), and at the next crossing it is the target of a "−" control, which sends kF|−⟩ to e^{−iπ/4X}kF|−⟩ ∝ XF|−⟩ ∝ F†|−⟩. Nothing ever entangles in the dressed frame. That is the whole proof of R2.53.

**Proposition (uniqueness among dressed product states).** Let sin 2h ≠ 0. If χ is a product of single-site vectors and the dressed-frame evolution of χ stays a product for four consecutive steps, then (up to the two sublattice labellings and phases) χ is the all-(F†|−⟩, |−⟩) configuration, i.e. 𝒟†χ ∈ {Ψ_h, its T/U images}.
*Proof.* Each crossing needs a control. A control leaves as k|s⟩ ∝ |s⟩, and F|s⟩ is not an X-eigenstate when sin 2h ≠ 0, so no qubit controls at two consecutive steps; hence its next partner must control, and by propagation along the chain one sublattice controls at odd steps and the other at even steps. A target with state |s⟩ meeting a control of sign s′ becomes e^{is′π/4X}kF|s⟩, which is of the required pre-control form F†|·⟩ iff s′ = −. Applying this at two consecutive steps forces every sign to be −. ∎

**Finite rings (exact overlaps; code/dimer_scar_symmetry_closure.py, h = 1.1, L = 8, 10, 12).**
 |⟨Ψ|UΨ⟩| = 2^{1−L/2}, |⟨Ψ|TUΨ⟩| = |cos h|^L, |⟨Ψ|TΨ⟩| = 0.084, 0.054, 0.010 (exponentially small),
and X₀X₁ is diagonal in {Ψ, TΨ, UΨ, TUΨ} up to the same exponentially small terms, with diagonal (cos 2h, 0, 0, cos 2h).
**Corollary.** For every h ∉ (π/2)ℤ and every even L ≥ 6 there are four joint (U_h, T)-eigenvectors (momenta 0, π; U-eigenvalues ±c^{1/2}) with
 ⟨X₀X₁⟩ = ½cos 2h + O(e^{−γ(h)L}), ⟨X₀Y₁⟩-type values ±¼ sin 2h + O(e^{−γL}),
half-chain entropy ≤ 3 bits + o(1). So ‖P_𝒦X₀X₁P_𝒦‖ does **not** tend to 0: strong ETH fails on even rings at every such h, with an explicit witness.

## R2.56 Disproof completed (notes/dimer_scar_disproof.tex); first tests of the refined conjecture

**Completed.** notes/dimer_scar_disproof.tex/.pdf contains full proofs of: the two-site identity, the scar theorem U_h²Ψ_h = cΨ_h (all h, all even L), the expectation lemma, the invariant state ω_h (ω_h(X₀X₁) = ½cos 2h, ω_h(X₀Y₁) = −¼sin 2h), and a rigorous finite-ring corollary that needs no overlap estimates: with Ā := ½(A + U*AU), the cross terms between the ±λ eigen-components of Ψ_h vanish, so the four joint (U_h, shift)-eigen-components of Ψ_h have ⟨A⟩ summing to ½cos 2h (resp. −¼sin 2h for X₀Y₁); hence on every even ring L ≥ 4 some joint eigenvector has |⟨X₀X₁⟩| ≥ ½|cos 2h| and some has |⟨X₀Y₁⟩| ≥ ¼|sin 2h|. All statements are machine-checked in code/verify_dimer_scar_disproof.py (L = 4..12, seven fields including 0 and π/4).

**Refined conjecture (RC).** For h ∉ (π/4)ℤ, every (T,τ_h)-invariant state is (1−p)·tr + p·ω_h.

**Test 1: the degenerate eigenspace with the multiplet removed** (code/chiral_eigenspace_minus_multiplet.py, h = 1.1). In each (k, λ±) sector project the four dimer states out of 𝒦 and compute the largest compressed norm over all single-site Paulis and all two-site Paulis at distance 1 and 2 (translation-averaged):

| L | dim after removal | largest norms | random scale 2√(d/2^L) |
|---|---|---|---|
| 12 | 15 | 0.17–0.23 | 0.121 |
| 14 | 31 | 0.14–0.17 | 0.087 |

The norms fall by ≈ 0.7 from L = 12 to 14, the same factor as the random scale. No second outlier: once the multiplet is removed, the index-protected eigenspace looks thermal for all observables on ≤ 3 sites.

**Test 2** (R2.54): no area-law vector among the 2308 non-degenerate joint eigenvectors at L = 12.

**Remaining items for RC.**
1. *Reduction (done, no new work needed).* By R2.33 + R2.44, RC ⇔ in every extremal (T,τ_h)-invariant state other than ω_h, the light-cone shift Φ has no invariant vectors beyond ℂΩ. (ω_h is extremal: it is the uniform mixture over a single ⟨T,τ⟩-orbit of four distinct pure states.)
2. *Other exact scars.* Excluded so far: products in the dressed frame (R2.55). Open: states entangled in the dressed frame; unit cells larger than 2 (only cells dividing 12 are probed by Test 2).
3. *The ergodicity statement itself*, now necessarily state-dependent: any proof must fail on ω_h, i.e. must use something ω_h violates. Candidates read off from the stabilizer form: ω_h has frozen chiral R-strings (r_m = +1) and frozen mirror Ỹ-strings, so its measured chiral entropy in those bases is 0 on half of the lines — exactly the extremal case of the Stage I inequality. A natural target: "an extremal invariant state in which no chiral line is frozen is tracial."
4. *Z₀.* RC implies strong ETH for Z₀ at generic h; this sub-statement may be provable separately since ω_h(Z₀) = 0.

## R2.57 What the scar is in our own language; the refined conjecture split in two; odd rings

**The scar is the trapped-count loophole (C1) of R2.38, realised exactly.** The stabilizer r_m = Z_{2m}B_{2m+1}(h) = +1 and the identity Z̃₀Z̃₁ = Z₀Φ(Z₀) = −Z₋₂B₋₁ give, for every even site j,
 (Z_j + Φ(Z_j))·Ψ_h = 0, i.e. Z̃₁ = −Z̃₀ on the light-cone line through j,
and by Φ²-invariance Z̃_{2i+1} = −Z̃_{2i} for all i, while different pairs are uncorrelated (ψ_h(Z̃₁Z̃₂) = 0). So the light-cone Z-count N_k = Σ_{i<k}Z̃_i is **bounded** (0 at even k, ±1 at odd k): the Z̃-sequence is a bounded Φ-coboundary, exactly the configuration that R2.38 showed is the only way to evade dephasing. The dephasing identity R2.41 is satisfied with a phase that takes two values. The mechanism analysis was right; what was wrong was the belief that (C1) could be excluded.

**ω_h is extremal but not a factor state.** Its four pure components are mutually disjoint product states, permuted by T and τ_h (each is only T²- and τ_h²-invariant). So ω_h breaks translation symmetry: the centre of π_{ω_h}(A)″ is ℂ⁴. Consequences:
- every result proved "for factor invariant states" (clustering, Theorem L′, P_{T²} = |Ω⟩⟨Ω|) does not apply to ω_h, and is not contradicted by it;
- Φ permutes the components in two 2-cycles, so the Φ-invariant vectors of ω_h are spanned by Ω and one central vector: the glider of ω_h is a **central** (symmetry-breaking order-parameter) element, not a tail element of a factor.

**Refined conjecture, split.** RC ⇔ (F) + (S), where
 (F) every (T,τ_h)-invariant **factor** state is tracial (h ∉ (π/4)ℤ);
 (S) the only extremal non-factor invariant state is ω_h; equivalently, for every finite-index subgroup Λ ⊂ ℤ², the Λ-invariant factor states are the trace and the T/τ-images of the dimer state ψ_h (plus the absence of extremal states with continuous centre).
(F) is the old statement (E) restricted to the class where the soft tools (clustering) actually hold; the scar shows it could not have been true for all extremal states. (S) is a symmetry-breaking classification; R2.55 proves it within dressed-frame product states.

**Odd rings** (code/eigenvector_entropy_scan.py, h = 1.1; no eigenvalue degeneracies occur):

| L | joint eigenvectors (k ≥ 0 sectors) | half-chain entropy min / median / max (bits) |
|---|---|---|
| 11 | 1118 | 4.24 / 4.58 / 4.73 |
| 13 | 4412 | 5.36 / 5.59 / 5.70 |

Every eigenvector is volume-law with a tight entropy distribution; the dimer state cannot be placed on an odd ring. This supports: **strong ETH holds on odd rings** (and on even rings for eigenvectors orthogonal to the 4-dimensional multiplet). L = 10 even ring, non-degenerate eigenvectors: 3.63 / 4.19 / 4.41, also no outlier.

## R2.58 Theorem (rigidity of the scar): one frozen chiral sublattice forces the dimer state

Notation: A_j := cos 2h·X_j − sin 2h·Y_j, B_j := sin 2h·X_j + cos 2h·Y_j, r_m := Z_{2m}B_{2m+1}, g_m := Y_{2m}Z_{2m+1}.

**Exact transport of the stabilizers** (Pauli-sum algebra, code/frozen_line_rigidity.py):
 τ_h⁻¹(Z_jB_{j+1}) = Z_{j+1}Y_{j+2}, τ_h(Y_jZ_{j+1}) = B_{j+1}Z_{j+2}, **τ_h⁻²(Z_jB_{j+1}) = (cos 2h·Z_{j+2} − sin 2h·X_{j+2})·Y_{j+3}.**
(First two from τ⁻¹(Z) = −Y, τ⁻¹(B_j) = −Y_{j−1}Z_jY_{j+1}, τ(Y) = −Z, τ(Z_j) = −Z_{j−1}B_jZ_{j+1}.)

**Lemma.** For h ∉ (π/2)ℤ the two-qubit self-adjoint unitaries P := Z ⊗ B and Q := (cos 2h·Z − sin 2h·X) ⊗ Y have a one-dimensional joint +1 eigenspace.
*Proof.* PQ = (c − sZX) ⊗ (c + sXY) = e^{−2ihY} ⊗ e^{2ihZ}. A vector fixed by P and Q is fixed by PQ, hence lies in span{|y₊⟩|↑⟩, |y₋⟩|↓⟩} (the other two joint eigenvectors of Y ⊗ 1, 1 ⊗ Z have eigenvalue e^{∓4ih} ≠ 1). P maps this plane to itself, exchanging the two basis vectors up to phases (Z flips y±, B flips ↑↓), so it is an involution there with exactly one +1 eigenvector. ∎ (Numerically: dimension 1 with gap > 0 for h = 0.3, π/8, 0.7, π/4, 1.1, 1.5.)

**Theorem (frozen-line rigidity).** Let h ∉ (π/2)ℤ and let ρ be any state on the chain with ρ∘τ_h² = ρ and ρ(Z_{2m}B_{2m+1}) = 1 for all m. Then ρ = ψ_h.
*Proof.* By invariance, ρ(τ_h⁻²(r_{m−1})) = ρ(r_{m−1}) = 1, and τ_h⁻²(r_{m−1}) = (cZ_{2m} − sX_{2m})Y_{2m+1} is supported on the same pair as r_m. So the reduced density matrix of ρ on (2m, 2m+1) is supported on the joint +1 eigenspace of P and Q, which is one-dimensional and contains the dimer vector of ψ_h. Hence every dimer marginal of ρ is pure and equal to that of ψ_h; a state with pure marginals on a partition is their product. ∎

**Corollaries.**
- No translation invariance is assumed; with T²-invariance the hypothesis is the single equation ρ(Z₀B₁) = 1.
- In light-cone language r_m = −T^{2m+2}(Z̃₀Z̃₁): the hypothesis says Z_jΦ(Z_j) = −1 for every even j (perfect anticorrelation of the first light-cone step, i.e. the trapped count of R2.57). So **the trapped-count configuration (C1) is realised by exactly one τ_h²-invariant state.** Any other non-thermal invariant state must have |ω(Z_jΦ(Z_j))| < 1 on every component.
- Consistency: in ω_h, C(1) = ω_h(Z̃₀Z̃₁) = ¼(−1 − cos 2h) = −½cos²h, which equals a·cot h with a = ω_h(X₀Y₁) = −¼sin 2h, as the two-site table requires.

**Status of (S).** Proved: uniqueness among dressed-frame product states (R2.55) and among τ_h²-invariant states with one frozen sublattice (this theorem). Open: non-factor extremal states with no frozen line, larger unit cells, continuous centre.

## R2.59 Stability of the frozen-line theorem; search over all dimer-product states

**Quantitative lemma.** With P, Q as in R2.58 and Π_P := (1−P)/2, Π_Q := (1−Q)/2 (projections), the operator Π_P + Π_Q has kernel ℂ·|A_h⟩ (the dimer vector) and smallest non-zero eigenvalue
 δ(h) = 1 − |cos 2h|
(the "gap" computed in code/frozen_line_rigidity.py equals 4δ(h) to four digits at h = 0.3, π/8, 0.7, π/4, 1.1, 1.5). Hence Π_P + Π_Q ≥ δ(h)·(1 − |A_h⟩⟨A_h|).

**Theorem (stability).** Let h ∉ (π/2)ℤ, ρ∘τ_h² = ρ and ρ(Z_{2m}B_{2m+1}) ≥ 1 − ε for all m. Then every dimer marginal satisfies ⟨A_h|ρ_{(2m,2m+1)}|A_h⟩ ≥ 1 − ε/δ(h), and for every observable O supported on n dimers
 |ρ(O) − ψ_h(O)| ≤ 2‖O‖·√(nε/δ(h)).
*Proof.* ρ(Π_P) ≤ ε/2 by hypothesis and ρ(Π_Q) ≤ ε/2 by τ_h²-invariance (R2.58), so ρ(1 − |A_h⟩⟨A_h|) ≤ ε/δ on each dimer; a union bound over n dimers and the gentle-measurement inequality give the second claim. ∎
So states that are nearly frozen on one sublattice are locally close to the dimer state, with a constant that degenerates only at the Clifford points h ∈ (π/2)ℤ (where the frozen-line family is larger).

**Numerical search over all translation-invariant dimer products** (code/dimer_product_search.py, L = 8). Maximise |⟨Ψ(a)|U_h²|Ψ(a)⟩| over arbitrary two-qubit dimer vectors a (Ψ(a) = ⊗_m a_{(2m,2m+1)}), 40 random starts per field:

| h | runs reaching 1 | → dimer A_h | → mirror dimer | → anything else | other local maxima |
|---|---|---|---|---|---|
| 1.1 | 11 | 3 | 8 | 0 | 0.811 |
| 0.4 | 24 | 11 | 13 | 0 | 0.998, 0.941, 0.759 |

Within the full 6-real-parameter family of dimer products (not only dressed-frame products), the only U_h²-invariant states found are the scar and its mirror image. (The 0.998 local maximum at h = 0.4 is not invariant at L = 8; whether it is a finite-size near-scar is unchecked.)

**Status of (S).** Unique among: dressed-frame product states (proved), τ_h²-invariant states with a frozen sublattice (proved, with stability), translation-invariant dimer products (numerical, L = 8, two fields). Open: larger unit cells, entangled symmetry-broken states.

## R2.60 Block-product search for further scars (numerics, L = 12)

Evidence for (S). Maximise |<Psi(a)|U_h^p|Psi(a)>| over translation-periodic product states
Psi(a) = a^{(x) L/b} of b-site blocks (a in C^{2^b} arbitrary, so entangled inside a block), BFGS from
random starts (`code/block_product_search.py`); converged maxima equal to 1 are then projected onto
the scar multiplet span{Psi_h, T Psi_h, U Psi_h, TU Psi_h} (`code/block_product_identify.py`).

| b | p | h   | starts | reach 1 | weight of those in scar multiplet | best other local max |
|---|---|-----|--------|---------|-----------------------------------|----------------------|
| 2 | 2 | 0.4 | 12     | 5       | (scar/mirror, R2.59)              | 0.661                |
| 2 | 1 | 1.1 | 10     | 0       | -                                 | 0.533                |
| 2 | 4 | 1.1 | 8      | 3       | 1.000000 each                     | 0.607                |
| 3 | 1 | 1.1 | 8      | 0       | -                                 | 0.647                |
| 3 | 2 | 1.1 | 8      | 0       | -                                 | 0.506                |
| 3 | 3 | 1.1 | 8      | 0       | -                                 | 0.591                |
| 4 | 1 | 1.1 | 6      | 0       | -                                 | 0.787                |
| 4 | 2 | 1.1 | 6      | 3       | 1.000000 each                     | 0.858                |
| 4 | 4 | 1.1 | 6      | 2       | 1.000000 each                     | 0.673                |

Reading.
* The 0.998 local maximum seen at L = 8, h = 0.4 (R2.59) was a finite-size artefact: at L = 12 the
  best non-scar value is 0.661.
* No U-invariant block product with b <= 4; no trimer-cell state with period <= 3; every exact
  U^2- or U^4-periodic block product found with b in {2,4} lies inside the 4-dimensional scar multiplet.
* Limits: one field value for b >= 3, few starts (6-12), a single ring size, product-of-blocks
  ansatz only (bond dimension 1 between blocks), periods <= 4. A scar that is a genuine MPS of bond
  dimension >= 2 with no block-product representative, or with unit cell >= 5, is not excluded.
  Non-scar local maxima are L-dependent overlaps and carry no meaning by themselves.

## R2.61 Theorem (sublattice exclusion) — what edge ergodicity gives for symmetry-broken components

Aim: attack (S) for finite centre. An extremal (T,τ_h)-invariant state with finite centre is the orbit
average of a factor state φ invariant under a finite-index Λ ⊂ ℤ²; Λ ⊇ nℤ × nℤ for some n, so φ is
T^n-, τ^n- and Φ^n-invariant but not T-invariant. R2.31 used T-invariance to turn ω(A)ω(T^jA) into a
square. Without it the same argument gives a dichotomy.

For a site a let
 𝒜_a := span{Pauli strings whose leftmost site is a, carrying X or Y},
 ℬ_a := span{strings whose rightmost site is a, carrying X or Z} + span{strings whose rightmost site is a+1, carrying Y, with I or Y at a},
and 𝒜'_a, ℬ'_a their mirror images (rightmost site a carrying X/Y; leftmost site a carrying X/Z, or leftmost a−1 carrying Y with I/Y at a).

**Theorem.** Let φ be a Φ^n-invariant state (some n ≥ 1) whose GNS unitary U_{Φ^n} has no invariant vector
besides Ω. Then for every site a: **φ vanishes on 𝒜_a, or φ vanishes on ℬ_a.** Same for Φ₊ with 𝒜'_a, ℬ'_a.
*Proof.* For Pauli strings A ∈ 𝒜_a, B ∈ ℬ_a the pinned-edge lemma (R2.31) gives {A, Φ^t(B)} = 0 for all
t ≥ 1 (Φ^t(B) ∈ A_{≤a−1} ⊗ Z_a; no invariance used). So φ(A Φ^{nt}B) ∈ iℝ, while its Cesàro mean tends
to φ(A)φ(B) ∈ ℝ. Hence φ(A)φ(B) = 0 for all such pairs; if some φ(A) ≠ 0, all φ(B) vanish. ∎

For T-invariant φ this is R2.31 (both alternatives coincide after translating). In the scar component
ψ_h (dimers on (2m,2m+1)): at even a, ψ_h(X_aX_{a+1}) ≠ 0 so ℬ_a must die — it does, strings ending on the
first site of a dimer vanish because dimers are maximally entangled; at odd a, 𝒜_a dies for the same reason.
So the dimer scar is exactly a state that takes *different* alternatives on the two sublattices.

## R2.62 Case closure for (T²,τ²)-invariant components: 252 of 256 alternatives are tracial; two classes survive

Setting: φ₀ invariant under T², τ_h², φ₁ := φ₀∘τ_h, both with Φ², Φ₊² ergodic (hypothesis E²). By R2.61 each
of (state b, sublattice a, leg) chooses one of two kill sets: 2⁸ = 256 cases, each a *linear* problem
(kills + exact relations φ_b(τ^{±1}A) = φ_{b±1}(A) for all strings of width ≤ W). `code/exclusion_case_closure.py`:

| h | W | cases with all width ≤ 3 expectations forced to 0 | surviving cases |
|---|---|---|---|
| 1.1 | 4 | 252 | 4 (dim 6 each) |
| 0.37 | 4 | 252 | 4 (same) |
| 1.1 | 5 | (only survivors rerun) | unchanged, dim 6 |

The 4 survivors are two classes, each with its T-translate:
* **Class D (dimer).** φ₀ vanishes on every string that starts on an odd site or ends on an even site,
  and on strings starting Y(I|Y) / ending (I|Y)Y. Alive at width ≤ 3: XX, XY, XZ, YX, YZ, ZX, ZY on the dimer
  (0,1); for φ₁ on (1,2). Contains ψ_h (XX, XY, YZ, ZX, ZY ≠ 0). Linear solution space of the dimer
  marginal: 6-dimensional, so linear relations alone do not single out ψ_h.
* **Class Z.** Alive: strings Z⋯Z from even site to even site and Y⋯Y from odd to odd (Z, ZIZ, ZXZ, ZYZ,
  ZZZ; Y, YIY, YXY, YYY, YZY), roles swapped in φ₁. No state of this class is known; finite-ring
  spectra (R2.56-57) show none. Not excluded by the linear closure.

**What this proves and what it does not.**
Proved: R2.61. Machine-checked (floating-point rank, two fields, width ≤ 3): under E², a 2×2 symmetry-broken
component is tracial on 3 sites unless it is of class D or class Z.
Not proved: (i) general-width induction for the 252 cases (R2.33-style); (ii) class D ⇒ ψ_h — needs a
nonlinear input (positivity/purity; R2.58 would finish it if ρ(Z₀B₁) = 1 could be forced);
(iii) class Z ⇒ tracial; (iv) E² itself, which is the Λ-version of (E_gen) and is as hard as (F);
(v) unit cells n > 2 and infinite centre.
Net effect on (S): for 2×2 breaking it is reduced, conditionally on E², to (ii)+(iii); the reduction of
(S) to (F) alone that I hoped for is not available — (S) needs ergodicity of components under Φ^n,
which (F) (a statement about T-invariant factor states) does not supply.

## R2.63 Pinning the mechanism of (F): the glider field is a classical K-process; the missing lemma is "light-ray invariants carry zero spatial entropy"

**Classical template (found, not ours).** For a bipermutative CA τ with neighbourhood {0,1} and a (σ,τ)-invariant
measure μ (σ = shift), arXiv:2604.10124 (building on Pivato 2005) proves, with no algebraic structure:
 (a) g(x) := μ(x₀ | x₁,x₂,…) is τ-invariant (Parry transfer-operator argument, left permutativity);
 (b) τ-invariant σ-algebras lie in the Pinsker algebra of τ;
 (c) Pinsker(τ) = Pinsker(σ) (right permutativity: the first N symbols of a row and of a column generate the same σ-algebra);
 (d) hence the conditional law of x₀ given the right half-row is uniform on a subset.
Corollary (binary alphabet): if μ is K for σ, then μ is uniform Bernoulli. Geometry: τ is the direction of a
light-cone edge, σ is space. Dictionary: σ ↔ T, τ ↔ Φ, column ↔ chiral chain ⊗C_k, τ-invariant function ↔ glider,
K ↔ factor state (trivial tail). So the *exact classical analogue of (F) is a theorem*, and its mechanism is entropy
bookkeeping between a row and a column — not harmonic analysis (the HMM/Pivato-character form killed in R2.28–29).
(I read the preprint through a summary; steps (c),(d) there are partly reconstructed. Treat as a guide, not a citation.)

**Three facts on our side (proved here).** Let ω be (T,τ_h)-invariant, Q₋ the Z₀-glider, q_m := T^m(Q₋), m ∈ ℤ.

*G1 (the glider field commutes).* For m ≥ 1, T^m(Z̃_j) = Φ^j(Z_m) ∈ Φ^j(A_{≥1}) ⊂ B₊, so q_m ∈ π(B₊)″; Q₋ is central in
π(B₊)″; hence [q₀, q_m] = 0, and by translation [q_m, q_n] = 0 for all m, n. (Previously known only for |m−n| = 1.)
So (q_m)_{m∈ℤ} is a genuine classical stationary [−1,1]-valued process ν, Φ-invariant pointwise, with q_m q_{m+1} = 0.

*G0 (trivial left tail).* If ω is a factor state, ∩_n π(A_{≤−n})″ = ℂ: an element of it lies in π(A)″ and commutes with every
π(A_{>−n}), hence with π(A), so it is central.

*Theorem K.* If ω is a factor state then ν has trivial remote past, i.e. (q_m) is a K-process. Proof: a ν-tail event gives
projections e_m ∈ vN(q_n : n ≤ −m) ⊂ π(A_{≤−m})″ with e_mΩ = η independent of m; uniform clustering of factor states gives
⟨η, π(B)Ω⟩ = lim ω(e_m B) = ν(event)·ω(B) for local B, so η = ν(event)Ω and ν(event) ∈ {0,1}. ∎

**Corollary (entropy criterion).** In a factor invariant state, exactly one of the following holds:
 (i) Q₋Ω = 0 (so ω(Z₀) = 0 and Φ is ergodic on the Z₀-sector), or
 (ii) every non-trivial finite coarse-graining of the glider field has strictly positive entropy rate under T.
Proof: a K-process has completely positive entropy (Rokhlin–Sinai); if all coarse-grainings have zero entropy the process is
a.s. constant, Q₋Ω = qΩ, and Lemma U (no fluctuation ⇒ z = 0) gives q = 0. ∎

**Mechanism, pinned.** Every known non-thermal state has a *deterministic* (zero-entropy) glider/order-parameter field:
Clifford scars and ω_h are periodic patterns with a random phase. Such a field needs a non-trivial tail to remember its phase,
which is exactly the non-trivial centre. A factor state cannot carry it. What a factor state could still carry is a
positive-entropy glider field, and the classical theorem says why that is impossible: an observable invariant along the
light ray costs no entropy in the column direction, rows and columns have the same entropy, so it carries none in space.

**The missing lemma (G2, "quantum Pinsker lemma").** For every (T,τ_h)-invariant ω: the glider field (q_m) has zero entropy rate.
Then (F) for Z₀ follows from the Corollary. G2 is the quantum form of (b)+(c).

**Where the classical proof does not transfer (the actual obstruction).** Classically one conditions the row x_{[1,n]} on the
invariant field at cuts 1..n. Here q_m anticommutes with X_m and, more generally, T(Q₋) anticommutes with every Z̃_a (R2.46):
the field at a cut does not commute with the row or column it cuts, so "entropy of the row given the field" is undefined.
Only q_m with m ≤ 0 commute with A_{≥1}. What is needed is an entropy inequality of the form
 H_ν(q_1,…,q_n) + S(row_n "given" field) ≤ S(row_{n+o(n)})
with a conditional entropy that tolerates anticommutation — e.g. via the flip covariance (Ad X_m: q_m ↦ −q_m, fixing q_{m'},
m' < m) or via a classical-quantum state on G₋ ⊗ A_{≥1}, G₋ := vN(q_m : m ≤ 0) ⊂ π(A_{≤0})″ ∩ π(A_{≥1})′.

**Status.** Proved: G1, G0, Theorem K, entropy criterion (all for the Z₀-glider; general gliders Q_B need G1 for B, unchecked).
Open: G2. This replaces "why can a factor state not trap the count" by a sharper question with a proved classical model.
It also retracts R2.48's conclusion that entropy can only give caps: with the K-property, zero entropy gives an exact zero.

## R2.64 Attack on G2: a Clifford model of branch (ii), and the quantum Parry lemma (equality in monotonicity)

**1. Branch (ii) of the entropy criterion is realised at Clifford points — by factor states.**
At h = 0: τ(Y_jZ_{j+1}) = (−Z_j)(−Z_jY_{j+1}Z_{j+2}) = Y_{j+1}Z_{j+2}, so every term of H := Σ_m Y_mZ_{m+1} is Φ-invariant and
τ(H) = T(H) = H formally. The β-Gibbs state of H (unique KMS state of a finite-range chain, hence a factor state; Araki) is
(T,τ₀)-invariant, non-tracial, of positive entropy, with ω_β(Y₀Z₁) ≠ 0. So at Clifford h there is a continuum of *factor*
non-thermal states, and their glider fields have positive entropy. Consequences:
- Theorem K's alternative (ii) is not vacuous; G2 cannot follow from soft structure (K-property, dual unitarity, G1).
- G2 at generic h is a "no generalised Gibbs state" statement: at field h the same density is transported as
  τ_h(Y_jZ_{j+1}) = B_{j+1}(h)Z_{j+2}, rotated by 2h per step (R2.58). Any proof must use sin 2h ≠ 0 at this point.
- The classical row-given-field conditioning fails here for the same reason as in R2.63: Y_mZ_{m+1} anticommutes with its
  neighbours and with site operators; the entropy the field carries is *subtracted* from the row entropy, not free.

**2. Quantum Parry lemma (proved).** Let M := A_{≥1}, N := alg(Z₀) ⊗ M, α := Φ₊ = Tτ_h, W := B₁Z₂. Then
 α(M) ⊂ M, α(Z₀) = −Z₀W, so α(N) ⊂ N and α: N → α(N) is a *-isomorphism.
Let ω be Φ₊-invariant and φ := (uniform bit) ⊗ ω|_M on N, i.e. φ(m₀ + Z₀m₁) := ω(m₀). Then φ∘α = φ on N
(φ(α(Z₀m)) = −φ(Z₀Wα(m)) = 0) and ω ≤ 2φ, so D := S(ω|_N ‖ φ) ≤ log 2 is finite and
 **S(ω|_{α^n(N)} ‖ φ|_{α^n(N)}) = S(ω|_N ‖ φ) for every n ≥ 0**
(invariance of both states under the isomorphism α). Monotonicity of relative entropy under restriction to α^n(N) ⊂ N is
therefore saturated: no information distinguishing ω from φ is lost on the decreasing chain N ⊃ α(N) ⊃ α²(N) ⊃ ⋯.
In classical-quantum terms D = log 2 − H(p) + χ, where p is the law of Z₀ and χ the Holevo quantity of the ensemble
{conditional states of ω on A_{≥1} given Z₀ = ±}. This is the quantum form of step (a) of R2.63 ("the conditional weight
of x₀ given the half-row is invariant"): the only qubit-degree of freedom for which Φ₊ is 'permutative' over A_{≥1} is the
classical bit Z₀ — Φ₊(X₀), Φ₊(Y₀) do not close (half-qubit shift), which is why the lemma is about Z₀ and not about C₀.

**3. What saturation gives (by Petz's sufficiency theorem; technical hypotheses on supports not checked).**
α^n(N) is sufficient for the pair (ω, φ): the functional δ(m) := ω(Z₀m) on A_{≥1} satisfies δ = δ∘K^n, where K is a
contraction built only from ω|_{A≥1} (the ω-adjoint of the inclusion α(M) ⊂ M, twisted by W and Φ₊⁻¹). So
 *every correlation between Z₀ and the right half-line factors through the Φ₊-tail* ∩_n π(Φ₊^n A_{≥1})″.
Corollary (conditional): if Φ₊ is exact on (π(A_{≥1})″, ω) — trivial tail — then ω(Z₀m) = ω(Z₀)ω(m) for all m ∈ A_{≥1}; with
z = 0 this kills every string beginning with Z, i.e. family (a) of R2.33 without τ-relations.

**4. Where this leaves G2.** Not proved. The cq route (gliders left of a cut ⊗ right half-chain) produced the Parry lemma
instead: it identifies *which* tail must be trivial (the Φ₊-tail of the half-line algebra, an "exactness" statement for a
one-sided endomorphism) and shows the Z₀-conditional data live there. Theorem K says the Φ-invariant part of the analogous
chiral tail is a K-process in factor states. Missing link, now precise:
 (X) for sin 2h ≠ 0, the Φ₊-tail of (π(A_{≥1})″, ω) is trivial for factor invariant ω — or at least carries no Z₀-information.
At h = 0 (X) fails (the Gibbs states above), through the invariant density Y_mZ_{m+1}; at generic h that density precesses by
2h per step and the collaborator's theorem excludes local invariants. (X) is the non-local version of his theorem.

## R2.65 The non-local extension: ℓ²-rigidity of conserved charges; the Parry glider; modular-flow form of (F)

**0. Already in the collaborator's notes.** rigidity_conserved_charges.tex, Thm "Fixed-field rigidity": off a countable set E
(e^{2ih} algebraic), τ_h has no finite-range TI conserved charge, hence ω_∞ is the only TI invariant faithful *finite-range*
KMS state. (His "follows immediately" is justified thus: ω∘τ = ω makes ω KMS for both α_t and τ⁻¹α_tτ; a KMS state is separating,
both groups equal its modular group in the GNS representation, A is simple, so the derivations agree and H is conserved.)

**1. Theorem (ℓ²-rigidity).** Let h be such that Φ and Φ₊ are ergodic on L²(A, tr) (tracial edge ergodicity; lightcone_filtration P1:
off a countable set). Then the only Q ∈ H_TI = ℓ²(TI Pauli classes) with α_h(Q) = Q is Q ∈ ℂ·1.
*Proof.* For local traceless q, q′ with Q = Σ_jT^j q, Q′ = Σ_jT^j q′: ⟨Q, Q′⟩ = Σ_j tr(q T^j q′), and α_h is unitary on H_TI.
Light-ray property of the dual-unitary dynamics: tr(τ^t(q) T^j q′) = 0 unless |j − t| ≤ w or |j + t| ≤ w (w = supports); so
⟨α^tQ, Q′⟩ = Σ_{|i|≤w}[tr(Φ^t(q) T^i q′) + tr(Φ₊^t(q) T^i q′)], whose Cesàro mean in t tends to 0 by tracial ergodicity.
For a fixed point Q ∈ H_TI and local Q_ε with ‖Q − Q_ε‖ < ε: ⟨Q, Q′⟩ = Cesàro_t⟨α^tQ, Q′⟩ = Cesàro_t⟨α^tQ_ε, Q′⟩ + O(ε‖Q′‖) → O(ε).
So Q ⊥ every local Q′, hence Q = 0 on the traceless part. ∎
Dependencies: (i) the light-ray property for finite-support operators (standard for dual-unitary circuits; spot-checked in
code/light_ray_support_check.py: components of width ≤ 3 of τ^t(q), t ≤ 4, sit only on the ray); (ii) P1.
Gain over the fixed-field theorem: all ℓ²-quasi-local charges (not only finite range), and the exceptional set is the explicit
set where the tracial edge channels have unimodular eigenvalues, not an abstract countable algebraic set.
*Corollary.* For such h, ω_∞ is the only TI invariant KMS state of any TI interaction with exponential decay (dynamics exists,
KMS states are separating, H_Ψ ∈ H_TI, argument of §0).

**2. The Parry glider (R2.64 §3 made explicit).** With P_± = (1 ± Z₀)/2, ρ_±(m) := ω(P_± m) on M = A_{≥1}, and assuming ω|_M faithful
on π(M)″, let u_t^± := [D(2ρ_±) : Dω_M]_t (Connes cocycles, in π(M)″) and u_t := P₊u_t⁺ + P₋u_t⁻. Saturated monotonicity + Petz:
 **Φ₊(u_t) = u_t for all t.**
Formally, with D the Radon–Nikodym derivative of δ(m) = ω(Z₀m) against ω_M: D = −W·Φ₊(D), i.e. G := Z₀D is a Φ₊-invariant element of
π(alg(Z₀) ⊗ A_{≥1})″, anticommuting with X₀. So the Z₀–half-line correlation functional *is* a glider; it vanishes identically
(ω(Z₀m) = zω(m)) iff that glider is scalar. Consistent with the Gibbs states at h = 0 (u_t = local Gibbs factor of Y₀Z₁).

**3. Modular-flow form of (F).** If ω is invariant and faithful on π(A)″, its modular group σ^ω_t commutes with U_T and U_τ
(σ^{ω∘α} = α⁻¹σ^ωα). So: *a faithful invariant state is non-tracial iff its modular flow is a non-trivial one-parameter symmetry
of the W*-dynamical system (π(A)″, T, τ_h).* Trichotomy for invariant factor states:
 (a) modular Hamiltonian in H_TI (Gibbsian, ℓ²-quasi-local): tracial, by §1;
 (b) faithful, non-Gibbsian (modular flow not generated by an ℓ² density): open — needs W*-rigidity of flows commuting with τ_h;
 (c) locally non-faithful (some local projection has ω(p) = 0): the supports s_n of the n-site marginals form a T- and
  τ-invariant "quantum subshift" (rank r_{m+n} ≤ r_m r_n, U s_{n+2}U† ≤ 1⊗s_n⊗1); ω_h lives here (rank ≤ 10 < 16 on 4 sites),
  and R2.58–59 is the rigidity theorem for its simplest instance.
(F) = [(b) is empty] + [(c) contains no factor state]. The h-dependent step is now needed only in (b) and (c); (a), the
only class in which a "generalised Gibbs" counterexample could have been written down explicitly, is closed.

## R2.66 Class (c): constraint closure for states with a local zero ("quantum subshift"); a 2-site zero forces the dimer state

**Sound closure rules.** For a state φ₀ invariant under T², τ_h² and φ₁ := φ₀∘τ_h, let K[b][p][n] be the space of vectors v on the
n sites starting at parity p with φ_b(|v⟩⟨v|) = 0 (the complement of the support V of the n-site marginal). Then
 (tensor) K[b][p][n]⊗ℂ², ℂ²⊗K[b][p+1][n] ⊂ K[b][p][n+1];
 (dynamics) U_{n+2}^{∓1}(ℂ²⊗K[b+1][p+1][n]⊗ℂ²) ⊂ K[b][p][n+2], U_n the open-chain Floquet unitary (from ρ_n = tr_ends(Uρ_{n+2}U†));
 (restriction) v⊗ℂ² ⊂ K[·][·][n+1] or ℂ²⊗v ⊂ K ⇒ v ∈ K[·][·][n].
A seed is *inconsistent* (no invariant state has that zero) if the closure reaches V = 0. Every implication is exact, so a
collapse is a proof for that seed up to floating-point rank. `code/zero_constraint_closure.py`.

**Results** (h = 1.1 unless stated; window N; random seeds):

| seed | N | outcome |
|---|---|---|
| all three vectors ⊥ A_h on dimer (0,1) | 8 | support ranks (1,4,4,1) for every n — exactly ψ_h (sanity check of the rules) |
| ONE random vector ⊥ A_h | 8 (also h = 0.37, N = 6) | closure fills all of A_h^⊥: **same ranks, state = ψ_h** |
| ONE random vector ⊥ A′ (dimer of ψ_h∘Tτ, the "mirror" of R2.59) | 8 | the same for ψ_h∘Tτ |
| ONE vector ⊥ both A_h and A′ | 8 | rank-2 support: mixtures of the two |
| ONE generic 2-site vector (4 seeds, h = 1.1 and 0.37) | 6 | **V = 0: inconsistent** (no collapse yet at N ≤ 5) |
| ONE generic 3-site vector, T²-setting | 10 | V = 0: inconsistent (not yet at N = 8) |
| the same 3-site zero imposed T- and τ-invariantly | 8 | V = 0: inconsistent |
| ONE generic 4-site vector; ONE random vector ⊥ A_h⊗A_h | 8 | undecided (V shrinking: 177/256), larger windows not run |

**Reading.** Numerically: a (T²,τ_h²)-invariant state with *any* zero on two adjacent sites is ψ_h, ψ_h∘Tτ (up to the orbit) or a
mixture of them; a generic two- or three-site zero cannot occur at all. This is R2.58 (one specific stabiliser equation ⇒ ψ_h)
extended to an arbitrary 2-site zero, and it is the first classification statement in class (c) that does not assume product form.

**What it is not.** Random seeds test generic points only. The set of consistent 2-site seeds is an algebraic subvariety of
ℂP³ containing the two planes A_h^⊥, A′^⊥; the numerics show it is proper, not that it has no further lower-dimensional
components (those would be new scars). A proof needs the window-6 closure done exactly in (cos 2h, sin 2h, k) — finite but not
done. Zeros that first appear at 4 sites (as for the T-invariant ω_h itself) are not settled; nothing here touches factor
states with zeros only at large size, or class (b).

## R2.67 Exactly which observables the scar violates (the disproved set), and what is left to disprove or prove

**Dimer tables.** In ψ_h a dimer (2m,2m+1) has Pauli expectations (first,second): YZ = 1, ZX = sin 2h, ZY = cos 2h, XX = cos 2h,
XY = −sin 2h, all other non-identity pairs and all single-site Paulis 0. ψ_h∘τ carries the reflected table on odd bonds.
**Rule.** For a Pauli string P, ω_h(P) = ¼ Σ over the four (alignment, table) choices of ∏_{dimers} (table entry), a dimer
contributing 1 if empty and 0 if half-occupied. Checked against the exact state for all 768 strings of width ≤ 5 (h = 1.1,
code/scar_violation_set.py): 0 mismatches.

**Disproved set 𝒟.** ω_h(P) ≠ 0 only if the support of P is a union of adjacent pairs of one alignment, each pair carrying an
entry of the table. Width ≤ 5: XX (½cos 2h), XY, YX (−¼ sin 2h), XZ, ZX (¼ sin 2h), YZ, ZY (¼(1+cos 2h)), 41 strings of width 4, none
of width 1, 3 or 5. Strong ETH is false, at every h, on 𝒟.

**Not touched by the scar (ω_h(P) = 0 exactly).** Every single-site observable; YY, ZZ; every string with a run of odd length
(all odd widths, XIX, …); every string whose pairs carry a zero entry. For these, strong ETH is still open, and RC says it holds.

**How to disprove more.** A further counterexample must be an invariant state that is non-zero somewhere outside 𝒟, or differs
from p·ω_h inside 𝒟. Current constraints on such a state: not a block product with cell ≤ 4 and period ≤ 4 (R2.60); no 2-site zero
other than the scar's (R2.66); not Gibbsian (R2.65); if its 2×2 components are edge-ergodic it is of class D or class Z (R2.62),
and class Z (Z on one sublattice, Y on the other) is the only algebraic room for a single-site violation.

## R2.68 Search for a single-site ("class Z") scar: staggered observables inside the degenerate eigenspace

**Why this was untested.** R2.56 compressed T-invariant observables to 𝒦_k = ker(U − λ) ∩ {momentum k} for k = 0 and k = π
separately. But 𝒦_0 and 𝒦_π have the *same* U-eigenvalue, so every vector of 𝒦_0 ⊕ 𝒦_π is an exact U-eigenvector, and a
staggered observable Σ_j(−1)^jA_j lives entirely in the off-diagonal block 𝒦_0 → 𝒦_π. That block was never looked at.

**Two computations** (h = 1.1 unless stated).
(i) `code/sublattice_observables_invariant_states.py`: maximum of sublattice averages over *all* density matrices commuting with
U² and T² (top eigenvalue inside each joint eigenspace). Scar check (XX on even bonds): 0.612, 0.602, 0.593 at L = 8, 10, 12
→ |cos 2h| = 0.589. Sublattice ⟨Z⟩: 0.351, 0.348, 0.291. Sublattice ⟨X⟩: 0.395, 0.333, 0.205.
(ii) `code/chiral_eigenspace_staggered_blocks.py`: largest singular value of the 𝒦_0 → 𝒦_π block, scar multiplet removed
(two values = the two eigenvalues λ±):

| L | dim | Z_stag, h = 1.1 | YZ_stag, h = 1.1 | Z_stag, h = 0.4 |
|---|---|---|---|---|
| 10 | 7 | 0.216, 0.241 | 0.262, 0.266 | 0.176, 0.274 |
| 12 | 15 | 0.193, 0.147 | 0.303, 0.289 | 0.180, 0.217 |
| 14 | 31 | 0.159, 0.166 | 0.241, 0.238 | 0.252, 0.233 |

Random-subspace scale at L = 14: ≈ 0.02. (With the multiplet kept, YZ_stag → (1 − cos 2h)/4 = 0.397: the scar, as it must.)

**Reading.**
- Finite-size fact: on even rings there are exact U_h-eigenvectors (in 𝒦_0 ⊕ 𝒦_π, orthogonal to the scar multiplet) with
  sublattice magnetisation 0.15–0.25 at L = 14, an order of magnitude above the random scale. So single-site strong ETH for
  *U-eigenvectors that are not T-eigenvectors* is badly violated at accessible sizes.
- Thermodynamic limit: undecided. At h = 1.1 the values fall slowly (roughly L^{-0.7}, the same slow decay as the certified
  width-W bounds 0.31, 0.24, 0.227); at h = 0.4 they do not fall between L = 10 and 14. A non-zero limit would be a class-Z
  scar and a single-site disproof; a slow decay to zero is equally consistent. L = 16, 18 would discriminate and were not run.
- This is where the remaining non-thermal weight of the degenerate eigenspace sits: not in T-invariant observables (R2.56) but
  in the k = 0 ↔ π coherences.

## R2.69 Arbitrary centre (any unit cell, infinite centre): central exclusion theorem and what it reduces (S) to

Setting: ω extremal (T,τ_h)-invariant, GNS (π, H, Ω), centre 𝒵 = L^∞(X, μ) with the ergodic ℤ²-action, ω = ∫ω_x dμ(x) the central
(factor) decomposition, ω_{gx} = ω_x∘g⁻¹. No assumption that X is finite.

**Hypothesis (E_c^n), "edge ergodicity modulo the centre".** Every U_Φ^n-invariant vector lies in cl(𝒵Ω) (and the same for Φ₊).
For finite centre with stabiliser ⊇ nℤ² this is exactly the collaborator's E^n (components Φ^n-ergodic). It is the natural form of
(E_gen) for non-factor states; ω_h satisfies the version we could check (its Φ-invariant vectors are central, R2.57).

**Theorem (central exclusion).** Assume (E_c^n) for Φ. Let ℐ_n be the Φ^n-invariant σ-algebra of (X, μ) and, for a string P,
p_n(x) := 𝔼[ω_·(P) | ℐ_n](x) — the expectation of P in the state averaged over the Φ^n-ergodic class of x. Then for μ-a.e. x and every
site a: **either a_n(x) = 0 for all A ∈ 𝒜_a, or b_n(x) = 0 for all B ∈ ℬ_a** (𝒜_a, ℬ_a as in R2.61). Same for Φ₊ with 𝒜′_a, ℬ′_a.
*Proof.* Under (E_c^n) the projection onto U_Φ^n-fixed vectors is the conditional expectation E_n of L²(X) onto L²(ℐ_n), and the
component of π(B)Ω in cl(𝒵Ω) is the function x ↦ ω_x(B). For real f ∈ L^∞(ℐ_n) (a central, Φ^n-invariant, self-adjoint element) and
Pauli A ∈ 𝒜_a, B ∈ ℬ_a: fA anticommutes with Φ^{nt}(B) for all t ≥ 1, so ω(fAΦ^{nt}B) ∈ iℝ, while its Cesàro mean tends to
⟨E_nπ(A)fΩ, E_nπ(B)Ω⟩ = ∫ f·a_n·b_n dμ ∈ ℝ. Hence ∫ f a_n b_n dμ = 0 for all such f, so a_n b_n = 0 a.e.; countably many pairs. ∎

**Corollaries.**
1. *Finite centre, any unit cell.* ℐ_n is everything, so the dichotomy holds for each component: R2.61 and the collaborator's
   starting point for every n, now from one statement.
2. *Symmetry breaking must be visible on a light ray.* If (E_c^1) holds on both legs and Φ and Φ₊ both act ergodically on X, then
   a_1 ≡ ω(A): the dichotomy is R2.31's, R2.33 applies, ω = tr, so X is a point. Hence **every non-factor extremal invariant state
   (satisfying E_c) carries a non-constant central function invariant under Φ or under Φ₊.** In ω_h: the sublattice indicator.
3. *Infinite centre.* The only part of the centre that matters for the exclusion pattern is Y := X/ℐ (Φ-invariant classes) with its
   ergodic T-action: the label ℓ(y) ∈ {L, R} at site 0 gives the label at site a as ℓ(T^{-a}y), i.e. the spatial pattern of
   alternatives is the ℓ-coding of a T-orbit in Y. If Y is finite (|Y| = n, T cyclic) the pattern has spatial period n even when X is
   infinite; if Y is infinite the pattern is an aperiodic stationary sequence. A centre on which Φ^n and Φ₊^n are ergodic for all n
   (irrational-rotation or weakly mixing type on both legs) is excluded by Corollary 2.

**What (S) is now.** Under (E_c), every non-factor extremal state is described by: an ergodic system (X, T, τ), the two factors
Y = X/ℐ_Φ and Y₊ = X/ℐ_{Φ₊}, measurable labels ℓ: Y → {L,R}, ℓ₊: Y₊ → {R′,L′}, and the class-averaged states, subject to the
kill sets and the exact relations ω_{τx}(A) = ω_x(τ⁻¹A). The n × n analyses (R2.62, the collaborator's n = 2, 3 automaton) are
the special cases X = ℤ_n². All of them are quotients of one universal problem: label fields on the free orbit ℤ² with the same
local rules. A local forcing lemma there ("a non-tracial point forces the class-D or class-Z pattern on its neighbours") would
settle every unit cell and every infinite centre at once; nothing of that kind is proved. His 4 unresolved 3 × 3 orbits are the
first place such a lemma could fail.

**Not achieved.** No unit cell n ≥ 3 is closed, infinite centre is restricted (Corollaries 2–3) but not excluded, and everything
is conditional on (E_c), which is as hard as (F).

## R2.70 Larger unit cells: the exclusion method has no power on light-ray-constant labels; spectral test for time period p

**1. Labels are functions of one light-cone coordinate.** In the central exclusion theorem (R2.69) the leg-0 label is attached to a
Φ-class and the leg-1 label to a Φ₊-class. With φ_b := φ∘τ^b and λ(a,b), λ′(a,b) the labels of φ_b at site a:
 label(ψ∘Φ, a) = label(ψ, a) ⇒ λ(a,b) = λ(a−1,b+1) (constant on a+b), λ′(a,b) = λ′(a+1,b+1) (constant on a−b).
So the whole pattern is two binary sequences u (leg 0) and v (leg 1). Class D and class Z are the two relative phases of
(u, v) = (alternating, alternating); T-invariant states are (constant, constant).

**2. Why the boundary automaton cannot see them (hand computation).** With left boundary kinds as in the collaborator's note:
a left edge of kind Z(X|Y) moves under τ and τ⁻¹ along one diagonal and is killed only by leg-1 labels on that diagonal — where
λ′ is constant; a left edge of kind Y(X|Z) moves along one anti-diagonal and is killed only by leg-0 labels there — where λ is
constant. Mirror statements for right edges. So an edge that starts alive stays alive: the kills never fire along its path.

**3. Machine check** (`code/light_ray_label_scan.py`, the collaborator's three-stage automaton with the leg-0 Y-clause index
corrected from a−1 to a+1; the correction does not change his n = 3 survivor set):

| n | light-ray-constant patterns | survive all three stages |
|---|---|---|
| 2 | 16 | 4 (= class D, class Z and translates) |
| 3 | 64 | 36 = (2³−2)² |
| 4 | 256 | 196 = (2⁴−2)² |
| 5 | 1024 | 900 = (2⁵−2)² |

Every pattern with both sequences non-constant survives. With the opposite (wrong) orientation almost nothing does (n = 3: 0;
n = 4: only the 4 period-2 patterns), which confirms that the survival is caused by the alignment in §2. The collaborator's
unresolved n = 3 residue after linear closure is 36 branches in 4 orbits — the same count and orbit structure; set equality
not checked.

**Consequence.** For n = 2 the pattern space is so small that exclusion plus linear closure leaves only D and Z. For n ≥ 3
the exclusion dichotomy carries no information that bounds the unit cell: every non-constant (u, v) is admissible. The route
"central exclusion ⇒ only period 2" is dead. What must be used instead is the content of the surviving strings (positivity,
the frozen-line mechanism), not which strings survive.

**4. Finite-ring spectral test for time period p** (`code/floquet_power_coincidences.py`). If U^p v = λv and no two distinct
U-eigenvalues have equal p-th powers, then v is a U-eigenvector. Count of coincidences in spec(U^p) beyond those of spec(U):

| L | p = 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| 6, 8, 10 (h = 1.1; 8, 10 also h = 0.37) | 1 | 0 | 1 | 0 | 1 |
| 7, 9, 11 (h = 1.1; 9 also h = 0.37) | 0 | 0 | 0 | 0 | 0 |

The single extra coincidence for even p on even rings is the scar pair ±√c. So on rings up to L = 11, every vector that is
periodic under U with period ≤ 6 is either U-invariant (as a state) or lies in the dimer-scar multiplet: **no time-period 3 or 5
structure, and nothing of period 2, 4, 6 beyond the scar.** (Exact scars only; a scar that is not exact on finite rings would not show.)
Spatial symmetry breaking with time period 1 is not tested by this (spec(U) has many symmetry-forced degeneracies); the
k = 0 ↔ π part of it is R2.68.

## R2.71 Weakening pass: every conditional result restated with the least input it actually uses

**W1. Edge ergodicity (E_gen, E^n, E_c) → an unconditional identity.** The proofs of R2.31, R2.61, R2.69 use the hypothesis only to
evaluate one limit. Without it: for every n ≥ 1, every Φ^n-invariant state ω (no T-invariance, no extremality), every site a and
all Pauli A ∈ 𝒜_a, B ∈ ℬ_a,
 **Re⟨π(A)Ω, P^{(n)}π(B)Ω⟩ = 0**, P^{(n)} := projection onto U_Φ^n-fixed vectors. (U1)
(The Cesàro mean of the purely imaginary ω(AΦ^{nt}B) converges to this by the mean ergodic theorem.) Mirror statement for Φ₊.
R2.31/61/69 are U1 plus "P^{(n)} is as small as possible". Everything downstream (the collaborator's all-width closure, class D/Z)
can be re-read with U1 in place of the kill sets: the "killed" quantity is not ω(A)ω(B) but ω(A)ω(B) + Re⟨π(A)Ω, P′π(B)Ω⟩, P′ := P^{(n)} − |Ω⟩⟨Ω|.

**W2. Two unconditional zeros (take B = A in U1).** If A ∈ 𝒜_a ∩ ℬ_a then ‖P_Φπ(A)Ω‖² = 0. This holds for A = X_a and A = Y_aY_{a+1}:
 **P_Φπ(X_a)Ω = 0 and P_Φπ(Y_aY_{a+1})Ω = 0 for every Φ-invariant state**, hence ω(X_a) = ω(Y_aY_{a+1}) = 0 and neither has a glider.
Only Φ-invariance is used (not T, not τ separately, not ergodicity). Mirror for Φ₊: X_a and Y_{a−1}Y_a. Consistent with ω_h
(X = 0, YY = 0) and with the h = 0 Gibbs states.

**W3. Spectral form of R2.31 (input: T- and Φ-invariance only).** For a killable string A with witness shift j,
 **ω(A)² = −∫cos(jθ) dμ_A(θ)**, μ_A := spectral measure of U_T in the vector P′π(A)Ω (‖μ_A‖ = ‖P′π(A)Ω‖² ≤ 1 − ω(A)²).
So ω(A) ≠ 0 forces the Φ-invariant vector P′π(A)Ω to oscillate under translation where cos(jθ) < 0. Consequences:
- E_gen can be replaced by: "spec(U_T) on P′H ⊂ {cos jθ ≥ 0} for the relevant j" — e.g. Φ-invariant vectors T-invariant.
- If U_T² = 1 on P′H (pure period-2 breaking), every killable string with even j vanishes and only odd-j strings can live —
  this is exactly the scar's disproved set (R2.67), now derived rather than computed.
- A string with even j can be non-zero only through spectral weight of U_T away from {0, π}: unit cell ≥ 3 or continuous spectrum.
  This is the first statement that ties *which observables* can violate to the unit cell.

**W4. Theorem K and the entropy criterion (R2.63).**
- "Z₀-glider only" → all chiral gliders. For B in the chiral half-chain 𝒞_{≥0} = B₊ ∩ A_{≤0}, Q_B is central in π(B₊)″ and
  T^m(Q_{B′}) ∈ π(B₊)″ for m ≥ 0 (T^mB₊ ⊂ B₊). Hence {T^mQ_B : m ∈ ℤ, B ∈ 𝒞_{≥0}} is one abelian family, and Theorem K holds for the
  whole field. (Gliders of B ∉ B₊, e.g. the anti-chiral part of A_{≤0}, are not covered.)
- "Factor state" → trivial remote past of the glider process (what the proof uses). Cannot be weakened to T-mixing.
- The missing lemma G2 ("the glider field has zero entropy") → **"the support process e_m := 1[q_m ≠ 0] has zero entropy"**.
  A K-process gives positive entropy to every non-trivial partition; if the two-set partition {q₀ = 0} is trivial then either
  q₀ = 0 a.s. (done) or q₀ ≠ 0 a.s., which with q₀q₁ = 0 and stationarity is impossible. So it suffices to control a binary
  hard-core process (no two adjacent 1s). Any single non-trivial zero-entropy function of the field would do.

**W5. Frozen-line rigidity (R2.58).** τ_h²-invariance is used once per dimer. Least input: ρ(P_m) = ρ(Q_m) = 1 with P_m = Z_{2m}B_{2m+1},
Q_m = (cZ − sX)_{2m}Y_{2m+1} forces the marginal on dimer m to be the pure dimer vector and ρ to factorise there — for any state
and any subset of dimers. Invariance enters only as ρ(Q_m) = ρ(P_{m−1}). The stability version (R2.59) weakens the same way.

**W6. ℓ²-rigidity (R2.65).** By the mean ergodic theorem on H_TI the statement is an equivalence:
 no non-trivial fixed vector of α_h in H_TI ⇔ Cesàro_t Σ_j tr(τ^t(q) T^j q′) = 0 for all traceless local q, q′.
The light-ray property and P1 are a sufficient pair, not needed separately; any proof that TI correlation sums Cesàro-vanish suffices.

**W7. Quantum Parry lemma (R2.64).** Saturation of monotonicity needs only Φ₊-invariance of ω. The step to sufficiency does not
need faithfulness: equality with finite relative entropy implies sufficiency under the support condition s(ω) ≤ s(φ), which
holds here (ω ≤ 2φ) — but this is from the literature on Petz's theorem beyond the faithful case and I have not checked the
exact hypotheses of a specific reference.

**W8. Not weakenable.** R2.66 (zero ⇒ scar) is numerical; a soft compactness argument would turn an exact version into
"small ⇒ close", but there is no exact version yet. R2.69 Corollary 2 needs E_c only through U1, so it becomes: if Φ, Φ₊ act
ergodically on the centre and P′H ⊂ cl(𝒵Ω), then tracial. R2.70 is a negative result and has no hypotheses to weaken.

**Net effect.** The conditional architecture collapses to unconditional identities (U1, W2, W3) plus one thing we cannot
compute: the T-spectral measure of the Φ-invariant vectors. (F) = "P′ = 0 in factor states"; (S) = "P′H is the sign
representation of T² and the state is ω_h". The weakest missing lemma is now W4's binary support-process statement.

## R2.72 Literature pass: what it closes, what it does not

**Sources read (via summaries; equation numbers not checked against the PDFs).**
Bertini–Kos–Prosen, *Exact correlation functions for dual-unitary lattice models in 1+1 dimensions* (arXiv:1904.02140);
the 2025 review *Exact solvability and quantum many-body dynamics in dual-unitary circuits* (arXiv:2505.11489);
Logarić–Dooley–Pappalardi–Goold, *Quantum many-body scars in dual-unitary circuits* (arXiv:2307.06755);
Faulkner–Hollands–Swingle–Wang, *Approximate recovery and relative entropy I* (arXiv:2006.08002);
*Ergodic properties of translation-invariant Clifford QCAs* (arXiv:2601.00511); Richter–Werner, *Ergodicity of quantum cellular
automata* (cond-mat/9504001); the bipermutative-CA preprint arXiv:2604.10124 (R2.63).

**Closed.**
1. *Parry sufficiency step (R2.64 §3, W7).* FHSW Theorem 1 with Corollary 1: for a von Neumann subalgebra B ⊂ A and normal states
   ρ, σ with support of ρ below that of σ (σ need not be faithful), S_A(ρ|σ) − S_B(ρ|σ) ≥ −2∫ln F(ρ, ρ∘ι∘α^t_σ)p(t)dt. Equality
   forces exact recovery by the rotated Petz maps. Our pair has ω ≤ 2φ, so the support condition holds; faithfulness is not needed.
2. *Light-ray property (R2.65 input i).* In dual-unitary circuits operators of finite support are exactly left- or right-moving
   and infinite-temperature correlations vanish off the light-cone edges (BKP; review §V.B). Citation replaces my spot check.
3. *Trace mixing for every sin 2h ≠ 0 (R2.65 input ii; replaces P1 and its countable exceptional set).*
   **Lemma.** Under Φ the right edge of a Pauli string never moves right and the left edge never moves right. Hence for
   V_s := span{strings supported in [−s, 0]} and M_s := Π_{V_s}ΦΠ_{V_s}: tr(q*Φ^t(q′)) = ⟨q, M_s^t q′⟩ for q, q′ ∈ V_s (a component that
   leaves the window never returns). ‖M_s‖ ≤ 1, and a unimodular eigenvalue of M_s gives ‖ΠΦv‖ = ‖Φv‖, i.e. an exact local
   eigenoperator of Φ, which does not exist for sin 2h ≠ 0 (collaborator's theorem). So the spectral radius of M_s on traceless
   operators is < 1 and tr(q*Φ^t q′) → 0 exponentially for all local traceless q, q′; same for Φ₊. ∎
   Check (`code/window_compression_spectrum.py`): radius 0.5885 = |cos 2h| at h = 1.1 for s = 2, 3, 4; 0.964 at h = 0.2; ≈ 0 at π/4;
   exactly 1 (7 unimodular eigenvalues) at h = 0 and π/2.
   **Consequences.** (a) ℓ²-rigidity (R2.65 §1) and its Gibbs corollary hold for every h ∉ (π/2)ℤ, with no unspecified exceptional
   set. (b) The (⇒) direction of R2.33 holds for every h ∉ (π/2)ℤ. Both still rest on the collaborator's local-eigenoperator theorem.
4. *Weak ETH (new here, not found stated in the review).* For any h, any L, any orthonormal eigenbasis {n} of U_h and any traceless
   A on w sites: ⟨n|A|n⟩ = ⟨n|A_T|n⟩ for the time average A_T over T steps, so
   2^{−L}Σ_n|⟨n|A|n⟩|² ≤ 2^{−L}tr(A_T²) = T^{−2}Σ_{t,t′<T}c(t−t′), c(k) := 2^{−L}tr(Aτ^k(A)). By item 2, c(k) = 0 for w ≤ |k| while the
   light cone has not wrapped (2T + w ≤ L). Hence **2^{−L}Σ_n|⟨n|A|n⟩|² ≤ (2w − 1)c(0)/T ≈ 4w·c(0)/L.** All but a fraction O(w/(Lε²)) of
   eigenvectors have |⟨A⟩| < ε — at every h, Clifford points included; it uses only dual unitarity. The review says results on
   dual-unitary dynamics "avoided the use of eigenstates"; I did not find this bound stated, but it is the standard variance
   argument and may well be known.

**Status of the scar in the literature.** The review's section on the self-dual kicked Ising model lists solvable (thermalising)
product states and the Clifford/matchgate points and mentions no non-thermalising state at generic h. Scars in dual-unitary
circuits appear only as embedded by construction (Logarić et al.). The review also reports the expectation that in ergodic
dual-unitary circuits relaxation "is expected to be asymptotically true for all states" (attributed to Foligno–Bertini); ψ_h is a
counterexample to that for this model. I cannot certify novelty from summaries.
Convention check needed: the review quotes universality of the spatial gate set (Ho–Choi) for h ∉ ℤπ/8 and calls h ∈ πℤ/8
Clifford; our exceptional set is (π/4)ℤ. Either the normalisation of h differs by 2 or h = π/8 is special in a way we have not seen.

**Not closed by anything found.**
- (F), in any form: no quantum analogue of the bipermutative Pinsker lemma; the Clifford-QCA paper classifies no invariant
  states and discusses no entropy; Richter–Werner concerns non-unitary automata.
- Class Z, non-product class D, unit cells ≥ 3, infinite centre, the binary support-process lemma.

## R2.73 The collaborator's bond-dimension-2 scar is real: (S) and RC are false. The period-2 eigenspace is exponentially large.

**His claim (commit 1a97437).** With dimer Kraus matrices K^{(a,b)} = ½ i^{a⊕b} e^{−2ihaZ} H e^{2ihbZ} (H = Hadamard, bond dimension 2 between
dimers), the periodic MPS Ψ⁽²⁾ satisfies U_h²Ψ⁽²⁾ = (−1)^{L/2}Ψ⁽²⁾ for every h and every even L; it is injective, in class D, not in
the dimer-scar multiplet, and its (T,τ_h)-average ω⁽²⁾_h is not on the segment [tr, ω_h] (witness: ω⁽²⁾_h(X₀X₃) = −¼ sin⁴2h).

**Independent check** (`code/mps_scar_independent_check.py`, my own Floquet operator and conventions, not his script):
‖U²Ψ − (−1)^{L/2}Ψ‖ ≈ 6·10⁻¹⁶ at (L, h) = (8, 1.1), (10, 0.37), (12, 1.1); weight in the dimer multiplet 1.1·10⁻⁵ at L = 12, h = 1.1;
orbit-averaged ⟨X₀X₃⟩ = −0.078 at L = 12 (his thermodynamic value −0.107; correlation length set by cos 2h); ⟨Z₀⟩ = 0; area-law entropy.
His own script (symbolic gauge identity, transfer spectrum, L ≤ 12) also passes. **The state exists.** I have not checked his proofs
of the class-D Kraus structure or of the "(T²,τ)/(T,τ²) traciality under E²" section.

**Consequences.**
- Conjecture (S) and the refined conjecture RC ("invariant states = [tr, ω_h]") are false at every h ∉ (π/2)ℤ.
- "Class D ⇒ dimer scar" is false; this is the non-product class-D state that the linear closure could not exclude (the 6-dimensional
  freedom of R2.62). R2.66 is unaffected in letter (this state has no 2-site zero) but its suggested reading is wrong.
- The disproved set of R2.67 is too small: X₀X₃ (support not pairable into dimers) is violated. Since ω⁽²⁾ is a U-average, the two
  U-eigen-components of Ψ⁽²⁾ are exact U_h-eigenvectors outside the dimer multiplet with non-thermal local expectations.
- R2.70 §4 misread its own data. The single extra coincidence in spec(U²) is not "the scar pair": it is λ₊² = λ₋² for the two
  degenerate index eigenvalues, and the whole of 𝒦₊ ⊕ 𝒦₋ is one U²-eigenspace.

**Size of the period-2 eigenspace** (`code/floquet_square_degenerate_eigenspace.py`): dim ker(U_h² − (−1)^{L/2}) = 6, 12, 30, 56 at
L = 4, 6, 8, 10, the same at h = 1.1 and 0.37 (compare 2^{L/2} = 4, 8, 16, 32); 0 on odd rings. So on even rings U_h² has an exactly
degenerate eigenspace of dimension ≈ 2^{L/2+1}, independent of h. The dimer scars and Ψ⁽²⁾ are particular low-entanglement vectors
in it; there is no reason to expect only two. The object to classify is this subspace (its structure, its area-law vectors, its
thermodynamic limits), not a list of scars.

**What survives.** The disproof (stronger). Weak ETH (R2.72). The unconditional identities (R2.71). (F), untouched and unproved.
On odd rings there is still no degeneracy and no known violation.

## R2.74 Structure of the period-2 subspace 𝒫 = ker(U_h² − (−i)^L)

**1. U is a product of two involutions with explicit form.** With σ₁ := (Y+Z)/√2 and k = e^{−iπ/4X}: σ₁k = Y exactly. Hence
 ΣU_h = V := Y^{⊗L}·𝔡, 𝔡 := DF = diag exp(−i(π/4 Σ z_jz_{j+1} + hΣz_j)),
and V² = D² = (−i)^L. So U_h = Σ·V with Σ² = 1, V² = (−i)^L: V maps |z⟩ to a phase times the globally flipped |z̄⟩. (This is the
finite-ring form of τ_h = υ∘σ with two involutive automorphisms: σ the on-site time reversal of R2.44, υ := Ad V.)

**2. 𝒫 is where the two involutions commute.** With V′ := V/c′, c′² = (−i)^L: ΣV′ − V′Σ ∝ U − (−i)^L U⁻¹, so
 𝒫 = ker(U² − (−i)^L) = span{joint eigenvectors of Σ and V′}, and U|_𝒫 = c′·ΣV′|_𝒫.
The joint eigenvectors are the degenerate U-eigenvectors (eigenvalues ±c′); they are the vectors invariant up to sign under
both Σ and V. A general vector of 𝒫 is a superposition of the two U-eigenvalues and has period 2.

**3. Index theorem: dim 𝒫 ≥ 2^{L/2} for every h and every even L.** In the sector T^{L/2} = s (s = ±1):
tr(T^{L/2}Σ) = (tr σ₁²)^{L/2} = 2^{L/2}; and tr(T^{L/2}V) = Σ over configurations z = (x, x̄) (second half the flip of the first), of which
there are 2^{L/2}, each with Σz_j = 0 (so h drops out) and with Ising phase ∏(−i z_jz_{j+1}) = (−i)^L (every spin appears in two
bonds), i.e. all terms have the same phase and |tr(T^{L/2}V)| = 2^{L/2}. So in each sector both involutions have trace of modulus 2^{L/2−1},
their dominant eigenspaces have dimensions adding to (sector dimension) + 2^{L/2−1}, and they intersect in dimension ≥ 2^{L/2−1}.
Two sectors give ≥ 2^{L/2}. (The sign bookkeeping of the two traces is checked only numerically.)
Measured (`code/period2_subspace.py`, built from the commutation property, not by diagonalising U): dim 𝒫 = 6, 12, 30, 56, 120 at
L = 4, 6, 8, 10, 12, split equally between V′ = ±1, same at h = 1.1 and 0.37. About twice the bound: further symmetry sectors contribute.
**This is why the scars exist at every h:** the h-dependence cancels on the antiperiodic configurations that carry the index.

**4. What 𝒫 looks like locally** (h = 1.1; "max" = largest |⟨A⟩| over all unit vectors of 𝒫 at one position; "avg" = maximally mixed state on 𝒫):

| A | L = 8 | 10 | 12 | avg (L = 12) | known scar value |
|---|---|---|---|---|---|
| Y₀Z₁ | 1.000 | 1.000 | 1.000 | 0.002 | 1 (dimer) |
| X₀X₁ | 0.806 | 0.627 | 0.628 | −0.005 | 0.589 (dimer) |
| X₀X₃ | 0.802 | 0.541 | 0.454 | −0.003 | 0.427 = sin⁴2h (MPS) |
| Z₀ | 0.550 | 0.453 | 0.332 | 0 | – |
| X₀ | 0.613 | 0.439 | 0.313 | 0 | – |
| Y₀Y₁, Z₀Z₁ | 0.715 | 0.467 | 0.404 | −0.001 | – |
| X₀X₂ | 0.753 | 0.570 | 0.383 | −0.005 | – |
| Z₀Z₂ | 0.625 | 0.497 | 0.371 | −0.004 | – |
| X₀X₁X₂ | 0.627 | 0.491 | 0.335 | 0 | – |

- The maximally mixed state on 𝒫 is locally thermal: a typical period-2 vector is not a scar.
- The observables carried by the two known scars keep an O(1) maximum; every other observable tested, single-site ones included,
  has a maximum that falls with L (three sizes; no claim about the limit).
- So far the data are consistent with: 𝒫 is exponentially large but its non-thermal content is a small family of
  low-entanglement vectors. The dimension of that family is unknown.

**Reformulated problem for the symmetry-breaking side.** Classify the thermodynamic limits of vectors in 𝒫, equivalently the
τ_h²-invariant states ψ; on finite rings these are exactly the states on which σ and υ "commute" in the sense of §2.

## R2.75 Inside the period-2 subspace: the scars are isolated

**1. Freezing one dimer forces the dimer scar (finite rings, no further hypothesis).** Compress the projector |A_h⟩⟨A_h| on one bond to 𝒫
(`code/period2_subspace_frozen_dimer.py`, h = 1.1):

| L | dim 𝒫 | eigenvalue 1 | next eigenvalue |
|---|---|---|---|
| 8 | 30 | once | 0.531 |
| 10 | 56 | once | 0.514 |
| 12 | 120 | once | 0.489 |

Same for the reflected dimer and for either bond parity; freezing two dimers gives the same single vector. So in 𝒫 there is exactly
one vector with a given bond in the dimer state — the dimer scar — and every other period-2 vector has dimer fidelity ≤ ≈ ½ on that
bond. 𝒫 has no local tensor structure ("scar here, something else there" does not exist), and the frozen-line theorem (R2.58) has a
finite-ring version with a gap.

**2. The bond-dimension-2 class-D family contains nothing else.** Search over K^{(a,b)} = ½ i^{a⊕b} u_L^a Q u_R^b with u_L, Q, u_R ∈ U(2)
for members of 𝒫 at L = 8, then test the same tensors at L = 10, 12 (`code/classD_bond2_family_search.py`, h = 1.1, 40 starts, 18 hits):
- half-ring entropy 0: the dimer scar and its reflection (stay in 𝒫 at L = 10, 12; a few L = 8-only accidents drop out);
- entropy ≈ 1 bit, continuously varying invariants: superpositions of the dimer scar and its reflection (block-diagonal, non-injective);
- entropy 1.406: the collaborator's state, three hits with identical invariants, in 𝒫 to 10⁻¹⁵ at L = 10, 12.
No continuous family of injective scars at bond dimension 2. At bond dimension 3 (14 starts) only products and scar/mirror
superpositions were found; this is a thin search and says little.

**Reading.** 𝒫 is large, typical vectors in it are thermal (R2.74), and the low-entanglement vectors found so far are three
isolated objects: dimer scar, its reflection, the bond-dimension-2 state (each with its T, U orbit). Whether there are
finitely many, a sequence in the bond dimension, or more, is open; the collaborator's step map on (u_L, Q, u_R) is the tool
to settle it for class-D matrix-product states.

## R2.76 Referee of the bond-dimension-2 uniqueness theorem; an unconditional orbit-average bound on sublattice magnetisation

**1. Collaborator's `notes/classD_mps_D2_uniqueness_classification.tex` (eed667d).** Read line by line; symbolic script passes.
- Type A / Type C dichotomy for D₀ = 2: exhaustive (checked the three ways the joint eigenspaces of X_r, X_ℓ can fall).
- Lemma "no A–A": correct (u_{L,1} = e^{iβN} for an involution N, so spec(ℓ₁) = {te^{±iβ}}, a conjugate pair only if t² = 1).
- Lemma "no C–C": the proof asserted twice that Type C forces r₀ (resp. r₁) to be the scalar ±I; Type C only gives eigenvalues in
  {±1}, possibly distinct. Both extra subcases are eliminated by a spectral argument (u_{L,1} scalar forces r₀ scalar in the first;
  spec(u_{L,2}) = {εt^{∓1}} ≠ spec(u_{L,0}) in the second). **Repaired in his file** (Cases 2a/2b, dated note).
- Main case C–A and the symbolic elimination of 7 of the 8 candidates: follows; the survivor is φ⁽²⁾_h.
- Scope: uniqueness is *within class D* and rests on Theorem 3.1 of his previous note (unitary Kraus form and the one-step
  criterion), which I have not refereed. Independent support: my numerical search over the Kraus form with u_L, Q, u_R ∈ U(2)
  (R2.75) found exactly the same list.

**2. Does the π/4 anticommuting-clique argument survive at generic h?** For any (T²,τ_h²)-invariant state φ and any orbit elements
Q_i = T^{2r}τ_h^{2t}(Z₀): |φ(Z₀)| ≤ λ_max(n⁻¹ΣQ_i). Uniform weights, exact on a 10-site window (`code/orbit_average_bound_Z0.py`):

| operators | h = 1.1 | h = 0.37 | h = π/4 |
|---|---|---|---|
| Z₀, τ^{±2}Z₀ | 0.800 | 0.926 | 0.577 |
| + T^{±2} translates (9) | 0.727 | 0.854 | 0.571 |
| + τ^{±4}Z₀ (11) | 0.646 | 0.817 | 0.530 |

- These are unconditional bounds on the sublattice magnetisation of any state invariant under two steps and two-site shifts
  (no exclusion hypothesis): e.g. |φ(Z₀)| ≤ 0.646 at h = 1.1. They improve with more operators, slowly.
- At π/4 the three-operator value is his 1/√3. At generic h there is no exact anticommutation inside the (T²,τ²)-orbit: the only
  exact sign rule (R2.46) links adjacent light-cone lines, which are related by odd powers of T and τ; lines two apart have
  h-dependent, indefinite commutators. So his clique mechanism has no exact analogue; whether the bound tends to 0 is open.

## R2.77 Collaborator's class-Z note (f3e991c): populated at π/4, still open at generic h; finite-ring comparison

**His note.** (i) Class Z is exactly: φ₀ non-zero only on strings whose endpoints are Z at even sites and Y at odd sites (φ₁: swapped) —
checked by his script on all 3072 placements of width ≤ 5. (ii) For every h ∉ (π/2)ℤ all width-2 strings vanish in class Z:
φ₀(Z₀Y₁) = cos²2h·φ₀(Z₀Y₁) (I checked the two-line argument; correct). (iii) At h = π/4 class Z is populated by an infinite family of
stabilizer states generated by Z₀Y_{2k+1}, k ≥ 1; the endpoint argument for the generated group reads correctly, and his exhaustive
check for k ≤ 3 passes. I have not refereed the underlying tower construction (590037d).
**What it does not do:** nothing at generic h beyond (ii). The title "resolution of class Z" holds only at the Clifford point π/4,
which is outside the range of the conjectures.

**Finite-ring comparison** (`code/period2_subspace_classZ_observables.py`; maximum of |⟨A⟩| over the whole period-2 subspace 𝒫):

| | dim 𝒫 (L = 8, 10, 12) | Z₀Z₂ | Y₁Y₃ | Z₀ | Z₀Y₃ |
|---|---|---|---|---|---|
| h = π/4 | 46, 104, 420 | 1, 1, 1 | 1, 1, 1 | 0.577 ×3 | 1, 1, 1 |
| h = 1.1 | 30, 56, 120 | 0.625, 0.497, 0.371 | 0.625, 0.497, 0.371 | 0.550, 0.453, 0.332 | 0.813, 0.582, 0.451 |

- At π/4 the subspace is much larger and the class-Z observables are frozen at 1, as his tower requires.
- At h = 1.1 the class-Z signatures (Z···Z between even sites, Y···Y between odd sites, single-site Z) have maxima that fall with L.
  (Z₀Y₃ is not a class-Z signature — it is allowed in class D — and may be converging to a value carried by the bond-dimension-2 scar.)
- Reading: class Z looks like a Clifford-point phenomenon; at generic h there is no sign of it in exact period-2 vectors up to L = 12.
  Three sizes; not a proof.

## R2.78 The period-2 subspace for the whole CZ + single-qubit-gate class (Dec 9)

**Setting.** $U=\big(\bigotimes_j M_j\big)\,D$, $D=\prod_j e^{-i\frac{\pi}{4}Z_jZ_{j+1}}$ on an even ring, $M_j\in SU(2)$ arbitrary with $M_{j+L/2}=M_j$. The kicked Ising chain at $J=\pi/4$ with any kick $b$ and field $h$ is the case $M_j=e^{-ibX}e^{-ihZ}$, and since a $Z$-rotation commutes with $D$, the uniform case covers every translation-invariant "CZ layer + one single-qubit gate" Floquet circuit.

**Theorem.** $\dim\ker\big(U^2-(-i)^L\big)\ge 2^{L/2}$.

*Proof.* (i) $D^2=\prod_j(-iZ_jZ_{j+1})=(-i)^L=:c$. (ii) Each $M_j$ is a rotation about some axis $m_j$; pick the equatorial Pauli $q_j=\cos\theta_jX+\sin\theta_jY=Ye^{-i\theta_j' Z}$ perpendicular to $m_j$, so $q_jM_jq_j=M_j^{-1}$, with $q_{j+L/2}=q_j$. $Q=\bigotimes q_j$ flips every $Z$, hence commutes with $D$, and $Q^2=1$. (iii) $R:=T^{L/2}D^{-1}Q$ commutes past $D$ and inverts $\bigotimes M_j$, so $RUR^{-1}=D^{-1}(\bigotimes M_j^{-1})D\cdot$ rearranged $=c\,U^{-1}$, and $R^2=c^{-1}$. Hence $\hat A=\sqrt c\,R$ and $B=RU$ are involutions with $U=\sqrt c\,\hat AB$. (iv) $U\psi=\pm\sqrt c\,\psi$ on $E^{s}_{\hat A}\cap E^{\pm s}_{B}$, and $\dim(E^s_{\hat A}\cap E^{s'}_B)\ge\tfrac12(s\,\mathrm{tr}\hat A+s'\mathrm{tr}B)$, so $\dim\ker(U^2-c)\ge|\mathrm{tr}\hat A|$. (v) $\mathrm{tr}(T^{L/2}D^{-1}Q)$ is supported on configurations $z=(x,\bar x)$: zero magnetisation kills the $\theta_j$ phases (half-periodicity), $\prod z_j=(-1)^{L/2}$, and $\sum z_jz_{j+1}=2S(x)$ with $S$ the bond sum of an antiperiodic ring of $n=L/2$ sites, which has an odd number $d$ of domain walls: $i^{S}=i^{n}(-1)^{d}=-i^n$. So $|\mathrm{tr}\hat A|=2^{L/2}$. $\square$

This replaces the self-dual-only argument of R2.74 (which used $\sigma_1k=Y$): the kick strength never enters. Corrects R2.74/summary claim that the kick must be $\pi/4$.

**Numerics** (`code/cz_single_qubit_class_degeneracy.py`): random half-periodic $SU(2)$ gates, $L=6,8,10$: $\|RUR^{-1}-cU^{-1}\|\sim10^{-14}$ and $\dim=8,16,32$, i.e. the bound is attained. Uniform gate: 12, 30, 56 for four different $(b,h)$ (`code/period2_degeneracy_parameter_scan.py`). Lost for fully random fields (1) and for $J=0.6$ (2).

**Scars at general kick** (`code/general_kick_dimer_scar_form.py`, $L=8$, three $(h,b)$): exact 2-site-block product eigenvectors of $U^2$ exist; each block is $e^{\pm i\frac\pi4 ZZ}(|\theta_L\rangle\otimes|\theta_R\rangle)$ with both factors **equatorial**, $\theta_L+\theta_R=-2h$, $\theta_R=\delta(b,h)$ with $\delta(\pi/4,h)=0$ ($\delta=-0.2540$ at $(h,b)=(1.1,0.6)$, $0.5588$ at $(0.37,1.0)$). Closed form of $\delta$ and proof not done.

**Basis-free test** (`code/cz_class_period2_subspace_local_observables.py`): largest $|{\rm eig}|$ of $P_{\mathcal P}Z_0P_{\mathcal P}$ for random half-periodic gates is 0.79, 0.86, 0.83 at $L=6,8,10$ while the random-subspace scale $2\sqrt{\dim/2^L}$ falls 0.71, 0.50, 0.35. Suggests nonthermal vectors in $\mathcal P$ across the class; three sizes, one seed.

**Literature (Dec 9).** No paper found with these states. Nearest: Logarić et al. (engineered DU scars, PRL 132 010401); Polvara–Witczak-Krempa arXiv:2611.29754 (singlet covers in 2D TFIM; their balance condition fails on a nearest-neighbour ring); Mizuta–Takasan–Kawakami arXiv:2004.04431 (exact Floquet scars, PXP type). Caveat: the BKP random-matrix theorem for the KIM needs averaging over random $h_j$, for which $\mathcal P$ is absent; it does not cover the clean model.

**Open.** (a) closed form + proof of the general-kick product scar; (b) prove a nonthermal vector in $\mathcal P$ for all gates (basis-free violation $P AP\not\approx 0$); (c) no local conserved charges off the self-dual point.

## R2.79 An exact nonthermal eigenstate for every single-qubit gate (Dec 9)

**Setting.** $U=M^{\otimes L}D$, $D=\prod_je^{-i\frac\pi4Z_jZ_{j+1}}$, $L$ even, $M\in SU(2)$ arbitrary (same on every site). Write $g=e^{-i\frac\pi4Z\otimes Z}$, $D=D_eD_o$ (even bonds $(2m,2m+1)$, odd bonds $(2m+1,2m+2)$), and $G=g\,(M\otimes M)\,g$ on two qubits.

**Lemma 1 (two qubits).** $G$ has eigenvalue $i$ with multiplicity $\ge2$, and the eigenspace contains a product vector $|a\rangle|b\rangle$ (hence also $|b\rangle|a\rangle$).

*Proof.* $G$ commutes with SWAP. On the singlet $s$: $M\otimes M$ acts trivially and $g s=e^{i\pi/4}s$, so $Gs=is$. Let $q$ be an equatorial Pauli with $qMq=M^{-1}$ and $r=(Z\otimes Z)(q\otimes q)$. Since $q\otimes q$ commutes with $g$ and $g^2=-iZ\otimes Z$, $rGr^{-1}=-G^{-1}$, so the spectrum is closed under $\lambda\mapsto-\bar\lambda$, whose fixed points are $\pm i$. $r$ commutes with SWAP, so this holds on the triplet space, where $\det=\det G/i=-i$. Three eigenvalues closed under $\lambda\mapsto-\bar\lambda$ with product $-i$ are $\{i,\lambda,-\bar\lambda\}$, $\{i,i,i\}$ or $\{i,-i,-i\}$: always a symmetric eigenvector $e$ with $Ge=ie$. For $v=e+\gamma s$ the coefficient matrix is $E+\gamma J/\sqrt2$ ($E$ symmetric, $J$ antisymmetric), with determinant $\det E+\gamma^2/2$; $\gamma=\pm\sqrt{-2\det E}$ gives product vectors, exchanged by SWAP. $\square$

**Theorem.** With $|a\rangle|b\rangle$ from Lemma 1, $\psi=\bigotimes_m g^{-1}_{2m,2m+1}|b\rangle_{2m}|a\rangle_{2m+1}$ satisfies $U^2\psi=(-i)^L\psi$.

*Proof.* $\psi=D_e^{-1}|\Theta\rangle$ with $|\Theta\rangle=\bigotimes_m|b\rangle_{2m}|a\rangle_{2m+1}$. $U\psi=M^{\otimes L}D_o|\Theta\rangle$, so $U^2\psi=M^{\otimes L}D_e\,[D_oM^{\otimes L}D_o]|\Theta\rangle=M^{\otimes L}D_e\bigotimes_{\rm odd}G|a,b\rangle=i^{L/2}M^{\otimes L}D_e|\Theta\rangle=i^{L/2}D_e^{-1}\bigotimes_{\rm even}G|b,a\rangle=i^{L}\psi$. $\square$

**Corollary (strong ETH fails for the whole class).** Let $\beta=g^{-1}|b,a\rangle$ and $O=|\beta\rangle\langle\beta|_{01}-\tfrac14$ (traceless, two sites, independent of $L$). The $U$-eigenvectors $\phi_\pm=\tfrac12(\psi\pm c^{-1/2}U\psi)$ satisfy $\sum_\pm\langle\phi_\pm|O|\phi_\pm\rangle=\tfrac12(\langle O\rangle_\psi+\langle O\rangle_{U\psi})\ge\tfrac12(\tfrac34-\tfrac14)=\tfrac14$ and $\sum_\pm\|\phi_\pm\|^2=1$, so for every even $L$ some normalised eigenvector of $U$ has $\langle O\rangle\ge\tfrac14$, against the infinite-temperature value $0$. No cross-term estimate is needed.

This covers every translation-invariant "CZ-type layer + one single-qubit gate" Floquet circuit, i.e. the kicked Ising chain at $J=\pi/4$ for every kick $b$ and field $h$; the self-dual dimer scar is the case $\cos2b=0$. It supersedes the open item (a) of R2.78 and gives (b) for uniform gates.

**Numerics** (`code/product_scar_every_gate.py`): four Haar-random $M$, $L=8,10$: $\dim E_i=2$, $\|U^2\psi-c\psi\|\le3\times10^{-15}$; $\langle O\rangle$ in the two $U$-eigenvectors between 0.32 and 0.75.

**Also found.** (i) The product of antipodal singlets $\Omega=\bigotimes_{j<L/2}s_{j,j+L/2}$ is an exact $U$-eigenvector for all half-periodic gates: $D$ is the scalar $-(-i)^{L/2}$ on the span of $|x,\bar x\rangle$ (antiperiodic half-ring has an odd number of domain walls) and singlets are $M\otimes M$-invariant. It is locally maximally mixed, so it is not a scar. (ii) For random half-periodic gates all of $\mathcal P$ has the single $U$-eigenvalue $-\sqrt c$, contains $\Omega$, and its nearest-neighbour reduced projector is close to maximally mixed (`code/period2_subspace_antipodal_structure.py`); the "0.8" of R2.78 is plausibly a finite-size effect there. The class-wide violation rests on the uniform-gate product scar above, not on $\mathcal P$.

**Open.** (c) no local conserved charges off the self-dual point; period-2 gates $(M_e,M_o)$: need a product eigenvector of $g(M_o\otimes M_e)g$ with eigenvalue $i$, not examined.

## R2.80 No local conserved quantities for almost every gate (Dec 9)

Setting as R2.79: $U_M=M^{\otimes L}D$, $\tau(A)=U^\dagger AU=D^\dagger(M^\dagger AM)D$. Write $M^\dagger ZM=n\cdot\sigma$, $n_z=\hat z\cdot O\hat z$.

**Edge rules (all $M$).** $D$ is Clifford: a Pauli string with $X/Y$ at an end gains a $Z$ one site further out; with $Z$ at an end it does not grow, and loses that end site iff the neighbouring site carries $X/Y$ (then that neighbour stays non-trivial, so at most one site is lost). The $M$-layer preserves supports. Hence under $\Phi=T^{-1}\tau$ the right edge never moves right and the left edge never moves right, exactly as at the self-dual point; the window lemma of R2.72 (correlations along the right ray are powers of the compression $M_s$) holds for every $M$.

**Lemma (no speed-1 gliders off the self-dual locus).** If $n_z\ne0$ there is no local $A\ne0$, traceless, with $\tau(A)=\lambda T(A)$.
*Proof.* Let $l$ be the left end of $A$. $\tau(A)$ must have left end $l+1$, so every string of $A'=M^\dagger AM$ with left end $l$ is $Z_l\otimes(X/Y)_{l+1}\otimes\cdots$, and the new left-end operator at $l+1$ is equatorial. So the left-end part of $A=MA'M^\dagger$ is $(MZM^\dagger)_l\otimes C$, and matching with $T(A)$ forces $MZM^\dagger$ to be equatorial, i.e. $n_z=0$. $\square$
So for $n_z\neq0$ the compression $M_s$ has spectral radius $<1$ for every $s$ and right-ray (and, by reflection, left-ray) correlations of local traceless operators decay exponentially, with no input from the collaborator's theorem. (At $n_z=0$ that theorem is still what excludes gliders.) Off the self-dual locus correlations are not confined to the rays, so this does not by itself exclude conserved charges.

**Theorem (generic absence of local charges).** For each range $\ell$ and each $k\ge1$, the set $V_{\ell,k}\subset SU(2)$ of gates for which $U_M^k$ commutes with some non-scalar $Q=\sum_xT^x q$, $q$ supported on $\ell$ sites, is a real-analytic subvariety. It is proper, hence closed, nowhere dense and of Haar measure zero; so is $\bigcup_{\ell,k}V_{\ell,k}$ up to "closed": **for almost every single-qubit gate (and a residual set), no power of $U_M$ has a strictly local translation-invariant conserved density of any range.**
*Proof.* A $\tau^k$-invariant $Q$ of range $\ell$ splits into $\tau$-eigen-charges $Q_\lambda=\sum_{j<k}\lambda^{-j}\tau^j(Q)$, $\lambda^k=1$, of range $\le\ell+2k$. For fixed $\lambda$ and range $r$, "$\tau_M(Q)=\lambda Q$ has a non-zero solution among left-pinned densities of range $\le r$" is the vanishing of all maximal minors of a finite matrix whose entries are polynomials in the entries of $M,\bar M$. $SU(2)$ is connected, so the solution set is all of $SU(2)$ or a proper analytic subvariety. Witness: $M_0=e^{-i\frac\pi4X}e^{-ihZ}$, $\sin2h\ne0$. There the light-ray property kills all correlations off the rays and trace mixing kills them on the rays (R2.72), so $\langle q,Q\rangle=\lambda^{-t}\sum_x{\rm tr}(q^*T^x\tau^t q)\to0$, i.e. the norm density of $Q$ is $0$, for every unimodular $\lambda$. $\square$
Dependency: the witness uses the collaborator's no-local-eigenoperator theorem at the self-dual point. Independently of it, `code/no_local_charge_small_range.py` gives the witness for range $\le3$, $\lambda=\pm1$ ($L=8$, 48 densities): smallest singular value of $\tau-\lambda$ is $0.618/0.511$ at the self-dual point $h=1.1$, $0.38/0.60$ at kick $0.6$, $0.03$–$0.58$ for three Haar gates, and $0$ for the controls ($Z$-rotation; Clifford point for $\lambda=1$).

**Not proved.** The statement for *every* gate with $n_z\ne0,\pm1$. A Shiraishi-type length analysis gives so far: the top-length part of any charge has the form $Z\otimes C\otimes Z+e\otimes K\otimes Z+Z\otimes\tilde K\otimes e$ with $e$ the direction of the equatorial part of $MZM^\dagger$; the next order couples lengths $\ell$ and $\ell-1$ and I did not close it.

**Strongest statement now available (R2.78–R2.80).** For the family "Ising layer at $\pi/4$ + the same single-qubit gate $M$ on every site", on every even ring: (i) for *every* $M$, $U$ has an exact eigenvector with a fixed two-site traceless observable $\ge\frac14$ (R2.79); (ii) for *every* $M$, $\dim\ker(U^2-(-i)^L)\ge2^{L/2}$ (R2.78); (iii) for *almost every* $M$, no power of $U$ has a local conserved density (this note). So for almost every member the violation of strong ETH cannot be attributed to a local conservation law, and no choice of $M$ removes it.

## R2.81 Can the two remaining caveats ($J=\pi/4$; Floquet) be removed? (Dec 9)

**The proof of R2.79 never uses $J=\pi/4$ except in Lemma 1.** For $g_J=e^{-iJZ\otimes Z}$ and $U=M^{\otimes L}\prod g_J$, the dimer state $\bigotimes g_J^{-1}|b,a\rangle$ satisfies $U^2\psi=\lambda^L\psi$ whenever $G_J=g_J(M\otimes M)g_J$ has a product eigenvector $|a,b\rangle$ (eigenvalue $\lambda$; $|b,a\rangle$ follows by swap symmetry). With $Gs=e^{2iJ}s$ on the singlet, a non-symmetric product eigenvector exists iff a triplet eigenvalue equals $e^{2iJ}$, i.e. iff the real-analytic function
$F(J,M)=\mathrm{Re}\big[\det(W-1)e^{4iJ}/(-8i)\big]=\prod_j\sin(\theta_j/2)$, $W=e^{-2iJ}G_J|_{\rm triplet}$, vanishes.

**Numerics** (`code/scar_condition_general_coupling.py`, grid of 5400 gates $e^{-ibX}e^{-ihZ}$): $F>0$ on the whole grid for $J=0.3,0.5,0.6,0.735$; $F\equiv0$ at $J=\pi/4$; $F<0$ for $J=0.835,1.0,1.2$; $|F|\to0$ only towards the trivial gates $b\to0$. So within the two-site dimer mechanism the scar locus is exactly $J=\pi/4$ (mod the obvious symmetries): there is no second sheet through other couplings. Consistently, at $J=\pi/8,3\pi/8,\pi/6,\pi/3,\pi/12,\pi/5,0.6$ no power $U^k$, $k\le8$, has any degeneracy beyond the momentum doublet ($L=8,10$), and block-product searches (blocks of 2 and 4 sites, $k\le4$, $L=8$) top out at $0.65$–$0.98$ (`code/floquet_power_degeneracy_other_couplings.py`). Also noted: at $J=\pi/4$ $U$ itself is 20- and 40-fold degenerate at $L=8,10$ for $(h,b)=(1.1,0.6)$.
Not proved: sign-definiteness of $F$ for $J\ne\pi/4$; symmetric product eigenvectors $|a,a\rangle$ (two real conditions) not scanned separately.

**Hamiltonian counterpart.** The singlet-dimer state on bonds $(2m,2m+1)$ is an exact excited eigenstate of $H=\sum_j(J_1Z_jZ_{j+1}+J_2Z_jZ_{j+2})+h_x\sum X_j+h_z\sum Z_j$ at $J_1=2J_2$ for all fields (`code/hamiltonian_j1j2_ising_singlet_dimer_check.py`: residual $4\times10^{-15}$ at $J_2=0.5$, $0.45$ at $J_2=0.4$, $L=10$). This is the balance criterion of Polvara–Witczak-Krempa (arXiv:2611.29754) applied to the zigzag chain, so it is theirs, not ours; it shows the Floquet caveat is not essential but carries the same kind of tuning (a coupling ratio).

**Conclusion.** Caveat 2 is removable only by citing or re-deriving existing Hamiltonian scars. Caveat 1 is not removable by this mechanism, and no robust (open-set) exact scar is known anywhere.

## R2.82 Removing the coupling tuning: the sublattice-chiral class (Dec 9)

**Class.** $U=\big(\bigotimes_jM_j\big)\exp(-iJ\sum_jZ_jZ_{j+1})$ on a ring with $L\equiv0\pmod 4$; **$J$ arbitrary**; even sites carry an arbitrary gate $M_e\in SU(2)$; odd sites carry a rotation about an equatorial axis, w.l.o.g. $M_o=e^{-ibX}$ (no longitudinal field on the odd sublattice).

**Theorem A (rainbow eigenstate, every $J$).** Fix an odd site $c$. Let $\Psi=|x\rangle_c\otimes|x'\rangle_{c+L/2}\otimes\bigotimes_{k=1}^{L/2-1}\chi_k$, where $x,x'\in\{+,-\}$ are $X$-eigenstates and $\chi_k$ on the pair $(c-k,c+k)$ is the singlet for $k$ odd (even sites) and $|00\rangle-|11\rangle$ for $k$ even (odd sites). Then $U\Psi=e^{-ib(x+x')}\Psi$, and $\langle X_c\rangle=x=\pm1$, $\langle Z_{c-1}Z_{c+1}\rangle=-1$.
*Proof.* Write the coupling as $\sum_{o\ {\rm odd}}Z_o(Z_{o-1}+Z_{o+1})$. For $o=c\pm k$ with $k$ even, the two terms pair up as $Z_{c-k}(Z_{c-k-1}+Z_{c-k+1})+Z_{c+k}(Z_{c+k-1}+Z_{c+k+1})$; on $\Psi$, $Z_{c-k}=Z_{c+k}$ and $Z_{c-k\mp1}=-Z_{c+k\pm1}$ (singlets), so the sum vanishes. For $o=c$ and $o=c+L/2$ the two neighbours form a singlet, so $Z_{o-1}+Z_{o+1}=0$. Hence the Ising layer acts as the identity on $\Psi$ for every $J$ ($L/2$ even is needed for the antipode of $c$ to be odd). The gate layer fixes each singlet ($M_e\otimes M_e$), fixes $|00\rangle-|11\rangle$ ($(X\otimes1+1\otimes X)$ annihilates it), and multiplies $|x\rangle,|x'\rangle$ by $e^{-ibx},e^{-ibx'}$. $\square$
Only reflection symmetry about $c$ is used, so $J_j$, $M_e$ and $b$ may vary with the site as long as they are mirror-symmetric about $c$. Check (`code/rainbow_scar_any_coupling.py`): $L=8,12,16,20$, random $J,b$, Haar $M_e$: residual $<10^{-15}$, $\langle X_c\rangle=1.000$.

**Theorem B (index, every $J$).** With $C=\prod_{\rm even}q_j\prod_{\rm odd}Z_j$ ($q_j$ the equatorial Pauli inverting $M_e$): $CDC^{-1}=D^{-1}$, $CMC^{-1}=M^{-1}$, so $R'=MC$ satisfies $R'UR'^{-1}=U^{-1}$. Twisting with $T^{L/2}$ and counting fixed configurations as in R2.78 gives $\dim\ker(U^2-1)\ge2^{L/2}$. Numerics (`code/sublattice_chiral_class_degeneracy.py`): $\dim\ker(U-1)=4,16,64$ exactly at $L=4,8,12$ (uniform and half-periodic random couplings), $0$ at $L=6,10$. (Trace count written out only in my head; the numerics agree.)

**Status / prior art.** These are rainbow scars (Langlett–Yang–Wildeboer–Gorshkov–Iadecola–Xu, PRB 105 L060301) and the degeneracy is the Floquet analogue of the Schecter–Iadecola index theorem; the mechanism is not new. What is specific here: it sits in the plain kicked Ising chain with a staggered longitudinal field, at every coupling, with a single-site observable pinned at $\pm1$. The state is volume-law entangled and locally maximally mixed away from $c$, $c\pm1$, $c+L/2$.
Not checked: that this class is chaotic (level statistics) and has no local conserved densities; the $L=12$ diagonalisation took 222 s and should not be repeated.

**Trade.** Coupling tuning is gone; in its place is a symmetry condition (no longitudinal field on one sublattice, mirror symmetry, $L\equiv0$ mod 4).

## R2.83 The index degeneracy is robust over the whole chiral class; the nonthermal vector is not (Dec 9)

**Theorem (Floquet chiral index).** Let $C=\prod_{\rm even}X_j\prod_{\rm odd}Z_j$ on a ring with $L\equiv0\pmod4$, and let $H_1,H_2$ be *arbitrary* Hamiltonians with $CH_iC=-H_i$ and $[T^{L/2},H_i]=0$. Then $U=e^{-iH_1}e^{-iH_2}$ has $\dim\ker(U^2-1)\ge2^{L/2}$.
*Proof.* $U$ is isospectral to $U_s=e^{-iH_1/2}e^{-iH_2}e^{-iH_1/2}$ and $CU_sC=U_s^{-1}$. $\Sigma=T^{L/2}C$ is an involution (the phases of $C$ under the half-shift cancel since $L/2$ is even), $\Sigma U_s\Sigma=U_s^{-1}$, so $B=\Sigma U_s$ is an involution, $U_s=\Sigma B$, and $\ker(U_s\mp1)\supseteq\bigoplus_s E^s_\Sigma\cap E^{\pm s}_B$ gives $\dim\ker(U_s^2-1)\ge|{\rm tr}\,\Sigma|$. $\Sigma$ does not depend on $H_i$: it maps $|z\rangle$ to a phase times the configuration with even spins flipped and everything shifted by $L/2$; fixed configurations have $z_{e+L/2}=-z_e$, $z_{o+L/2}=z_o$ ($2^{L/2}$ of them) and weight $\prod_{o}z_o=+1$. $\square$
This is the Floquet counterpart of the Schecter–Iadecola zero-mode theorem; no coupling, range or body-number is restricted, only the symmetry. Check (`code/chiral_class_general.py`, $L=8$): random 1-, 2- and 3-body $C$-odd terms (up to 80+80 independent coefficients): exactly 16 eigenvalues $+1$; none at $L=6$.

**But** the largest $|{\rm eig}|$ of $P_{\mathcal K}AP_{\mathcal K}$ for $A\in\{X_1,Y_1,Z_1,X_0,Z_0,Z_0Z_2,Z_0Z_1\}$ is $0.29$–$0.56$ in those runs, at the random-subspace scale $0.50$. The exact $\pm1$ of R2.82 (rainbow) is gone once mirror symmetry and the "pure kick" form are dropped. $L=8$ cannot separate "thermal" from "weakly nonthermal", and dimension counting cannot force a nonthermal vector (a rate-$\frac12$ code of linear distance is not excluded). So: **robust within the symmetry class = the degeneracy; not (shown to be) robust = the violation of diagonal ETH.**

**Decisive open question.** Does the index-protected eigenspace of a generic chiral drive contain a vector with $\langle A\rangle$ bounded away from the thermal value for some local $A$, uniformly in $L$? Needs $L=12,16$ (kernel of dimension 64, 256), i.e. a C/Lanczos computation on $\Sigma+B$, or an argument.

## R2.84 Referee of the collaborator's all-gates note (a262dba) (Dec 9)

File: `notes/all_gates_conserved_charge_rigidity_and_general_su2_scars.tex`.

**Theorem 2.2 (no local charges for every gate with $c,s,\sin2h\ne0$).**
- Lemma 2.1 (no speed-1 glider for $n_z\ne0$): correct; same argument as R2.80.
- Step 1 (top-width part is $u_0\otimes A\otimes Z_{W-1}+Z_0\otimes B\otimes u_{W-1}$): correct. I rederived the intersection in the basis $\{u,Z,X\}$; it agrees with the form found in R2.80.
- Step 2 (norm saturation gives the exact identity $(\star)$: $D^\dagger(Z_0\otimes M^\dagger AM\otimes e_{W-1})D=-\lambda Y_1\otimes T(A)\otimes Z_W$): correct; the case analysis on the left end is complete.
- Step 3 ($W=2$) and Step 4 ($AA^\dagger$ is a glider, so $A$ is unitary up to scale): correct.
- **Step 5 has a gap for $r\ge2$.** From "the site-$(r+1)$ factor of $T(B_1)$ is purely $Z$" one gets $B_1=C\otimes Z_r+E$ with $E$ supported on $[1,r-1]$, not $B_1=C\otimes Z_r$. With $E$ kept, matching the $I_{r+1}$ and $I_0$ components gives $E'=M^\dagger EM=E'_{\rm eq}-cZ_1$, so $E\ne0$ necessarily when $r\ge2$ and $c\ne0$, and the claimed contradiction "$(M^\dagger CM)\otimes Z_r=-Z_1$" does not follow. The case $r=1$ (in particular $W=3$) is fine; I also checked $W=3$ directly ($A\propto X$ is forced, then $(\star)$ needs $\sin2h=0$).

**What is established.** Steps 1–4 reduce "a charge of width $W=n+2$ exists" to "$(\star)$ has a solution $A$ on $n$ sites", which is a unimodular eigenvalue of an explicit $4^n\times4^n$ compression. `code/referee_all_gates_rigidity_star_compression.py`: spectral radius for $n=1..4$ is $0.11,0.59,0.55,0.56$ at $(b,h)=(0.6,1.1)$; $0.73,0.82,0.69,0.69$ at $(1.0,0.37)$; $0.73,0.69,0.48,0.82$ at $(0.3,0.9)$; $0.35,0.43,0.48,0.59$ at the self-dual $(\pi/4,1.1)$; exactly $1$ at $h=0,\pi/2$ (where Prop. 2.3 exhibits charges). So no charge of width $\le6$ at those gates, and the theorem is very likely true; general $W$ needs Step 5 repaired.

**Extra identities for a repair** (all follow from $(\star)$ with $X:=u_0\otimes A\otimes f_{n+1}$, $f=MeM^\dagger$, $\tau(X)=-\lambda Y_1T(A)Z_{n+2}$):
(a) $X^2=A^2$ and $\tau(X)^2=\lambda^2T(A^2)$, so $A^2$ is a glider and hence scalar: $A$ is a phase times a Hermitian involution.
(b) every Pauli string of $A$ has $X/Y$ at site $n$ ($AZ_nA^\dagger=-Z_n$) and $A$ commutes with $Z_{n-1}e_n$; every string of $M^\dagger AM$ has $X/Y$ at site 1 ($Au_1A^\dagger=-u_1$).
(c) $\tau(A)=\lambda\,Y_1Z_0\,T(A)\,e_{n+1}Z_n$ (twisted glider).
(d) ${\rm Ad}(A)$ commutes with $\Phi=T^{-1}\tau$ on $\mathcal A_{[3,n]}$ and on $u_2$.

**Theorem 3.1 (dihedral index) and Theorem 4.1 (period-2 dimer criterion).** Not line-checked. The index values $(4,8,12),(10,20,30),(16,40,56),120$ match every dimension I measured (R2.74, R2.78), and the similarity $g^{-1}G g=-i(MZ)\otimes(MZ)$ is correct and gives Lemma 1 of R2.79 in one line (spectrum $\{-ie^{\pm2i\theta},i,i\}$).

## R2.85 Gap pass (Dec 9)

**Closed.**
1. *Index count for the chiral class (R2.82 Thm B).* Superseded by the proof in R2.83, which is complete: $\Sigma=T^{L/2}C$ sends $|z\rangle$ to $\prod_{o}z_o$ times the configuration with even spins flipped and shifted by $L/2$; fixed configurations have weight $\prod_{o<L/2}z_o^2=1$, so ${\rm tr}\,\Sigma=2^{L/2}$ exactly.
2. *Collaborator's Thm 4.1 (period-2 dimer criterion).* The similarity $g^{-1}G_{eo}g=-i(M_eZ)\otimes(M_oZ)$ and the spectrum are correct by inspection. Numerically (`code/check_period2_dimer_criterion_and_rainbow_class_level_statistics.py`): three random pairs with ${\rm tr}(ZM_e)={\rm tr}(ZM_o)$ give a doubly degenerate eigenvalue $i$, a product eigenvector (Schmidt coefficient $<10^{-15}$) and $\|U^2\psi-c\psi\|<3\times10^{-15}$ at $L=6,8$; three generic pairs have no eigenvalue within $0.018$ of $\pm i$ and no eigenvector with second Schmidt coefficient below $0.23$. The "only if" proof (determinant argument forcing $\lambda=\pm i$) reads correctly.
3. *Is the rainbow class chaotic?* $L=10$, even-site Haar gate, odd-site kick $b=0.61$, $J=0.77$: mean gap ratio $\langle r\rangle=0.517,0.516,0.495,0.495,0.516$ in the five $T^2$-momentum sectors (Poisson $0.386$, COE $0.531$, CUE $0.600$). Not Poisson; consistent with a chaotic model with a time-reversal-type symmetry. One size, one gate.

**Still open after a serious attempt: Step 5 of the all-gates theorem (R2.84).** What I tried, so nobody repeats it:
- The inverse-time identity (same argument for $\tau^{-1}$) is *equivalent* to $(\star)$, not new: with $\delta={\rm Ad}(D)$, $(\star)$ reads $\delta(A')=\lambda Z_0Y_1T(A)e_{n+1}Z_n$ and the $\tau^{-1}$ version reads $\delta(A)=\lambda Z_1Y_0T^{-1}(A')e_nZ_{n+1}$; applying $\delta$ to one gives the other.
- $(\star)$ is equivalent to $\Phi(A)=\lambda\kappa A$ with $\kappa=Z_{-1}Y_0Z_{n-1}e_n$ commuting with $A$, $A^2=1$, $\lambda=\pm1$.
- End constraints: $A=X_1\alpha+w_1\beta$ ($w=cY+sZ$) with $\|\cos2h\,\beta-\sin2h\,\alpha\|=|s|\|\beta\|$; $A=Px_n+Re_n$ with $P$ anticommuting and $R$ commuting with $Z_{n-1}$, $PR=RP$, $P^2+R^2=1$, $\|R\|=|s|\|\cos2h\,R-\sin2h\,P\|$, $R\ne0$. These kill $n=1,2$ by hand ($W=3,4$) but each peeling of a site doubles the number of unknown components, so the induction does not close.
- Structure worth using: $\mathcal G={\rm Ad}(e^{ihZ_n})\circ\mathcal C_0\circ{\rm Ad}(M^\dagger)^{\otimes n}$ with $\mathcal C_0$ a partial signed permutation of Pauli strings (a sliding block code with end caps); the theorem is "$\mathcal G$ has no unimodular eigenvalue unless $\sin2h\cdot\sin2b\cdot\cos2b=0$".
Status of the "every gate" statement: proved for $W\le4$ by hand, verified numerically for $W\le6$ at four gates, proved for almost every gate and all $W$ (R2.80).

## R2.86 Head-on attack on Step 5 (all-gates rigidity): not closed; the target is now one line (Dec 9)

Notation of R2.84–85: $A$ a Hermitian involution on $[1,n]$, $A'=M^\dagger AM$, $\delta={\rm Ad}(D)$, $\lambda=\pm1$, and $(\star)$: $T(A)=\lambda\,Y_1Z_0\,\delta(A')\,Z_ne_{n+1}$. Write $\mathcal G(B)=T^{-1}[Y_1Z_0\delta(M^\dagger BM)Z_ne_{n+1}]$; $(\star)$ is $\mathcal GA=\lambda A$.

**1. All the constraint sits at the left end.** $\mathcal G$ is a contraction and $\|\mathcal GB\|=\|B\|$ iff $\tau(B)\in Z_0Y_1\otimes\mathcal A_{[2,n+1]}$, i.e. every string of $B'$ is $Y_1\otimes(I/Z)_2\cdots$ or $X_1\otimes(X/Y)_2\cdots$. The right end never leaks (the cap $e_{n+1}$ restores the edge every step).

**2. Site-1 structure of any solution.** $A=X_1\otimes\alpha+w_1\otimes\beta$ with $w=cY+sZ$ (no identity, no $u$-component). Requiring the same of $\mathcal G(A)$ gives, with $S_2=Z_1X_2Z_3=-\delta(X_2)$,
$$A'=e^{ibS_2}\,(X_1\otimes\Xi)\,e^{-ibS_2},\qquad \Xi\ \text{on }[2,n]\ \text{with }X/Y\text{ at site 2 on every string}.$$
Checked on the actual solutions at $h=0$ (`code/step5_factorization_check.py`).

**3. The one-line target.** If $\beta=0$ (every string of $A$ has $X$ at site 1) then $A'=x_{h,1}\otimes\alpha'$ has a $Y_1$-component $-\sin2h\,\alpha'$, while $\beta=0$ forces the $Y_1$-part of $A'$ to vanish: contradiction for $\sin2h\ne0$. Equivalently at the right end: if $R=0$ in $A=Px_n+Re_n$ then $\|R\|=|s|\|\cos2h\,R-\sin2h\,P\|$ gives $P=0$. **So Step 5 is equivalent to: a solution of $(\star)$ has only $X$ at site 1.** Norm identities alone do not give this (they force the opposite inequality $\beta\neq0$ to be *consistent*: the allowed ratio $\|E_X\|/\|E_Y\|$ lies between $(|\cos2h|\pm|s|)/(|c\sin2h|)$).

**4. What the solution is when it exists.** At $h=0$ the compression has exactly one unimodular eigenvalue ($\lambda=1$) for $n=2,3,4$, with $A=X_1X_2\cdots X_n$: the charges are $\sum_ju_jX_{j+1}\cdots X_{j+n}Z_{j+n+1}$, the free-fermion bilinears. So the theorem says these do not deform to $h\neq0$.

**5. Recursion.** With $A^{(2)}:=\cos2h\,\alpha+\sin2h\,\beta$ on $[2,n]$: $A^{(2)}$ again has site-2 factor in ${\rm span}\{X,w\}$, $A$ is determined by $A^{(2)}$, and $(\star)$ becomes two equations (F1), (F2) for the single unknown $E=M^\dagger A^{(2)}M$. It is overdetermined but not self-similar in any way I could use.

**6. The obstruction is not local** (`code/step5_left_leak_free_map.py`). For the map without the right cap, the space of operators on $[1,m]$ that do not leak for $k$ steps has dimension $[16,2,0]$, $[64,16,0]$, $[256,64,8,0]$ for $m=3,4,5$, $k=1,2,3,(4)$ at $(b,h)=(0.6,1.1)$: non-zero exactly while $m\ge2k-1$. So no finite number of steps near the left end gives a contradiction; the proof has to use the right cap, i.e. it is global in $n$.

**7. A stronger fallback than "almost every gate".** For fixed $h$ with $\sin2h\ne0$, fixed width and fixed root of unity $\lambda$, "a $\lambda$-charge of that width exists" is the vanishing of trigonometric polynomials in $b$, which do not all vanish at $b=\pi/4$ (R2.72). Hence: **for every $h$ with $\sin2h\ne0$, all but countably many $b$ have no local conserved density for any power of $U$.** (Same dependency on the collaborator's self-dual theorem as R2.80.)

Status of "every gate": $W\le4$ by hand, $W\le6$ numerically at four gates, all $W$ outside a countable set of $b$ for each $h$. General statement open.

## R2.87 Collaborator's note `general_cz_coplanar_locus_and_local_charge_rigidity.md` (45ab133): contents and cross-check (Dec 9)

Contents: (1) explicit charges $Q^{(m+2)}_-=\sum_j(Y_jX\cdots XZ_{j+m+1}-Z_jX\cdots XY_{j+m+1})$ of every range on $\sin2h=0$ (eigenvalue $+1$ at $h=0$, $(-1)^{m+1}$ at $h=\pi/2$); (2) reduction of any eigencharge of range $\ell$ to a boundary equation (I) for one operator $R$ on $\ell-2$ sites, with $R$ a Hermitian involution and $\lambda=\pm1$; (3) $R=0$ by hand for $\ell\le4$, a site-0 decomposition $R=u_\parallel\otimes R^{(d)}+u_\perp\otimes R^{(e)}$ with ${\rm tr}(R^{(d)})^2=s^2\sin^22h/(1-s^2\cos4h)$, numerics for $\ell\le7$; (4) for generic period-2 gate pairs the two-site gate has no product eigenvector.
It no longer claims the all-range theorem of a262dba; the flawed Step 5 is gone.

Cross-check against R2.84–86 (derived independently): his (I) is the mirror image of $(\star)$; his form of $q^{(\ell)}$ agrees with $u_0AZ+Z_0Bu$ ($L=-sA$, $R=-sB$, $C=c(A+B)$); involution and $\lambda=\pm1$ agree with R2.86; $\ell\le4$ agrees with my $n=1,2$; his tower is the antisymmetrised form of the unique $h=0$ solution $A=X^{\otimes n}$ found in R2.86 §4; his trace identity is my (N2) plus the orthogonality $\langle R,P\rangle=0$ that I had not used. His numerics reach $\ell=7$, mine $W=6$.

**Correction to R2.86 §3.** The trace identity pins the norm of the "$R$" (and by reflection the "$\beta$") component to a strictly positive value for every solution. So "show $\beta=0$" is not a useful target: any solution has $\beta\ne0$, and proving $\beta=0$ is the same as proving there is no solution. What R2.86 §3 legitimately gives is only the implication, not a simplification. The open problem is unchanged: no solution of (I)/$(\star)$ for general width.

## R2.88 The dimer scar under detuning of the coupling (Dec 9)

`code/dimer_scar_under_coupling_detuning.py`, $(h,b)=(1.1,0.6)$, $J=\pi/4+\varepsilon$, momentum-resolved eigenvectors, scar observable $O=|\beta\rangle\langle\beta|_{01}-\frac14$ (value $0.75$ in $\psi$, $0$ thermal):

| $\varepsilon$ | $L=8$: max$\langle O\rangle$ | $L=10$: max$\langle O\rangle$ |
|---|---|---|
| $10^{-3}$ | 0.227 | 0.140 |
| $10^{-2}$ | 0.226 | 0.138 |
| $3\times10^{-2}$ | 0.225 | 0.132 |
| $10^{-1}$ | 0.210 | 0.140 |
| $3\times10^{-1}$ | 0.133 | 0.136 |

The value is flat in $\varepsilon$ down to $10^{-3}$ and falls with $L$. Reading: the scar lives in the $\ge2^{L/2}$-fold degenerate space $\mathcal P$, so an arbitrarily small detuning already selects (at first order) a basis of $\mathcal P$ in which the scar is spread over exponentially many vectors. It is not that the scar hybridises once $\varepsilon\gtrsim2^{-L/2}$; it has no stability at all. The degeneracy that makes the existence proof two lines is the reason the state cannot be continued off $J=\pi/4$. Minimum half-chain entropy among eigenstates stays within about one unit of the Page value at both sizes.
Together with R2.81 (the product-eigenvector condition is sign-definite off $\pi/4$; no degeneracy of any $U^k$, $k\le8$, at seven other couplings; block-product searches negative) this is the evidence that the coupling tuning cannot be removed for this family.

## R2.89 A family with no coupling tuning: the staggered-field Ising chain (time-independent Hamiltonian) (Dec 9)

**Model.** Open chain of odd length $N=2K+1$, centre $c$, uniform couplings:
$$H=J\sum_{j}Z_jZ_{j+1}+h_x\sum_jX_j+h_z\!\!\sum_{j:\,|j-c|\ {\rm odd}}\!\!Z_j ,$$
with $J,h_x,h_z$ **arbitrary**. (Transverse field everywhere, longitudinal field on alternate sites, none on the centre's sublattice.)

**Theorem.** $\Psi=|x\rangle_c\otimes\bigotimes_{k=1}^{K}\chi_k$, with $\chi_k$ on $(c-k,c+k)$ the singlet for $k$ odd and $|00\rangle-|11\rangle$ for $k$ even, satisfies $H\Psi=x\,h_x\Psi$ ($x=\pm1$), with $\langle X_c\rangle=x$ and $\langle Z_{c-1}Z_{c+1}\rangle=-1$.
*Proof.* Group terms in mirror pairs. $Z_{c-k}Z_{c-k-1}+Z_{c+k}Z_{c+k+1}$: one of the two pairs involved is a singlet ($Z\to-Z$ across the mirror) and the other is $|00\rangle-|11\rangle$ ($Z\to+Z$), so the two terms cancel. $X_{c-k}+X_{c+k}$ annihilates both pair states. $Z_{c-k}+Z_{c+k}$ with $k$ odd annihilates the singlet. $Z_c(Z_{c-1}+Z_{c+1})$ vanishes on the singlet. What is left is $h_xX_c$. $\square$
General rule: a mirror pair of terms cancels iff the term contains an odd number of [Paulis on the $h_z$-sublattice] + [$X$'s on the other sublattice]. So $Y$ fields on the $h_z$-sublattice, three-body $Z_eX_oZ_{e'}$, and mirror-symmetric *random* values of all couplings are also allowed (`code/ring_mirror_symmetric_hamiltonian_rainbow_eigenstate.py`: residual $<5\times10^{-15}$, $L=8,12,16$). A longitudinal field on the centre's sublattice destroys it (residual 1.41).

**Numerics** ($J,h_x,h_z=0.83,0.61,0.47$; `code/open_chain_staggered_field_ising_*.py`): residual $<3\times10^{-16}$ for $N=9,11,13,17$; the level $E=h_x$ is **non-degenerate** and mid-spectrum (index 297/512, 1166/2048), and lies in the mirror-odd sector; mirror-resolved gap ratios $0.513,0.519$ ($N=11$) and $0.535,0.527$ ($N=13$) against GOE $0.531$; the rms of $\langle X_c\rangle$ over the middle half of the spectrum falls $0.212\to0.130$ from $N=9$ to $11$ while this state stays at $1$.

**What this removes:** coupling tuning (all three couplings free), the Floquet setting, and the degeneracy/basis objection (single level after resolving the only symmetry).
**What it does not:** (i) the longitudinal field must vanish on one sublattice, which makes $H$ odd under an on-site antiunitary (spectral-reflection class); (ii) the violation is at the centre site and its two neighbours only; elsewhere the state is locally maximally mixed and it is volume-law entangled; (iii) the mechanism is the rainbow-scar construction with spectral-reflection symmetry (Langlett et al., PRB 105 L060301, who state that this symmetry gives rainbow scars in translation-invariant models and give an XY + three-spin example). This specific model is not in their paper, but it is an instance of their principle.

**Other architectures with the CZ-type layer** (`code/cz_kicked_other_architectures.py`, $L=8$, Haar gate): kicked ring 20/30-fold degeneracy of $U/U^2$ and exact dimer scars (reference); brickwork ring: nothing (degeneracy 2, best block overlap 0.92); kicked 2-leg ladder: degeneracy 14/25; kicked $2\times4$ torus: 34/50. So the index structure extends to kicked circuits on other graphs, not to brickwork. This is breadth at the same tuning, not removal of it.

## R2.90 Prior art for the rainbow/antiunitary-odd class, and an extensive version on a 3-leg ladder (Dec 9)

**Prior art (read tonight).**
- Mohapatra–Moudgalya–Balram, arXiv:2410.22773 (PRL 2025), Theorem 1: if every term of a translation-invariant $H$ anticommutes with $\mathcal CK$ ($\mathcal C$ a product of on-site invertible operators, $K$ complex conjugation), then the product of antipodal dimers $\bigotimes_i\sum_s\mathcal C_i|s\rangle_i|s\rangle_{i+L}$ is a zero-energy eigenstate on the ring of $2L$ sites. Our "parity rule" of R2.89 is exactly this condition (with $\mathcal C_j=Y$ on the $h_z$-sublattice and $Z$ on the other). They state explicitly that their states are *thermal for local observables*. So the ring state $\Omega$ of R2.79 and the class of R2.83/R2.89 are instances of their theorem.
- Langlett et al., PRB 105 L060301: spectral-reflection symmetry lets $H_2=+MH_1^*M$, so mirror-symmetric translation-invariant chains host rainbow scars; they describe rainbow scars as non-thermal for suitable local observables.
- Iversen–Srivatsa–Nielsen-type "inverted scarring" (arXiv:2208.01054): a rainbow eigenstate that persists for all mirror-symmetric disorder.
What R2.89 adds to these is only the combination: open chain, odd length, an *unpaired* centre site carrying $\langle X_c\rangle=\pm1$, in the plain staggered-field Ising chain, as a non-degenerate level. I did not find this model in those papers, but it is a corollary of their principles.

**Extensive version (new to this log).** Three-leg ladder with legs $t,m,b$, mirror symmetry $t\leftrightarrow b$, periodic along the ladder:
outer-leg Ising coupling $J_\ell Z_{a,j}Z_{a,j+1}$ ($a=t,b$); rung coupling $J_zZ_m(Z_t+Z_b)$ on even rungs and $J_xX_m(X_t+X_b)$ on odd rungs; arbitrary fields $(h_x,h_y,h_z)$ on the outer sites of even rungs and $g_xX$ on those of odd rungs; and an **arbitrary** Hamiltonian $H_{\rm mid}$ on the middle leg.
**Claim.** With $\delta=\bigotimes_j\chi_j$ on the outer legs ($\chi_j$ on $(t_j,b_j)$ the singlet for $j$ even, $|00\rangle-|11\rangle$ for $j$ odd), $H(\xi\otimes\delta)=(H_{\rm mid}\xi)\otimes\delta$ for every middle-leg state $\xi$. So every eigenstate of the decoupled middle chain gives an exact eigenstate of the ladder: $2^R$ of them for $R$ rungs, each with $\langle Z_tZ_b\rangle=-1$ on even rungs and $+1$ on odd rungs.
*Proof.* Same mirror cancellation as R2.89, with the mirror now the leg exchange: every term other than $H_{\rm mid}$ either comes in a $t\leftrightarrow b$ pair that cancels on $\chi_j\otimes\chi_{j+1}$ (leg couplings: $Z\to-Z$ on singlet rungs, $Z\to+Z$ on the others) or has the form $O_m\otimes(A_t+A_b)$ with $A_t+A_b$ annihilating $\chi_j$.
Check (`code/three_leg_ladder_decoupled_middle_chain_eigenstates.py`): 4 rungs, 12 spins, ten random couplings, mixed-field Ising middle chain: residual $\le5\times10^{-15}$ for all 16 states.
Compared with R2.89: the violation is on every rung (extensive, translation-invariant with period 2), the dimers are local, and there are exponentially many such eigenstates. Not checked: that the ladder is chaotic outside this subspace; that no local symmetry or conserved density accounts for the subspace (single-rung exchange is *not* a symmetry because of the leg couplings); novelty. The mechanism is the "site coupled equally to both ends of a dimer" wedge of Polvara–Witczak-Krempa combined with the alternation trick, so it may well be known.

**Standing correction.** None of these removes the tuning in the sense of an open set of all local Hamiltonians. They replace a tuned number by a symmetry condition (every term odd under an on-site antiunitary, plus a mirror).

## R2.91 Looking with no symmetry and no tuning (Dec 9)

`code/generic_chain_outlier_scan_with_rainbow_control.py`: open chains with a uniform but otherwise random nearest-neighbour two-site term (15 random Pauli-pair coefficients; no reflection, no antiunitary-odd structure). Largest deviation of a centre-site Pauli expectation from its energy-window average over the middle half of the spectrum: $0.314,0.188,0.209$ at $N=9$ and $0.193,0.171,0.159$ at $N=11$ (three instances). Control, the staggered-field Ising chain of R2.89 with the same diagnostic: $0.912$ and $0.920$. So the diagnostic sees the rainbow state and sees nothing comparable at generic points; the generic maxima shrink with $N$.

Why no family of ours can be symmetry-free. Every exact example in this log has the form "a fixed simple state $\delta$ is annihilated by (sums of) the terms that would otherwise move it". That is a set of linear conditions on the Hamiltonian's terms, i.e. a proper linear subspace of the space of local Hamiltonians, whatever one calls it (tuning when the subspace is cut out by a number, symmetry when it is cut out by an operator identity). An exact non-thermal eigenstate on an *open* set of local Hamiltonians would need a different idea, and none is known in the literature either.

## R2.92 Constraint on any "different mechanism" (Dec 9)

**Counting constraint.** Translation-invariant chain, local dimension $d$, two-site term $h$ ($d^4$ real parameters). A product eigenstate $|a\rangle^{\otimes L}$ with the telescoping condition $h|aa\rangle=e|aa\rangle+|xa\rangle-|ax\rangle$ imposes $2d^2$ real equations on $h$ for each of the $O(d)$-parameter choices of $(a,x)$: codimension about $2d^2-4d>0$. For matrix-product eigenstates of bond dimension $\chi$ the same count gives about $2d^2\chi^2$ equations against $O(d\chi^2)$ free parameters in the state. So **any eigenstate with a closed-form finite description exists only on a positive-codimension set of Hamiltonians**, whatever name (tuning, symmetry, constraint) that set is given. Every example in R2.60–R2.91 is of this kind.
**Consequence.** A mechanism valid on an open set cannot produce a closed-form eigenstate. It has to be a *stability* mechanism: the non-thermal eigenstate deforms continuously with the Hamiltonian and is known only implicitly (as for KAM tori, localisation, discrete breathers, topological protection).
**Candidates of that type, with status.** (i) Many-body localisation with quenched or quasi-periodic potentials: open set, no symmetry, not translation-invariant, asymptotic stability disputed. (ii) Semiclassical/collective scars in long-range models: robust, mapped recently. (iii) Energy self-trapping (quantum counterparts of discrete breathers) in translation-invariant chains with large local dimension: classical existence theorem on an open set (MacKay–Aubry), quantum finite-energy-density fate not settled. (iv) Confinement-induced non-thermal states in the ferromagnetic mixed-field Ising chain: open set, numerics only, believed prethermal. None is exact; none is ours.

## R2.93 Referee of the collaborator's strong-induction closure of Step 5 (1663581) and of his synthesis note (70478b1) (Dec 9)

**Lemma 2.2 ($\star_{n,w}$ has no unitary solution for any equatorial cap $w$, any $|\mu|=1$, when $c,s,\sin2h\ne0$).** Read line by line; I find it correct.
- *Base $n=1$:* $M^\dagger AM$ is forced equatorial, the left side factors as $(A'Z)_1(Ze)_2Z_3$, so $A=\gamma Ze$, and ${\rm tr}(ZM^\dagger AM)=\gamma\,{\rm tr}(uZe)=-2i\gamma s\sin2h\ne0$. Checked.
- *Branch $r=1$* ($B_1=AZ_1A^\dagger$ on one site): $B_1=-Z_1$; with $Au_1A^\dagger=-u_1$ this gives $A=X_1\otimes\tilde A$; the $Z_2$-parity argument makes $M^\dagger\tilde AM$ anticommute with $Z_2$; factoring out site 1 gives $e=\pm w$ and a solution of $(\star_{n-1,Y})$. Each identity checked ($-x'Z=ie$, $D^\dagger(Z_0x'_1)D=-x'_1Z_2$, $Z_2X_2=iY_2$).
- *Branch $2\le r\le n$:* now $B_1=C\otimes Z_r+E\otimes I_r$ with $E$ kept. Only the $Z_{r+1}$-component is used, in which $E$ does not appear: $D^\dagger(M^\dagger CM\otimes e_r)D=-Z_0(wew)_1\otimes T(C)\otimes Z_{r+1}$. Squaring makes $C^2$ a glider, so $C$ is a multiple of a unitary, and multiplying by $Z_0$ gives a solution of $(\star_{r-1,wew})$. Checked.
This is the equation I had as "(ii)" in R2.84 and set aside because its cap was $\tilde e$, not $Y$; widening the hypothesis to all caps is exactly what closes it. My R2.86 §6 (no finite-step local contradiction) is not in conflict: the induction is global in $n$.
Numerical support for the widened statement (`code/referee_star_nw_generalised_cap_compression.py`): over 13 cap directions, spectral radius $\le0.68$ ($n=1,2,3$) at $(b,h)=(0.6,1.1)$, $\le0.82$ at $(1.0,0.37)$, and exactly $1$ at $h=0$.
**Consequence.** With Steps 1–4 (R2.84), the all-gates theorem holds: for every $M$ with $\cos2b\ne0$, $\sin2b\ne0$, $\sin2h\ne0$, no power of $U_M$ has a strictly local translation-invariant conserved density of any width. This supersedes "almost every gate" (R2.80) and the countable-exception fallback (R2.86 §7), and removes the dependence on the self-dual witness. One reading by me; a second independent reading is still worth having.

**Chiral-class test at $L=8,12$ (his §6).** Largest $|{\rm eig}|$ of $P_{\mathcal K}AP_{\mathcal K}$, three seeds: 3-body drives $0.44$–$0.50\to0.26$–$0.31$, tracking the random-subspace scale $0.50\to0.25$; 2-body drives $0.44$–$0.66\to0.31$–$0.48$, which decays more slowly and is not discussed in his text. His conclusion (index degeneracy alone does not violate diagonal ETH) agrees with R2.83; the 2-body row deserves a third size before it is called settled.

**Synthesis note.** Inventory, post-mortem (accurate, including the Step 5 failure and why peeling failed), and 16 proposed "proof chains" with priorities: Chain 9 (dual-unitary gate with an embedded scar), Chain 1 (two alternating gates on the hypersurface $|{\rm tr}ZM_e|=|{\rm tr}ZM_o|$ at $L\equiv2$ mod 4, where the index vanishes and the scar is isolated), Chain 14 (3-local Hamiltonian with one embedded product scar plus a no-charges proof), then Chains 2 and 7.
Comments. (a) "Strong ETH unconditionally disproved" should read "strong ETH fails for every non-coplanar member of the $J=\pi/4$ family, with no local conserved density"; the three objections he lists (degeneracy, Clifford coupling, Floquet) are the right ones. (b) Chains 3, 5, 9, 14 are projector-embedding constructions; scars of that type exist already (Shiraishi–Mori; Logarić et al. for dual-unitary circuits), so the new content there would be the rigorous no-charges proof, not the scar. (c) Chain 1 is the most valuable: by R2.88 the degeneracy is what makes the dimer scar unstable and basis-dependent, and an isolated scar removes that objection. (d) Chain 6 gives absence of charges on an interval of $J$, but the dimer scar itself exists only at $\pi/4$ (R2.81), so it needs a different scar. (e) The note predates R2.89–R2.92 (Hamiltonian rainbow chain, ladder, prior art, counting constraint).

## R2.94 Referee of collaborator's 8c93d2c (XYZ + tilted field product eigenstate; inhomogeneous Ising charges) (2026-12-09)
- **II.1 correct** (rechecked by hand: rotate by R_y(θ); XX coefficient J_z + (J_x−J_z)cos²θ = J_y, single-X coefficient −2α, and XZ+ZX−2X sums to zero on |0…0⟩). Numerically (code/referee_xyz_field_product_eigenstate_spectrum_position.py, J = (1.3, .5, −.7)): residual 1e−15, rank 552/1024 at L = 10 and 1108/2048 at L = 11 for e_θ = 0.05, so mid-spectrum, non-degenerate.
- **On the E = 0 locus M₃ the state is degenerate at even L** (L = 8, 10: a second eigenvalue at 0 to 1e−15; L = 11 non-degenerate). Consistent with II.2 (M₃ may lie in the exceptional set for even L) but the abstract's "exact infinite-temperature locus" should carry this caveat.
- II.2 (polynomial non-vanishing), II.3 (Peierls/Weyl bound), II.4 (Tr H³) read correctly. II.5 and Theorem I not line-checked; II.5 is covered by the published classification (Yamaguchi–Chiba–Shiraishi, arXiv:2411.02162/2411.02163), so it can be cited.
- **Status of the claim.** Still codimension 1 (h_x tied to the other four couplings): same category as before, cleanest instance so far (TI, period 1, NN, spin-1/2, no symmetry, PBC, all L). Prior art to check before any novelty claim: factorizing fields (Kurmann–Thomas–Müller 1982; non-transverse version Cerezo–Rossignoli–Canosa 2015), Shiraishi–Mori embedding 2017. "Unconditional disproof" in the title is not what it is: scars in nonintegrable NN chains are known since 2017.

## R2.95 Can the tuning in the XYZ product scar be removed? No (2026-12-09)
- **Count.** A uniform product eigenstate needs, for the two-site term rotated to the state's frame, h|00> = a|00> + b(|01> − |10>): the |11> component vanishes and the |01>, |10> components cancel. For the real 5-parameter XYZ + (h_x, h_z) family that is 2 real equations against 1 free angle: codimension 1, which is exactly M_4. Larger unit cells or MPS add state parameters and at least as many equations (R2.92).
- **Detuning h_x -> h_x + eps** (code/xyz_product_scar_under_field_detuning.py; max of the scar observable over eigenstates within 0.1 L of the scar energy): eps = 0.01: 0.994, 0.995, 0.891 at L = 8, 10, 12; eps = 0.05: 0.959, 0.800, 0.948; eps = 0.2: 0.48, 0.51 (L = 8, 10). Degrades with L at fixed eps, non-monotonically (accidental resonances). No sign of a stable phase. L = 12 runs ~25 s per point; do not rerun the whole table in one go.
- **Side observation (unverified).** On M_4 the second-largest value in the window is 0.500, 0.600, 0.667 = 1 − 4/L at L = 8, 10, 12. Looks like a further exact low-entanglement eigenstate (two flips on the product state); possibly a tower. Worth identifying.

## R2.96 Positive direction, restart: the planned test is vacuous; level-velocity identity and two exact consequences (2026-12-09)
**Planned test (does the all-gates induction close the local version of the wall?).** Vacuous. Φ = T⁻¹τ moves the left edge of every local operator strictly left (leading X/Z at site a gives Z_{a−2}, leading Y gives Z_{a−1}), so Φ has no local fixed point at any h, including h = 0 where the scar exists (Lemma M already says this). The Hilbert–Schmidt version is also done (R2.65, R2.72 item 3). So there is no intermediate "local" rung for an induction on width to prove: the whole content is non-tracial GNS closures. Constraint logged: width-induction methods prove statements about local operators or about linear closures of expectation tables (R2.62 type), and the latter are conditional on E².

**Level-velocity identity (trivial, not used before here).** U = M^{⊗L}D and G_n := Σ_j n·σ_j. For the family e^{−iδG_n}U, every analytic eigenphase branch has dθ/dδ = ⟨ψ|G_n|ψ⟩ (sign by convention). In the self-dual model n = z-direction is the field h: **⟨Z₀⟩ in a momentum eigenstate = (1/L)·dθ/dh.** Single-site strong ETH for Z ⟺ no level moves ballistically (velocity of order L) in h.

**Theorem V (rank-continued levels, every L, every gate, every direction n).** Sort the eigenphases of U in a momentum sector cyclically and follow rank i continuously in δ. Then for all a < b,
  |∫_a^b ⟨n·σ₀⟩_{(i)} dδ| ≤ 2π/L.
*Proof.* Lifts keep cyclic order, so θ_(i) − θ_(j) ∈ [0, 2π] for all δ; hence |∫_a^b (v_i − v_j)| ≤ 2π with v = L⟨n·σ₀⟩ a.e.; the sector mean of v is tr(P_k G_n)/d_k = 0 (tr(T^x σ_0) = 0). ∎
*What it is not.* It follows a rank through avoided crossings. A scar that persists in h crosses the spectrum diabatically and occupies each rank only briefly, so Theorem V does not exclude it. It says: a Z-violation at generic h must be a diabatic level, i.e. exponentially narrow avoided crossings with everything it passes.

**Theorem W (exact single-site thermality inside the protected subspace).** Let λ₀² = (−i)^L and E = ker(U − λ₀), on the open dense set of gates where dim E is locally constant. Then **P_E G_n P_E = 0 for every n**; in particular every momentum eigenvector in E has maximally mixed one-site density matrix, exactly, at every even L.
*Proof.* λ₀ does not depend on the gate and its multiplicity is locally constant, so all dim E perturbed eigenvalues of e^{−iδG_n}U stay at λ₀; their first derivatives are the eigenvalues of P_E G_n P_E. ∎
Check (code/period2_eigenspace_single_site_generators_vanish.py): self-dual h = 1.1 and a random gate, L = 8 (dims 10, 20) and L = 10 (dims 40, 16): ‖P_E X_tot P_E‖ = ‖P_E Y_tot P_E‖ = ‖P_E Z_tot P_E‖ = 0 to 1e−10.
*Scope.* Uniform sums only. Staggered sums and E₊–E₋ cross terms are not controlled (the R2.77 maxima 0.55, 0.45, 0.33 for Z₀ over all of 𝒫 are of that kind), so class Z is not closed by this.

## R2.97 gkc on "no ballistic levels"; class Z closed inside the protected subspace for single-site observables (2026-12-09)
**Corollary of Theorem W (new).** For every ψ ∈ 𝒫 = E₊ ⊕ E₋ and every n: ⟨ψ|G_n|ψ⟩ + ⟨Uψ|G_n|Uψ⟩ = 2(⟨e₊|G_n|e₊⟩ + ⟨e₋|G_n|e₋⟩) = 0. So the τ-average of any period-2 vector in 𝒫 has zero uniform single-site expectation. A class-Z pair (φ₀, φ₁) realised in 𝒫 therefore has φ₀(Z_even) = −φ₁(Z_odd), and its (T,τ)-orbit average has ω(Z₀) = 0: **no single-site violation can come out of the protected subspace**, in class Z or any other class. What stays open is period-2 breaking carried by approximate (θ, θ+π) pairs outside 𝒫, and everything without symmetry breaking.

**Generated and killed.**
- *Level dynamics alone.* Rank ordering, Pechukas–Yukawa energy (tr G² = Σv² + Σ|G_nm|²) and spectral flow over the period h → h+π allow one particle of velocity δL among 2^L slow ones. Model-independent arguments cannot exclude a ballistic level (U = e^{−ihG}V with [G,V] = 0 has them). **Constraint:** the reformulation is equivalent to the wall; model input is needed.
- *Gate-space curl identity.* dθ closed on SU(2) gives m_z = ½(∂_x m_y − ∂_y m_x) with m the one-site Bloch vector and ∂ the gate directions. It is ⟨[G_x,G_y]⟩ = 2i⟨G_z⟩ in disguise; smallness of m_x on the self-dual line says nothing about its transverse derivative.
- *Tracial L^p route.* max_n|v_n| ≤ 2^{L/p}‖G_T‖_p (Jensen on the time average), so p = εL and Gaussian-type bounds ‖G_T‖_p ≤ C√(pL/T) would give |z| ≤ C′/√T. But ‖·‖_{εL} is within 2^{1/ε} of the operator norm: this is the norm-ergodic criterion for TI states again, and the needed moments are trace-state correlators at finite insertion density ε/T, where the cluster/cumulant routes are already ruled out (STATUS).
- *Chiral unitary R₀ = D⁻¹Q.* R₀UR₀⁻¹ = cU⁻¹ and R₀Z₀R₀⁻¹ = −Z₀: pairs eigenphase θ with −θ and z with −z. Zero only on the fixed levels λ² = c, which is Theorem W's subspace. Nothing for generic levels.
**Survivor:** none this round. The only new exact content tonight is Theorem V, Theorem W and the corollary above.
