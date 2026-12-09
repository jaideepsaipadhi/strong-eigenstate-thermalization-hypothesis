# An exact renormalization map for the Clifford KIM (2026-12-08)

Setting: the Pauli group modulo phases is P = F₂[u^{±1}]², with v = (x, z). The symplectic form is ⟨v,w⟩ = constant coefficient of v^T J w̄, where J = [[0,1],[1,0]] and the bar means u ↦ u^{-1}. At h = π/4 the Heisenberg step τ_c acts by M = [[1,1],[t,s]], with s = u + u^{-1} and t = 1 + s (det M = 1, entries bar-symmetric). Frobenius φ: v(u) ↦ v(u²) (in characteristic 2, f(u)² = f(u²)).

**Theorem (Clifford Cooley–Tukey).** Let P = [[t, 0], [t, 1]] and Ψ := P∘φ, i.e. Ψ(v)(u) = P(u)·v(u²). Then:
1. **Intertwining:** M² Ψ = Ψ M, i.e. τ_c² ∘ Ψ = Ψ ∘ τ_c on Pauli strings (up to signs).
2. **Symplectic:** ⟨Ψv, Ψw⟩ = ⟨v, w⟩. So Ψ is an injective, finite-range (scale-2) embedding of the Pauli group that preserves commutation, and it lifts (with a sign choice) to a *-endomorphism of the quasi-local algebra.

*Proof of 1.* M(u²) = [[1,1],[t², s²]], because t(u²) = t² and s(u²) = s² in characteristic 2. Then φ(Mv) = M(u²)φ(v), so it suffices to check M² P = P M(u²). From M² = tM + I, M² = [[1+t, t],[t², t+s²]].
 P M(u²) = [[t, t], [t + t², t + s²]].
 M² P = [[(1+t)t + t², t], [t³ + (t+s²)t, t+s²]] = [[t, t], [t(t² + t + s²), t + s²]].
These agree iff t + t² = t(t² + t + s²), i.e. 1 + t = t² + t + s², i.e. t² + s² = 1. That holds: t² = 1 + u² + u^{-2} and s² = u² + u^{-2}. ∎
*Proof of 2.* P^T J P = [[t,t],[0,1]]·[[0,1],[1,0]]·[[t,0],[t,1]] = [[0, t],[t, 0]] = tJ, and P̄ = P. So the symbol of ⟨Ψv,Ψw⟩ is t(u)·f(u²), with f the symbol of ⟨v,w⟩. Its constant coefficient equals that of f(u²) (u·f(u²) and u^{-1}·f(u²) have only odd powers), which equals the constant coefficient of f. ∎
**Remarks.**
- det P = t is not a unit, so P is **not** a Clifford conjugacy. (A direct computation shows every solution P of M²P = PM(u²) over F₂(u) has det ∈ t·(w² + qwt + q²t), never a unit.) Ψ is a strict embedding: τ_c² restricted to the subalgebra Ψ(𝔄) *is* τ_c, but Ψ(𝔄) is a proper, "coarse" subalgebra.
- Iterating: τ_c^{2^m} ∘ Ψ^m = Ψ^m ∘ τ_c. **This is exact self-similarity across scales**, the many-body analogue of F_{2N} = butterfly ∘ (F_N ⊕ F_N) ∘ twiddle. It is the structural reason for (a) the char-2 doubling a_{2k} = t a_k², (b) the arithmetic (2-adic) recurrences at π/4, (c) the Walsh-type FUP failure there (Demeter).
- Ψ(Z_j) = Z_{2j} (since P(0,1)^T = (0,1)^T). So Ψ(Z_tot) = Σ_j Z_{2j}.

**Off the Clifford point: an RG on circuit families.** With τ_h = D_h ∘ τ_c, D_h = Ad exp(ih Z_tot):
 Ψ ∘ τ_h = D_h^{even} ∘ Ψ ∘ τ_c = D_h^{even} ∘ τ_c² ∘ Ψ, where D_h^{even} rotates only even sites,
whereas the true two-step map is τ_h² = D_h τ_c D_h τ_c. So under Ψ the one-parameter KIM family flows into the larger family
 𝒦 = { D_{θ^{(k)}} τ_c ⋯ D_{θ^{(1)}} τ_c : θ^{(i)} arbitrary site-dependent Z-field layers }
("Clifford skeleton + diagonal non-Clifford layers"). **The RG question:** under coarse-graining by Ψ, does the non-Clifford content of a circuit in 𝒦 grow (relevant) or shrink (irrelevant)? If it is relevant at every scale, the uncertainty gain should accumulate *multiplicatively across scales*: the missing multiscale mechanism for the t ≥ L FUP. If it is irrelevant somewhere, that identifies the resonant fields.
**Next steps.** (i) Write the exact pullback: Ψ^{-1}-image of τ_h² restricted to Ψ(𝔄), i.e. which circuit in 𝒦 on the coarse lattice it equals, plus the defect from leaving Ψ(𝔄). (ii) Track a scalar measure of non-Clifford content (e.g. stabilizer Rényi entropy / magic per site of the coarse-grained step) under one RG step.

## One exact RG step: τ_h² = (coupling layer) ∘ (KIM(h) on coarse ⊗ Clifford env) (2026-12-08, `code/rg.py`, verified)
**Splitting of the fine chain.** Coarse qubit j: (X^c_j, Z^c_j) := (Y_{2j−1}Y_{2j}Y_{2j+1}, Z_{2j}) = (Ψ(X_j), Ψ(Z_j)). Env qubit j: (Y^e_j, K^e_j) := (Y_{2j+1}, Z_{2j}X_{2j+1}Z_{2j+2}). Verified: coarse and env generators commute; each pair anticommutes. Two qubits per two sites, so 𝔄_fine = 𝔄^c ⊗ 𝔄^e. Write S^e_j := iK^e_jY^e_j.
**Clifford part factorizes (exact Cooley–Tukey):** τ_c² = τ_c^{(c)} ⊗ τ^{(e)}, where τ_c^{(c)} ≅ τ_c (the Theorem) and the env is again a Clifford QCA of the same type: Y^e ↦ K^e, K^e_j ↦ Y^e_j K^e_{j−1}K^e_jK^e_{j+1}, i.e. symplectic matrix [[0,1],[1,t]] (trace t, det 1, same characteristic polynomial as M). **So U_c² ≅ U_c ⊗ U_c' on two half-density chains: the many-body F_{2N} ≅ F_N ⊕ F_N.**
**Dictionary for the non-Clifford generators (verified, up to signs):**
- Z_{2j} = Z^c_j
- Z_{2j+1} = Z^c_j Z^c_{j+1} ⊗ S^e_j
- K_{2j} := Z_{2j−1}X_{2j}Z_{2j+1} = (Z^c_{j−1}Y^c_jZ^c_{j+1}) ⊗ (K^e_{j−1}K^e_j)
- K_{2j+1} = K^e_j
**Theorem (one RG step).** With τ_h = Ad(e^{ihZ_tot}) ∘ τ_c and τ_c(Z_j) = −K_j:
 τ_h² = Ad[ e^{ih Σ_j (Z^c_j + Z^c_jZ^c_{j+1} S^e_j)} · e^{−ih Σ_j (Z^c_{j−1}Y^c_jZ^c_{j+1} K^e_{j−1}K^e_j + K^e_j)} ] ∘ (τ_c^{(c)} ⊗ τ^{(e)}).
So **two fine steps of KIM(h) = one coarse step of KIM(h) (field Z^c at the same angle h) ⊗ one step of a Clifford env, dressed by couplings of the same strength h**: a ZZ⊗S term, a ZYZ⊗KK term, and a non-Clifford env field K^e. At h = 0 (relative to π/4) everything decouples: pure self-similarity, arithmetic recurrences. The coupling strength **does not renormalize to zero**: it is exactly h at the next scale, so the non-Clifford content is marginal/relevant at every scale.
**Consequence for the FUP set.** X = {even sites in |0⟩} = {Z^c_j = +1 ∀j} is a condition on the **coarse sector only**. Hence ‖1_X U^{2t} 1_X‖ is the norm of a coarse projector compressed by coarse dynamics KIM(h) coupled to an env chain. At π/4 the env decouples and the problem recurses exactly to a chain of half the length (the 2-adic arithmetic). Off π/4 the env acts as a nontrivially coupled bath at every scale.
**Multiscale heuristic for the exponent.** Iterating m times gives 2^m Clifford chains of density 2^{−m}, coupled pairwise by strength-h layers (a quantum-FFT / tree representation of U_h^{2^m}). If each coupled cell at scale m contributes a fixed gain factor γ(h) < 1, the total is γ^{Σ_m L/2^m} = γ^{2L}, an **exponential FUP 2^{−βL} with β ≈ −2 log₂γ(h)**. Proving a uniform per-cell gain is now a *local* problem (one coupled coarse–env cell), which is the scale-by-scale structure the Dyatlov–Jin proof needs.

## Verification and the return-amplitude reformulation (2026-12-08)
**Corollary (π/4, exact).** Since X = {Z^c = +1} is a single product state |0^c⟩ of the coarse chain (L/2 sites) and U_c² = U_c^{(c)} ⊗ U^{(e)}:
 ‖1_X U_c^{L} 1_X‖ (ring of L) = |⟨0^{L/2}| U_c^{L/2} |0^{L/2}⟩| (ring of L/2).
**Numerical check (`code/fup.c`, family −1 = all sites fixed):** |⟨0|U_c^n|0⟩| on rings n = 5, 6, 7, 8, 9, 10 = .7071, .5000, .0884, .0625, .0625, .5000. Earlier, σ at π/4 for L = 10, 12, 14, 16, 18, 20 = .707, .500, .088, .0625, .0625, .500. **Exact match at every size.** The Cooley–Tukey splitting is confirmed numerically, and the π/4 "arithmetic" values are just Clifford return amplitudes of the half-size chain.
**Reformulation off π/4.** In general, with W := U_h² = C_h ∘ (U^{(c)} ⊗ U^{(e)}):
 σ_L(2t') = ‖Q_{t'}‖, where Q_{t'} := (⟨0^c| ⊗ 1_e) W^{t'} (|0^c⟩ ⊗ 1_e), an operator on the env Hilbert space (dimension 2^{L/2}).
So **the FUP is equivalent to: for every env state φ, the coarse chain started in the product state |0^c⟩ has return amplitude ‖(⟨0^c|⊗1)W^{t'}|0^c⟩|φ⟩‖ ≤ 2^{-βL}, uniformly in φ.** That is a "worst-case-bath return probability" statement. At π/4 the bath decouples and the return amplitude is the Clifford one (arithmetic). Off π/4 the strength-h couplings (ZZ⊗S, ZYZ⊗KK) make the bath act as a quantum random field on the coarse chain.
**Next.** Iterate: at the next level the condition |0^c⟩ splits into a coarse-coarse condition (even coarse sites) and an env′ condition (odd coarse sites, Z^c_{2k+1} = Z^{cc}Z^{cc}⊗S′). So the FUP set is tree-structured. The per-cell lemma should be a uniform-over-bath bound on the return amplitude of one coarse qubit under one coupled step.

## Averaged (bath-averaged) FUP: a tractable first theorem target (2026-12-08, `code/ret.c`)
R_L(t) := E_{s∈X} ‖1_X U^t|s⟩‖² = tr(P_X τ^t(P_X)) / tr P_X, the bath-averaged return probability (HS version of the FUP). The Haar value is |X|/N = 2^{-L/2}, i.e. log₂R/L = −½. Always σ² ≥ R.
| L | h=π/4 | h=0.3 | h=0.7 | h=1.1 |
|---|---|---|---|---|
| 12 | −.167 | −.234 | −.262 | −.457 |
| 16 | −.500 | −.278 | −.393 | −.482 |
| 20 | −.100 | −.302 | −.293 | −.496 |
(entries log₂R/L, 8 sampled basis states.) **h = 1.1 reaches the Haar value (−.496 at L = 20).** h = 0.3 approaches it slowly; h = 0.7 shows the L ≡ 0 (mod 4) dip again; π/4 is arithmetic.
**Why it is tractable.** Expanding P_X = 2^{-L/2} Σ_{S ⊆ even} Z_S gives
 R_L(t) = 2^{-L/2} [1 + Σ_{S,S′ ≠ ∅} C_t(S,S′)],  C_t(S,S′) = 2^{-L} tr(Z_S τ^t(Z_{S′})),
an infinite-temperature correlation sum. In dual-unitary circuits such correlations are carried only along light rays, and for single sites they decay like λ(h)^t, with λ the edge-channel subleading eigenvalue (≈ .59 at h = 1.1, ≈ .92 at h = 0.3). Crude count: at most 4^{L/2} = 2^L pairs, each ≲ λ^{Θ(L)} at t = L. That suggests the **averaged FUP holds (R = 2^{-L/2}(1 + o(1))) whenever λ(h) < 2^{-1/2}**, matching h = 1.1 (Haar) vs h = 0.3 (slow).
**Theorem target (averaged FUP).** For h with λ(h) < 1/√2 (and outside the L ≡ 0 mod 4 symmetry sectors), R_L(L) ≤ C·2^{-L/2}. The proof needs a DU correlation lemma for *string* operators: |C_t(S,S′)| ≤ (ray weight) × λ^{(number of ray crossings)}, summable over S, S′. This is a statement about the light-cone channel of width up to L/2, not about Heisenberg time. Caveat: an averaged FUP gives eigenstate statements only for *most* eigenstates or bath states; the operator-norm FUP (worst bath) is still needed for every-eigenstate Stage I.

## Lemma-1 work: the averaged FUP as a boundary-measured dual circuit (2026-12-08)
**Exact rewriting (column transfer matrices).** Fold the trace tr(P_X U^t P_X U^{−t}) (forward and backward copies stacked), and read the space–time network column by column (space direction). Each column x is a folded transfer matrix T_x(α_x, β_x) acting on the folded time column ((ℂ²⊗ℂ²)^{⊗t}), with insertion α at time 0 and β at time t. Summing the Pauli expansion of P_X site by site gives
 R_L(t) = 2^{-L/2} · Tr[ Π_{x=1}^{L} T_x ],  T_x = T(1+Z, 1+Z) = 4·T(|0⟩⟨0|, |0⟩⟨0|) for even x, and T_x = T(1,1) for odd x,
with Tr the trace over the folded time column (periodic space). This is exact, for any h.
**Dual-unitarity input.** For the self-dual KIM the space-direction (dual) evolution is again unitary, and is itself a self-dual KIM step (Bertini–Kos–Prosen). So T(1,1) is a *unitary channel* on the folded time column: no contraction in the bulk. All contraction comes from the projector insertions, which sit at the two *ends* of the time column (dual sites 0 and t).
**Dual picture.** R_L(t) is the return quantity of a dual circuit on an open chain of t sites, run for L dual steps, with the two end spins projected onto |0⟩ at every other dual step. **So the averaged FUP is a boundary-measurement problem:** the bulk dual dynamics is unitary, and the gain comes only from how unbiased the end spins are each time they are projected. The Haar value 2^{-L/2} corresponds to "factor ½ per projection", i.e. the end spin is maximally mixed just before each projection. Deviations are governed by the edge (light-cone) channel ℳ, which in the dual picture is exactly the boundary channel of the end site. Its subleading eigenvalue λ(h) controls the memory between successive projections.
**Lemma 1, restated (target).** Let ℰ be the dual one-step channel with end projections. Show Tr[ℰ^{L/2}] ≤ C·(1 + O(λ^{c·t}))^{L} at t ≥ L, i.e. end-site memory dies within each window. Expected mechanism: between projections the end spin's state relaxes through ℳ; correlations between distant projections decay like λ^{distance}, and the Haar normalization is recovered when Σ_k λ^k-type corrections are summable with total weight < 2^{1/2} per site. This is the precise form of the heuristic criterion λ(h) < 1/√2.
**Status.** The rewriting is exact. The relaxation estimate for the boundary-measured dual chain is the remaining analytic step, and it is a statement about a single-site channel plus a unitary bulk (no Heisenberg time).

## Crossing expansion, first terms (2026-12-08)
Expand each end projector |0⟩⟨0| = (1+Z)/2 in the dual picture. Then R/R_Haar = Σ over insertion patterns (Z or 1 at each end at each even dual time) of normalized multi-time correlations of end-spin Z's in the boundary-measured dual circuit. The all-identity pattern gives 1 (the Haar term).
**Exact fact: two-point boundary memory vanishes for every h.** The single-site edge channel E_1 (W = 1 in `code/edge.py`) has spectrum {1, 0, 0, 0} at h = 0, 0.3, 0.7, π/4, 1.1, i.e. it kills all traceless single-site operators. Hence ⟨Z_end(x) Z_end(x′)⟩ = 0 for x ≠ x′ (same end). The naive "Markov boundary" correction (1+μ)^L with μ = ⟨Z|ℳ²|Z⟩ is therefore absent (μ = 0), consistent with R ≈ Haar at h = 1.1. A nonzero μ ≈ λ² would have given exponent ≈ −0.07, which the data rule out.
**Where corrections come from.**
 (a) k ≥ 3-point end correlations, which are carried by multi-site edge structure (the W ≥ 2 edge channels, gap λ₂(h): .17 at h = .7, .59 at 1.1, .83–.92 at .3).
 (b) bulk crossings between the two ends, which need ≥ t = L dual steps along a ray. Their weight is of order the ray channel to the power t.
At h = 0, (a) does not decay (W ≥ 2 edge channels have unimodular eigenvalues, the gliders), so R stays far from Haar. At π/4 all W-edge channels are nilpotent, yet R is arithmetic: there the dominant contributions are type (b), exact Clifford crossings with weight ±1 instead of λ^t.
**Lemma 1, refined.** Bound the k-point end correlations by C^k λ₂^{(gaps)} and the crossing terms by C^k ν^{t} with ν = ν(h) < 1 the ray (bulk-diagonal) channel contraction. Then sum the pattern expansion. The Haar normalization survives if the generating function of patterns converges at activity ½ per site. Two inputs need computing: (i) ν(h), the subleading eigenvalue of the bulk-diagonal (crossing) channel, which must be < 1 at generic h and = 1 at π/4 (Clifford crossings are exact); (ii) the combinatorial constant C.

## Correction and synthesis: ν(h) is not a new channel (2026-12-08)
Following a light ray in the bulk *is* the edge-channel dynamics: β = τ^{-1}T is exactly the comoving frame of the left light ray. So the "crossing channel" contraction ν(h) on the infinite chain equals the edge-channel data E_W already computed (λ_W(h)). In particular, at π/4 every E_W is nilpotent, so **ray crossings on the infinite chain vanish at π/4 too**. The π/4 arithmetic therefore does *not* come from ray transport. It comes from **global recurrences on the finite ring**: the trace over the periodic space direction, Tr Π_{x=1}^{L} T_x with t = L, picks up exact Clifford returns after the operator wraps around the ring (the half-size return amplitudes |⟨0|U_c^{L/2}|0⟩| = ½ at L/2 = 6, 10).
**Synthesis: the averaged FUP has exactly two kinds of corrections, each with its own tool.**
 (a) **Local (edge) corrections:** k ≥ 3-point end correlations through multi-site edge channels. Controlled by λ_W(h) < 1 (proved off a countable set, earlier section). Summability over W and k (the constant C) is the remaining combinatorics.
 (b) **Global recurrences (wrap-around at t ~ L):** not visible to any local channel. At π/4 they are exactly the Cooley–Tukey recursion onto the half chain. **So the right tool for (b) is the exact RG tree**: one RG step reduces the global return on L sites to a return on L/2 sites, coupled to a bath with strength h. The per-cell worst-bath gain lemma is precisely what must suppress (b) at generic h.
This pins down the remaining difficulty. (a) is local and should be provable from the edge-channel gap. (b) is the global core, and the Cooley–Tukey RG is the only structure we have that sees it.

## RG checked off π/4: σ_{2n}(h) ≈ half-chain Loschmidt echo (2026-12-08)
r_n(h) := |⟨0^n| U_h^n |0^n⟩| (ring of n, t = n) is the "decoupled RG" prediction for σ_{2n}(h) (drop the coarse–env couplings).
| n | r_n(1.1) | σ_{2n}(1.1) | r_n(0.7) | σ_{2n}(0.7) |
|---|---|---|---|---|
| 6 | .292 | .310 | .429 | .411 |
| 7 | .165 | .254 | .194 | .270 |
| 8 | .272 | .175 | .151 | .210 |
| 9 | .164 | .116 | .075 | .125 |
| 10 | .047 | .077 | .164 | .236 |
- **Agreement within an O(1) factor (≈ 0.6–1.6) at generic h.** The couplings renormalize the decoupled prediction but do not destroy it. The RG tree is quantitatively the right skeleton off the Clifford point too.
- **The h = 0.7, L = 20 "dip" is inherited:** the half-chain echo r_10(0.7) = .164 is itself anomalously large (vs r_9 = .075). The dips are Loschmidt-echo recurrences of the half-size chain, propagated up one RG level. This explains the L ≡ 0 (mod 4) pattern: L/2 even, so the half chain itself sits at an even, symmetry-enhanced size.
**Tree recursion for the fully pinned echo.** Since |0^n⟩ = |0^c⟩ ⊗ |S^e = +1⟩ (because Z_{2j+1} = Z^c_jZ^c_{j+1}S^e_j and Z^cZ^c = 1 on |0^c⟩), the echo itself recurses: r_n = |⟨0^c, s^e| W^{n/2} |0^c, s^e⟩|, coupled coarse (n/2) ⊗ env (n/2). Decoupled, this gives r_n ≈ r_{n/2}(coarse) × (env echo). Iterating over log₂n levels gives a **product formula over scales**, with level-m factor = the env echo on n/2^m sites. If each env echo is ≤ γ^{(env size)}, then r_n ≤ γ^{Σ_m n/2^m} ≈ γ^{n}: an exponential FUP. At π/4 the env echoes are exact Clifford echoes (arithmetic), which reproduces the recurrences.
**Remaining for a proof.** (1) Bound the coupling correction at each level by a uniform O(1) factor (the data say 0.6–1.6). The danger is that O(1) per level compounds to (1.6)^{log n} = poly(n), which is harmless against an exponential gain. (2) Prove the env echo decays exponentially in its size at generic h. That is a statement about a Clifford env chain driven by strength-h non-Clifford fields (K^e rotations), one level at a time: the per-cell problem in its cleanest form.

## The per-cell problem = product-state Loschmidt echo at t ~ L (2026-12-08, `code/echo.py`, `code/echo2.py`)
**Family closure.** The decoupled env chain is again "Clifford QCA with the same characteristic polynomial + strength-h rotations about a stabilizer generator". Relabelling (X′, Z′) := (Y^e, K^e), the Clifford part is X′ ↦ Z′, Z′ ↦ X′Z′_{−1}Z′Z′_{+1} (∝ Z′Y′Z′), the rotation is e^{−ihΣZ′}, and the env initial condition S^e = +1 is a Y′-product state. So every level of the tree poses the same problem: **the echo of a stabilizer product state under (Clifford + h-rotations), at time ≈ the chain length.**
**Echo data, self-dual KIM, |⟨0^n|U^T|0^n⟩| (Y-product gives identical values; the X-product differs):**
- h = 0.7, n = 10: T = 8…20: .022 .061 .164 .199 .148 (T = 15: .498, T = 20: .484); n = 12: T = 12: .315, T = 24: .600.
- h = 1.1, n = 12: T = 10…24: .129 .195 .045 .237 .192 .080 .033.
These sit far above 2^{-n/2} ≈ .02 and fluctuate strongly. **Explanation:** the product state is translation-, reflection- and (self-dual) antiunitary-symmetric, so it lives in a symmetry sector of dimension D_s ≈ 2^n/(4n) (≈ 40 at n = 12). A random-matrix echo is then ~ D_s^{−1/2} ≈ .15 with O(1) fluctuations, matching the data. So the "resonances" (the L ≡ 0 mod 4 dips, the inherited echo spikes) are **symmetry-sector finite-size effects, polynomial in L**, not failures of exponential decay: the asymptotic exponent stays ½ (Haar), with poly(L) prefactors and random-amplitude fluctuations.
**What the per-cell lemma really requires.** Exponential decay of a product-state echo ⟨ψ|U^T|ψ⟩ at T ~ L: a light-crossing-time spectral statement (smoothness of ψ's local density of states at quasi-energy scale 1/L), *not* Heisenberg-time.
**Lead: solvable states.** Bertini–Kos–Prosen (arXiv:1812.05090) identify separable initial states of the self-dual KIM whose dynamics is exactly computable through space–time duality; Piroli–Bertini–Cirac–Prosen (PRB 2020) generalize this to "solvable" MPS for all dual-unitary circuits. **If the pinned set is chosen in a basis whose product states are solvable, the echo, and hence the per-cell factor, becomes an exact dual-transfer-matrix computation, and the FUP for that family could be *proved*.** Next: test which product bases are solvable for the self-dual KIM, and whether an FUP with pinning in a solvable basis has the same failure set (h = 0, π/2, π/4).

## Solvable states: the diagonal part of the FUP is h-independent and essentially proved (2026-12-08)
**Input (Bertini–Kos–Prosen, arXiv:1812.05090).** For the self-dual KIM (|J| = |b| = π/4, arbitrary longitudinal fields h_j), the "separating" product states are class T (all spins in the x–y plane, arbitrary phases) and class L (computational-basis states, spins along ±z), with S_L(t) = S_T(t−1). From class T, every block of N spins has S^{(α)}(t) = min(2t, N) log 2 *exactly* (flat spectrum), in the thermodynamic limit, **for all h_j**.
**Consequence: a single-state FUP.** Our pinned basis states |s⟩ ∈ X are class-L states. For a block A of size ≤ min(2t−2, L/2), U^t|s⟩ is maximally mixed on A (finite-ring version: S(A) = min(2(t−1), |A|, L−|A|), which needs checking but is the standard minimal-cut statement). P_X ≤ P_{X∩A}, so with |A| = L/2:
 ‖1_X U^t |s⟩‖² ≤ tr(P_{X∩A})/2^{|A|} = 2^{-L/4} for every basis state s ∈ X, every h, and t ≥ L/4 + 1.
Hence the averaged FUP holds with **R_L(t) ≤ 2^{-L/4} for all h** (log₂R/L ≤ −¼). That is rigorous modulo the finite-ring minimal-cut check. It is *h-independent*: it holds even at h = 0, where the worst-case σ = 1.
**Where the chaos lives.** σ² = ‖G‖ with G := 1_X U^{-t} P_X U^t 1_X (a 2^{L/2} × 2^{L/2} matrix). Solvability controls the *diagonal* G_ss ≤ 2^{-L/4} uniformly in h. The h = 0 failure (σ = 1) and the π/4 arithmetic must therefore come entirely from the **off-diagonal interference** G_{ss′} = ⟨s′|U^{-t}P_XU^t|s⟩, s ≠ s′: coherent superpositions of solvable states (glider wavepackets at h = 0, stabilizer codes at π/4).
**Next (sharp).** (i) G_{ss′} is a "mixed-boundary" quantity: two different class-L boundary states at the two ends of the folded time column. The duality method should extend to it (Piroli–Bertini–Cirac–Prosen treat general solvable MPS boundaries). (ii) A Schur-test bound ‖G‖ ≤ max_s Σ_{s′}|G_{ss′}| then needs Σ_{s′}|G_{ss′}| ≤ 2^{-2βL}: off-diagonal decay faster than 2^{-L/2}·2^{-2βL} on average. That is the chaos-sensitive estimate, and the first place where h must enter.
**CORRECTION (same day, `code/ret.c`).** The finite-ring extension is **false at t ~ L**. At h = 0, R_L(L) = 1 exactly for L = 12 and 16 (integrable revivals after the light cone wraps the ring). The minimal-cut formula is an infinite-volume statement and fails once t ≳ L/2. What does hold: before the wrap, R is exactly Haar for all h (L = 16, t = 5: R = 3.906e-3 = 2^{-8} at h = 0, and 4.04e-3 at h = 1.1). So:
- **Pre-wrap window L/4 < t < L/2: the averaged FUP holds with the exact Haar value for every h (solvable-state duality).** But this window cannot separate π/4 or h = 0 for Stage I purposes (the earlier constraint: separation needs t ≥ L).
- **The chaos-separating regime is exactly the post-wrap regime t ≥ L**, where infinite-volume solvable-state tools say nothing and finite-ring revivals (integrable at h = 0, Clifford at π/4) must be excluded by chaos.
Net: solvable states settle the pre-wrap regime completely. The core is now precisely **"no revivals after the wrap at generic h"**, a finite-ring, t ∈ [L, 2L] statement, which is what the Cooley–Tukey tree controls at π/4 and must control off it.

## Post-wrap regime: R(t) for t ≫ L, and the duality link to eigenstates (2026-12-08)
Data, L = 12, R(t) = averaged return (16 samples); Haar = 2^{-6} = .0156:
| t | 12 | 18 | 24 | 25 | 30 | 36 | 37 |
|---|---|---|---|---|---|---|---|
| h=0 | 1 | .5 | 1 | .0156 | .5 | 1 | .0156 |
| π/4 | .25 | .0625 | **1** | .0156 | .0625 | .25 | .0156 |
| 0.7 | .118 | .068 | .304 | .014 | .022 | .056 | .021 |
| 1.1 | .022 | .021 | .023 | .021 | .020 | .021 | .023 |
- h = 0 and π/4: **exact periodic revivals in t** (finite-order or commensurate dynamics on the ring: R = 1 at t = 12, 24, 36 at h = 0; at π/4, U^{24} acts trivially on X). Odd t gives exactly Haar.
- **h = 1.1: R(t) is t-independent (≈ 1.3 × Haar) for all t ≥ L.** No revivals, already converged to a plateau.
- h = 0.7 at L = 12 (≡ 0 mod 4) fluctuates: the symmetry-sector effect.
**The plateau is an eigenstate quantity.** For non-degenerate quasi-energies, the long-time average of R equals
 R̄ = (1/|X|) Σ_{m,n: θ_m = θ_n} |⟨m|P_X|n⟩|² = (1/|X|) Σ_n ⟨n|P_X|n⟩² (+ degenerate-pair terms),
i.e. the mean-square eigenstate expectation of the projector P_X. The Haar value corresponds to ⟨n|P_X|n⟩ ≈ |X|/N for all n (ETH for P_X). **So the t → ∞ plateau is precisely an ETH diagnostic: the Heisenberg-time quantity we cannot reach directly.**
**Duality mechanism (the key observation).** In the folded dual picture, the original time t becomes the dual *chain length*, and the original ring size L becomes the dual *periodic time*. So t → ∞ at fixed L is a **thermodynamic limit of the dual circuit at fixed dual time L**, with projector insertions at the two ends of the dual chain. If the dual bulk transmits nothing between the ends (crossings suppressed like λ^t at generic h; unimodular dual modes, i.e. gliders, at h = 0; exact Clifford transport at π/4), the plateau **factorizes into two single-end dual problems of dual time L**, independent of t. The h = 1.1 data (flat in t) are consistent with this; h = 0 and π/4 (periodic revivals) are exactly the cases with non-decaying crossings.
**Why this matters.** It is the mechanism Bertini–Kos–Prosen use for the SFF (a thermodynamic-limit quantity of one circuit equals a finite-time quantity of its dual), here applied to an *eigenstate* diagnostic: **the Heisenberg-time plateau of R becomes a fixed-dual-time, infinite-dual-volume problem**, controlled by the unimodular spectrum of the dual column transfer matrix with end insertions. The new core lemma: at generic h, the only unimodular dual modes are the trivial ones, so the plateau equals the one-end factor squared, and that factor can be computed from dual dynamics up to dual time L (no Heisenberg time). Caveats: Bertini–Kos–Prosen average over random longitudinal fields and prove odd t only. Fixed uniform h and the symmetry sectors (L ≡ 0 mod 4, translation/reflection degeneracies) need separate treatment.
**CORRECTION (same day): the duality mechanism above is circular.** At fixed L and t → ∞, the dual chain length → ∞ at fixed dual time L. A thermodynamic limit along the dual *space* direction is governed by the transfer matrix along that direction, which is the folded original Floquet operator U ⊗ Ū (dimension 4^L). Its unimodular eigenvectors are exactly the pairs (m, n) with θ_m = θ_n, i.e. **the eigenstates themselves**. So "the plateau = one-end factor squared, computable at dual time L" re-expresses the Heisenberg-time quantity; it does not bypass it. Bertini–Kos–Prosen's SFF argument works because they fix t (column transfer of dimension 4^t) and send L → ∞: in our language that is the **pre-wrap** regime, which we have already settled.
What survives: (1) the plateau R̄ is an exact eigenstate diagnostic (mean-square ⟨n|P_X|n⟩); (2) numerically, generic h shows a flat plateau at ≈ 1.3 × Haar and no revivals, while h = 0 and π/4 revive periodically. **The post-wrap no-revival lemma is equivalent to an eigenstate statement and is the wall itself.** Self-duality does not move it.

## First induction attempt on coherent returns: the coarse problem leaves the self-dual family (2026-12-08)
Worst-case bath, one level. The env qubits are independent, and S^e_j is the third Pauli of env qubit j, so all S^e_j commute and the bath can sit in a joint S-eigenstate (s_j = ±1). Then:
- the coupling e^{ih Z^c_jZ^c_{j+1} S^e_j} becomes **a classical extra Ising coupling h·s_j on the coarse chain**: J_eff = π/4 ± h. **The coarse chain is no longer self-dual / dual-unitary.**
- the coupling e^{−ih Z^c Y^c Z^c ⊗ K^e K^e} flips the bath out of the S-eigenbasis (K anticommutes with S), so the bath cannot stay classical. Meanwhile the env Clifford τ^{(e)} also moves it.
**Consequence.** The RG does not close on the self-dual KIM family. After one step the coarse dynamics is a kicked Ising chain with J = π/4 ± h (site-dependent, bath-controlled), field h, and an extra ZYZ term. The exact Cooley–Tukey structure needs J = b = π/4, so at the next level it is gone. **Under coarse-graining the flow is *away from* the Clifford skeleton (non-Clifford content is relevant).** That is what makes the dynamics chaotic, and it is also why no exact multiscale structure survives beyond O(1) levels. This is the precise obstruction to a Dyatlov–Jin-type induction, whose Fourier factorization holds exactly at every scale.
**Idea logged for later (not developed): "Clifford continued fractions".** Diophantine/KAM methods control irrational rotations through a *different* rational approximant at each scale. Analogue: at each RG level, approximate the coarse step by the *nearest* Clifford QCA (its own Cooley–Tukey structure) and carry the remainder as a perturbation whose size is controlled by a "Clifford-Diophantine" condition on h. The fields where the approximants are too good (h near 0, π/4, π/2, and perhaps other "Clifford-Liouville" fields) would be the resonances. Unexplored; it would need (i) a metric on the space of QCAs to the nearest Clifford QCA, (ii) control of how the Cooley–Tukey embedding of one approximant interacts with the next.
**Status.** No inductive mechanism yet. The wall stands, sharpened: any proof must handle an RG flow that leaves every exactly solvable family after O(1) steps.

## Clifford continued fractions, first test: are there hidden Clifford approximants U_h^q? (2026-12-08, `code/cliff.py`)
Clifford fidelity F_q(h) := max_P |c_P|², where τ_h^q(Z_0) = Σ_P c_P P. F = 1 iff τ^q acts on Z_0 like a Clifford map. Grid h = 0 … π/2, step π/32:
- q = 1: 1.00 .96 .85 .69 .50 .69 .85 .96 1.00 …(symmetric)
- q = 2: 1.00 .89 .62 .33 .13 .23 .53 .86 1.00 …
- q = 3: 1.00 .79 .41 .15 .05 .11 .39 .79 1.00 …
- q = 4: 1.00 .69 .26 .07 .01 .02 .18 .65 1.00 …
**Readings.** F_q → 0 with q at every non-Clifford grid field; **no spikes back toward 1 at any other field or power** (at this resolution). The only Clifford approximants are the trivial ones at h ∈ {0, π/4, π/2}, with deviation 1 − F_q growing roughly like q^{1.5}δ² near them (δ = distance to the nearest Clifford field). The most "anti-Clifford" fields are h ≈ π/8, 3π/8 (F_4 ≈ .01).
**Interpretation (Diophantine analogy).** Unlike an irrational rotation, which keeps coming back near rationals at the continued-fraction denominators, U_h^q does *not* return near Clifford unitaries. Generic h is "uniformly badly approximable by Cliffords". So a continued-fraction scheme has no nontrivial approximants to use. Conversely, this supports the sharpened conjecture: **the resonant set of the FUP (and of strong ETH in this model) is exactly {0, π/4, π/2}**, with gain β(h) ~ δ(h)^{O(1)} near them. The earlier L = 16 dips (h = .35, 1.35–1.55) are then symmetry-sector effects, not new resonances.
**Provable piece.** "Clifford-Diophantine bound": F_q(h) ≤ 1 − c·min(1, q^a δ(h)²) is a light-cone (O(q)-site) statement, provable by direct expansion. It quantifies non-Clifford content at every scale. It is a candidate input for any multiscale argument, but on its own it does not exclude post-wrap revivals.

## Many-body Weyl sums = complex 2D Ising partition functions in a field (2026-12-08, `code/ly.py`)
**Exact form.** Inserting computational-basis resolutions between all Ising and kick layers, ⟨s′|U_h^t|s⟩ = 2^{−Lt/2} Σ_{histories σ ∈ {±1}^{L×(t−1)}} i^{Q(σ)} e^{ih M(σ)}, where Q is an integer quadratic form (Ising bonds in space, kick bonds in time, all at π/4) and M(σ) is the total space–time magnetization. This is a **2D Ising partition function with purely imaginary couplings iπ/4 in both directions and an imaginary field ih**, with boundary spins fixed by s and s′ (Bertini–Kos–Prosen use the same 2D Ising mapping for the SFF). In the variable w = e^{−2ih} it is a polynomial A(w) = Σ_m G_m w^m, where G_m are **Gauss sums restricted to magnetization level sets**. That is literally a Weyl sum: the Fourier transform in h of how the quadratic Gauss sum distributes over magnetization.
- h ∈ (π/4)ℤ: the field phase is itself quadratic-compatible, so A is a pure Gauss sum (arithmetic, modulus 2^{−k/2} or 0). This is the π/4 and h = 0 exactness in one line.
- Revivals at generic h ⇔ |A(e^{ih})| large ⇔ the restricted Gauss sums G_m conspire coherently in m.
**Zeros (Lee–Yang picture).** log|A(e^{ih})| = log|lead| + Σ_k log|e^{−2ih} − r_k| over the zeros r_k of A. Echo ⟨0|U^t|0⟩: n = t = 6 (degree 30) gives |zeros| quantiles .09/.26/.72/1.0/1.77/3.9/9.2; n = t = 8 (degree 56) gives .08/.26/.65/.93/1.66/3.4/11.6. Zeros sit on both sides of the unit circle, roughly log-symmetric, a few near it (n = 8: at h ≈ .96, 1.21, 1.93, 2.19 mod π). **Unlike the ferromagnetic Lee–Yang circle theorem, nothing pins them to |w| = 1** (couplings are imaginary), and the echo magnitude on the circle is governed by the logarithmic potential of this zero distribution.
**What a proof would need in this language.** Echo/FUP decay ~ 2^{−L/2} independent of t means the relevant quantity is not a bulk free-energy density (which is → 0 per space–time site) but a **sign-problem "interface" rate**: (1/L) log|Z_{L×t}(h)| → −φ(h) < 0 for t ≥ L, uniformly, with φ = 0 exactly on the Gauss-sum (Clifford) fields. Equivalently: a potential-theoretic bound on the zero distribution of the complex-coupling 2D Ising partition function in an imaginary field. **No exact solution exists in nonzero field** (the zero-field model is free-fermionic). This is a classical stat-mech formulation of the wall: a cancellation (sign-problem) estimate for a non-integrable 2D model with complex weights.
**Status.** Reformulation, not progress on the estimate. It does give the wall a third equivalent face, alongside the post-wrap no-revival statement and the eigenstate plateau: exponential cancellation in Gauss sums restricted to magnetization shells, at generic h.

## Weyl differencing for KIM amplitudes (2026-12-08, `code/weyl.py`)
**Derivation.** Write spins z = 1 − 2x with x ∈ F₂ on the space–time grid G = ℤ_L × {1,…,t−1} (boundary layers fixed by s, s′). The Clifford phase is i^{Q(x)}, with Q(x) = Σ_k α_k x_k + 2Σ_{bonds} x_ix_j (mod 4) and every α_k even. The field phase is e^{−ihΣz}. Differencing x ↦ x + d (d ⊆ G):
 Q(x+d) − Q(x) = Q(d) + 2 Σ_k x_k (Ad)_k (mod 4), where (Ad)_k = #(neighbours of k in d) mod 2 (grid adjacency),
 and the field difference is linear in the x_k with k ∈ d. The sum over x then **factorizes over vertices**:
 |S|² = Σ_{d ⊆ G} i^{Q(d)} e^{−2ih|d|} Π_{k∉d} (1 + (−1)^{(Ad)_k}) · Π_{k∈d} (1 + (−1)^{(Ad)_k} e^{4ih}).
Only d in **𝒟 := {d : every vertex outside d has an even number of neighbours in d}** survive. Taking absolute values, and using n − Lt = −L:
 **|⟨s′|U_h^t|s⟩|² ≤ 2^{−L} Z_𝒟(h),  Z_𝒟(h) = Σ_{d∈𝒟} |cos 2h|^{e(d)} |sin 2h|^{o(d)}**,
where e(d) and o(d) count the vertices of d with an even / odd number of neighbours in d.
**Checks (echo ⟨0|U^t|0⟩; L×t = 3×3, 4×3, 4×4, 5×4, 4×5; h = 0, .3, .7, π/4, 1.1):** the inequality holds in all 25 cases, and it is an **exact equality at h = 0 and h = π/4 in every case** (e.g. 4×4: 1.0000 = 1.0000 at h = 0; .0625 = .0625 at π/4). So the Clifford/integrable values are exactly weighted counts of 𝒟 (at h = 0: the "even-everywhere" sets, i.e. ker A over F₂ in the in/out sense; at π/4: odd-in/even-out sets). This is the cleanest combinatorial explanation of the special fields so far.
**Why the absolute bound is not enough.** |𝒟| = 11, 28, 129, 388, 596 for |G| = 6, 8, 12, 15, 16, i.e. ≈ 2^{0.58|G|}. Since max(|cos 2h|, |sin 2h|) ≥ 1/√2, the absolute sum grows like 2^{(0.58 − ~0.25)|G|} and exceeds 1 once t is moderately large (4×5 at h = 1.1: bound 1.08). At generic h the triangle inequality throws away exactly the cancellation we need.
**Next.** Keep the phases: the exact identity is a *signed* sum over 𝒟 with phases i^{Q(d)} e^{−2ih|d|} Π_{k∈d}(1 ± e^{4ih})/2. 𝒟 is not a linear code (the condition depends on supp d), so a second van der Corput step needs a parametrization of 𝒟. Its structure (odd-in/even-out sets of the grid) is itself a natural combinatorial object to study: growth rate, minimum weight, and how the phases distribute over it.

## Structure of 𝒟 (2026-12-08, `code/dstruct.py`)
𝒟 = {d ⊆ G : supp(Ad) ⊆ supp(d)} over F₂, with A the grid adjacency (space periodic, time open).
| grid | n | rank A | |𝒟| | log₂|𝒟|/n | min nonzero |d| | mean |d| |
|---|---|---|---|---|---|---|
| 3×2 | 6 | 4 | 11 | .58 | 4 | 4.2 |
| 4×2 | 8 | 8 | 28 | .60 | 4 | 5.0 |
| 4×3 | 12 | 8 | 129 | .58 | 4 | 7.6 |
| 5×3 | 15 | 14 | 388 | .57 | 6 | 9.7 |
| 4×4 | 16 | 16 | 596 | .58 | 6 | 10.5 |
| 6×3 | 18 | 16 | 1326 | .58 | 6 | 11.5 |
| 5×4 | 20 | 16 | 2944 | .58 | 8 | 13.0 |
- **𝒟 is a constrained lattice gas with entropy density ≈ 0.58 bits/site**, stable across sizes; mean density ≈ 0.65. Small local members exist (min weight 4–8), so there is no large minimum distance to exploit.
- **Parametrization.** Writing o := Ad (the "odd-in" set), 𝒟 = ∪_o {d ∈ A^{-1}(o) : o ⊆ d}. When A is invertible over F₂ (here 4×2 and 4×4), 𝒟 ≅ {o ⊆ G : o ⊆ A^{-1}o}, with o(d) = |o| and e(d) = |A^{-1}o| − |o|. The Clifford phase becomes i^{Q(A^{-1}o)}, again a ℤ₄-quadratic form in o. The constraint o ⊆ A^{-1}o is the only non-linearity.
**Consequence.** The absolute bound scales like 2^{n(0.58 + 0.65·log₂μ)} with μ ≥ 1/√2, i.e. ≥ 2^{0.25n}: hopeless by a margin exponential in the space–time volume. **The needed cancellation is a sign problem of this constrained gas**: the signed sum Σ_{o ⊆ A^{-1}o} i^{Q(A^{-1}o)} e^{−2ih|A^{-1}o|} (1−e^{4ih})^{|o|}(1+e^{4ih})^{|A^{-1}o|−|o|} must collapse from 2^{0.58n} terms to O(1) (relative to 2^{-L} normalisation), uniformly in t, at generic h. One Weyl step converts the original Gauss sum into a constrained-gas Gauss sum of the same difficulty. A second step needs the constraint o ⊆ A^{-1}o linearized (e.g. by summing over an auxiliary indicator with its own Fourier expansion, which reintroduces a full Gauss sum).
**Verdict on the Weyl route.** It yields (i) an exact identity, (ii) an exact combinatorial description of the h = 0 and π/4 values, (iii) a precise sign-problem formulation. It does not reduce the difficulty: van der Corput moves the cancellation, it does not create it.

## Disordered self-dual KIM: everything becomes clean RMT (2026-12-08, `code/dis.c`)
Fields h_j i.i.d. uniform on [0, 2π), static in time (the Bertini–Kos–Prosen SFF setting).
| L | t | E|⟨0|U^t|0⟩|²·2^L | E σ | −log₂(Eσ)/L |
|---|---|---|---|---|
| 10 | 10 | 2.77 | .338 | .156 |
| 10 | 20 | 2.05 | .340 | .156 |
| 12 | 12 | 2.23 | .245 | .169 |
| 12 | 24 | 2.00 | .241 | .171 |
| 14 | 14 | 2.73 | .174 | .180 |
| 16 | 16 | 2.03 | .122 | .190 |
- **Second moment of the echo = 2·2^{-L}**, the COE value (the self-dual KIM is time-reversal symmetric), independent of t ≥ L and of L. Disorder removes all revivals: no π/4 arithmetic, no L ≡ 0 (mod 4) dips.
- **Worst-case FUP exponent rises monotonically** (.156 → .190 by L = 16, toward the Haar ~ .2–.25), with no dips.
**Why this is the right first theorem target.** Averaging over one random field per site turns the field phases into column-magnetization constraints: E Π_j e^{ih_j(M_j(σ)−M_j(σ′))} = Π_j 1[M_j(σ) = M_j(σ′)]. That is exactly the mechanism behind Bertini–Kos–Prosen's rigorous RMT form factor. The sign problem of the uniform model is replaced by a *combinatorial matching problem* (pairs of histories with equal column magnetizations), which is the standard entry point for diagram/pairing (Wick-type) arguments.
**Program "strong ETH for almost every disorder realization":**
 (1) Second moment: prove E|⟨s′|U^t|s⟩|² = (2 + o(1))2^{−L} for t ≥ L (extend BKP's fixed-t dual-transfer argument past the wrap, using that only the two "pairing" sectors, identity and time reversal, survive).
 (2) Higher moments E Tr(G^k) for k ~ L (G = 1_X U^{-t} P_X U^t 1_X): dominated by non-crossing pairings ⇒ ‖G‖ ≤ C 2^{−2βL} with high probability.
 (3) Union bound over the 2^{O(L)} relevant sets ⇒ the FUP for a.e. realization, hence (via quasi-factorization and Stage II) eigenstate statements for a.e. disorder.
The randomness is only L real parameters for a 2^L-dimensional problem, so step (2) is the crux: whether L random phases give enough independence to control k ~ L moments. This is still hard, but it is a *probabilistic combinatorics* problem with a clear precedent (the BKP SFF proof), not a sign problem.

## Step 1 (disorder second moment past the wrap): it does not reduce to Bertini–Kos–Prosen (2026-12-08)
After averaging the static fields, E|⟨s′|U^t|s⟩|² factorizes only along **space**: a product of L column operators T_t (two replicas of a time column of length t, dimension 4^t) with the column-magnetization constraint. BKP's rigorous regime is **fixed t, L → ∞** (powers of a fixed matrix ⇒ leading-eigenvalue/pairing count). Past the wrap we need **fixed or comparable L with t → ∞**: a fixed power of a growing matrix. Writing the constraint back as an integral over column fields θ_j reproduces E_θ of the folded U_θ ⊗ Ū_θ along time, whose spectrum is unimodular, i.e. eigenstate data again. Static disorder is *not* self-dual (it becomes time-random in the dual), so space ↔ time cannot be swapped either.
**So the clean numerics (E|echo|²·2^L → 2, COE) express an averaged eigenvector statement**: E[Σ_n |⟨n|0⟩|⁴] ≈ 2·2^{-L} at Heisenberg time ("averaged QUE for random static fields"). That is genuinely easier than the uniform case (randomness available), but it is still an eigenvector statement. Natural tools would be random-matrix-style (resolvent/local-law or Dyson-type flows in the L field parameters), which are not developed for structured unitaries with only L random parameters.
**Status of the wall, end of this round.** Exact reformulations: post-wrap no-revival = eigenstate plateau = restricted Gauss sums = constrained-gas sign problem. Disorder removes the sign problem in favour of a matching problem, but past the wrap the matching problem is again eigenvector-level. No mechanism yet crosses it.

## gkc round on the post-wrap core (2026-12-08)
1. **Parametric eigenvector flow (fields as "times").** For U = K·e^{−iΣh_jZ_j}·(Ising), ∂_{h_j}U = U(−iZ_j), so dθ_n/dh_j = −⟨n|Z_j|n⟩ and eigenvectors move via off-diagonal ⟨m|Z_j|n⟩/(e^{iθ_n} − e^{iθ_m}): a Pechukas–Yukawa gas. **Killed:** the gas closes only on all D² matrix elements, and its ergodicity is equivalent to the RMT statistics we want. Bourgade–Yau-type eigenvector moment flows need Brownian (isotropic) matrix increments; here the increments are L fixed local directions Z_j.
2. **Finite order of Clifford QCAs vs infinite order at generic h.** π/4 revivals come from U_c having finite order on the ring. **Killed:** "infinite order" is qualitative. Quantitative non-recurrence of a unitary at times ~ L is again a spectral (eigenphase) statement.
3. **Operator entanglement of U^t.** DU circuits saturate operator entanglement past the wrap. **Killed:** maximal operator entanglement is compatible with ‖1_X U^t 1_X‖ = 1 (e.g. permutation-like maps sending X into X).
4. **Magic (non-stabilizerness) growth of U^t.** Revivals at π/4 have zero magic. **Killed as a mechanism:** magic gives no upper bound on restricted norms; large magic is compatible with revivals on a subspace.
5. **Average over a uniform field h ∈ [0, 2π) (Parseval).** ∫|⟨0|U_h^t|0⟩|² dh/2π = 2^{−Lt}Σ_m |G_m|², the second moment of restricted Gauss sums with one *global* magnetization constraint. **Not a crossing:** past the wrap it equals an h-averaged eigenphase-pair sum (no factorization in t or L). It would yield only "for almost every h" statements, and still at eigenvector level.
**Constraint logged (strongest form so far).** Every route tested reduces the post-wrap regime to Heisenberg-time eigenvector information. Currently crossings of that wall exist only where there is isotropic randomness (Wigner/Wigner-type; Erdős et al.; Sugimoto–Henheik–Riabov–Erdős with L-body random interactions). For a deterministic local circuit, or for one with only O(L) random parameters, **no known mechanism crosses it**. A proof of strong ETH here would need a new cancellation principle for structured unitaries at times between L and 2^L.
