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
