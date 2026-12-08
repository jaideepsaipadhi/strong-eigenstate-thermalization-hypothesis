# Light-cone filtration: a quantum substitute for leafwise measures (2026-12-08)

Setting: τ = τ_h = D_h ∘ α_0 (range 1, maximal butterfly velocity 1 both ways: dual-unitary), T = right shift.
Write 𝔅 = A_{[0,∞)} (right half-line algebra), and set β := τ^{-1} ∘ T.

**Lemma 1 (one-sided spreading; proved).** τ^{-1} maps A_{[a,b]} into A_{[a-1,b+1]} and T maps it to A_{[a+1,b+1]}, so
β(A_{[a,b]}) ⊆ A_{[a,b+2]}. Hence β(𝔅) ⊆ 𝔅 for every h.

**Lemma 2 (one qubit per step; standard GNVW argument).** β is a QCA with GNVW index 2 (ind τ = 1, ind T = 2). Since β has finite range,
β(𝔅) ⊇ A_{[R,∞)} for some R, so β(𝔅) = D ⊗ A_{[R,∞)} with D ⊆ A_{[0,R)} a subfactor. The relative commutant
C_0 := 𝔅 ∩ β(𝔅)' is a type I factor with dim C_0 = 2² (index 2), i.e. C_0 ≅ M_2.
Check at h = 0, symplectically: β = u·M^{-1} = u[[s+1,1],[s,1]], and det of the image generators = u², so the quotient is 2-dimensional over F_2.

**Definition (light-cone chain).** C_n := β^n(C_0). The C_n commute pairwise (C_m commutes with β^{m+1}(𝔅) ∋ C_n for n > m), and they are M_2 factors.
So C_0 ∨ … ∨ C_{N-1} ≅ M_{2^N}, and 𝔅 = (C_0 ∨ … ∨ C_{N-1}) ⊗ β^N(𝔅). Define the tail 𝔗 := ∩_N β^N(𝔅).

**Directional entropy.** If ω is TI and τ-invariant, then ω∘β = ω, so ω restricted to ⊗_n C_n is a shift-invariant state on a new qubit chain.
Define h_β(ω) := lim_N (1/N) S(ω|_{C_0 ∨ … ∨ C_{N-1}}) ∈ [0, log 2] (the limit exists by subadditivity). Mirror version: β' := τ ∘ T, which spreads only leftwards.

**Consistency checks.**
- h = 0: β fixes the right-movers R_j (gliders), so R_j ∈ 𝔗 and the tail is nontrivial. Chiral positive-entropy states can hide their entropy in the tail with h_β = 0, which matches the known failure of rigidity at h = 0.
- h ∉ E (the collaborator's fixed-field theorem): there are no finite-range gliders, which is consistent with a trivial tail.
- π/4: ω̄ has zero entropy, so nothing is violated.

**Program (the quantum EKL scheme).**
- (P1) *Tail triviality.* For h outside a countable set, 𝔗 = ℂ (no quasi-local gliders). Then 𝔅 = ⊗_n C_n.
- (P2) *Maximal directional entropy ⇒ tracial (proved given P1).* If 𝔅 = ⊗C_n and h_β(ω) = log 2, then ω|_𝔅 has maximal mean entropy, so it is tracial on ⊗C_n = 𝔅, and by TI ω = ω_∞.
- (P3) *Entropy is carried by the light cones.* s(ω) ≤ ½(h_β(ω) + h_{β'}(ω)) (expected from S(ω|_{[0,2N+R)}) ≤ S(C-part) + S(rest)). So s > 0 ⇒ some directional entropy is > 0.
- (P4) *Rigidity, the real step.* With h generic, h_β(ω) > 0 ⇒ h_β(ω) = log 2, using invariance under the commuting element T (which acts on the C-chain non-trivially) and the non-Clifford rotation D_h. This must fail at π/4 (char-2 pathologies), so it needs an ε-dependent input.

Stage II = P1 + P3 + P4 (P2 is done). P4 is now a statement about shift-invariant states on a qubit chain carrying a second commuting automorphism.
