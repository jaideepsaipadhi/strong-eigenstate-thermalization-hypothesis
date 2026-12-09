# Strong ETH for the self-dual kicked Ising model: status (2026-12-09)

Model: τ_h = Floquet step of the self-dual KIM (J = b = π/4, longitudinal field h). Target: every momentum eigenstate is thermal (infinite temperature) for every local observable, as L → ∞.

## Proved (rigorous)
| result | where |
|---|---|
| Every eigenvector: |⟨Z⟩| ≤ √((1+κ)/(3+κ)), κ = |cos2h| | notes/norm_ergodic_route.md |
| Unconditional weak ETH: fraction with |⟨Z⟩| > δ ≤ 1/(Tδ²), T < L/2 | norm_ergodic_route.md |
| Edge lemma, edge parity rule (m₂ = 1/T), light-cone anticommutation, F(1), F(2) = cos4h, F(3) = 2sin⁴2h − 1 | norm_ergodic_route.md |
| Clifford point = F₂ cellular automaton; Chebyshev doubling lemma | norm_ergodic_route.md |
| **Exact strong ETH, rate L^{−1/2}, all h: X₀, Z₀Z₁, Y₀Y₁** (anticommuting light-cone rays) | lightcone_strong_eth.tex (princeanand099) |
| TI-invariant states: |ω(Z₀)| ≤ 1/2 (sharp at h = 0); ≤ ½√((1+|sin h|)/(1+3|sin h|)) | lightcone_strong_eth.tex, rank1 branch |
| h = π/4: ω(Z₀) = 0 (Cantor set), strong ETH for q(σ) = 1 strings; TI scar ⟨X₀X₁⟩ = −1/4 | lightcone_strong_eth.tex |
| Scars: h = 0 (⟨Z⟩ = 1/2), h = π/2 (⟨Z⟩ = 1/4); so sin2h·cos2h ≠ 0 is necessary | rank1 branch |
| Universal (free) comparison model uniquely ergodic (Chatterji–Ruane RD + Abadie–Dykema) | norm_ergodic_route.md |
| Lemma H (edge channels O(√n)), Lemma I (single-string orthogonality) | norm_ergodic_route.md |
| Lemma K: Φ(A_{≥1}) = A_{≥1} ∨ ⟨Z₀, Z₋₁X₀, Z₋₁Y₀⟩ (one qubit per light-cone step, h-independent) | norm_ergodic_route.md |
| Glider = non-central tail element of the light-cone filtration Φ^t(A_{≤0}); glider field commutes, τ-covariant | norm_ergodic_route.md |
| **Exact frame recursion:** gliders = fixed points of (r_X, r_Y) ↦ Rot_{2h}(Wr_YW*, A Wr_XW*) | norm_ergodic_route.md |

## Certified numerically (h = 1.1)
- All eigenvectors (time-only bootstrap): |⟨Z⟩| ≤ .518 (11 sites). Exact worst eigenvector at L = 12: .254.
- Momentum eigenstates (τ+σ bootstrap + exact zeros): |⟨Z⟩| ≤ .2747 (7 sites); collaborator's 5-site reflection-symmetric value .310. Exact worst momentum eigenstate: .133 at L = 10.

## Ruled out
Factorizing cluster expansion; small free cumulants; sign-definite cumulants; near-Clifford perturbation beyond d ~ 1/ε; disorder spectral gap; selection rule; alternating-sign cancellation; edge transfer; weak containment in the free model; frozen-core/evolved-seed recursions; effective q(h); Gaussian (mixed-q) reference; local Majorana generators of the left channel (none: no solitons).

## Killed today (glider programme)
Literal cocycle reduction (frame not affiliated with abelian glider algebra); noncommutative Anzai skew product (gliders entangled leftward, Q_k only contractions, so no fibre structure); mixed Z/Y anticommuting families (single orbit, cliques ≤ 2); usc/analyticity in h; light-cone symbolic dynamics (Φ^t(Z₀) commute, but the joint spectrum is the full shift, one- and two-sided); spectral "many lines" criterion (K exact Re-zero directions through the origin would give |m| ≤ K^{−1/2}, but Z₀ has exactly two: the light cones).
**Constraints:** (i) methods must be intrinsically one-sided (gliders act on everything to their left); (ii) all light-cone combinatorics of Z₀ is abelian and unconstrained, so the obstruction lives in the **cone interior**, in operator norm.

## The wall (final form)
Single-site strong ETH for Z at generic h ⟺ no nonzero fixed point of the twisted-rotation operator
  (r_X, r_Y) ↦ (s·Wr_YW* + c·A Wr_XW*, c·Wr_YW* − s·A Wr_XW*),  s = sin2h, c = cos2h, A = −Z₋₃σ₋₂,
in the invariant GNS weak closure (equivalently, the weak tail of Φ^t(A_{≤0}) is central). Multi-site observables need the same input plus an induction on support.

## Update 2026-12-09 (route 2; details in norm_ergodic_route.md R2.1–R2.30)

**New unconditional results.**
| Result | Where |
|---|---|
| Glider orthogonality Q₋T(Q₋) = 0 ⇒ \|ω(Z₀)\| ≤ ½ for all h, sharp | R (glider orthogonality); collaborator f2d927c |
| Glider central in π(B₊)''; chiral reduction: every chiral observable has a central glider | R2 centrality, chiral reduction thm |
| Nearest-neighbour sector reduces to a = ω(X₀Y₁), b = ω(Y₀X₁); \|a\|, \|b\| ≤ (2/π)\|sin h\| (rotated path families, T1) | R2 two-site thm, T1 |
| X₀X₁ = chiral–tag correlator ω(R_hW) | R2.18 |
| Stage I: measured Ỹ-entropy ≥ ½log₂(2/(1+\|cos2h\|)) (+ ½s(ω\|_C), collaborator) | R2.4; aa09b9c |
| Z-glider process = integral of the Ỹ-process; \|z\|² ≤ Fejér mean of alternating Ỹ-block products | R2.10 |
| Lemma U: no glider fluctuation ⇒ ω(Z₀) = 0 | R2.12 |
| Theorem L′: factor states, ⟨Q₋T^kQ₊⟩ = z² (two-point leg independence) | R2.17 |
| Collaborator: rotated Kramers–Wannier Ψ_h (tag-free on even sector); glider variance ω(Q₋²) < ½ for sin2h ≠ 0; no local chiral eigenoperators; new ray YIZ/ZIY; edge spectra nested | aa09b9c, 098a62b, 204b8d3 |

**Linear wall at width ≤ 3.**
- 24 free directions unconditionally.
- 17 under (E) on both legs.
- 5 under (E) plus leg factorization: XIY, YIX, XXX, XYX, XZX (the apex family).

**The wall, current form.**
- (E): for a factor invariant state, the Cesàro mean of the light-cone Z-field F(k, m) = Φ^kΦ₊^m(Z₀) along a light-cone line has no fluctuation. Equivalently, there is no non-scalar Φ-invariant glider vector.
- Any proof must use the in-cone non-commutativity of F (the anti-chiral tag) quantitatively. Arguments confined to the chiral chain cannot reach Z̃-strings (R2.29). Soft ergodic theory, self-duality, interior-ray ergodicity (Ampelogiannis–Doyon) and tracial gaps are all ruled out.
- The closest classical templates are Host–Maass–Martínez and Pivato (linear CA). The quantum transplant needs a non-algebraic rigidity statement that does not yet exist.

## Update 2026-12-09 (evening): strong ETH is FALSE at every h in its literal form — exact dimer scar (R2.53)

**Theorem.** With k = e^{−iπ/4X}, F = e^{−ihZ}, D = e^{−iπ/4ZZ}: the product-of-dimers state Ψ_h = ⊗_m D†(|−⟩ ⊗ F†|−⟩)_{(2m,2m+1)} satisfies U_h²Ψ_h = cΨ_h for every h and every even L (and on the infinite chain). Proof: two-site identity D(k⊗k)D ∝ SWAP·e^{iπ/4XX}(k⊗k); machine-checked to 10⁻¹⁵ (code/exact_dimer_scar_all_h.py).
- ⟨X_{2m}X_{2m+1}⟩ = cos 2h, |⟨X_{2m}Y_{2m+1}⟩| = |sin 2h| in Ψ_h.
- ω_h = ¼(ψ + ψ∘T + ψ∘τ + ψ∘Tτ) is a non-tracial (T,τ_h)-invariant state for every h: ω_h(X₀X₁) = ½cos 2h, |ω_h(X₀Y₁)| = ¼|sin 2h|.
- Exact area-law joint eigenvectors on every even ring with ⟨X₀X₁⟩ → ½cos 2h (seen numerically as an isolated outlier up to L = 16).
- Unique ergodicity, (E)/(E_gen), "trivial chiral tail" and the countable exceptional set are all false as general statements. Everything unconditional above (rays, bounds, reductions as implications) stands, and ω_h satisfies all of it.
- Open now: strong ETH for Z₀ specifically; odd-L / non-degenerate-eigenvector versions; classification of scars.

**Disproof written up:** notes/dimer_scar_disproof.tex (+ .pdf), verified by code/verify_dimer_scar_disproof.py. On every even ring L >= 4 some joint (U_h, T)-eigenvector has |<X0X1>| >= (1/2)|cos 2h| and some has |<X0Y1>| >= (1/4)|sin 2h| (rigorous, all h).
**Refined conjecture (RC):** for h not in (pi/4)Z the invariant states are exactly (1-p) tr + p omega_h. Evidence: single 4-dim multiplet closed under T, U, R, Sigma; unique among dressed-frame product states; index eigenspace minus multiplet thermal at L = 12, 14; no area-law non-degenerate eigenvectors at L = 12. RC <=> Phi ergodic in every extremal invariant state other than omega_h (R2.33, R2.44, R2.56).
