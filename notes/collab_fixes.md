# Fixes for the four open proofreading items (ready to insert)

Written 2026-12-09. Each item gives the text to insert or replace in the collaborator's notes.

## 1. edge_compression_and_dyadic_closure.md, Theorem 2(1): ‖M_n(h)‖ = 1 for every n (general proof)

*Replace the "direct SVD verification" sentence with the following.*

Let A₁ := Y₋₁Z₀. Then A₁ ∈ L₁^anti(h):
- it anticommutes with X₀ and Y₀;
- it commutes with C₀ = Alg(Z₋₁X₀, Z₋₁Y₀, Z₀), since in each case the anticommuting pairs cancel.

Its image Φ₋(A₁) = Φ₋(Y₋₁)Φ₋(Z₀) = (−Z₋₂)(−Z₋₂B₋₁(h)Z₀) = B₋₁(h)Z₀ also lies in A_{[−1,0]} and in L₁^anti(h). It anticommutes with X₀ and Y₀, and it commutes with C₀ because B₋₁ anticommutes with Z₋₁ and Z₀ anticommutes with X₀ and Y₀.

Since Φ₋(L_k^anti) ⊆ L_{k+1}^anti (Theorem 1(1)), the element A_n := Φ₋^{n−1}(A₁) lies in L_n^anti(h), and so does Φ₋(A_n) = Φ₋^{n−1}(B₋₁Z₀). Hence M_n(h)(A_n) = Φ₋(A_n), with no partial-trace loss. Since Φ₋ is an HS isometry, ‖M_n(h)(A_n)‖₂ = ‖A_n‖₂, so ‖M_n(h)‖_{HS→HS} = 1 for every n ≥ 1 and every h. ∎

## 2. rotated_kw_reduction_and_glider_variance_bounds.tex, proof of Theorem (glider variance), part (2)

*Insert after "Every ergodic component ν̃ of (s̃_k) has |E_ν̃[s̃₁]| = m(ν)".*

Justification. If m(ν) > 0, the skew product (Ω_Y × {±1}, σ̃, ν × Unif) is not ergodic. If it were, Birkhoff's theorem would give N⁻¹Σ_{k≤N} s̃_k → E[s̃₁] = 0 almost surely, since η is uniform and independent of y. But N⁻¹Σ s̃_k = η·N⁻¹Σ s_k → η·G_Y(y), and |G_Y| = m(ν) > 0 almost surely. On each ergodic component ν̃ the Cesàro limit η·G_Y is almost surely constant (an invariant function), so it equals E_ν̃[s̃₁], whose modulus is m(ν).

## 3. Same note, add after Table "Unconditional analytical glider-norm…"

*Remark.* For |ω(Z₀)|, the bound max(⅓, β(h)/2) improves on earlier bounds only near h = π/8 and h = π/4 (mod π/2). Elsewhere it is weaker than:
- the rank-one bound ½√((1+|sin h|)/(1+3|sin h|)) (0.359 at h = 1.1);
- the certified W=8/9 bounds (≤ 0.2499 on [0.899, 1.337]).

The new content of the theorem is the unconditional bound ω(Q₋²) < ½ on the glider second moment. By the no-fluctuation lemma (ω(Z₀)² ≤ ω(Q₋²), with ω(Z₀) = 0 whenever Q₋Ω ∈ ℂΩ), this is the quantity that controls ω(Z₀).

## 4. Same note: the clause "in particular every pure injective TI MPS of arbitrary bond dimension"

**This does not follow as written, and I could not supply a proof.**
- Φ-ergodicity of ω|_C asks for N⁻¹Σ_t ω(A·Φ^t(B)) → ω(A)ω(B) for chiral A, B.
- Φ^t(B) stays pinned at site 0: Φ(A_{[a,b]}) ⊆ A_{[a−2,b]}. So A and Φ^t(B) never separate in space, and the exponential spatial clustering of an injective MPS does not apply.
- In fact, Φ-ergodicity of ω|_C for a general invariant state is exactly the open statement (E), so the MPS case would need an MPS-specific argument, for instance via the transfer matrix of ω evaluated on Φ^t-images. No such argument is given.

*Suggested replacement* (abstract l.36, theorem l.100, proof l.126): "in particular every (T,τ_h)-invariant state whose chiral restriction is Φ-mixing". The χ = 2 MPS case is covered separately in clifford_phase_portrait_and_mps_rigidity.tex.
