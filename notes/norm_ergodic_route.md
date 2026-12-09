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
