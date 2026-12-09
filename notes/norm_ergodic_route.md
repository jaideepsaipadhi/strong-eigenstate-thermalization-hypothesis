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
