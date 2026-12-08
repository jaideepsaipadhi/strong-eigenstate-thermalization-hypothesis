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

## P3: what is proved (2026-12-08)
Fix the window W_N = [0, K) with K = R + 2N, and set 𝒞_N := C_0 ∨ … ∨ C_{N-1} (N qubits).

**Lemma 3 (window splitting).** 𝒞_N ⊆ A_{W_N}, and A_{W_N} = 𝒞_N ⊗ 𝒟_N with 𝒟_N := β^N(𝔅) ∩ A_{W_N} ≅ M_{2^{N+R}}.
*Proof.* C_n ⊆ β^n(A_{[0,R)}) ⊆ A_{[0,R+2n)} by Lemma 1, so 𝒞_N ⊆ A_{W_N}. Since 𝔅 = 𝒞_N ⊗ β^N(𝔅) with 𝒞_N a finite type I factor, the subalgebra A_{W_N} ⊇ 𝒞_N splits as 𝒞_N ⊗ (A_{W_N} ∩ 𝒞_N') = 𝒞_N ⊗ (A_{W_N} ∩ β^N(𝔅)). Counting dimensions gives 2^K = 2^N · 2^{N+R}. ∎

**Theorem P3' (proved).** For every TI, τ-invariant ω,
  2 s(ω) ≤ h_β(ω) + δ_β(ω),  where δ_β(ω) := limsup_N (1/N) S(ω|_{𝒟_N}) ∈ [0, log 2].
*Proof.* Subadditivity gives S(ω|A_{W_N}) ≤ S(ω|𝒞_N) + S(ω|𝒟_N). The left side is (2N+R)s + o(N) and the first term is N h_β + o(N). Divide by N. ∎

**Corollary (proved, unconditional).** h_β(ω) ≥ 2s(ω) − log 2, and the same holds for the mirror filtration. So every invariant state with s > ½ log 2 has positive directional entropy along both light cones.

**What remains of P3.** To show δ_β ≤ h_{β^{-1}}, i.e. that 𝒟_N (β^N-images of the half-line that still fit in the window) is, up to O(R) qubits, a block of the mirror chain C'_m = β^{-m}(C'_0). At h = 0 this is exact: the 𝒞-chain consists of left-movers (β moves them by 2), while 𝒟_N is the right-mover content, which β fixes. Obstacle: the crude support bounds only show that 𝒞_{N_1} and 𝒞'_{N_2} commute when N_1 + N_2 ≤ N, which is half of what is needed. Closing it needs a localization statement for C_n (C_n sits near site 2n rather than spreading over all of [0, 2n]). For DU circuits that is plausible because the C_n are left-movers dressed by D_h. δ_β is also exactly where tail/glider entropy lives (at h = 0, δ_β = entropy of the right-mover chain), which ties P3 to P1.

## Localization lemma: false in the support sense (2026-12-08, `code/loc.py`)
I computed C_0 exactly. R = 2: β(A_{[0,∞)}) ⊇ A_{[2,∞)}, and the commutant of β(𝔅) inside A_{[0,2)} has dimension 4 (= M_2, which confirms Lemma 2). I then evolved a traceless element x ∈ C_0 to β^n(x) and measured the operator weight per site (the fraction of Pauli weight that is non-identity at site j):
- h = 0.7: n=1: .94 .94 1.00 .96; n=3: .94 .94 .91 .97 .96 .97 1.00 .96; n=4: .94 .94 .97 .93 .95 .93 .24 .22 1.00 .96.
- h = 0: n=3: .99 on every site of [0, 8) except the last (0.77).
So C_n is spread over the whole window [0, 2n+2), **even at h = 0**. At h = 0 the reason is free-fermion structure: the light-cone chain factors are Jordan–Wigner Majoranas, i.e. left-movers carrying Z-strings back to the edge. "C_n sits near site 2n" is therefore false. It holds only modulo strings.
Consequence for P3: the missing inequality δ_β ≤ h_{β^{-1}} cannot come from support bounds. It needs either (a) an algebraic commutation argument between the β- and β^{-1}-chains that does not use supports, or (b) the space–time self-duality of the KIM (it swaps the two light-cone filtrations), turned into an entropy identity.

## The two light-cone chains commute exactly on a triangle (2026-12-08, `code/comm.py`)
Window [0, K) with K = 2 + 2N. C_n = β^n(C_0) and C'_m = β^{-m}(C'_0), where C'_0 = A_{(-∞,K)} ∩ β^{-1}(A_{(-∞,K)})' (both M_2, computed exactly).
**Proved:** [C_n, C'_m] = 0 whenever n + m < N. *Proof.* [β^n c, β^{-m} c'] = β^n[c, β^{-(n+m)} c']. c commutes with β(𝔅), and β^{-(n+m)}c' ∈ β(𝔅) iff β^{-(n+m+1)}c' ∈ A_{[0,∞)}, which holds iff n+m+1 ≤ N (β^{-1} keeps the right edge and moves the left edge by 2). ∎
**Numerics (N = 3, h = 0 and h = 0.7):** ‖[C_n, C'_m]‖ ≤ 6·10⁻¹⁴ for every n+m < N, and ≈ 30 (i.e. O(1)) for every n+m ≥ N, at both fields.
So the triangle is sharp, even at h = 0. The two chains are not complementary blocks of the window: they behave like the two null boundaries of a causal diamond, and they stop commuting once they "meet". P3 as stated (δ_β ≤ h_{β^{-1}}) therefore cannot come from a tensor decomposition into the two chains. The correct geometric object is the space-time diamond: a window at time 0 versus the two null edges. What survives unconditionally is 2s ≤ h_β + δ_β, hence h_β ≥ 2s − log 2.

## P3 PROVED with the correct mirror γ = τ^{-1} T^{-1} (2026-12-08, `code/comm2.py`)
The mirror filtration must also point into the **past**: γ := τ^{-1}∘T^{-1}, not β^{-1} = T^{-1}∘τ (which points into the future, and that is why its chain only commuted with the β-chain on a triangle). γ maps A_{[a,b]} into A_{[a-2,b]}, so it preserves left half-lines A_{(-∞,K)}. Its relative commutant C^γ_0 ⊆ A_{[K-R,K)} is M_2, and C^γ_m := γ^m(C^γ_0). TI + τ-invariance gives ω∘γ = ω, so h_γ(ω) is defined exactly like h_β.

**Lemma 4 (the two past light-cone chains commute).** For K = R + 2N and all n, m < N: [C_n, C^γ_m] = 0.
*Proof.* β^n = τ^{-n}T^n and γ^m = τ^{-m}T^{-m}, since τ and T commute. Say n ≥ m and apply the automorphism τ^m:
τ^m[β^n c, γ^m c'] = [τ^{-(n-m)}T^n c, T^{-m} c'].
Here T^n c ⊆ A_{[n,n+R)}, so τ^{-(n-m)}T^n c ⊆ A_{[m, 2n-m+R)}, while T^{-m}c' ⊆ A_{[K-R-m, K-m)}. These supports are disjoint iff 2n + 2R ≤ K = R + 2N, i.e. n ≤ N − R/2 = N − 1. The case m ≥ n is symmetric. ∎
Numerics agree: ‖[C_n, C^γ_m]‖ ≤ 2·10⁻¹⁴ for all n, m < 3 at h = 0 and h = 0.7.
(Geometry: the two chains are the two legs of the past causal triangle under the window. Dual-unitarity makes that triangle a unitary from its legs to its top.)

**Theorem P3 (proved).** For every TI, τ_h-invariant state ω and every h:
  s(ω) ≤ ½ (h_β(ω) + h_γ(ω)).
*Proof.* 𝒞_N = ∨_{n<N} C_n ⊆ A_{[0,R+2N)} and 𝒞^γ_N = ∨_{m<N} C^γ_m ⊆ A_{[0,K)} (because K − R − 2m ≥ 0). These are commuting M_{2^N} factors (Lemma 4), so A_{[0,K)} = 𝒞_N ⊗ 𝒞^γ_N ⊗ ℛ with ℛ ≅ M_{2^R}. Subadditivity gives (2N+R)s + o(N) ≤ N h_β + N h_γ + R log 2 + o(N). Divide by N. ∎
**Corollary.** s(ω) > 0 ⇒ h_β(ω) > 0 or h_γ(ω) > 0: positive entropy is always carried by a light-cone chain. (Supersedes the β^{-1} formulation and the h_β ≥ 2s − log 2 corollary.)
Note: P3 holds for all h, including h = 0. There the tail of the β-filtration is nontrivial, but h_β, h_γ are defined on the chains themselves, so nothing breaks. The tail matters only in P2 (generation).

## P1: reduction to edge channels (2026-12-08, `code/edge.py`)
P2 needs the light-cone chain to *generate* the half-line: ∪_N 𝒞_N dense in 𝔅 = A_{[0,∞)}. Since 𝒞_N = 𝔅 ∩ β^N(𝔅)', this is the statement that β^N(𝔅) asymptotically commutes with each local x ∈ A_{[0,L)}. β preserves left edges, so what matters is how much of β^N(y) stays on the left boundary region [0,L).
**Edge channel.** E_W(x) := Φ_W(β(x)) on A_{[0,W)}, where Φ_W is the normalized partial trace over sites ≥ W. It is unital and completely positive, so its spectrum lies in the closed unit disc, and 1 is an eigenvalue (on the identity). This is the dual-unitary "light-cone channel" (Bertini–Kos–Prosen), and essentially the collaborator's E_W(h).
**Numerics, second-largest |eigenvalue| of E_W:**
| h | W=1 | W=2 | W=3 | W=4 |
|---|---|---|---|---|
| 0 | 0 | 1.000 | 1.000 | 1.000 |  (gliders)
| 0.3 | 0 | 0.825 | 0.825 | 0.917 |
| 0.7 | 0 | 0.170 | 0.170 | 0.417 |
| π/4 | 0 | 0 | 0 | 0 |  (nilpotent)
| 1.1 | 0 | 0.589 | 0.589 | 0.589 |
**Proposition (edge mixing off a countable set; proof sketch, rigorous modulo writing).** For each W, the set of h at which E_W(h) has a unimodular eigenvalue on the traceless operators is finite.
*Proof.* Let P_W(z, λ) be the characteristic polynomial of E_W(h) restricted to traceless operators, with z = e^{2ih} (the entries are polynomials in z^{±1}). Its zero set is an algebraic curve. Suppose some branch λ(z) had |λ| = 1 on an arc of |z| = 1. The real-analytic function |λ|² − 1 vanishes on that arc, so it vanishes along the analytic continuation around the whole circle. That continuation reaches z = e^{iπ/2}, where E_W is nilpotent and every eigenvalue is 0. Contradiction. So each branch meets the torus |z| = |λ| = 1 in finitely many points. ∎
Hence, for h outside the countable set E' = ∪_W {bad h}, every edge channel is mixing: E_W^N → (projection onto ℂ·1) exponentially fast, for each fixed W.
**Gaps left in P1.**
(a) *Edge factorization:* a norm estimate showing that ‖[x, β^N y]‖ for x ∈ A_{[0,L)} and ‖y‖ ≤ 1 is controlled by E_{W(L)}^N. The subtlety is that β(p ⊗ q), with p on [0,W) and q on [W,∞), leaks into [W, W+2).
(b) The rates are *not* uniform in W (0.825 → 0.917 at h = 0.3). That is harmless for P1, since each x has fixed L, but it will matter for P4.

## CORRECTION: P1/P2 are false as stated. The β-chain does not generate the half-line (2026-12-08)
`code/dist2.py`: window K = 8 (N = 3), h = 0.7. For every single-site Pauli X_a, Z_a (a = 0…7), the trace-preserving conditional expectation onto 𝒞_N is **0**, so ‖x − E(x)‖ = 1 and dist(x, 𝒞_N) ≥ ½. It is the same at h = 0. `code/maj.py`: the norm majorant of the right-edge coefficients of β^{-k}(P) has spectral radius exactly 1 for k = 1..4 at h = 0.3, 0.7, 1.1, so the edge content never decays in operator norm (the dual-unitary front never broadens). The edge-channel gap (P1 section) controls only the *identity component*, i.e. Hilbert–Schmidt quantities, not operator norm.
**Meaning.** The light-cone chain 𝒞^β consists of string-dressed "left-mover" degrees of freedom (Majorana-like at h = 0). Local operators are built from *both* chains: by Lemma 4, A_{[0,K)} = 𝒞^β_N ⊗ 𝒞^γ_N ⊗ ℛ with ℛ ≅ M_4. So ∪𝒞^β_N is never dense in A_{[0,∞)}, for any h. P2 ("h_β = log 2 ⇒ ω = ω_∞") is **false as stated**: a state can be maximally mixed on the β-chain while being correlated with, or non-tracial on, the γ-chain.
**Repaired endgame.** By Lemma 4 and subadditivity, (2N+R)s = N h_β + N h_γ − I_N + O(1), where I_N is the mutual information between the two leg blocks 𝒞^β_N and 𝒞^γ_N. Hence
  s(ω) = ½(h_β + h_γ) − ι(ω),  ι(ω) := lim I_N / (2N) ≥ 0,
and ω = ω_∞ ⇔ s = log 2 ⇔ h_β = h_γ = log 2 and ι = 0.
So Stage II now needs **P4** (positive directional entropy ⇒ maximal) together with **P5** (the two past legs are asymptotically independent in any invariant state with maximal directional entropies: ι = 0). P3 stands.

## P4 attack, gkc (2026-12-08)
Target: generic h, TI τ_h-invariant ω, h_β(ω) > 0 ⇒ h_β(ω) = log 2.
- **Idea A: use T as the second element acting on the β-chain (EKL / Rudolph style).** T commutes with β and maps 𝔅 into T𝔅 = A_{[1,∞)} ⊂ 𝔅. But T does not preserve the β-chain: `code/tact.py` (h = 0.7, N = 3) shows that T^j(C_0) has only a partial HS fraction (0.98 / 0.17 / 0.07 for three basis elements, dropping to 0.17 / 0.03 / 0.01 for j ≥ 3) inside 𝒞_N. So T is not an endomorphism of the leg, and there is no "second expanding map on the same leaf". **Killed as a direct transplant.**
- **Idea B: Rudolph/EKL via an irrational ratio of expansions.** Every element g = τ^{-n}T^a (a ≥ n) that preserves 𝔅 has GNVW index 2^{a} (index τ = 1, index T = 2). The expansion rates are integral (log-ratios rational), like ×2 and ×4 rather than ×2 and ×3. Classically that is exactly the regime where rigidity fails (Ledrappier / Einsiedler, and our π/4 counterexample). **Killed:** the "irrationality" that rigidity needs cannot come from the index. It has to come from h being non-Clifford, i.e. from the *non-algebraic* nature of D_h.
- **Constraint (the honest one).** The classical analogue of P4 is measure rigidity for a shift together with a commuting *non-algebraic* reversible cellular automaton, assuming positive entropy. Host–Maass–Martínez and Pivato–Sablik handle only algebraic CA (with ergodicity hypotheses); the non-algebraic case is open classically. P4 is at least that hard in spirit (this is not a formal reduction: the KIM is not a classical CA). Any proof of P4 must contain a genuinely new mechanism that uses non-algebraicity quantitatively. Example of what that would need to look like: a uniform-in-W spectral gap for the edge channels E_W(h) at a fixed generic h (numerics: 0.825 → 0.917 for W = 2 → 4 at h = 0.3, so not yet clear), upgraded from Hilbert–Schmidt to the state ω using h_β > 0.
- **Uniform edge gap? (`code/edge6.py`)** Second |eigenvalue| of E_W for W = 4, 5, 6: h = 0.3: .917, .917, .938; h = 0.7: .417, .417, .451; h = 1.1: .589, .589, .589. Increases come only at even W and are small. At h = 1.1 the value is flat. **Uniform-in-W gap is plausible at generic h.** That is the one candidate quantitative non-Clifford input found so far.
