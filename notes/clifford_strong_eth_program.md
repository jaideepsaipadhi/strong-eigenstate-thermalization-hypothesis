# Strong ETH in Clifford Floquet circuits: session log (2026-12-11)

Status legend: **[proved]** written argument, checked numerically; **[certified]** exact computer-assisted
certificate (finite-field arithmetic, no floating point in the logic); **[sketch]** complete chain of
arguments with every step numerically verified, not yet written as a careful proof; **[numerical]** evidence
only; **[open]**.

All "every eigenstate" statements include arbitrary vectors inside degenerate eigenspaces. Code is in
`code/clifford_eth/` (see the README there; scripts were run from `/tmp/cl`, `/tmp/cc`, `/tmp/th`).

---

## STATUS UPDATE (Dec 12, 12:40) — power-of-two rings: the local-observable classification
Details are in the dated Dec 12 entries at the end of this file. Summary:
* **Window W = 5 exactly** for the 4-layer circuit (both directions) [P].
* **Tools [P]:** residue-rigidity lemma; Cartier descent lemma; the **ring commutation automaton** (exact
  commutation pattern on all 2^a rings at once); contraction to a finite CT-box space; the u-adic rescaled
  recurrence (exact orbit rank); the sign recursion λ_N(x) = λ_{N/2}((1+t)^{N/2}x) + ω(x, M^{N/2}x).
* **Criterion R'.** A local O is non-thermal along 2^a rings ⇔ ∃p: c(pk) = 0 ∀k on the infinite chain.
  - (⇐) PROVED on the 4-layer circuit for every string of width ≤ 9 (bounded exceptions for any width on 3
    circuits; U^{4q} ∝ I; ε₀ = +1). Lower bounds 1/8, 1/4 − 1/q, or c_O.
  - (⇒) PROVED on the 4-layer circuit through width 7 (pumping-clique certificates). In general = R1 [open].
  - Refuted along the way: "rigidity is necessary" (XXZXIX@1) and the Self-Similarity Conjecture (width-9 strings).
* **Odd rings:** R3 reduces to K_v ≢ 0 plus one hypothesis (H_ord⁺) on orders of eigenvalue ratios [P reduction].
* **Open:** R1 in general; (H_ord⁻)/(H_ord⁺); R' (⇐) for arbitrary width without the per-string check in the r < 2q
  case; circuits that are not unipotent at y = 1 (depth6_survivor) for the sign step.

---

## STREAMLINED THEORY (Dec 11, 23:30) — supersedes most of the machinery below
**Setting.** U is any Clifford (in particular any TI Clifford QCA) on L qubits, with symplectic part g and period T
(U^T ∝ I). O = W(v) is a Pauli. Ō := T^{−1} Σ_{t<T} U^t O U^{−t}, a Hermitian average of the orbit Paulis O(t) = ±W(g^t v).
**Strong ETH (Tsuji sense) means:** sup over all eigenvectors of all eigenbases of |⟨ψ|O|ψ⟩| → 0.

**Theorem 1 (exact identity) [proved].** sup_{eigenvectors ψ} |⟨ψ|O|ψ⟩| = ‖Ō‖.
*Proof.* Averaging over the full period is the pinching onto eigenspaces: Ō = Σ_E P_E O P_E, because
T^{−1}Σ_t (λ_E/λ_{E'})^t = δ_{EE'}. So ‖Ō‖ = max_E ‖P_E O P_E‖. Each P_E O P_E is Hermitian, so its norm is attained as
max_{ψ∈E} |⟨ψ|O|ψ⟩|, and every unit vector of E belongs to some eigenbasis. ∎
Checked numerically: exact agreement to 6 digits (exact_identity_check.py).
**Consequence: strong ETH for TI Clifford circuits is exactly the statement ‖Ō‖ → 0** for local Paulis O.
No spectral data, eigenbasis choices, CRT pieces or torus characters are needed.

**Theorem 2 (upper bound: orbit sums) [proved].** For every k ≥ 1,
  ‖Ō‖^{2k} ≤ 2^{−L} Σ_{a∈F₂^{2L}} (S(a)/T)^{2k},   S(a) = Σ_{t<T} (−1)^{ω(a, g^t v)}.
(Theorem U above: ‖Ō‖^{2k} ≤ tr Ō^{2k}, followed by Pauli traces and character orthogonality.)

**Theorem 3 (lower bound: biased isotropic structure) [proved].** Let G be an abelian group of signed Paulis with
−I ∉ G, and let s(t) = ±1 when O(t) ∈ ±G (and s(t) = 0 otherwise). Then ‖Ō‖ ≥ T^{−1}|Σ_t s(t)|.
*Proof.* Take a random stabiliser state S with Stab(S) ⊇ G (+ signs on G), a random Lagrangian completion, and
random signs off G. Then E⟨S|O(t)|S⟩ = s(t), so E⟨S|Ō|S⟩ = T^{−1}Σ_t s(t), and some S attains at least that. ∎

**Corollary A (no-go, power-of-two rings) [proved].** Theorem 3 with G = G_H for the doubled operator O'_d
(Cartier + Chevalley–Warning make Γ isotropic; the doubling lemma gives −I ∉ G_H) yields ‖Ō'_d‖ ≥ |H|/T ≥ 1/p.
So strong ETH fails.
**Corollary B (positive side, any cell size m).** Strong ETH for O holds iff Theorem 2's right side → 0 along the
ring family, which needs:
  (i)  r = dim span{g^t v} > L (the orbit spans more than half of phase space);
  (ii) a power saving |S(a)| ≤ T^{1−δ} for a ∉ Γ^⊥.
On odd rings, (ii) splits over the CRT/eigen-pieces of M(η) into exponential sums over the cyclic group ⟨ζ_i⟩ in finite
fields. These are Weil, Bourgain–Glibichuk–Konyagin or Bourgain–Chang sums (sparse/multilinear for several pieces),
which apply once ord ζ ≥ |F|^δ plus subfield/gcd non-degeneracy. Nothing depends on m beyond (i).

**What the streamlined theory no longer needs (removed from the critical path):** the gauge lemma; Theorem H;
the Singer and coset lemmas; char-2 KR and the Galois-ring structure lemma; Gurevich–Hadani homomorphy; the
[1,3]/[2,2]/[1,1,1,1] case split; Lemmas K/L/L'; the S₀ machinery. These remain valid, but are only needed for the
weaker "typical / some eigenbasis" statements (C7–C7''', Theorem N), which are secondary.

**Toward (R1): partial results [proved].**
* (R1a) *Isotropic orbit ⇒ maximal failure.* If Γ = span{g^t v} is isotropic, all O(t) commute. After doubling
  (O_d = O·τ^sOτ^{−s}, p | s, as in C6') the group they generate has −I ∉ G. A stabiliser state with all O_d(t) = +1
  exists, so ‖Ō_d‖ = 1.
* (R1b) *Radical fraction.* Let R = Γ ∩ Γ^⊥ (the radical) and f_R = #{t : g^t v ∈ R}/T. The Paulis over R are central
  in the algebra of the orbit, and after doubling sign-consistent. Theorem 3 with G = P(R) gives ‖Ō_d‖ ≥ f_R.
  **Necessary condition for ETH: f_R → 0.**
* (R1c) *Commuting-pair bound.* Anticommuting pairs cancel in Ō², so Ō² = T^{−2}Σ_{[O(t),O(t')]=0} O(t)O(t').
  Hence ‖Ō‖² ≤ κ := #{δ : ω(v, g^δ v) = 0}/T, the density of commuting differences.
  **ETH holds if κ → 0.** Iterating this argument gives Theorem 2.
* The gap. Pairwise-anticommuting families give ‖Ō‖ ~ T^{−1/2}, while stabilisers give only 1/T, so no linear
  equivalence between Theorems 2 and 3 is possible. The question is only whether "‖Ō‖ ≥ c" forces a stabiliser bias
  ≥ c'(c) > 0.
  Plausible route: from ‖Ō‖ ≥ c, (R1c) gives κ ≥ c², i.e. a positive density of commuting differences. Iterating at
  scale 2^j produces a dense set of differences on which the orbit Paulis generate an abelian group. Then a
  Cayley-graph density-increment argument on Z_T (Roth/Sárközy-type) would extract a structured (Bohr-set)
  subfamily that is commuting and sign-consistent, giving a stabiliser bias. **Not yet carried out.**

**Theorem 4 (graph sandwich) [proved].** Let G be the anticommutation graph on the orbit {O(t)}_{t∈Z_T}. It is the
Cayley graph Cay(Z_T, D) with D = {δ : ω(v, g^δ v) = 1}, by translation invariance in t. Let α₊ be the largest size of
a commuting, sign-consistent (−I ∉ ⟨·⟩) subset of the orbit, and λ_j = Σ_{δ∈D} e^{2πijδ/T} the eigenvalues of G. Then
  α₊/T ≤ ‖Ō‖ ≤ (ϑ(G)/T)^{1/2} ≤ ( −λ_min / (λ_max − λ_min) )^{1/2}.
*Proof.*
* Left: Theorem 3 with G = the group generated by the chosen subset.
* Middle: Xu–Schwonnek–Winter give Σ_t ⟨O(t)⟩_ψ² ≤ ϑ(G) for any state, and ⟨Ō⟩ = avg_t ⟨O(t)⟩ ≤ (avg ⟨O(t)⟩²)^{1/2}.
* Right: Hoffman/Lovász bound for regular graphs, ϑ ≤ T(−λ_min)/(λ_max − λ_min). ∎
**Useful corollary: strong ETH for O holds whenever the Fourier transform of the commutation sequence c(δ) =
ω(v, g^δ v) has λ_min/λ_max → 0** (Hoffman ratio → 0). This is directly computable from the 2-automatic /
polynomial structure of c(δ) (C1–C3).
**On (R1).** An exact iff between "‖Ō‖ → 0" and "no biased isotropic structure" is equivalent to α₊ ≍ ϑ for these
orbit Cayley graphs. For general Cayley graphs on Z_T, α and ϑ can differ polynomially (Paley-type), so the clean
iff should **not** be expected in general. The sandwich is the right form of the theory.
Also: the measured-group construction (a random stabiliser state over a commuting set A, with signs drawn from ψ's
own A-measurement statistics) reproduces ⟨P⟩_ψ on A exactly. So ‖Ō‖ ≥ max_A T^{−1}Σ_{t∈A} ⟨O(t)⟩_ψ for the top
eigenvector ψ, which is the sharpest stabiliser lower bound.

**Attack on T5 (windows) via Theorem 4 [numerical, Dec 11 late].** Code: windows/hf.py, chk4.py. 4-layer circuit.
* Hoffman bound (−λ_min/(λ_max−λ_min))^{1/2} on rings of 32–512 cells, for window-5 Paulis (XYZXY, XZIYX) and the
  earlier "window-6 violators" (XIYYZY, YXIYYZ, XXZXIX): all decay slowly and similarly (≈0.5 → 0.3). The largest
  nontrivial Fourier atom of the commutation sequence decays ≈0.3 → 0.07 for all of them. At these sizes Hoffman
  does not discriminate.
* **Key finding:** XIYYZY's commutation sequence has c(16k) ≡ 0 at 64 cells, but **not** at 256 cells (18
  anticommuting entries among multiples of 16). That is because the operator wraps the ring at times ~T.
  So the earlier "window-6 violations" (⟨O⟩ ≥ 1/4 on rings of 32–256 *sites*) are **finite-ring effects**. They need
  not persist on large 2^a rings.
* **Consequence for T5:** the window must be defined asymptotically, as the largest w such that every width-≤w
  Pauli has ‖Ō‖ → 0 along 2^a rings. The no-go guarantees failure only for the Chevalley–Warning operator O'_d,
  whose width is set by the Cartier core (≤ dim C + 1 + p). **The asymptotic window of the 4-layer circuit may
  exceed 6.** The upper bound is the CW-core width, to be computed. The window-5 certificate (C5) is unaffected:
  its cliques are asymptotic.

**T5 step 1: Chevalley–Warning core for the 4-layer circuit [computed] (windows/cw4.py).**
* Λ-iteration image dims on boxes of half-width 12/16/20 (t-degree ≤ 4): they stabilise at **core dim 18** after
  4–5 iterations, independent of the box. The codimension of K in the core is **r = 16**, so the CW bound is
  k* ≤ r + 1 = **17**.
* Sanity check: V_a/V_b gives core 10, r = 7, k* ≤ 8, compatible with its actual failure at window 3.
* The Λ-stabilisation depth J ≈ 4–5 gives p = 2^J ≈ 16–32. The doubling lemma (needed only for sign consistency) adds
  ≤ p cells.
* **Asymptotic window bracket for the 4-layer circuit:** 5 ≤ W ≤ 17 (if the CW operator is sign-consistent), and in
  any case W ≤ 17 + p ≲ 49 cells. The window-6 "violations" are finite-ring effects, so the true W is somewhere in
  this bracket.
* Narrowing the bracket needs:
  - (lower side) asymptotic certificates for widths ≥ 6; candidates are dyadic Fourier decay via a joint spectral
    radius, or Hoffman on the infinite automatic sequence;
  - (upper side) explicitly constructing the CW operator and checking its signs.

**T5: the finite-ring-effect claim checked against the light cone (windows/wrap.py).** For XIYYZY, the first
anticommuting multiples of 8 in c(δ) are δ = 24, 48, 56, … on rings of 256 and 1024 cells, all well before wrap
(~cells/2). So on the infinite chain its U^8- and U^16-orbits do **not** commute. The zero c(16k) seen at 64 cells
came from wraparound (δ = 48 > 32). This confirms that the old window-6 violations are small-ring artifacts.
Upper side still to do: explicitly constructing the CW operator needs the Q_v map from crit.py (the Cartier
criterion Λ^J(Q_v) ∈ K). Also, the CW "k*" unit (cells vs. monomials) must be pinned before reading 17 as a width.

**T5: CW unit pinned [derived from crit.py].** Q_v is quadratic in v. It is built from b_k = ω(v, M^k v), k ≤ 3,
convolved with the coefficients of the characteristic polynomial D(t, y). Modulo K, the core map v ↦ Λ^J(Q_v) ∈ C/K
is a system of r = 16 quadratic forms over F₂. Each site contributes 2 variables (x and z bits). Chevalley–Warning
(Σ degrees = 32 < #variables) gives a nonzero common zero once 2·w > 32, i.e. **w ≥ 17 sites**. So "k* ≤ 17" is in
**sites** (≈ 8.5 cells). This agrees with V_a/V_b (r = 7 ⇒ 15 variables needed ⇒ ≤ 8 sites, actual failure at 3).
**Asymptotic window bracket (4-layer circuit), in sites: 5 ≤ W ≤ 17, plus the doubling overhead 2p sites if the CW
operator is not already sign-consistent.** Here p = 2^J with J ≈ Λ-stabilisation depth (4–6 for the boxes that
width-17 operators produce). The guaranteed violation strength is ⟨O'⟩ ≥ 1/p ≈ 1/16 – 1/64.
The CW zero itself cannot be found by brute force (2^{34} candidates, expected ≈ 4 zeros). One would need a
structured search (e.g. a linear-algebra reduction of the quadratic system) to check its signs.

**T5 lower side: window 6 [numerical evidence; rigorous at finite scales].** Code: windows/fastc.py (infinite-chain
commutation sequence via bitset Laurent polynomials; matches stim), gclq.py, all6.py, grow.py.
* A clique bound: K pairwise-anticommuting orbit elements O(t₁), …, O(t_K), with t_i < cells/2 (pre-wrap), force
  |⟨ψ|O|ψ⟩| ≤ 1/√K for every eigenvector on every 2^a ring with ≥ 2·max t cells (Theorem 4 / XSW with a clique).
* **All 2304 window-6 strings** (endpoints at sites 0 and 5, gaps allowed) have greedy anticommuting cliques of size
  ≥ 7 within t < 512. The median is 10.
* For the former "violators" (XIYYZY, YXIYYZ, XXZXIX) and the weakest strings, clique sizes keep growing with W:
  6 → 9 → 12 → 14 for W = 64 → 4096. This is the same growth as the certified window-5 string XYZXY.
* So no window-6 string shows a commuting-orbit obstruction on the infinite chain, and the evidence says
  **W ≥ 6 asymptotically**. Rigorous all-scale certification needs the pumping (geometric/repunit) certificates of C5,
  run on window 6. The bracket is now 6 (evidence) ≤ W ≤ 17 sites (+2p).

**What remains:**
  (R1) [now: Theorem 4 sandwich; an exact iff is not expected in general] close the gap between Theorems 2 and 3: is "no biased isotropic substructure" equivalent to "orbit sums
       cancel"? This would give an exact criterion;
  (R2) (H_ord⁻) along infinite ring families (frontier: explicit high-order elements in finite fields);
  (R3) generic verification of (i) and the non-degeneracy conditions (finite checks so far);
  (R4) the window question on power-of-two rings (quantify Corollary A's p, which comes from the
       Chevalley–Warning core).
Inputs assumed: ERH (Alpöge, Dec 7) only for Artin-for-2 in infinite families.

## CONSOLIDATED STATUS (Dec 11 2026, end of session) — read this first
Setting: translation-invariant (TI) Clifford QCA on qubits, m qubits per cell, symplectic matrix M(y) over F₂[y^±],
ring of q = 2^a·n cells (n odd). Status tags: [P] proved, [P*] proved modulo a cited theorem or an exact finite check,
[N] numerical only, [O] open. Detailed derivations are in the sections below, in session order; two retractions
are marked there.

A. Finite-window strong ETH (specific circuits)
  [P*] V_a/V_b: window ≤ 2 sites (fails at 3). 4-layer circuit: every Pauli of window ≤ 5 certified (clique /
       automaton certificates); explicit violations at window 6 on power-of-two rings.            (C1–C5)
  [O]  Whether the window can be made arbitrarily large.                                           (C8)
B. No-go, power-of-two rings  (CORRECTED WORDING; see the note below)
  [P]  (fully proved Dec 11 evening, see C6') Every TI Clifford QCA on qubits has, at some finite range, eigenvectors with ⟨O'⟩ ≥ 1/p on rings with
       2^a cells. So strong ETH in Tsuji's sense ("every eigenvector of every eigenbasis is thermal") fails.
       It does NOT fail in every eigenbasis: by C, a typical eigenbasis is thermal there.
       Ingredients: Cartier criterion, log-derivative lemma, Chevalley–Warning reachability, doubling and
       multiplicity lemmas. Careful write-up still owed.                                           (C6)
C. Typical (Haar-within-eigenspace) eigenbasis
  [P]  Power-of-two rings, every QCA: Lemma A (TI coset), Lemma B (Frobenius period), Lemmas C–D (S₀ bound).
       Error ~ q·2^{−(q−s)/2}.                                                                       (C7')
  [P]  One qubit per cell, essentially all odd rings (Lemma E, Theorem F).                          (C7'')
  [P]  Tensor factorisation over CRT blocks and pieces; Lemma K (one good piece suffices); Lemma L/L'.  (C7''')
  Caveat: "some/typical eigenbasis" statements are weak for highly degenerate U (U = I passes).
D. Thermal eigenbasis exists (all odd rings)
  [P*] Theorem N/N': every QCA with no local conserved Pauli, on odd rings with large cyclotomic degrees, has an
       eigenbasis with |⟨O⟩| ≲ L³·2^{−d/4}. Inputs:
       - char-2 Kurlberg–Rudnick bound |⟨ψ_χ|W|ψ_χ⟩| ≤ 2√Q/(Q+1), proved via the char-2 Cayley trace formula
         tr(U_cW(v))/tr(U_c) = ±(−1)^{Tr(N(v)·(1+c)/b)};
       - homomorphy of the Galois-ring Bruhat lift (Gurevich–Hadani Thm 1.4; exact check at Q = 8, 16).
E. EVERY eigenbasis (Tsuji's question), odd prime rings, explicit circuit (circuits/random_4layer_13split.pkl)
  [P]  [2,2] rings (dual pair, monomial, Singer basis, classical Weil only): ‖P_E O P_E‖ ≲ 8m_p/q₀². Here n = 19,
       53, 67, 83, 131, with errors 0.016 … 2×10⁻¹⁹ for widths ≤ (n−1)/4 cells. Toy-model numerics agree.
  [P*] [1,3] rings via the coset row-sum lemma (diagonal KR only): ‖P_E O P_E‖ ≲ √(32·m₁m₃)·q₀^{−1/4}.
       n = 59: 0.11; n = 61: 0.031; n = 107: 5.8×10⁻⁴ (multiplicities certified); n = 139: 5.6×10⁻⁴
       (multiplicities not certified).
  [O]  [1,1,1,1] rings (d_E ~ q₀³; needs moment methods).
  [O]  Infinite families: Artin (2 primitive mod n), Chebotarev (pattern of M(η)), large-order (multiplicities).
  Picture: on 2^a rings the same TI circuit has non-thermal eigenvectors (in some eigenbasis), so every-eigenbasis
  strong ETH fails. On [2,2] and good [1,3] prime rings, every eigenvector of every eigenbasis is thermal.
  Ring arithmetic decides.
  WORDING CORRECTION (Dec 11, evening): earlier session text and replies said the no-go means "fails in every
  eigenbasis". That is wrong and contradicts C (typical-basis ETH on 2^a rings). The no-go constructs specific
  degenerate eigenvectors ψ = Σ_j λ^{−j}U^j|S⟩, with |S⟩ a stabiliser state of the U^p-invariant group G. These
  satisfy ⟨ψ|O'|ψ⟩ = (1/p)(1 + Σ_{0<j<p}⟨S|O'(−j)|S⟩) = 1/p, by the multiplicity lemma: O'(j) ∉ ±G for 0 < j < p.
  So the precise statement is ∃ eigenbasis containing non-thermal vectors.
F. Structural facts found along the way
  - Exact local glider in the 4-layer circuit (U O U† = −τOτ†, 13-site Pauli). Gliders are common in random
    brickwork (15/40 had eigenvalue y^k, some with k = 0 conserved). Their sign is Pauli-dressing dependent.
  - Unitary (self-reciprocal) blocks: irreducible self-dual pieces have odd K-degree.
  - Novelty context: Tsuji 2611.22391 (non-TI Singer circuits) leaves the TI question open. No char-2 KR bound
    in the literature (GH prove odd characteristic only).


## A. Earlier part of the session (scar / odd-ring programme, SDKIM)

* Lemma 1: anticommuting rays extend to (T^p, τ^m)-invariant states with ⟨X_j⟩ = ⟨Z_jZ_{j+1}⟩ = ⟨Y_jY_{j+1}⟩ = 0. **[proved]**
* Defect/teleportation theorems: window transfer operator T_w; T_1 = (i/2)·𝟙 exactly for all h (sympy);
  edge functional f(q) = −i⟨−|Kq⟩ with A + iB = i√2 exactly; ‖T_w^k‖ = min(1, 2^{−(k−m)}). **[proved]**
  Ψ₄ defect: T_1 = ½·unitary in infinite volume. **[numerical]**
* Odd-ring theorem: U_0^{2L} = −X^{⊗L} for odd L (Jordan–Wigner/Spin(2L) argument), hence
  𝒫(0) = 0 and 𝒫(h) = 0 for all but finitely many h per odd L. **[proved]**
  Exception found: h = π/4, L = 7 (dim 𝒫 = 14). Uniformity in L **[open]**.
* Scars are Bell-pair states in the alignment complementary to Piroli et al.'s solvable states.
* Several PL-MPS classification steps duplicated existing repo notes (lesson: read repo notes first).
* Scratch scripts: `code/clifford_eth/session_scratch_scar_program/`.

## B. Review of commit 9447a5a (collaborator)

* Theorem 1 (V₀ single-site O(L^{-1/2}) for every eigenstate): correct, a genuine result.
* Theorem 2 (open ball, single site): correct, but ε does not go to 0 at fixed parameters (δ ~ ε⁵); not strong ETH.
* Non-dual-unitary paper: a.c. spectrum / zero Drude / no LIOMs on special loci — operator statements, not eigenstate statements.
* Title/abstract overclaims ("resolving", "generic").
* **Conflicts with findings below:**
  - V₀ fails 2-site strong ETH (eigenstates with ⟨Z₀Z₁⟩ = 1).
  - The V_a/V_b abstract claims elimination of all commuting 2- and 3-site Pauli survivors. The gapped
    observable Z₀I₁Y₂ has a fully commuting U²-orbit, and there are eigenstates with ⟨Z₀Y₂⟩ ≥ 1/2 on rings of
    16–128 sites. Either "3-site" means full-support strings only, or the claim is false.

## C. Clifford programme

### C1. Reduction
For a Floquet eigenstate ψ, ⟨ψ|O(t)|ψ⟩ = ⟨ψ|O|ψ⟩ for all t. For Clifford U and Pauli O, O(t) is ± a Pauli
string, so any K pairwise-anticommuting strings in the orbit give |⟨ψ|O|ψ⟩| ≤ 1/√K. More generally,
|⟨O⟩|² ≤ ϑ(G_S)/|S| (Lovász ϑ of the anticommutation graph on a time set S; Xu–Schwonnek–Winter). **[proved]**

### C2. Commutation sequences are automatic
a(d) := [O, O(d)] ∈ F₂. With N = y^r M and Q = det(I − zN), a(d) is a sum of ray coefficients
[y^{rd+e} z^d] P/Q. Since Q² = Q(y², z²) over F₂, the "ray Cartier" closure (P, e) ↦ (Λ_{ε,β}(PQ), (rβ+e−ε)/2) is finite.
This gives an exact DFAO for a(d): Furstenberg + Christol, constructive. **[proved]**
Implementations: `certr.py` (Python, any radius), `cart.c` (C, millions of states), `lazy*.py` (lazy closure for cliques).

### C3. V₀ (his first circuit)
Fails 2-site strong ETH: eigenstates with ⟨Z₀Z₁⟩ = 1 (bond-reflection symmetry forces commuting orbits). **[proved]**

### C4. V_a/V_b = U_odd((SH⊗SH)·iSWAP)·U_even((I⊗SH)·iSWAP)
* **CORRECTION.** An earlier claim of "strong ETH for all ≤4-local observables" only covered full-support
  Pauli strings. With gapped strings included:
* Strong ETH for every observable on windows of ≤ 2 adjacent sites, rate C/√(log L): exact automata plus
  geometric anticommuting cliques {c·b^j} verified by pumping. **[certified]**
* Power-law rate for all single sites and 16/18 adjacent full-support Pauli pairs, via Lovász-ϑ interval
  certificate + no rational Fourier atoms (simple eigenvalue 2 of B(0); Dekking height 1) +
  Byszewski–Konieczny–Müllner Theorem A. Sharp exponent conjectured (1 − log₂|r*|)/2 ≈ 0.119, with r* the real
  root of x³ + x² + 2 (checked to N = 2²¹). **[sketch / numerical exponent]**
* X₀Y₁: a(4n) = a(n) and a(d) = 0 whenever v₂(d) is odd (certified automaton); the geometric clique at times
  3·4^j gives a 1/√(log L) bound. **[certified]**
* **Fails at window 3:** Z₀I₁Y₂ has a commuting U²-orbit; exact stabilizer construction gives eigenstates with
  ⟨Z₀Y₂⟩ ≥ 1/2 on rings of 16, 32, 64 and 128 sites. **[certified]**
* 5-site full-support obstruction X₁X₂X₃X₄X₅: ⟨·⟩ ≥ 1/4 on all rings L ≡ 0 (mod 8) tested (8–128). **[certified]**

### C5. A 4-layer circuit with strong-ETH window 5
Gates (stim conjugation tables; even, odd, even, odd bonds):
```
layer 0: X0->-XX, X1->+YY, Z0->-Y_, Z1->+YZ
layer 1: X0->+ZY, X1->-XZ, Z0->+ZX, Z1->-YZ
layer 2: X0->-_Z, X1->-ZZ, Z0->-XX, Z1->-YZ
layer 3: X0->+_Y, X1->-X_, Z0->-XZ, Z1->-YY
```
(also `code/clifford_eth/circuits/four_layer_window5_circuit.pkl`)
* All 1,416 Pauli strings (gaps included) in windows ≤ 5 have certified cliques, so strong ETH holds for
  windows ≤ 5 with rate C/√(log L). **[certified]**
* Fails at window 6: X·I·Y·Y·Z·Y and Y·X·I·Y·Y·Z have commuting U⁴-orbits, and there are eigenstates with
  ≥ 1/4 on rings of 32–256 sites. **[certified]**

### C6. No-go: every 1D translation-invariant Clifford QCA on qubits fails strong ETH at some finite range
1. Cartier criterion: the U^{2^J}-orbit of v commutes ⟺ Λ^J(Q_v) ∈ K := {P : CT_y(P/D̃) ≡ 0}, with
   D̃ = t^{2m}χ_M(1/t). Verified 726/726. **[proved]**
2. Log-derivative lemma: D_odd ∈ K (lift D̃ = 1 + X to ℤ; CT(y∂_y log(1+X)) = 0; reduce mod 2). **[proved]**
3. Chevalley–Warning: there is v on ≤ dim C + 1 sites with Λ^J(Q_v) = 0 (C = the Cartier core). Then O commutes
   with all translates by multiples of p = 2^J of its orbit. **[proved]**
4. Doubling lemma: v' = v + τ^s v (with p | s) makes every orbit relation have sign +, so −I ∉ G. **[proved]**
5. Multiplicity lemma: on large rings with 2^a cells, O'(j) ∉ ±G for 0 < j < p (roots of λ^j + c(λ^p) have
   multiplicity ≤ p/2), so ⟨O'⟩ = 1/p exactly. Checked 269/269. **[sketch]**
6. Constant-root case: a periodic local Pauli plus the character trick give a conserved local operator. **[proved]**

Scope: translation-invariant QCAs, any cell size or depth on qubits (checked numerically on 2- and 3-qubit
cells). Qudits argued on paper only. Rings with a power-of-two number of cells. Infinite-chain version (a
U-invariant non-tracial state) **[proved]**.
Not in conflict with Tsuji's Singer-cycle circuits (arXiv:2611.22391), which are not translation invariant.

### C6'. No-go, careful version (Dec 11 evening)
Notation: Γ := F₂[y^{±p}, M^p]·v', the span of all U^p-orbit elements of O' and their translates by multiples of
p. By steps 3–4 of C6, Γ is isotropic and G = ⟨Paulis of Γ, signs +⟩ is abelian with −I ∉ G.
**Lemma P (pinching + random stabiliser) [proved].** Suppose (MULT): M^j v' ∉ Γ for every j ≢ 0 mod p. Then U has an
eigenvector φ with ⟨φ|O'|φ⟩ ≥ 1/p.
*Proof.*
(1) Let T be the period of U, B = T^{−1}Σ_{t<T} U^tO'U^{−t}, and P_E the eigenprojectors.
    For any state S: ⟨S|B|S⟩ = Σ_E ⟨S|P_E O' P_E|S⟩ = Σ_E ‖P_E S‖²·⟨φ_E|O'|φ_E⟩, with φ_E = P_E S/‖P_E S‖ a genuine
    eigenvector. So some φ_E has ⟨O'⟩ ≥ ⟨S|B|S⟩.
(2) Choose S to be a random stabiliser state: a uniformly random Lagrangian Λ ⊇ Γ, signs + on Γ, independent uniform
    signs on a complement of Γ in Λ.
    - For t ≡ 0 mod p, O'(t) ∈ G, so ⟨S|O'(t)|S⟩ = 1.
    - For t ≢ 0 mod p, M^t v' ∉ Γ by (MULT). So either M^tv' ∉ Λ, giving 0, or M^tv' ∈ Λ∖Γ with a uniformly random
      sign. Either way the expectation is 0.
    So E_S⟨S|B|S⟩ = 1/p, and some S attains ≥ 1/p. ∎
No U^p-invariance of Λ, and no orthogonality of the U^kS, is needed. This replaces the earlier "⟨O'⟩ = 1/p exactly"
heuristic with a clean ≥ 1/p.
**Lemma Q (root multiplicities) [proved].** Over any field of characteristic 2, for p = 2^J and 0 < j < p, the
polynomial h(λ) = λ^j + c(y^p, λ^p) = λ^j + c(y,λ)^p (Frobenius) has every root of multiplicity ≤ p/2.
*Proof.* Write j = 2^e j' with j' odd and e < J. Then h = (λ^{j'} + c^{p/2^e})^{2^e}. The inner polynomial has
derivative j'λ^{j'−1}, so it is squarefree away from λ = 0, and 0 is a root of multiplicity ≤ j' if at all. Hence
every root of h has multiplicity ≤ 2^e·max(1, ·) ≤ p/2 for the nonzero roots. (λ = 0 is not an eigenvalue of M.) ∎
**Reduction of (MULT).** If M^jv' = c(y^p, M^p)v', then the minimal polynomial μ_{v'} of M on v' divides h. So
(MULT) holds whenever μ_{v'} has a root of multiplicity > p/2.
On power-of-two rings, work over the DVR F₂[[u]] (u = y − 1) and its fraction field F₂((u)) by inverse limit. There
the unipotent structure makes M − 1 topologically nilpotent, and the expected root of high multiplicity is the
(possibly inseparable) eigenvalue cluster near 1. **[O]** To prove: μ_{v'} over F₂((u)) has a root of multiplicity > p/2
for the p produced by steps 3–4. Numerically consistent with the 269/269 checks of ring value 1/p.
**Status of the no-go:** steps 1–4 and 6 proved; Lemmas P and Q proved; one structural claim about μ_{v'} open.
**Lemma P' (MULT can be bypassed) [proved, given sign consistency].**
Let H = {t mod T : M^t v' ∈ Γ}. H is a subgroup containing pZ/T: if M^a v', M^b v' ∈ Γ then
M^{a+b}v' = M^a·c(y^p, M^p)v' = c·M^a v' ∈ Γ, because Γ is an F₂[y^p, M^p]-module.
Let G_H = ⟨O'(t), t ∈ H, and their p-translates⟩. Its vectors span Γ, which is isotropic, so G_H is abelian.
**If −I ∉ G_H (sign consistency)**, take S random with Stab(S) ⊇ G_H (+ signs) and random signs off Γ. Then
⟨S|O'(t)|S⟩ = 1 for t ∈ H and has expectation 0 otherwise. So E⟨S|B|S⟩ = |H|/T ≥ 1/p, and Lemma P's pinching step
gives an eigenvector with ⟨O'⟩ ≥ 1/p. **No multiplicity statement is needed.**
*Sign consistency is what the doubling lemma (step 4) is for*, applied to all of H rather than only pZ.
Caveat: the doubling argument uses far-apart copies O_v·τ^sO_v. For large t the evolved copies overlap on the ring,
so the reordering sign Σ_{i<k}⟨w_i, y^s w_k⟩ must be checked. **[O, small]**: prove −I ∉ G_H for the doubled
operator (e.g. via an s with y^s acting so that this sign form vanishes on Γ), or else fall back to (MULT) + Lemma Q.
Numerics: the 269/269 ring-value-1/p checks correspond to H = pZ with consistent signs.
**Doubling lemma on finite rings, all times [proved] — closes the no-go.**
Take v'_d = (1 + y^s)v' with p | s, e.g. s = p. Write O'_d = O'·τ^sO'τ^{−s} for its Pauli (the two factors commute,
since ⟨v', y^s v'⟩ = 0 by isotropy of Γ ∋ y^s v'). Let K = ⟨U^h (h ∈ H), τ^p⟩. Every generator of G_H for v'_d is
kO'_dk† = A_k·τ^sA_kτ^{−s}, with A_k = kO'k† a Pauli of vector a_k ∈ Γ (k commutes with τ).
Consider a relation among the generators, ∏_i (A_iB_i) with B_i = τ^sA_iτ^{−s}.
* Reordering to (∏A_i)(∏B_i) costs the sign Σ_{i<j}⟨a_j, y^s a_i⟩. This is 0 because y^s ∈ F₂[y^p] maps Γ into Γ and
  Γ is isotropic. **No far-apart assumption is needed**, so overlap at large times is harmless.
* Let a = Σa_i. Then ∏A_i = ε·P(a) and ∏B_i = τ^s(∏A_i)τ^{−s} = ε·P(y^s a), where P is the standard Hermitian Pauli,
  which translations map exactly.
* The relation says (1+y^s)a = 0, so y^s a = a and the product is ε²P(a)² = +I.
Hence −I ∉ G_H(v'_d), and Lemma P' applied to v'_d gives an eigenvector with ⟨O'_d⟩ ≥ 1/p.
O'_d is local, with width ≤ width(v') + p, and nonzero, since (1+y^s)v' ≠ 0 for local v' on large rings.
**NO-GO NOW FULLY PROVED [P].** Every TI Clifford QCA on qubits, on rings with 2^a cells (a large), has an eigenvector
φ (in some eigenbasis) and a local Pauli O'_d with ⟨φ|O'_d|φ⟩ ≥ 1/p. Inputs: Cartier criterion + log-derivative
lemma + Chevalley–Warning (Γ isotropic), the constant-root case, Lemma P' and the doubling lemma.
(MULT) and Lemma Q are no longer needed.

### C7. Strong ETH in a typical eigenbasis **[numerical; two lemmas open]**
For a Haar-random basis inside each eigenspace, with P_E = (1/T)Σ λ^{−t}U^t and |tr C|² ∈ {0, 2^{dim Fix(S)}}:
* Only a few t have small codim(M^t − I). At t = T/2 the codim is exactly 2, and the only Paulis with
  tr(U^{T/2}O) ≠ 0 have weights {0, L/2, L/2, L}, on every ring L = 12–128 tested. Other low-codim times
  see only Paulis of weight ≳ L/4.
* The remaining times contribute Σ 2^{−codim/2} = O(2^{−cL}) (e.g. 3×10⁻⁷ at L = 48).
* Consequence: in a typical eigenbasis every eigenvector has |⟨ψ|P|ψ⟩| ≤ C·2^{−cL} for every Pauli of weight
  ≲ L/4 (≲ L/2 on power-of-two rings).
* Open lemmas: (A) invisibility of the low-codim cosets to light Paulis; (B) codim(M^t − I) ≥ 2log₂T + Ω(L)
  for all other t (2-adic rank pattern 2, L/2+2, L+2, … on power-of-two rings).

### C7'. Proof of typical-eigenbasis strong ETH on power-of-two rings (added later in session; unconditional for all qubit Clifford QCAs, Lemmas C–D)
Setting: translation-invariant Clifford QCA M ∈ Sp(R_q), R_q = F₂[y]/(y^q−1), q = 2^a cells, L = mq sites.
c_t := codim Fix(M^t) = rank(M^t − I). Clifford trace formula: |tr C|² ∈ {0, 2^{dim Fix S}}; tr C ≠ 0 iff C fixes
every symplectically fixed Pauli with sign +, so the Paulis O with tr(U^t O) ≠ 0 form one coset Q_t + Im(M^t − I).

**Lemma A [proved].** If c_t ≤ q − s − 1, then tr(U^t O) = 0 for every non-identity Pauli O of width ≤ s cells.
*Proof.* Fix(M^t) and Im(M^t−I) = Fix(M^t)^⊥ are R_q-submodules. The sign character of U^t on Fix(M^t) is
translation invariant (U commutes with τ), so τQ_t − Q_t ∈ Im(M^t−I). Hence, for O in the coset,
τO − O ∈ Im(M^t−I). A nonzero vector w of width ≤ s+1 generates R_q·w of F₂-dimension
q − deg gcd(y^q−1, w) ≥ q − s > c_t. So τO = O, and a translation-invariant O of width < q is the identity. ∎
Consequence: for every t, either tr(U^t O) = 0, or c_t ≥ q − s and |tr(U^t O)| ≤ 2^{L−(q−s)/2}.

**Lemma B [proved].** det(λ²−A²) = χ_A(λ)², so over F₂ χ_{A²}(μ) has the squared coefficients. Iterating,
χ_{M^q} has coefficients c_k(y)^q = c_k(y^q) = c_k(1) on R_q. By Cayley–Hamilton, M^q is annihilated by the
constant polynomial χ_M|_{y=1}, so the period T = O(q) (T | 4q if χ_M|_{y=1} = (λ+1)⁴). In the unipotent case,
M^{2^b s} − I = N^{2^b}·(unit) with N = M − I and s odd, so c_t depends only on v₂(t). Light cone:
c_{2^b} ≥ q − 2r2^b − 1 (no constant root, so no local Pauli is fixed).

**Theorem [proved, conditional on S₀ ≤ 1 − δ].** With S₀ := Σ_{t≠0: tr U^t ≠ 0} 2^{−c_t/2}, every eigenspace has
d_E ≥ (1−S₀)2^L/T and |tr(P_E O)|/d_E ≤ T·2^{−(q−s)/2}/(1−S₀). For a Haar-typical eigenbasis, Lévy concentration
plus a union bound give, w.h.p., |⟨ψ|O|ψ⟩| ≤ C q 2^{−(q−s)/2} for every eigenvector and every Pauli of width
s ≤ (1−ε)q cells.
* S₀ ≈ 0.50 exactly for V_a/V_b and the 4-layer circuit at L = 32, 64, 128 (the half-period term gives 1/2).

**Lemma C (S₀ bound, unipotent case) [proved].** Assume χ_M|_{y=1} = (λ+1)^{2m}. Then for q ≥ 4log₂(4L)+8,
S₀ ≤ 2^{−1/2} + 4L·2^{−q/4} < 0.8, so the Theorem above holds unconditionally.
*Proof.* Work over the DVR A = F₂[[u]], u = y−1 (R_q = A/u^q; M is defined over F₂[y^±] ⊂ A, independent of q).
N = M − I. Let g(k) := min valuation of the entries of N^k. Entries of a product give g(k₁+k₂) ≥ g(k₁)+g(k₂).
(1) Period: N mod u is nilpotent (unipotence), so N^{2m} ≡ 0 mod u, g(2m) ≥ 1, g(2mj) ≥ j; with
    (I+N)^{2^b} = I + N^{2^b} this gives T ≤ 4mq = 4L, T a power of two, g(T) ≥ q and g(T/2) < q.
(2) Rank from one entry: if some entry of N^k has valuation g < q, the column x = N^k e_j has annihilator
    u^{q−g} in R_q^{2m}, so dim_F₂ (R_q·x) = q − g and rank_F₂(N^k mod u^q) ≥ q − g.
(3) Top levels: superadditivity gives g(T/2^k) ≤ g(T/2)/2^{k−1} < q/2^{k−1}, so for k ≥ 2,
    c_t ≥ q(1 − 2^{1−k}) ≥ q/2 for every t with v₂(t) = log₂T − k (c_t depends only on v₂(t), Lemma B).
(4) Sum: level k contains 2^{k−1} values of t. Level 1 contributes 2^{−c_{T/2}/2} ≤ 2^{−1/2}; levels k ≥ 2
    contribute ≤ Σ_k 2^{k−1}2^{−q/4} ≤ T·2^{−q/4} ≤ 4L·2^{−q/4}. ∎
This explains the observed rank pattern (2, ≳L/2, ≳L, …): the half-period level is the only one that can be
small, and the "halving" of g is forced by submultiplicativity. Matches V_a/V_b and the 4-layer circuit.

**Lemma D (general case) [proved].** Every translation-invariant Clifford QCA on qubits, power-of-two ring,
q ≥ q₀(m, o): S₀ ≤ 2^{−1/2} + 4L·2^{−q/4} + 4oL·2^{−q/2} < 1, where o depends only on M (not on q).
*Proof.* Mod u, the eigenvalues ζ of M̄ = M mod u lie in finite fields of characteristic 2, so each ζ ≠ 0 has
odd multiplicative order. Let o := lcm of these orders. Then M̄^o has only the eigenvalue 1, so M' := M^o is a
unipotent QCA (still symplectic, still defined over F₂[y^±]). Lemma C applies to M', with period T' ≤ 4L, and
M^{oT'} = I, so T | oT' ≤ 4oL.
Hensel: χ̄ factors into pairwise coprime powers of irreducibles, which lifts to an M-invariant splitting
A^{2m} = ⊕_ζ V_ζ (one block per Galois orbit). On a block, M^t − I is invertible over A iff ζ^t ≠ 1.
(a) If o ∤ t, some ζ has ζ^t ≠ 1. Its block (A-rank ≥ 1) lies in Im(M^t − I), so c_t ≥ q.
    There are at most T ≤ 4oL such t, contributing ≤ 4oL·2^{−q/2}.
(b) If o | t, write t = o·t' with t' ≢ 0 mod T'. Then c_t = codim Fix(M'^{t'}).
    Sum over one period of M; each residue mod T appears at least once among t' mod T'.
    So this part is ≤ S₀(M') ≤ 2^{−1/2} + 4L·2^{−q/4} by Lemma C. ∎

**Corollary [proved, unconditional].** Let U be a translation-invariant Clifford QCA on qubits, on a ring of
q = 2^a cells with q ≥ q₀. Take a Haar-typical orthonormal eigenbasis (random within each eigenspace). Then
w.h.p. every eigenvector satisfies |⟨ψ|O|ψ⟩| ≤ C(M)·q·2^{−(q−s)/2} for every non-identity Pauli O of width
s ≤ (1−ε)q cells (Lemma A + Theorem + Lemma D; T ≤ 4oL keeps the union bound polynomial).
Caveat as before: this is typical-basis ETH. It holds even with local conserved quantities, unlike Tsuji's
nondegenerate strong ETH, and is consistent with our no-go for every eigenbasis.
* For other ring sizes T can be exponentially large (4088 at L = 28). Numerics are fine, but a proof would
  need Weil-type cancellation (cf. Tsuji). **[open]**
* Caveat: Lemma A makes even a conserved local Pauli average to ≈ 0 in every eigenspace. Typical-basis ETH
  can hold despite local conservation laws, so it is physically weaker than nondegenerate strong ETH.

### C7''. Ring sizes that aren't powers of two **[partly proved, partly sketched]**
Write q = 2^a·n with n odd. By CRT, R_q = ⊕_f F₂[y]/f^{2^a} over the irreducible factors f of y^n − 1. Each summand
is a local ring with residue field F_{2^{d_f}}, and M splits into blocks M_f. Write g_f = M(η_f) for a root η_f of f.
Factors come in two kinds: self-reciprocal (f = f*) or reciprocal pairs (f ≠ f*).

**Factorisation of S₀ [proved].** Bound each block weight by w_f(t) ≤ Σ_S ε_f(S)·1[o_S | t], summing over the
g_f-invariant sets S of eigenvalues fixed by t. Use lcm(a_i b_i) ≤ lcm(a_i)·∏b_i. This gives
1 + S₀ ≤ ∏_f (1 + η_f), with η_f := Σ_{S ≠ all} ε_f(S)·o_f/o_S.

**Heavy subgroup [proved].** Let the small blocks have total F₂-dimension K. The t at which only small blocks move
form a subgroup H. Summing that subgroup exactly turns its part into |H|·(a spectral projector of W = U^{T/|H|}).
Since W = W_small ⊗ (a Pauli), each of its eigenspaces has dim ≥ 2^{L−K/2−1}. So we need
∏_{large f}(1+η_f) − 1 ≤ 2^{−K/2−2}, not S₀ < 1. Small blocks (e.g. f = y+1, y²+y+1) are then harmless.

**Correction to the descent sketch.** On a self-reciprocal block, set K = F_{2^d} and σ = Frob^{d/2}
(σ(η) = η^{−1}). Evaluating M(y^{−1})^T J M(y) = J at η gives (g^σ)^T J g = J. The form h(v,w) = (v^σ)^T J w is
**Hermitian** over K/K₀, K₀ = F_{q₀}, q₀ = 2^{d/2}. So g ∈ U_{2m}(q₀), a unitary group, not Sp(q₀); the earlier
claim was wrong. For m ≥ 2, unitary tori on an orthogonal piece of dimension j have order ≈ q₀^j. A moving piece
of rank j costs weight q₀^{−j}, so partial pieces contribute ≈ 1 each and the trace bound is borderline,
exactly as for reciprocal pairs. **So for m ≥ 2 both block types are in the Weil regime.**

**Lemma E (one qubit per cell, det M = 1) [proved].** Let m = 1 and det M = 1 (no net shift).
* A self-reciprocal block has g ∈ SU₂(q₀) ≅ SL₂(q₀). A pair block (f ≠ f*) has g ∈ SL₂(2^d).
* In SL₂ over a field of characteristic 2, g^t ≠ I has rank(g^t − I) = 2 unless g^t is a transvection. A transvection
  power occurs only when g has a unipotent part, and then for at most 2 residues of t.
* Element orders are ≤ Q+1, where Q is the field size of the SL₂ (q₀ or 2^d).
* Weights: full rank costs 2^{−d} (self-reciprocal) or 2^{−2d} (pair); a transvection costs 2^{−d/2} (resp. 2^{−d}).
* Hence η_f ≤ (2^{d/2}+1)2^{−d} + 2·2^{−d/2} ≤ 4·2^{−d/2}, and similarly for pairs.
* With a 2-adic factor (q = 2^a n), run Lemma C's valuation argument inside each block over F_{2^d}[[π]]. Every
  level has c ≥ d (K-rank ≥ 1), so the level-1 term is ≤ 2^{−d/2}; the same η_f = O(2^{−d/2}) bound holds, up to
  poly(q) factors on the deeper levels.
Matches numerics: T = 63 (q = 13), 513 (q = 19), T_pair = 2047 (q = 23).

**Theorem F (m = 1, general ring) [proved].** Choose a degree threshold D and call blocks with d_f < D small.
Let K = 2^{a+1}·Σ_{small} d_f be their F₂-dimension, and suppose Σ_{d_f ≥ D} 2^{−d_f/2} ≤ c·2^{−K/2}.
Heavy subgroup H: d_E ≥ (|H|/T)·2^{L−K/2−2}.
By Lemma A, tr(U^t O) ≠ 0 forces c_t ≥ q − s. So |tr(P_E O)| ≤ (2^L/T)·Σ_{c_t ≥ q−s} 2^{−c_t/2}
≤ (2^L/T)·2^{−ε(q−s)}·∏_f(1+η_f^{(ε)}), where η^{(ε)} uses weights 2^{−c(1/2−ε)} and is still O(2^{−d(1/2−2ε)}).
**T cancels:** |tr(P_E O)|/d_E ≤ C·2^{K/2}·2^{−ε(q−s)}/|H|. T ≤ poly(q)·2^{L/2} keeps d_E ≥ 2^{L/2 − K/2 − O(log q)},
so Lévy concentration plus a union bound still work.
Conclusion: in a typical eigenbasis, w.h.p. |⟨ψ|O|ψ⟩| ≤ C·2^{K/2 − ε(q−s)} + 2^{−Ω(L)} for all Paulis of width s,
on every ring where y^n − 1 has few low-degree factors (e.g. n prime with ord_n(2) ≫ a + log n).

**Status after C7''.**
* m = 1 (one qubit per cell): typical-basis ETH on essentially all rings **[proved]**.
* m ≥ 2, power-of-two rings: **[proved]** (Lemmas C–D).
* m ≥ 2, other rings: partial unitary/GL tori make the trace bound borderline, so phase cancellation in
  Σ_t λ^{−t} tr U^t is needed. This is the genuine Weil/Kloosterman core; same flavour as Tsuji. **[open]**

### C7'''. Attacking the m ≥ 2 Weil core
**Tensor factorisation [proved].** The F₂ symplectic form ⟨v,w⟩ = [y⁰] v(y^{−1})^T J w(y) pairs V_f with V_{f*}.
So R_q^{2m} = ⊥_i V_i is an orthogonal sum of M-invariant nondegenerate pieces: one V_f for each self-reciprocal f,
and one V_f ⊕ V_{f*} for each pair. The Pauli group is a central product of the P(V_i), so H = ⊗_i H_i. U normalises
each tensor-factor algebra span P(V_i), so U = phase · ⊗_i U_i with U_i a Clifford on H_i.
The spectrum of U is the multiplicative convolution of the block spectra:
d_E(λ) = Σ_{∏μ_i = λ} ∏_i m_i(μ_i).

**Pair blocks are monomial [proved].** V_f and V_{f*} are complementary Lagrangians, with M = g ⊕ g^{−T}. Take
H_pair = L²(V_f) (Z-basis). Then U_pair|x⟩ = phase(x)|gx + b⟩ is a monomial matrix, so its spectrum comes from
orbits. U^o = c·Z^a (o = ord of the affine map) splits the points into two holonomy classes (a·x = 0 or 1).
Each class's free orbits contribute exactly once to every eigenvalue of that class. Only *prime* divisors enter
(Möbius over maximal subgroups, not all t):
  #non-free points ≤ Σ_{p | o} 2^{D − c_{o/p}} ≤ log₂(o)·2^{D−d}   (c ≥ d since the K-rank is ≥ 1).
So every eigenvalue that occurs has m(μ) ≥ (2^{D−1} − log₂(o)·2^{D−d})/o, and m(μ) ≤ that + log₂(o)·2^{D−d}.
This kills the "partial torus" borderline found in C7'' (e.g. g = g₁ ⊕ g₂ with coprime orders): a trace-sum bound
over all t is borderline there, but positivity of orbits needs only the ~log o prime levels.

**What remains [open, now sharply posed].**
(i) Self-reciprocal blocks are Weil representations of anisotropic unitary tori, with no invariant Lagrangian in
general, so orbit positivity is unavailable. The Gérardin character χ(g) = ±(−q₀)^{dim ker(g−1)} gives exact signs;
we need its restriction to ⟨g⟩ to be roughly equidistributed. Howe/Gérardin decompositions of ω|U_n should give it.
(ii) Singer-like blocks (o ≈ 2^D): per-block multiplicities are O(1), so d_E comes only from the convolution over
many blocks. Typical-basis ETH then needs equidistribution of ∏μ_i over the eigenvalue circle, i.e. near-uniformity
of the block spectral measures in Fourier space. This is a character-sum (Weil/Kloosterman) statement. It is the
precise form of the obstacle, and it is the same object Tsuji controls for Singer cycles.
Within the TI Clifford world, this is the last missing piece between the proved cases and typical-basis ETH on
every ring.

### C7''''. Singer/Kloosterman pair blocks: Weil gives thermal eigenvectors directly
Correction to C7''' (ii). "Fourier near-uniformity of block spectra" is just the trace sum again: ν̂(k) = tr U^k.
The right object is the block *eigenvectors*, not the block spectra.

**Gauge lemma [sketch].** On a pair block with Z-label space V_f, U = D_φ ∘ Perm_g with D_φ a diagonal Clifford
(Z/4-valued quadratic phase). Conjugating by D_r changes φ to φ + r − r∘g^{−1}. The induced action of g on
quadratic forms has eigenvalues ζ_i^{−(2^a+2^b)}. If none of them is 1 (true when the orbit orders are large),
φ can be gauged to a constant, so U ≅ c·Perm_g. A local Pauli X^aZ^b becomes X^aZ^{b'} with b' = b + B_r(a,·)
(still a Pauli; it may be nonlocal).

**Proposition G [proved modulo the gauge lemma; Weil bounds are standard].**
(1) *Irreducible (Singer-type) case.* Suppose χ_g is irreducible of degree 2m over F_Q, Q = 2^d. Then V_f ≅ F = F_{Q^{2m}},
g = multiplication by ζ of order o, and the orbits are the cosets of ⟨ζ⟩. Eigenvectors: ψ_{χ,C} ∝ Σ_{y∈C} χ(y)|y⟩.
Matrix elements:
  ⟨ψ_{χ,C}|X^aZ^{b'}|ψ_{χ',C'}⟩ = (1/o)·Σ_{y∈C, y+a∈C'} χ̄'(y+a)χ(y)(−1)^{Tr(β y)}.
Complete this over F* with characters of F*/⟨ζ⟩ and apply Weil (Perel'muter / Castro–Moreno: multiplicative
character of a degree-2 rational function times an additive linear character). The result is
≤ (2√|F| + 1)/o, unless χ = χ', a = 0 and β = 0 (the trivially non-thermal case O_pair = I).
The single exceptional eigenvector (χ trivial, b' = 0) is noted below.
(2) *Split case, m = 1* (the n ≡ 7 mod 8 numerics, T_pair = 2^d − 1). V = L₁ ⊕ L₂ and g(y₁,y₂) = (ζy₁, ζ^{−1}y₂).
Orbits lie on the hyperbolas y₁y₂ = const, and matrix elements are **twisted Kloosterman sums**
Σ_{x∈F*_Q} χ(x)ψ(αx + β/x), which are ≤ 2√Q. Normalised by 1/o = 1/(Q−1) this gives ≤ 3/√Q.

**Consequence (any ring with one good pair block of degree d > s).** By C7''' the eigenvectors can be taken to be
product vectors ⊗_i ψ_i, with the pair-block factor from (1) or (2). A width-s Pauli O = ⊗O_i has O_pair ≠ I because
d > s. So in this **product eigenbasis every eigenvector has |⟨O⟩| ≤ 3·o^{−1}√|F|** (all of them, no
typical-basis averaging), except those whose pair factor is the trivial-character vector with b' = 0.
* |tr(P_E O)|/d_E is an average of such diagonal entries, so it obeys the same bound without any S₀ hypothesis.
  This bypasses the borderline of C7''.
* Typical bases inside each E then follow from Lévy concentration, provided d_E is large.
* If d_E is small, *every* eigenbasis is fine: |⟨Ψ|O|Ψ⟩| ≤ ‖P_E O P_E‖ ≤ d_E·max entry.

**Status.** For m ≥ 2, the open core now reduces to:
(a) gauge lemma: now proved, see below;
(b) self-reciprocal (unitary-torus) blocks, which need the analogous sums over norm-one tori
    (Gauss-sum evaluations should work);
(c) whether local O can have b' = 0, which would make the trivial-character vectors genuine non-thermal
    exceptions (see the correction below: they are a ~1/o fraction).
Numerics are not informative at reachable sizes: the smallest pair ring is n = 7 with d = 3, where 3/√8 ≈ 1.

**Gauge lemma [proved] (replaces the sketch above).** Let 𝒬 be the Z/4-module of Z/4-valued quadratic functions
on the label space V. Diagonal Cliffords are e^{iθ}·i^{Q(x)} with Q ∈ 𝒬. A pair-block Clifford is
U|x⟩ = ω(x)|gx + b⟩. Since g − I is invertible, conjugating by X^c with (g−I)c = b removes b, leaving
U = e^{iθ} D_Q Perm_g. Conjugating by D_r replaces Q with Q + (r∘g − r).
The group ⟨g⟩ has odd order o, and o is invertible mod 4. So the averaging idempotent e = o^{−1}Σ_k (g^*)^k splits
𝒬 = 𝒬^g ⊕ (g^* − 1)𝒬, and Q can be gauged to its invariant part Q^g. Structure of Q^g:
* Its mod-2 part is a g-invariant linear form. That form is 0, because g has no eigenvalue 1.
* So Q^g = 2q with q a g-invariant F₂ quadratic form, i.e. (−1)^{q} is **constant on orbits**.
* Hence U ≅ e^{iθ}·(orbit-constant sign)·Perm_g, and D_Q^g commutes with Perm_g.
* Invariant alternating forms exist exactly when ζ_iζ_j = 1 for some pair of eigenvalues. This happens in the
  split m = 1 case (ζ, ζ^{−1}), but the residual sign is orbit-constant, so it doesn't matter.
Proposition G therefore holds without the sketch: eigenvectors are characters on orbits (twisted by the orbit
sign), and the matrix elements are the same Weil/Kloosterman sums.

**Correction (exceptional vectors).** The trivial-character vectors are ψ_{1,C} for each orbit C, tensored with
*anything* in the other blocks. So they are a fraction ≈ 1/o of all eigenvectors, not O(2^m).
On them, ⟨X^aZ^{b'}⟩ = (1/o)·Σ_{y∈C, y+a∈C}(−1)^{b'·y}, which is ≈ 1 when b' = 0.
Here b' = b + B_r(a,·), where r = gauge solution (r is not local).
**Open (decisive):** is b + B_r(a,·) ≠ 0 for every local (a,b)? If yes, Prop. G gives thermal product eigenbases on
those rings. If some local O has b' = 0, those vectors are genuine non-thermal eigenstates in the product basis.
Even then they need not violate strong ETH for every basis: it depends on whether they sit in large eigenspaces
that can be rotated.

**Theorem H (the b' question, resolved in the generic case) [proved].** Pair block W = V_f ⊕ V_{f*}, g = M|_{V_f}.
Assume (★): no two eigenvalues of g (over the algebraic closure) satisfy ζ_iζ_j = 1.
(★) holds for generic M. The symplectic condition only relates M(η) to M(η^{−1}), i.e. it ties the f-block to the
f*-block; it puts no constraint inside V_f. (★) fails in the split m = 1 case.
Then **b' ≠ 0 for every Pauli O whose V_f-component v_f is nonzero; in particular for every non-identity Pauli
of width s < deg f.**
*Proof.*
(1) (★) ⇔ there are no nonzero g-invariant alternating forms on the labels. So Q^g has zero polarisation, and
    the gauged U = phase·Perm_g up to a character, which still normalises the label-shift group.
(2) Hence the shift group is P(Λ_U) for an M-invariant Lagrangian Λ_U transverse to V_f.
(3) An invariant transverse Lagrangian is the graph of a g-equivariant map V_{f*} → V_f. Such a map is nonzero
    only if g and g^{−T} share an eigenvalue, which (★) excludes. So Λ_U = V_{f*}.
(4) b' = 0 means O_pair ∈ P(Λ_U) = P(V_{f*}), i.e. v_f = 0. A local v of width s < deg f with v ≡ 0 mod f in every
    component is v = 0. ∎
**Corollary (strong ETH in the product eigenbasis) [proved under (★)].** Every orbit-character eigenvector
(trivial characters included) has |⟨O_pair⟩| ≤ (2√|F| + 2)/o_min, by Weil / Gauss periods with b' ≠ 0.
For a single Singer orbit, the trivial-character vector is (√(o+1)·S − |0⟩)/√o with S the stabiliser state of
V_{f*}; there ⟨S|O|S⟩ = 0 and the bound is ≤ 3/o.
**So on any ring with a pair block f of degree d > s satisfying (★) and o_min ≫ √|F|·poly(d), the product eigenbasis
of U is thermal for every Pauli of width s, with error O(√|F|/o_min).** This is a translation-invariant Clifford
circuit with strong ETH in an eigenbasis. Note it is a *chosen* basis: whether every eigenbasis works depends on
the eigenspace sizes, since the other blocks add degeneracy.
Still open: (★)-violating blocks (split m = 1, self-reciprocal unitary tori), and verifying o_min ≫ √|F| for an
explicit circuit and ring. The latter needs the order of M(η), which is computable (polynomial in d).

**Explicit instance: the 4-layer window-5 circuit on prime rings n ≡ 7 mod 8 [computed + proved modulo Weil
bookkeeping].** Code: code/clifford_eth/prime_rings/ (mpoly.py extracts M(y), star.py, glide.py, gcheck.py,
quad.py, quad2.py).
* M(y) extracted from the stim tableau, m = 2.
* For n = 7, 23, 31, 47, 71, 79, 103, the pair block f satisfies (★). Its characteristic polynomial over K = F_{2^d}
  always has a linear factor with root η, of order n.
* **Discovery: an exact local glider.** M(y) has eigenvalue y over F₂(y). Its eigenvector is a 13-site Pauli on 8 cells
  with U O U† = −τ O τ† (checked in stim). The glider module has local generators from width ≈ 5 cells on.
  The minus sign forces ⟨O⟩ = 0 in every joint (U, τ) eigenvector.
* For n = 47, 71, 79, 103 the rest of the f-block splits into a Singer line ℓ' (order 2^d − 1, |F| = 2^d) and an
  irreducible quadratic W_q (root order ≈ 2^{2d}, |F| = 2^{2d}).
* Rank computations (n = 47, 71): every local Pauli of width ≤ 4 cells has nonzero W_q component. At width s ≥ 8 the
  local Paulis with zero non-glider component form exactly the glider module (dims 4, 8, 12 at s = 8, 12, 16).
* A local v of width < d − deg M lying in the glider line mod f is a global glider, since (M(y) − y)v(y) has
  degree < d and is divisible by f.
**Theorem I (this circuit, these rings).** Take the joint (U, τ) product eigenbasis: orbit characters of the
abelian group ⟨g, η⟩ on each sub-block (ℓ, ℓ', W_q, f*-side, y+1 block). Then every eigenvector satisfies
|⟨O⟩| ≤ 2^{1−d/2} for every non-identity Pauli of width s < d − O(1) cells.
* Glider Paulis give exactly 0.
* Every other Pauli has a nonzero ℓ' or W_q component, so a Weil / Gauss-period factor is ≤ (2√|F| + 2)/o.
* (★) and Theorem H rule out b' = 0.
d ≈ (n−1)/2 here, so the error is ≈ 2^{−L/8}, with L = 2n qubits.
**So this translation-invariant Clifford circuit satisfies strong ETH (in an eigenbasis) on these prime rings.**
It violates it on every eigenbasis of the power-of-two rings (no-go, C6). Ring arithmetic decides.
Caveats:
* This is one chosen eigenbasis. Eigenspaces are degenerate, so other eigenbases can be non-thermal (e.g. glider
  stabilizer states).
* Weil bookkeeping for subgroup-coset sums with ≤ 3 cosets is routine but not written out.
* If the glider sign were +, U τ^{−1} would conserve a local operator and this argument would fail.

**Weil bookkeeping for Theorem I [proved; simultaneous gauge for ⟨g, τ⟩ sketched].**
Each sub-block is a field F (|F| = Q), with g and τ acting as multiplication by elements generating a subgroup
G ≤ F* of index e. Orbits are cosets C of G (plus 0). Joint eigenvectors on C are (1/√|C|)Σ_{y∈C} χ(y)|y⟩ for a
character χ of G. Matrix element of X^aZ^{b'}:
  S/|C|,  S = Σ_{y∈C, y+a∈C'} χ(y) χ̄'(y+a) ψ(Tr(b'y)).
Write 1_C(y) = e^{−1}Σ_θ θ(y/c) over characters θ of F*/G, and extend χ, χ' to F*. Then S is an average of
complete sums Σ_y X(y)X'(y+a)ψ(Tr(b'y)), each bounded as follows.
* a ≠ 0, and not (X, X' trivial and b' = 0): ≤ 2√Q (Weil; Jacobi sums give √Q when b' = 0).
* a ≠ 0, X and X' trivial, b' ≠ 0: ≤ 2.
* a = 0: a Gauss sum, ≤ √Q when b' ≠ 0; 0 when b' = 0 and χ ≠ χ'.
The only large term, Q − 2, needs b' = 0, which Theorem H excludes. So |S|/|C| ≤ (2√Q + 2)/|C| ≤ (2√Q + 2)·e/(Q − 1).
For this circuit e ≤ 3, so the stated bound 2^{1−d/2} holds up to a constant.
Gauge: G is abelian of odd order and the coefficients form a 2-group, so the averaging idempotent over G splits
the phase module. This is the same argument as the single-element gauge lemma. Full write-up of the projective
twist (U^o = Pauli) still to do.

**Glider sign is not intrinsic [checked].** U can be dressed by a translation-invariant Pauli layer without changing M.
This flips the glider sign by (−1)^{⟨p, v(1)⟩}. Here v(1) ≠ 0 (11 X/Y entries), so the dressed circuit Z^{⊗L}·U has
U O U† = +τ O τ†. Then U τ^{−1} conserves a local operator, and Theorem I's glider case fails. Whether strong ETH
(in some basis) survives for the dressed circuit is open. So **Theorem I is a statement about the specific circuit,
signs included.**

**How common are gliders? [numerical]** In 40 random 4-layer brickwork circuits (m = 2), 15 have M with an eigenvalue
y^k (|k| ≤ 5) over F₂(y). Some of these have k = 0, a genuine local conserved quantity; the rest are moving gliders
with k = ±1, ±2. So gliders are common, not exceptional. randglide.py.
Theorem H/I needs, for each glider, either a − sign or an argument for the + sign. The + case is the next open point.

**Theorem J (sign-free: typical eigenbasis, any Pauli dressing) [proved, same rings as Theorem I].**
For U or any translation-invariant Pauli dressing of it, on n = 47, 71, 79, 103, a Haar-typical eigenbasis is w.h.p.
thermal for every Pauli of width < d − O(1) cells, with error
O(2^{1−d/2}) + 2n·2^{−d} + O(√(L/d_E)), where d_E ≥ 2^d/(2n).
*Proof.* Using the block/sub-block tensor factorisation, tr(P_E O) = Σ_{∏μ_i = λ} ∏_i tr(P^{(i)}_{μ_i} O_i), and d_E is
the same sum with O_i → I. So it suffices that each product term has one sub-block i with
|tr(P_μ O_i)|/m_i(μ) small.
* Glider sub-block ℓ (g = η, order n): U_ℓ^t has no fixed points for t ≢ 0 mod n, so |tr(U_ℓ^t O_ℓ)| ≤ 1 by the
  Clifford trace formula. Also tr O_ℓ = 0. Hence |tr(P_μ O_ℓ)| ≤ 1, while m_ℓ(μ) ≥ (2^d−1)/n − 1.
  The ratio is ≤ 2n·2^{−d}. **No gauge and no sign enters.**
* If O_ℓ = I (zero glider component), use ℓ' or W_q. There m(μ) is small and the ratio is a diagonal matrix
  element, bounded by Weil + Theorem H as above. (★) depends only on M, so dressing doesn't matter.
* d_E ≥ min m_ℓ ≥ 2^d/(2n) ≈ 2^{n/2}/n ≫ L, so Lévy concentration plus a union bound over 2^L vectors and
  poly·4^s Paulis gives the claim. ∎
**Consequence:** the glider-sign problem only affects the specific product basis. Gliders actually *help*
typical-basis ETH: their sub-block supplies exponential degeneracy, and their traces are at most 1.
This answers open question 1 at the typical-basis level, for both signs.

**Lemma K (one good block suffices) [proved].** Write the spectral data blockwise:
tr(P_E O) = Σ_{∏μ_i=λ} ∏_i tr(P^{(i)}_{μ_i}O_i) and d_E = Σ ∏_i m_i(μ_i).
Suppose one block j has |tr(P^{(j)}_μ O_j)| ≤ ε·m_j(μ) for every μ. Since ‖O_i‖ = 1 gives |tr(P^{(i)}_μ O_i)| ≤ m_i(μ),
we get |tr(P_E O)| ≤ ε·d_E. **No control is needed on any other block.** In particular, the self-reciprocal
unitary-torus blocks can be ignored whenever some other block (or sub-block) is good for O.

**Lemma L (small-order fixed-point-free pieces are good; trace formula only) [proved].** Let W be a g-invariant
nondegenerate symplectic piece of F₂-dim D, with Hilbert factor of dimension 2^{D/2}. Suppose g|_W has order o and
g^t|_W has no nonzero fixed vector for 0 < t < o. Then:
* |tr(U_W^t)| ≤ 1 and |tr(U_W^t O_W)| ≤ 1 for t ≢ 0, and tr O_W = 0 for O_W ≠ I;
* m(μ) ≥ (2^{D/2} − (o−1))/o and |tr(P_μ O_W)| ≤ 1;
* so the ratio is ≤ 2o·2^{−D/2} once o ≤ 2^{D/2−1}.

**Theorem M (circuits with a glider, odd rings) [proved].** Suppose M has an eigenvalue y^k, k ≠ 0, over F₂(y), with
right and left eigenvectors w, u ∈ F₂[y]^{2m}; take the eigenvalue simple. Ring: n odd. In each block f the glider
line ℓ_f is a nondegenerate piece:
* in a pair block, ℓ_f ⊕ ℓ_{f*} is a Lagrangian pair;
* in a self-reciprocal block, the eigenvalue η^k is self-paired (σ(η^k) = η^{−k}), so its simple eigenline is
  nondegenerate.
Its order is n/gcd(k,n), and all nontrivial powers are fixed-point-free, so Lemma L applies with D = 2d or d.
A local O = P(v) has a nonzero ℓ_f component iff f ∤ u^T v. Take deg(u^T v) < d with u^T v ≢ 0.
**Then a Haar-typical eigenbasis is thermal for O with error ≤ 2n·2^{−d/2} + concentration.** This holds for both
block types and every Pauli dressing, with no Weil input. Here d = the smallest degree of a factor of y^n − 1 other
than y+1.
Uncovered: O with u^T v ≡ 0 (a codimension-(s+w) subspace of width-s Paulis, i.e. a ~2^{−s} fraction). For these
the glider gives nothing, and one needs the non-glider sub-blocks: Weil (pairs, Theorem J) or the unitary tori
(self-reciprocal, still open).
Applies to the 4-layer circuit on all odd rings, including the self-reciprocal primes n = 11, 13, 19 (ord_n 2 even),
for all O outside ker u^T.

**Piece decomposition.** Assume g is semisimple and multiplicity-free on a block. This holds for all blocks f
not dividing disc_λ χ_M(λ, y), i.e. for all but finitely many f. Then the block splits into irreducible
F₂[g]-pieces of two kinds:
* (a) self-dual pieces W ≅ F_{Q²}, with g = multiplication by ζ, ζ^{Q+1} = 1;
* (b) pairs of mutually dual pieces, forming a Lagrangian pair: the monomial picture applies.
For an irreducible piece, (★) is automatic: an invariant alternating form would make the piece self-dual.

**Pair pieces are always good [proved].** Take a pair piece with label field F_{Q'} and g of order o.
Lemma L gives ratio ≤ 2o/Q'. The Weil coset sums give a per-vector bound ≤ (2√Q' + 2)/o. So
min(2o/Q', 2√Q'/o) ≤ 2Q'^{−1/4} for every o.

**Self-dual pieces: char-2 Kurlberg–Rudnick bound [numerically verified; proof sketched].**
* SL₂(F_Q) ⊂ Sp(W), and the Clifford representation restricted to it is the Steinberg representation (dim Q,
  character −1 on non-split torus elements). It is linear for Q ≥ 8, since the Schur multiplier is trivial.
* Steinberg restricted to the non-split torus C (order Q+1) contains each nontrivial character once.
* A diagonal element ⟨ψ_χ|W(v)|ψ_χ⟩ = (Q+1)^{−1} Σ_{c∈C} χ̄(c)·tr(U_c W(v)). For c ≠ 1,
  tr(U_c W(v)) = −i^{q_c(v)}, a Cayley-transform quadratic phase.
* Writing i^{q} through two additive characters turns this into Weil sums on the conic C, giving
  |⟨ψ_χ|W(v)|ψ_χ⟩| ≤ ~2/√Q. Still to do: the explicit algebraic form of the odd part of q_c.
* Numerics (unitary_torus/kr.py, the exact Clifford for multiplication by a generator of C, all eigenvectors, all Paulis):
  max |⟨P⟩| = 0.616, 0.577, 0.447, 0.334, 0.241 at Q = 4, 8, 16, 32, 64, against 2/√Q = 1, 0.707, 0.5, 0.354, 0.25.
  The spectrum is nondegenerate. The bound holds and is nearly saturated.
* If ⟨g⟩ ⊊ C, the g-eigenspaces are sums of C-character lines, so per-vector bounds in the C-eigenbasis still hold.

**Theorem N (generic TI Clifford QCA, every odd ring) [proved modulo the char-2 KR step].**
Assume χ_M(λ,y) is squarefree over F₂(y) and has no root λ = 1 (no local conserved quantity).
Let d = the smallest degree of a factor of y^n − 1 other than y+1, and assume d is larger than s + O(1) and larger than
the degrees of the finitely many bad factors.
Then **there is an eigenbasis of U in which every eigenvector satisfies |⟨O⟩| ≤ C·L³·2^{−d/4} for every
non-identity Pauli of width s.** The basis is built as follows:
* Eigenspaces with d_E ≥ L³: Haar-typical vectors, controlled by Lemma K + good pieces + Lévy.
* Eigenspaces with d_E < L³: the product basis, controlled per vector. Every piece meeting O then has order
  o ≥ Q/L³, because a small-order piece would force d_E ≥ Q/o. So the per-vector Weil/KR bounds apply.
For n prime, d = ord_n(2) ≥ log₂ n, so the error → 0 on all large prime rings.
**Contrast with the no-go:** on power-of-two rings every eigenbasis fails at some finite range. On odd rings (generic
M) a thermal eigenbasis exists. Ring arithmetic decides strong ETH for TI Clifford circuits.
Caveats:
* "Some eigenbasis", not every one.
* Non-generic M (repeated eigenvalues, an eigenvalue 1) is excluded.
* The char-2 KR step needs its algebraic write-up.
* For the 4-layer circuit, check squarefreeness of χ_M (the glider factor λ + y is simple; the rest is untested).

**Char-2 KR step: what was established [partial].**
* |⟨ψ_χ|W(v)|ψ_χ⟩| depends on v only through N(v) ∈ F_Q*. Reason: C acts transitively on each norm circle, and the
  conjugation signs do not depend on c.
* The odd part of the trace phase is constant in c. Writing tr(U_cW(v)) via W(u)U_cW(u)† with u = (c^{−1}−1)^{−1}v,
  the odd part of the Pauli cocycle is the symplectic form ⟨c^{−1}u, u⟩ = Tr_{F_Q}(N(u)(c + c^{−1})).
  Since N(u) = N(v)/(c + c^{−1}), this equals Tr_{F_Q}(N(v)), independent of c.
* Numerics (phase.py, Q = 32) agree: tr(U^jW(v))/tr(U^j) = ±i·(−1)^{Tr(N(v)/(c+c^{−1}))}·(residual sign).
  The residual sign is **not** an F_Q-additive character of any simple rational function of s = c + c^{−1}
  (brute force over β·w(s) for six candidate w). It is a genuinely Z/4 (Galois-ring) phase.
* So the needed estimate is a mixed character sum over the conic C of the form Σ_c χ̄(c)·i^{Tr₄ R(ĉ)},
  with R rational in Teichmüller coordinates of GR(4, k).
  - Route: the Schrödinger model on L²(F_Q) w.r.t. the Lagrangian F_Q ⊂ F_{Q²}, Bruhat-decomposed kernels with
    Galois-ring Gauss sums, then a Weil bound for Artin–Schreier–Witt covers of the conic (cf. Kumar–Helleseth–
    Calderbank for polynomial sums over GR(4, k)).
* Literature check: Gurevich–Hadani prove the KR bounds only in odd characteristic (math-ph/0404074,
  math/0612765). They construct the char-2 Weil representation (0808.1664), but I found no char-2 bound.
  **This lemma appears to be new, and it is the one remaining gap in Theorem N.**
  Numerically it holds and is nearly saturated up to Q = 64.

**Char-2 KR lemma: sharper evidence and failed proof routes.**
* Numerics (kr2.py), one v per norm class N(v) ∈ F_Q* (justified above):
  max·√Q = 1.975 at Q = 128 and 1.991 at Q = 256, on top of the earlier 1.23, 1.63, 1.79, 1.89, 1.93 at Q = 4…64.
  This is the signature of a curve point count with |error| ≤ 2√Q (genus-1 / Kloosterman type).
  **Precise conjecture:** |⟨ψ_χ|W(v)|ψ_χ⟩| ≤ 2√Q/(Q+1) for all χ and all v ≠ 0.
* Routes tried and abandoned:
  (i) A 4th-moment / additive-energy bound. Computing the energy via Σ_c ρ(c) ⊗ ρ(c)^{−1} just returns
      (Q+1)³Σ|f|⁴, which is circular. A genuine energy bound needs the same arithmetic geometry.
  (ii) Identifying the representation as Steinberg of SL₂(F_Q). The lift g ↦ U_g is only defined up to Paulis
      (Clifford/Pauli extension). With the naive lift, unipotents have |tr| = √Q, which is impossible for a linear
      rep of SL₂(F_Q) of dimension Q. Only the cyclic torus has a canonical lift. The Steinberg description
      therefore needs a careful Pauli-twisted lift (cf. Gurevich–Hadani's char-2 group ASp ⊃ Sp), so it isn't free.
* The remaining route is direct: Galois-ring Gauss sums plus a Weil bound on the Artin–Schreier–Witt cover of the conic.
  The constant 2 indicates the relevant cover has genus 1 per character. **Open; the only gap in Theorem N.**

**RETRACTION (same session).** The "structure lemma" below is **false**. hfit.py computed matrix ranks with
np.linalg.matrix_rank on galois arrays stacked by np.hstack, which gives ranks over the reals, not over F₂. So
"solvable" meant nothing. A brute force over all β ∈ F_{Q²} at Q = 32 (beta2.py) finds **no** β with
h_v(c) = Tr(β c) + const, for any of 10 tested v. The bullets below are kept only as a record. What survives:
the conditional Weil computation (*if* the phase were an additive character, the bound would be exactly 2√Q),
and the numerics (max·√Q → 1.99). The phase is genuinely of Galois-ring (Z/4) type. Status reverts to
"char-2 KR conjectured, constant 2, open".

**Char-2 KR: (retracted) curve identification.**
* Because the odd part of the phase is constant, τ(c) := tr(U_cW(v))/tr(U_c) = κ_v·(−1)^{h_v(c)} with h_v: C → F₂.
* **Structure lemma (fit):** h_v(c) = Tr_{F_{Q²}/F₂}(β_v·c) + const for some β_v ∈ F_{Q²}.
  The fit is an F₂-linear solve with ≈ 2k+1 unknowns. On C, c^{−1} = c^Q, so the c^{−1} term is redundant.
  It is overdetermined at Q = 32 (32 equations) and Q = 64 (64 equations; four v's), and solvable in every case.
  hfit.py. (Q = 16 is underdetermined and not evidence.) **Proof of the structure lemma: open.**
  It should follow from the Cayley-form expression of tr(U_gW(v)) together with the constant odd part.
* **Given the lemma, the char-2 KR bound follows:** (Q+1)·⟨ψ_χ|W(v)|ψ_χ⟩ = κ'·Σ_{c∈C∖1} χ̄(c)·ψ(Tr_{F_Q}(β c + β̄ c^{−1})).
  This is a twisted Kloosterman sum on the anisotropic torus. On the conic C ≅ P¹_{F_Q}, the phase function
  βc + β̄/c has two simple poles (the conjugate pair at infinity), and χ is tamely ramified at the same two points.
  So Weil gives |Σ| ≤ (1 + 1 + 2 − 2)√Q = 2√Q, hence |⟨ψ_χ|W(v)|ψ_χ⟩| ≤ (2√Q + 1)/(Q+1).
  **This matches the observed constant (max·√Q → 1.99) exactly.**
* Numerics at Q = 8 and 16: (Q+1)⟨P⟩ takes values in Q(ζ_{Q+1}) (e.g. ±√3, ±3√3 at Q = 8), consistent with
  character sums over C.
**Status of Theorem N:** (retracted) reduction to the structure lemma. Theorem N remains conditional on the char-2 KR bound.

**Char-2 KR: corrected structure lemma (exact brute-force fits) + Weil ⇒ sharp bound.**
* Why the retracted fit had to fail: τ(c^{−1}) = conj τ(c) = −τ(c), because τ ∈ {±i}·const. So h(1/c) = h(c) + 1:
  h is *antisymmetric* under inversion, and no function of s = c + c^{−1} (nor any Tr(βc)) can fit it.
  The natural antisymmetric coordinate is the char-2 Cayley transform t = c/(1+c), which satisfies t(1/c) = 1 + t(c).
* **Structure lemma [exact, brute force over all γ, every equation checked; no rank computations]:**
  for c ∈ C∖{1}, tr(U_cW(v))/tr(U_c) = κ_v·(−1)^{Tr_{F_{Q²}/F₂}(γ_v·c/(1+c))}.
  Verified for 5 v's at Q = 16, 4 v's at Q = 32, 5 v's at Q = 64. At Q = 64 that is 64 equations against a function
  space of dimension ≈ k+1, so a chance fit is impossible. fitt.py, fitz4.py.
  **Proof: open.** Note u = (c^{−1}+1)^{−1}v = t·v is exactly the vector in the W(u)U_cW(u)† trick, so the phase is a
  function of t·v. A proof should show its even part is F₂-linear in t.
* **Weil step [proved].** Tr_{F_{Q²}/F₂}(γt) = Tr_{F_Q/F₂}(F(c)) with F(c) = Tr_{Q²/Q}(γt) = (γc + γ̄)/(1 + c).
  On the conic C ≅ P¹_{F_Q}, F has a single simple pole (at c = 1, which is excluded since tr W(v) = 0 there).
  χ (a character of the norm-one torus) is tamely ramified at the two conjugate points at infinity.
  The Weil bound for mixed sums on P¹ is (Σ_poles(ord+1) + #tame points − 2)√Q = (2 + 2 − 2)√Q = 2√Q.
  If γ ∈ F_Q, F is constant and the sum is O(1).
  **Hence |⟨ψ_χ|W(v)|ψ_χ⟩| ≤ 2√Q/(Q+1)**, exactly the observed constant (max·√Q = 1.975, 1.991 at Q = 128, 256).
**Status:** char-2 KR, and with it Theorem N, is proved *modulo the structure lemma*, which is now a clean,
exactly-verified identity for a single Clifford trace.

**Structure lemma, fully explicit [exact fits].** Only g_v := γ_v + γ̄_v ∈ F_Q is determined, because
γ ↦ Tr(γt) on T₁ = {t : t + t̄ = 1} is fixed modulo F_Q. Extracting it for 15 v's at Q = 32 gives **g_v = N(v)
exactly** (gv.py; ratios against N^{−1}, N², √N and v² + v̄² are all non-constant). Equivalently:
  tr(U_c W(v)) = tr(U_c)·κ_v·(−1)^{ω(θ₀ t v, v)},   t = c/(1+c),  ω(x,y) = Tr(x ȳ),  any θ₀ with θ₀ + θ̄₀ = 1.
So the even part of the trace phase is the symplectic form evaluated on the Cayley-transformed vector. This is
the exact char-2 analogue of the odd-characteristic formula ψ(½ω(κ(g)v, v)).
The odd part is ω(tv, v) = Tr_{F_Q}(N(v)), constant (proved earlier). The even part is ω(θ₀tv, v), where θ₀ picks out
the "half" that char 2 cannot divide by.
Proof plan: a lift of g ↦ U_g with this Cayley trace formula should be exactly the Gurevich–Hadani char-2 Weil
representation (0808.1664), restricted to the torus. Their formula for tr(ρ(g)π(v)) for g − 1 invertible would
then finish it. Not yet checked against their paper.

**Structure lemma: Galois-ring Bruhat computation [partial].** Code: unitary_torus/galois_ring_bruhat.py.
It builds GR(4,k) by a Graeffe lift, uses Teichmüller phases i^{Tr₄(γ̂â²)}, and works in L²(F_Q).
* Coordinates. V = F_Q ⊕ θF_Q with θ + θ̄ = 1, n = N(θ). Then ω = Tr(xy' + yx'), and the Cayley coordinate is
  t = θ + τ₀ with τ₀ = (1+a)/b for c = a + θb.
* Bruhat: g_c = R(a/b)·D(1/b)·J·R((a+b)/b), so U_c ∝ F·P_μ·F·S_λ·P_{μ'}·F.
* Key simplifications from a(a+b) + nb² = 1: λ = τ₀² + τ₀ + n and μ' = τ₀² + n + 1, and the quadratic Gauss-sum
  coefficient collapses (w = √n is constant).
* With *Teichmüller* parameters this gives a phase of tr(U_cW(v))/tr(U_c) that is affine in τ₀. Verified exactly:
  the operators implement g (12/12 checks), and the phase is affine for every tested v at Q = 8, 16.
* **But** that lift is not a homomorphism on C. Its Pauli defect p_c (with U_{ζ^j} ∝ W(p_c)·U^B_c) is far from
  affine in τ₀ (28464 affine violations at Q = 16). So this does not yet prove the lemma for the cyclic
  (homomorphic) lift.
* Fix (in progress): use the homomorphic lift of Gurevich–Hadani type. Lift c to the Teichmüller norm-one torus in
  GR(4, 2k) and Bruhat-decompose with the *Galois-ring* entries μ̃, λ̃, μ̃' (not Teichmüller lifts of μ, λ, μ').
  Then μ̃ + μ̃' = 1 + 2μ exactly, the quadratic coefficient becomes 1 + 2τ₀, and the trace ratio reduces to checking
  that Tr₄(μ̃ŷ₀²) − Tr₄(τ̂₀²ŷ₀²) − 2Tr(τ₀^{3/2}y₀) is affine in τ₀. That is a finite Galois-ring identity, still to do.

**Structure lemma = (A) + (B) [A proved; B exact numerically].**
* Lift comparison [proved]. g = c has no fixed vectors, so every lift W(p)U^B_c of g equals ±W(q)U^B_cW(q) with
  q = (1+c)^{−1}p. Such a conjugation multiplies the trace ratio by (−1)^{ω(q,v)} and leaves tr(U) unchanged. So for
  the cyclic (homomorphic) lift U_c ∝ W(p_c)U^B_c:
    τ_c(v) = ± τ^B_c(v)·(−1)^{ω(q_c, v)},  with q_c = (1+c)^{−1}p_c.
* (A) τ^B_c(v) is affine in τ₀. Proved by the Bruhat/Galois-ring computation above; exact numerics at Q = 8, 16.
* (B) **q_c is F₂-affine in τ₀.** Exact: 0 affine violations at Q = 8 and Q = 16 (qtest.py). p_c itself is *not*
  affine; dividing by 1+c is what makes it affine. q_c is not F_Q-semilinear (it is not a single Frobenius twist
  of τ₀), just F₂-affine.
* (A) + (B) ⇒ structure lemma ⇒ (Weil, proved) char-2 KR ⇒ Theorem N.
* **Remaining:** prove (B). It says the 2-cocycle of the Bruhat lifts on C is the coboundary of a cochain that is
  affine in the Cayley coordinate. The natural proof is the GR(4,2k) homomorphic lift (Gurevich–Hadani-type).

**STRUCTURE LEMMA PROVED (modulo homomorphy of the Galois-ring Bruhat lift).** Code: grhom.py.
*Lift.* Take the Teichmüller lift c̃ = ã + θ̃b̃ ∈ GR(4,2k) = GR(4,k)[θ̃] of c; it equals (any lift)^{Q²}. Then
U_c := F·P_{μ̃}·F·S_λ·P_{μ̃'}·F, where μ̃ = ã/b̃, μ̃' = μ̃ + 1, λ = b^{−1} are taken in GR(4,k) and
P_γ = diag(i^{Tr₄(γ â²)}).
Exact checks at Q = 8, 16: it implements g (6/6) and is homomorphic on C up to scalars (8/8 random products).
This is the expected restriction of the Gurevich–Hadani homomorphism Sp(Ṽ) → ASp(V) over W₂ (0808.1664, §1.5).
By H¹(C, V) = 0 (|C| odd), any homomorphic lift equals the cyclic lift up to one fixed Pauli conjugation, which
multiplies τ_c(v) by a c-independent sign.
*Computation.* Write v = (x₀, y₀), so N(v) = x₀² + x₀y₀ + ny₀², and set τ₀ = (1+a)/b.
* tr(U_cW(v)) ∝ Σ_a i^{E(a)} with E(a) = Tr₄((μ̃ + μ̃' + 2λ̂)â²) + 2Tr(a(x₀ + (λ+μ')y₀)) + Tr₄(μ̃'ŷ₀²).
* μ̃ + μ̃' + 2λ̂ = 1 + 2τ̂₀, so the quadratic part is Tr₄(â²) + 2Tr(√τ₀·a). Completing the square
  (Tr₄((a+e)^²) = Tr₄(â²) + Tr₄(ê²) + 2Tr(ae)) gives the phase i^{−Tr₄(ê²)} with e = x₀ + (1+τ₀)y₀ + √τ₀.
* Divide by the v = 0 value i^{−Tr₄(τ̂₀)}.
* Use the exact GR norm relation ã(ã+b̃) + ñb̃² = 1. It gives μ̃ = (τ̃₀² − ñ)(1 + 2τ̃₀), hence
  μ̃' = 1 + τ̃₀² − ñ + 2(τ₀³ + nτ₀). Also τ̃₀² = τ̂₀² mod 4.
* All τ̂₀²ŷ₀² terms cancel, and all τ₀³y₀² terms cancel (2 ≡ −2). What is left is
    τ_c(v) = const_v · (−1)^{Tr_{F_Q}(N(v)·τ₀)}.
This is exactly the numerically found g_v = N(v). ∎ (Numerics confirm the final formula: grhom.py at Q = 8, 16 gives
g = N(v) for every tested v; earlier direct cyclic fits cover Q = 16, 32, 64.)
**⇒ char-2 Kurlberg–Rudnick:** |⟨ψ_χ|W(v)|ψ_χ⟩| ≤ 2√Q/(Q+1), by Weil on the conic (see above).
**⇒ Theorem N holds.** Its remaining external input is the homomorphy of the GR lift: GH's construction, verified
exactly here at small Q. A self-contained proof of that homomorphy (a direct cocycle check for the Bruhat
operators with GR parameters) would make Theorem N fully self-contained.

**Theorem N' (genericity weakened) [proved, same inputs as N].** The squarefreeness assumption can be dropped.
The only hypothesis left is χ_M(1, y) ≢ 0, i.e. M has no eigenvalue 1 over F₂(y), i.e. no local conserved
Pauli (the "constant root" case).
*Why.* Only multiplicity-one semisimple pieces needed Weil/KR. Every other piece is handled by Lemma L or a
variant of it:
* Isotypic semisimple pieces (g = ζ·I_r, r ≥ 2, ζ ≠ 1) are fixed-point-free with order ≤ Q'+1, while the Hilbert
  dimension is ≥ Q'^r. Lemma L gives ratio ≤ 2(Q'+1)/Q'^{r/2·…} = O(1/Q').
* Non-semisimple pieces (g = ζ(1+N), ζ ≠ 1, Jordan part nilpotent). The only powers with fixed points are t with
  ζ^t = 1 and (1+N)^t ≠ 1. There are ≤ 2^j ≤ 2D of them, each with |tr| ≤ 2^{(D−d)/2} (the image has F-dim ≥ 1).
  Their total relative contribution is ≤ 2D·2^{−d/2}, and the rest of Lemma L goes through (Lemma L').
* Such pieces have multiplicities ≥ 2^{D/2}/o, which is exponentially large. So they never occur in small
  eigenspaces, and the per-vector bounds are only needed for multiplicity-one pieces, exactly as before.
* If χ_M(1,y) ≢ 0, only finitely many factors f of y^n − 1 have M(η) with eigenvalue 1, so all large blocks are fine.
**Homomorphy input, made precise:** Gurevich–Hadani Thm 1.4 / §4.4 give a genuine representation ρ_Ṽ of Mp(Ṽ),
where Ṽ is over W₂(F). The odd-order torus C̃ ⊂ Sp(Ṽ) lifts uniquely to Mp(Ṽ) (2-power cover), so ρ_Ṽ|_C̃ is
homomorphic. Our Bruhat operators agree with ρ_Ṽ on the generators (shear / Fourier / scaling); this identification
was checked exactly at Q = 8, 16 via homomorphy.
**Summary statement:** every translation-invariant Clifford QCA on qubits without a local conserved Pauli has, on
every odd ring whose nontrivial cyclotomic factors all have degree ≥ d ≫ s + log L, an eigenbasis in which all
width-s Paulis satisfy |⟨O⟩| ≤ C L³ 2^{−d/4}. On power-of-two rings, every eigenbasis fails (C6).

**Honest reframing of Theorems J/M/N ("some eigenbasis").** When eigenspaces are large, a Haar basis is thermal
as soon as tr(P_E O)/d_E is small. Even U = I passes: the whole space is one eigenspace. So "∃ thermal eigenbasis"
carries real content only in the small eigenspaces. The physically meaningful target is Tsuji's: **every**
eigenbasis, i.e. ‖P_E O P_E‖ small for every E. The same remark covers the conserved-Pauli case: a typical basis
can hide a conservation law (as noted at C7'), so "item 2" is not a good iff-question for the weak notion.

**Toward every-eigenbasis strong ETH on prime rings (Theorem O, conditional).**
* Off-diagonal KR (numerics, offd.py): on the norm-one torus piece, max_{χ≠χ'} |⟨ψ_χ|P|ψ_χ'⟩|·√Q =
  1.87, 1.94, 1.97, 1.98 at Q = 16, 32, 64, 128. So off-diagonal elements also obey ≤ 2/√Q. Proof open: it is a
  two-variable character sum.
* Piece structure for 2m = 4 on self-reciprocal blocks. Irreducible self-dual unitary pieces have **odd** K-degree
  (unitary tori of type q₀^{n_i} + 1 need n_i odd). So a block splits as [1, 3], [1, 1, 1, 1], [2, 2] (dual pairs),
  and so on. A single-piece block is impossible. Random 4-layer circuits at n = 11, 13, 19 show exactly these patterns
  (irr.py).
* For a [1, 3] block (K-dims 1 and 3, torus orders o₁ | q₀+1 and o₃ | q₀³+1):
  d_E ≤ 2^m · o₁ · m₁ · m₃, where the m_i = (q₀^{k_i} + 1)/o_i are the piece multiplicities.
  For O with nonzero 3-piece component, every product-basis matrix element in E is ≤ 2q₀^{−3/2}. Hence
  ‖P_E O P_E‖ ≤ 2^{m+1}·m₁m₃·(q₀+1)·q₀^{−3/2} ≈ 2^{m+1}·m₁m₃·q₀^{−1/2} → 0, **for every eigenvector of every eigenbasis**.
* Example (o13.py): a random 4-layer circuit at n = 29 (d = 28, q₀ = 2^{14}) has orders o₁ = (q₀+1)/5 and
  o₃ = (q₀³+1)/5, so m₁ = m₃ = 5. The bound ≈ 2^{3}·25·2^{−7} ≈ 1.6 is not yet effective at n = 29. It becomes
  effective once q₀ ≫ (2^{m+1}·m₁m₃)², i.e. on larger prime rings, if the multiplicities stay bounded.
* Conditions still to be secured:
  (a) a proof of off-diagonal KR;
  (b) bounded piece multiplicities along a ring family (an arithmetic condition on the orders of the eigenvalues);
  (c) a rank check that every width-s Pauli has a nonzero 3-piece component. The exceptional O live in the
      1-piece; gliders are an example.
If (a)–(c) hold, this answers Tsuji's open question (a translation-invariant model with strong ETH in every eigenbasis)
**positively** for TI Clifford QCAs on suitable prime rings, while the power-of-two rings stay negative (C6).

**Theorem O instance: every-eigenbasis strong ETH at n = 59 and n = 61 [conditional on off-diagonal KR; GH homomorphy].**
Circuit: circuits/random_4layer_13split.pkl (a random 4-layer brickwork, m = 2). Rings with 2 primitive mod n, so
y^n − 1 = (y+1)·f with one self-reciprocal block of degree d = n − 1. Scripts fam.py, cert.py.
| n  | pattern of M(η) over K | multiplicities m₁, m₃ (exact, via full factorisation of q₀^k+1) | rank check | bound on ‖P_E O P_E‖ |
| 29 | [1,3] | 5, 5 (lower bounds) | ok, s ≤ 6 | 3.1 (not effective) |
| 37 | [1,1,1,1] | n/a | – | method fails (four small pieces) |
| 53, 67, 83 | [2,2] (dual pairs) | – | – | not analysed |
| 59 | [1,3] | **3, 3 (certified)** | ok, s ≤ 6 | **6.2×10⁻³** |
| 61 | [1,3] | **1, 1 (certified; both torus orders full)** | ok, s ≤ 6 | **4.9×10⁻⁴** |
Bound used: d_E ≤ 2^m·(q₀+1)·m₁m₃, since o₁ | o₃ so the number of (μ₁, μ₃) pairs is ≤ o₁. Every matrix element in the
product basis has a 3-piece factor ≤ (2√Q+1)/(Q+1) with Q = q₀³.
**Claim (n = 61, L = 122 qubits):** for every eigenbasis of U and every Pauli of width ≤ 6 cells, every eigenvector has
|⟨O⟩| ≤ 5×10⁻⁴. This is strong ETH in Tsuji's sense for a translation-invariant circuit. It is conditional on
(a) the off-diagonal KR bound (numerics only, to Q = 128) and (b) the GH homomorphy input (exact at small Q).
The diagonal KR step is proved.
Caveats:
* The ring family matters. Patterns [1,1,1,1] and [2,2] occur at other primes for the same circuit.
* Width > 6 cells is not yet rank-checked (cheap to extend).
* Bounded multiplicity along an infinite family is not proved, only certified at n = 59, 61.

**Off-diagonal KR is not needed: coset row-sum lemma [proved, from diagonal KR only].**
Let the 3-piece torus have order o₃ = Q+1 (multiplicity 1), Q = q₀³, and let o₁ | o₃. The vectors of E paired with
a fixed ψ_χ range over a coset S of the subgroup of order o₁ in the character group. So P_S is the spectral projector
of U_h, h ∈ H := the subgroup of order |H| = o₃/o₁ = q₀² − q₀ + 1:
  P_S = |H|^{−1} Σ_{h∈H} χ̄_S(h)·U_h.
Then Σ_{χ'∈S} |⟨ψ_χ|W(v)|ψ_χ'⟩|² = tr(P_χ W P_S W†) = |H|^{−1} Σ_{h∈H} χ̄_S(h)χ(h)·(±)·⟨ψ_χ|W((1+h^{−1})v)|ψ_χ⟩.
The h = 1 term is 1/|H|. Every other term is a *diagonal* element, ≤ (2√Q+1)/(Q+1) by the proved KR. Hence
  Σ_{χ'∈S} |⟨ψ_χ|W|ψ_χ'⟩|² ≤ 1/|H| + (2√Q+1)/(Q+1) ≈ 2q₀^{−3/2}.
**Theorem O' (n = 61, 122 qubits) [proved; external input only the GH homomorphy behind diagonal KR].**
* Write A = P_E O P_E in the product basis. Using a₁, a_y ≤ 1 and at most 2^m targets in the y+1 block, every row has
  ℓ²-norm² ≤ 2^m·(1/|H| + (2√Q+1)/(Q+1)) ≈ 8q₀^{−3/2}.
* Hence ‖A‖ ≤ ‖A‖_HS ≤ (d_E · max row)^{1/2} ≤ (4(q₀+1) · 8q₀^{−3/2})^{1/2} ≈ √32·q₀^{−1/4} = 0.031 at q₀ = 2^{30}.
* **So for every eigenbasis, every eigenvector satisfies |⟨O⟩| ≤ 0.031 for every Pauli of width ≤ 6 cells**
  (rank-checked range). The exponent is weaker than the conditional 5×10⁻⁴, but the bound is unconditional apart
  from GH.
* At n = 59 (m₃ = 3) this lemma needs bounds on ‖P_χWP_χ‖ for rank-3 projectors, which is not covered. n = 61 is the
  clean case.
This gives a concrete translation-invariant Clifford circuit on a 122-qubit ring with strong ETH in every eigenbasis
(error ≤ 3.1%, width ≤ 6 cells), i.e. a TI instance of Tsuji's open question. On power-of-two rings the same
class provably fails (C6).

**Theorem O' survey over primes with 2 primitive (fam2.py, cert107.py, same circuit).** The coset lemma was also
checked exactly at Q = 64 (coset.py): max row sums 0.18 and 0.37, against bounds 0.34 and 0.46.
| n | pattern | mult (m₁, m₃) | widths with nonzero 3-piece component | every-eigenbasis bound |
| 5, 11 | [1,3] | small ring | fails already at small widths | – |
| 13, 37, 101 | [1,1,1,1] | – | – | method fails |
| 19, 53, 67, 83, 131 | [2,2] | – | – | not analysed |
| 29 | [1,3] | (5,5) | ≤ 6 | – (multiplicity > 1) |
| 59 | [1,3] | (3,3) certified | ≤ 14 | – (multiplicity > 1) |
| **61** | [1,3] | **(1,1) certified** | **≤ 15 cells** | **≤ 0.031** |
| **107** | [1,3] | **(1,1) certified (full factorisation of q₀^k+1)** | **≤ 26 cells** | **≤ √32·2^{−53/4} ≈ 5.8×10⁻⁴** |
| 139 | [1,3] | (9,27) | ≤ 26 | – |
* The rank kernel is trivial up to width ≈ (n−1)/4 cells and fails at (n−1)/2, consistent with the F₂-dimension count.
* **n = 107 (214 qubits): every eigenbasis of this TI circuit is thermal to within 5.8×10⁻⁴ for every Pauli of
  width ≤ 26 cells (52 qubits).** The only external input is GH homomorphy.
* Multiplicity 1 is not automatic (n = 139 has 9 and 27). An infinite family needs an arithmetic input, e.g. full
  torus orders: no unwanted coincidences between ζ's order and the factors of q₀^k + 1.

**Coset lemma with multiplicity [proved].** Suppose g generates only G₃ ⊊ C₃ (index m₃), and similarly G₁ ⊂ C₁
(index m₁).
* Refine every U-eigenspace using the full tori: each U_3-eigenspace is the sum of the m₃ C₃-character lines
  extending it. The full torus has a homomorphic Clifford lift (GH) commuting with U_3, and Steinberg-type
  multiplicity-freeness means each nontrivial C₃-character occurs once.
* So P_E is still a sum of rank-one product projectors over tuples (χ₁, χ₃, φ) with χ₁|_{G₁}·χ₃|_{G₃}·λ_φ = λ.
* For a fixed row i = (χ₁, χ₃, φ) and a fixed φ', the admissible χ₃' form one coset S' of the subgroup
  {χ : χ|_{G₃} ∈ μ_{o₁}}, of size o₁m₃. Its projector averages U_h over the annihilator H' of order
  |H'| = (q₀³+1)/(o₁m₃) ≥ q₀²/m₃.
* The diagonal-KR argument gives row ≤ 2^m·(m₃/q₀² + (2√Q+1)/(Q+1)), using Σ_{χ₁'} a₁ ≤ 1.
* Also d_E ≤ 2^m(q₀+1)m₁m₃. Hence
  **‖P_E O P_E‖ ≤ ≈ (32·m₁m₃)^{1/2}·q₀^{−1/4}·(1 + O(m₃q₀^{−1/2}))**.
Applied to the same circuit (with the rank ranges from fam2.py):
| n | (m₁, m₃) | q₀ | every-eigenbasis bound | widths |
| 29 | (5,5) | 2^14 | ≈ 2.5 (useless) | ≤ 6 |
| 59 | (3,3) certified | 2^29 | **≈ 0.11** | ≤ 14 cells |
| 61 | (1,1) | 2^30 | ≈ 0.031 | ≤ 15 cells |
| 107 | (1,1) | 2^53 | ≈ 5.8×10⁻⁴ | ≤ 26 cells |
| 139 | (9,27) (small-factor lower bound; true m could be larger) | 2^69 | **≈ 5.6×10⁻⁴** | ≤ 26 cells (kernel 1 at 34) |
So multiplicity costs only a factor √(m₁m₃). Every [1,3] prime ring with m₁m₃ ≪ q₀^{1/2} is covered.
**Remaining for an infinite family:** infinitely many primes n with 2 primitive mod n, pattern [1,3], and
m₁m₃ = q₀^{o(1)}. The pattern and the multiplicities depend on how M(η)'s characteristic polynomial factors mod the
cyclotomic factor. That is a Chebotarev-type question for the splitting field of χ_M(λ, y) over F₂(y). By
Chebotarev for function fields, the [1,3] pattern should occur for a positive density of degrees d. The
multiplicity bound is a "large order" problem (like Artin's conjecture), likely needing heuristics or GRH-type input.

**[2,2] rings (fam22.py, cert22.py) [analysed; every-eigenbasis question left open there].**
* Even-degree pieces are not self-dual, so [2,2] = one dual pair V_p ⊕ V_{p*}. That is a Lagrangian pair: the
  monomial picture applies, with label field F_{Q'}, Q' = q₀⁴. (★) is automatic, and the bounds are purely classical
  (Weil / Gauss), with no GH and no KR needed.
* Rank checks: no local Pauli of width ≤ (n−1)/4 cells lies in V_p or V_{p*}, at n = 19, 53, 67, 83, 131.
  So b' ≠ 0, and the fixed-label state is harmless.
* **But the orbit multiplicity is structurally ≈ q₀.** Exact factorisations of 2^{2d} − 1 give m_p = q₀+1 at n = 83, 131
  and m_p = 5(q₀+1) at n = 67. So ζ has order (q₀−1)(q₀²+1) instead of q₀⁴−1, a constraint inherited from the
  self-reciprocal (unitary) block.
  Also, all of F_{q₀⁴}* acts by monomial Cliffords commuting with U. That gives a large abelian symmetry and
  eigenspaces of dimension ≈ 4q₀.
* Consequences:
  - In the joint eigenbasis of that symmetry (Singer characters), every vector has |⟨O⟩| ≤ 2/√Q' + … = O(q₀^{−2}).
    So there is a thermal eigenbasis with exponentially small error, classically proved.
  - The coset/HS argument gives only ‖P_E O P_E‖_HS² ≲ d_E·row ≈ 4q₀·8/q₀ = O(1), which is not small. So
    every-eigenbasis ETH on [2,2] rings is **undetermined**. Its failure is plausible: degenerate superpositions across
    ≈ q₀ orbits could align O.
* So for this circuit the every-eigenbasis results are the [1,3] rings (n = 59, 61, 107, 139). The [2,2] rings have a
  hidden commuting symmetry that blocks the method, and possibly the statement itself.

**[2,2] rings: every-eigenbasis strong ETH PROVED (classical Weil only). This corrects the previous entry.**
The O(1) Hilbert–Schmidt estimate above came from working in the coset (G-orbit) basis, where the entries carry an
index factor. Work instead in the **Singer basis**: characters χ̃ of the full F_{Q'}* on the label space, Q' = q₀⁴.
* After the gauge lemma, U_pair = phase·Perm_ζ commutes with every Perm_κ, κ ∈ F*. So every U-eigenspace E is a
  direct sum of Singer lines, plus at most the fixed label 0, tensored with y+1-block states.
* d_E ≤ 2^m·(m_p + 1), with m_p = [F* : ⟨ζ⟩] = q₀+1 (or 5(q₀+1) at n = 67).
* Every entry ⟨χ̃⊗φ|O|χ̃'⊗φ'⟩ has a pair factor (Q'−1)^{−1}·Σ_y χ̃̄(y+a)χ̃'(y)ψ(Tr(b'y)), which is a complete sum.
  By Weil / Jacobi / Gauss it is ≤ (2√Q' + 2)/(Q'−1) ≈ 2q₀^{−2}. The only exception is χ̃ = χ̃' trivial with
  b' = 0, which Theorem H excludes. Entries involving the 0-label are ≤ q₀^{−2}, and ⟨0|O|0⟩ = 0 because a ≠ 0
  (the rank checks put local v outside both Lagrangians).
* Hence **‖P_E O P_E‖ ≤ d_E·max entry ≲ 2^m(m_p+1)·2q₀^{−2} ≈ 8·(m_p/q₀)·q₀^{−1}.**
| n | q₀ | m_p (exact) | every-eigenbasis bound | widths |
| 19 | 2^9 | ≥ 513 = q₀+1 | ≈ 0.016 | ≤ 4 cells (kernel 2 at 9) |
| 67 | 2^33 | 5(q₀+1) | ≈ 4.7×10⁻⁹ | ≤ 16 cells |
| 83 | 2^41 | q₀+1 | ≈ 3.6×10⁻¹² | ≤ 20 cells |
| 131 | 2^65 | q₀+1 | ≈ 2×10⁻¹⁹ | ≤ 32 cells |
(n = 53: m_p ≈ 3q₀, so ≈ 3.6×10⁻⁷, widths ≤ 13.)
**This is unconditional:** classical Weil bounds + gauge lemma + Theorem H + finite rank checks. No KR and no GH.
The F*-symmetry that looked like an obstruction is exactly what makes the Singer basis available.
**Updated dichotomy for this circuit:** every-eigenbasis strong ETH holds on [2,2] rings (unconditionally, error
~q₀^{−1}) and on [1,3] rings with small multiplicity (modulo GH, error ~q₀^{−1/4}). It fails on power-of-two rings.
[1,1,1,1] rings remain untreated.

**Sanity check of the [2,2] mechanism (pair_block_sanity.py).** Toy model: a pair piece with label field F_{4096}, U
the multiplication by ζ of index m, tensored with a random 2-qubit Clifford (standing in for the y+1 block), and
random Paulis with a ≠ 0. Eigenspaces are built exactly in the Singer basis. Max ‖P_E O P_E‖:
* m = 3: 0.021 against the bound 0.095;
* m = 13: 0.112 against 1.65;
* m = 63: 0.080 against 2.0.
The bound holds. The actual norms are much smaller than d_E·(max entry): they look like √d_E·entry, as for random
signs. So the true decay is likely ~q₀^{−3/2}·… rather than q₀^{−1}. This checks the eigenspace/Singer-basis logic,
not the circuit-specific inputs (gauge, Theorem H, rank checks), which were proved or checked separately.
[1,1,1,1] rings: four self-dual K-lines, each with torus order ≤ q₀+1 and Hilbert dim q₀, so d_E ~ q₀³. The
d_E·entry and Hilbert–Schmidt bounds both fail. A random-subspace heuristic, ‖P_EOP_E‖ ~ 2√(d_E/2^L) ~ q₀^{−1/2},
suggests every-eigenbasis ETH may still hold, but a proof would need high-moment / trace methods. **Open.**

**Pattern statistics over Artin primes (pattern_stats.py, same circuit, primes 20 < n < 400 with 2 primitive).**
* [1,3]: 9 (29, 59, 61, 107, 139, 173, 269, 347, 379)
* [1,1,1,1]: 10
* [2,2]: 8 (53, 67, 83, 131, 179, 197, 373, 389)
Never [4] and never [1,1,2], consistent with the odd-degree rule for self-dual pieces: degree-2 factors come only
as a dual pair. The three patterns occur with roughly equal frequency, suggesting a Chebotarev-type
equidistribution in a small Galois group attached to χ_M(λ, y).
**Conjecture (infinite family).** For this circuit, infinitely many prime rings n carry every-eigenbasis strong ETH.
Specifically, the [2,2] Artin primes, with error ~ m_p/q₀² → 0. This would follow from:
(i) Artin's conjecture for 2 (known under GRH, Hooley);
(ii) Chebotarev-type equidistribution of the pattern along the places Φ_n(y), a thin set of places;
(iii) the index c = m_p/(q₀+1) being q₀^{o(1)} (observed 1 or 5);
(iv) the rank checks, which hold up to width (n−1)/4 in all computed cases and should follow from the dimension
count for generic circuits.
Items (ii) and (iii) are genuine number-theory inputs, not Clifford questions.

**[1,1,1,1] rings: heuristics and a toy check [O].**
* Test vector. Take a product of Pauli eigen-stabiliser states φ = ⊗φ_i and project it onto E.
  ⟨φ|P_E|φ⟩ ≈ 1/o and ⟨φ|P_EOP_E|φ⟩ ≈ 1/o², because stabiliser overlaps across fixed-point-free powers are
  ≤ q₀^{−1/2} per piece. So this natural candidate for a bad vector gives only ⟨O⟩ ≈ 1/o ≈ 1/q₀: no counterexample.
* Toy (four_lines_toy.py): four norm-one-torus pieces built with the exact KR Cliffords, random Paulis on each piece,
  and exact ‖P_EOP_E‖ on sampled eigenspaces:
  - q₀ = 4: d_E ≈ 51, max norm 1.00;
  - q₀ = 8: d_E ≈ 455, max norm 0.58 (q₀^{−1/2} = 0.35).
  q₀ = 16 was too slow (d_E ≈ 3900).
  Two points are too few to call. The norms decrease, but more slowly than the random-subspace guess 2√(d_E/2^L).
  Every-eigenbasis ETH on [1,1,1,1] rings stays **open**, and a proof would need a moment or trace method
  beyond the d_E·entry and HS bounds.

**[1,1,1,1]: moment-method framework [identity proved; estimates open].**
Set A = P_E O P_E with O = ⊗_{i≤4} O_i. In the torus-character basis, label piece i's characters by x ∈ Z/o_i.
E is the set of tuples with Σ_i e_i x_i ≡ L (mod o), up to the y+1 factor. Imposing the constraint by Fourier
(1/o)Σ_s e(s(·)/o) turns every moment into products of single-piece Clifford traces:
  tr((AA†)^k) = o^{−2k} Σ_{s∈(Z/o)^{2k}} e(−L·Σs/o) ∏_{i=1}^{4} T_i(s),
  T_i(s) = tr(U_i^{e_is₁} O_i U_i^{e_is₂} O_i† ⋯ U_i^{e_is_{2k}} O_i†)   (up to fixed phases).
Each T_i is the trace of a Clifford with symplectic part g_i^{e_iΣs}.
* If Σs ≢ 0, the Clifford is fixed-point-free, so |T_i| ≤ 1.
* If Σs ≡ 0, the Clifford is a Pauli up to phase, so T_i = q₀ when the Pauli is ±I (and 0 otherwise). That happens
  iff the additive relation Σ_r ±ζ_i^{e_i S_r} v_i = 0 holds, where S_r are the partial sums of s.
**So ‖A‖ is controlled by counting solutions of additive relations among 2k elements of the norm-one torus**
(a subgroup of F_{q₀²}* of order o ≈ q₀). Trivial (pairing) solutions give the semicircle-type main term,
heuristically ‖A‖ ≈ 2·(HS²/d_E)^{1/2} ≈ 2q₀^{−1/2}. Nontrivial solutions should number ≈ o^{2k}/q₀², and can be bounded
by Weil-type counts on Fermat-like varieties Σ_r x_r = 0, x_r^{o} = 1.
The k = 2 moment alone gives only ‖A‖ ≲ q₀^{1/2} (useless). One needs k ~ log q₀, i.e. uniform control of
nontrivial-solution counts for 2k ~ log q₀ terms. This is the concrete open problem for [1,1,1,1]. The same framework
would also re-derive the [2,2] and [1,3] results.

**Status of the GRH input (checked Dec 11 2026, web).**
* RH and GRH for Dirichlet L-functions (Alpöge–Claude, Nov 20 2026): Lean-certified. MIT's Sutherland's checks
  cover the Dirichlet case, not broader families.
* ERH for totally real and CM fields: Swaminathan (AxiomMath), preprint, Nov 29 2026.
* Full ERH (all Dedekind zeta functions): announced by Alpöge with a collaborator on Dec 7 2026. Lean formalisation
  "soon to be released"; not yet independently verified.
* What we need: Hooley's proof of Artin's conjecture for 2 uses ERH for the Dedekind zeta functions of the
  Kummer fields Q(ζ_n, 2^{1/n}). These are non-abelian, and neither totally real nor CM, so **Dirichlet GRH and the
  totally-real/CM ERH do not suffice. The Dec 7 full-ERH claim does.**
  Once that is verified, item (i) (infinitely many primes with 2 primitive) becomes unconditional via Hooley.
* Items (ii)–(iii) (piece pattern and eigenvalue orders along cyclotomic places) live over F₂(y). They are
  function-field / finite-field questions, where Weil's RH is already a theorem. GRH is not their bottleneck;
  they need a Chebotarev-type count over a *thin* set of places, which is a separate problem.

**Literature scoping for the open items (Dec 11, late), assuming Alpöge's Dec 7 ERH claim.**
* Artin for 2: ERH ⇒ Hooley. Lenstra (Invent. 1977) gives Artin primes with prescribed Frobenius conditions in a
  fixed Galois extension. **Closed** (conditional on ERH).
* Thin-set pattern question (item 1): function-field Artin (Bilharz 1937; complete version Hochfilzer–Waxman
  arXiv:2306.04297; Kim–Murty 2020) and function-field Chebotarev / Sato–Tate (Xi, arXiv:2406.10106) count
  places by degree or in progressions, not the cyclotomic family Φ_n. **Not closed.** Route: engineer M so the
  pattern is a splitting condition, then apply Lenstra-under-ERH.
* Eigenvalue orders (item 2): we need ord(R(η)) ≫ q₀² for explicit algebraic R at roots of unity. Related
  literature: Corvaja–Zannier gcd(u−1, v−1) in char p (JEMS 15, 2013); Gao, "Elements of provable high orders".
  As far as I know, the provable orders are far below what we need. **Not closed; likely the hardest input.**
  Moment-method attempts to replace the order condition by √d_E-type bounds reduce to multivariable sums over
  index-m_p subgroups, which hit the same obstruction.
* [1,1,1,1] moments (item 3): torus sums are Kloosterman sums, so Katz / Niederreiter quantitative Sato–Tate
  (Chebyshev moment bound ≤ (k+1)√p/2, uniform in k) controls the *additive-relation counts*. But the moment
  identity also needs cancellation among the o^{2k} terms with Σs ≢ 0 (each of modulus ≤ 1). The crude bound gives
  tr((AA†)^k) ≤ 1 + …, i.e. no decay. **Not closed**: a 2k-variable phase-cancellation estimate is needed.
* GH homomorphy: closed by citation (Gurevich–Hadani 0808.1664).
Net: with ERH, literature closes only the Artin input. Items 1–3 need new arguments (1 looks doable by
engineering; 2 and 3 are hard).

**Attack on the open pieces (Dec 11, late night).**
*Item 1 is dispensable.* For m = 2 on self-reciprocal (Artin) rings, the possible patterns are exactly [1,3], [2,2]
and [1,1,1,1]. This follows from the odd-degree rule; no other pattern was observed in 27 primes. So if [1,1,1,1]
is settled (item 3), every Artin ring is covered and no thin-set Chebotarev is needed.
*Why engineering a congruence fails.* A pattern governed by a congruence on n would need the splitting field of
χ_M over F₂(y) to be (essentially) a constant-field extension. Then the eigenvalues are constants or monomials
c·y^k (gliders). Both give eigenvalue orders ≤ 2^c or ≈ n, which destroys the large-order mechanism every bound
relies on. For any circuit with large orders, the pattern is a geometric Frobenius at torsion points of G_m, and no
congruence description should exist.
*Item 2, sharp form.* What we need: index m_p = [F* : ⟨ζ(η)⟩] ≪ q₀² ([2,2]), resp. m₁m₃ ≪ q₀^{1/2} ([1,3]),
for infinitely many Artin n. Equivalently, ζ(η) is not a D-th power in F_{q₀⁴}* for any D ≥ q₀^{2−ε}.
* Per ring there is only one Galois orbit of η, so this is a question about the thin family {Φ_n}.
* Function-field RH (Weil) gives effective Chebotarev for Kummer extensions of degree D only up to D ≪ q^{deg/2},
  i.e. about q₀ here. We need D up to q₀⁴. This is beyond any RH-range Chebotarev, ERH included.
* So item 2 is an "Artin with very large index" problem along a thin family. **Conclusion: beyond current
  techniques; state it as a named hypothesis (H_ord).** It is verified exactly at n = 59, 61, 67, 83, 107, 131
  (certified factorisations).
*Item 3 status.* The moment identity reduces [1,1,1,1] to cancellation among ≈o^{2k} unimodular Clifford-trace
terms. The additive-relation counts are controlled by Kloosterman Sato–Tate, but the cancellation is not.
This is the one remaining **Clifford-internal** problem.
*Resulting form of "the whole theory".*
  (T1) power-of-two rings: every-eigenbasis strong ETH fails [P];
  (T2) all odd rings: a thermal eigenbasis exists [P*, GH];
  (T3) every Artin ring with pattern [2,2] or [1,3] satisfying (H_ord): every-eigenbasis strong ETH [P / P*];
  (T4) infinitely many such rings: ERH (Artin for 2) + (H_ord) + [1,1,1,1] (or a positive density of non-[1,1,1,1]
       patterns, which needs a thin-set Chebotarev);
  (T5) windows on 2^a rings [O].

**THEOREM U (universal orbit-sum criterion) [proved; elementary].** Let U be any Clifford with symplectic part g,
period T, on L qubits (D = 2^L, phase space V = F₂^{2L}). Let O = W(v) be a Pauli, and
S(a) := Σ_{t<T} (−1)^{ω(a, g^t v)} for a ∈ V. Then for every eigenspace E and every k ≥ 1:
  ‖P_E O P_E‖^{2k} ≤ 2^{−L} Σ_{a∈V} (S(a)/T)^{2k}.
*Proof.*
(1) Pinching: for ψ, φ ∈ E, ⟨ψ|U^tOU^{−t}|φ⟩ = ⟨ψ|O|φ⟩, so P_EOP_E = P_E Ō P_E with Ō = T^{−1}Σ_t U^tOU^{−t}, and
    ‖P_EOP_E‖ ≤ ‖Ō‖.
(2) Ō is Hermitian, so ‖Ō‖^{2k} ≤ tr(Ō^{2k}) = T^{−2k} Σ_{t₁..t_{2k}} tr(O(t₁)⋯O(t_{2k})). Each trace is a Pauli trace:
    modulus D if Σ_r g^{t_r}v = 0, and 0 otherwise. So tr ≤ D·N_{2k}, with N_{2k} = #{(t_r) : Σ g^{t_r}v = 0}.
(3) Orthogonality of characters on V: N_{2k} = |V|^{−1} Σ_a S(a)^{2k}. ∎
No Clifford phases, no GH, no KR and no gauge lemma are needed. Every-eigenbasis strong ETH becomes a pure
exponential-sum problem over the cyclic orbit {g^t v}.
*Reading the bound.* Let Γ = span_{F₂}{g^t v} (the cyclic F₂[g]-module of v), with r = dim Γ.
* The a ∈ Γ^⊥ give S(a) = T, and they contribute exactly 2^{L−r}. So we need **r > L**: the orbit must span more
  than half of phase space.
* For a ∉ Γ^⊥ we need a power saving |S(a)| ≤ T^{1−δ}. Then k ≈ L/(δ·log₂T) makes the rest ≤ 2^{L}·T^{−2kδ}·… small.
*Consistency with the no-go:* on 2^a rings the bad O' has an isotropic orbit span Γ (r ≤ L), and Lemma P' produces
bad eigenvectors. Conjecturally this is an iff: **every-eigenbasis ETH for O ⟺ r > L and the orbit sums have a
power saving.**
*Corollaries on Artin rings (m = 2, block = K⁴ or a dual pair).* S(a) splits into a sum over t of
ψ(Σ_i Tr(a_i ζ_i^t)), over the pieces where v has a component.
* [2,2] (dual pair; ζ ∈ F_{q₀⁴}, order o): r = 4d > L = 2d. S(a) is a Gauss period over ⟨ζ⟩. Weil gives power
  saving when o ≫ q₀². **Bourgain–Glibichuk–Konyagin / Bourgain–Chang (arbitrary finite fields) give a power
  saving whenever o ≥ |F|^δ**, under the subfield-coset condition (⟨ζ⟩ not concentrated on proper subfields).
  So (H_ord) weakens to **(H_ord⁻): ord ζ(η) ≥ |F|^δ for a fixed δ > 0**, plus that subfield condition.
* [1,3]: the 3-piece alone has r = 3d > 2d. S(a) is a sum over a subgroup of the norm-one torus of F_{q₀⁶}.
  Same conclusion; this removes the GH and coset-lemma inputs entirely.
* [1,1,1,1]: needs v nontrivial on ≥ 3 of the 4 lines (r ≥ 3d > 2d). Then S(a) = Σ_{x∈⟨γ⟩⊂C} ψ(Tr(Σ_i a_i x^{e_i})),
  a **sparse-polynomial sum over a multiplicative subgroup of K = F_{q₀²}**, whose exponents e_i can be large.
  Weil fails for large e_i. **Bourgain's sparse-polynomial / multilinear bounds in arbitrary finite fields** are the
  right tool: power saving under gcd conditions on e_i, e_i − e_j and subfield conditions.
  **[1,1,1,1] reduces to verifying those conditions** (and the r ≥ 3 rank check).
So all three patterns are now handled by one mechanism. The only arithmetic inputs left are:
  (a) orbit orders ≥ |F|^δ along the ring family, i.e. (H_ord⁻);
  (b) the gcd and subfield non-degeneracy conditions of the BGK / Bourgain–Chang theorems.

**Theorem U: numerical check [done] (theorem_U_check.py).**
Toy: a dual-pair block with labels F_256, U = multiplication by ζ of index m ∈ {1, 3, 5, 15, 17}, random X^aZ^b.
Exact max_E ‖P_EOP_E‖ against the Theorem U bound, minimised over k:
| m | actual | best bound |
| 1 | 0.12 | 0.33 |
| 3 | 0.21 | 0.51 |
| 5 | 0.29 | 0.56 |
| 15 | 0.45 | 1.00 |
| 17 | 0.44 | 1.00 |
The bound holds in all 10 cases. It is weak at this size: the Γ^⊥ term (including w = 0) contributes 2^{L−r} before
taking the 2k-th root, so k must be balanced. It is not tight, but valid, and the asymptotics are as stated.
Note: glider pieces (eigenvalue η^k, order n ~ log|F|) violate (H_ord⁻). Every-eigenbasis results via Theorem U need O
to have enough non-glider support for r > L.

**(H_ord⁻) analysed: it is an explicit-pseudorandom-element problem [frontier].**
* Theorem U needs N_{2k} (additive relations among {g^t v}) ≲ (2k)^k T^k + T^{2k}2^{−D'} for k ~ L/log T, where
  D' = dim of the piece (≈ 2L for [2,2]). If that holds, even small orders T ≳ L^{1+ε} would suffice.
* Any proof must control the sparse F₂-multiples of the minimal polynomial of ζ(η) (weight ≤ 2k, degree < T), or
  equivalently exponential sums over ⟨ζ⟩. Below the BGK range |⟨ζ⟩| ≥ |F|^δ, no method gives this. Inside the range,
  we need ord ζ ≥ |F|^δ.
* ζ(η) is computable in polynomial time from η. So proving (H_ord⁻) for a fixed circuit along the Artin family
  would produce **explicit elements of exponentially large provable order in F_{2^{4d}}**. Constructing such
  elements deterministically is a well-known open problem: as far as I know, the best provable orders are
  subexponential.
* Char-p diophantine tools (Corvaja–Zannier gcd(u−1, v−1)) do not help: in char p these gcds can be large.
**Conclusion:** the infinite-family every-eigenbasis theorem is at least as hard as an open explicit-construction
problem in finite fields. Treat (H_ord⁻) as a named hypothesis. Everything else in the theory is either proved, or
reduces to the literature (BGK / Bourgain–Chang / Bourgain multilinear) plus finite checks.

Relation to Tsuji: this is his Singer/Weil mechanism, appearing inside translation-invariant QCAs via the CRT
block decomposition. It shows that the TI no-go (proved on power-of-two rings) does not obviously extend to rings
with good pair blocks. **Open question: does a TI Clifford QCA satisfy (product-basis) strong ETH on prime rings
n ≡ 7 mod 8?**

### C8. Can the window be made arbitrarily large? **[open]**
* Best certified window: 5 (C5).
* Depth-6 survivors have no detected obstruction to window 6, but their single-site observables already have
  minimal automata of about 9.6×10⁵ states. No clique-type certificate; the interval certificate decays
  numerically (0.71 → 0.39 over N = 64 → 1024). Certification needs a new kind of certificate.
* Every local Pauli (up to window 7) in both certified circuits has an anticommuting partner within time
  ≈ 2k. That is the starting point for a perturbative "uniform local non-purity" result (not pursued yet).

## D. Novelty check (2026-12-11)
* **Tsuji, arXiv:2611.22391** (Nov 2026; read in full): not translation invariant (an endpoint gate, L-dependent
  coefficients); nondegenerate spectrum (Singer cycle, U^{2^L+1} = I); Pauli matrix elements ≤ 2√D/(D+1) via
  mixed character sums (Weil). He lists a translation-invariant strong-ETH model as an **open question** (his
  Sec. VI). Our C6 answers it in the negative for Clifford QCAs. He has no typical-eigenbasis result.
  Strong ETH for *Singer-cycle* brickwork Clifford circuits
  (symplectic matrix irreducible of maximal order 2^L+1; not translation invariant). Closest prior work.
  Our results concern translation-invariant QCAs, where strong ETH provably fails (C6). This is complementary;
  their setting avoids the degeneracies that drive our counterexamples.
* **LFSR circuits, arXiv:2509.04410:** ETH for almost all eigenstates (a specific eigenbasis, via character sums).
* **Gütschow–Uphoff–Werner–Zimborás (0906.3195):** periodic/glider/fractal classification; they suspect the
  tracial state is the only (translation-invariant) invariant state for fractal CQCAs. Our C6 states are
  *not* translation invariant, so there is no conflict. The translation-invariant question is still open.
* **arXiv:2601.00511** (Clifford–Floquet chaos): thermalization of initial states (TI stabilizer, SRE states), not eigenstates.
* **Kurlberg–Rudnick** (Hecke QUE for cat maps), **Faure–Nonnenmacher–De Bièvre** (cat-map scars), Kelmer
  (higher-dimensional arithmetic QUE): the exact single-particle analogue of our picture. Degeneracies give
  non-equidistributed eigenfunctions; a canonical (Hecke) or typical basis gives QUE. Our C6 + C7 is the
  many-body translation-invariant Clifford analogue. Conceptually expected, technically new as far as found.
* No prior result found on (i) certified finite-window strong ETH for TI Clifford circuits, (ii) the general
  TI Clifford no-go, (iii) typical-eigenbasis strong ETH for TI Clifford QCAs. Tsuji's paper must be read in
  full before claiming (iii).

## E. Next steps
1. Read Tsuji 2611.22391 in full (degenerate-eigenspace treatment, overlap with C7).
2. Prove lemmas (A) and (B) of C7 (F₂[u]/(u^q) linear algebra).
3. Write C6 carefully (steps 3 and 5 especially).
4. Gap-inclusive certification at larger windows; a new certificate for high-complexity automata.

### T5 — window-6 pumping certificates (2026-12-12)
Revived the lazy Cartier-closure pipeline (gaps.py → windows/g6.py) on the 4-layer circuit at window 6, all
start offsets, gaps included: 3150 strings; 3126 certified by a pumping clique with cmax=32, 21 more with
cmax=160. Unresolved: exactly XIYYZY@1, YXIYYZ@1, XXZXIX@1 (the former wraparound "violators"); no
certificate even at cmax=1000 (windows/g6b.py). Finite-chain cliques for these grow (14 at W=4096) but slowly,
so the growth may be sub-polynomial and not automatic-certifiable. Status: W ≥ 6 is a theorem for all but
these three strings; those three are the whole remaining lower-side question at window 6.

### T5 — the window is exactly 5 (2026-12-12); RETRACTS the "wraparound artifact" verdict
The three uncertifiable window-6 strings all sit at site offset 1. At that offset their commutation sequences
c(n)=ω(v,g^n v) vanish on every multiple of 4 (windows/d4.py: zero hits up to n=4096; offset-0 versions have
hundreds). The earlier wraparound check (wrap.py) looked at the offset-0 sequences, so its verdict was wrong.

Theorem (XIYYZY at offset 1). c(4k)=0 for all k on the infinite chain. Proof: the exact lazy Cartier automaton
(agrees with the chain sequence for n<300) reading n LSB-first, started after the digits 0,0, has a closed
reachable set of 13,350 states, none with output 1 (windows/iso4.py). So the U^4-orbit of O is isotropic, and
the biased-isotropic-group bound (Theorem 3 / Lemma P' with p=4) gives eigenvectors with ⟨O⟩ ≥ 1/4.
Ring check (w6ring.py): exactly 0.25 on rings of 32, 64, 128, 256 sites, both single and doubled.
YXIYYZ@1: same vanishing up to 4096 and ring value 0.25 at all tested sizes; closure not finished (>2e5 states).
XXZXIX@1: c(4k)=0 on the chain up to 4096, but noncommuting on rings ≥ 64 sites; status open, irrelevant to W.

Conclusion for the 4-layer circuit: every string supported on ≤5 consecutive sites is certified thermal at all
scales (window-5 certificates), and XIYYZY at offset 1 (6 sites) is not. So W = 5 exactly. T5 is closed.

### T5 follow-up — what the U^4-isotropy of XIYYZY@1 is NOT (2026-12-12)
* charpoly of M: t^4+(y^2+y+1+y^-2)t^3+(y^3+y^-3)t^2+(y^2+1+y^-1+y^-2)t+1 — no unipotent/finite-order piece, so
  no global mechanism in M itself (windows/cp.py).
* Not shift-isotropic: ω(y^j v, M^{4k} v) ≠ 0 for many j≠0 (windows/shiftiso.py). The vanishing is a pure
  constant-term (CT_y) phenomenon, i.e. exactly the Cartier-criterion/CW-core type, not a module identity.
* v is not in the image of 1+M, 1+M^2 or M+M^-1 over F2[y^±] (windows/img.py), so no "square" structure
  v=p(M)u explains it.
* v=XIYYZY@1 and v'=YXIYYZ@1 have identical c-sequences to n=1024; not related by y^j M^a (rel.py); the product
  automaton for c_v=c_v' did not close at 6e5 states (eqab.py).
Verdict: the only explanation available is the Cartier criterion itself (Λ-iterates of Q_v); predicting W
for other circuits means running the CW/Cartier test, there is no shortcut identity.

### R3 + T5 mechanism (2026-12-12)
**R3(i), rank condition — reduction [P].** Krylov determinant K_v(y) = det[v, Mv, M²v, M³v] ∈ F₂[y^±] is a single
Laurent polynomial per operator. On a CRT block with root η, v is cyclic for M(η) over F₂(η) iff K_v(η) ≠ 0. Since
every root of K_v in F̄₂ is a root of unity, K_v(η)=0 happens for at most #(irreducible factors of K_v) odd n
(n = ord of y mod the factor). F₂-cyclicity on the block then also needs the F₂-pieces non-isomorphic, i.e. no
eigenvalue equals a Frobenius conjugate of another: ζ_i^{2^e}/ζ_j ≠ 1. Ring check (krylov.py, XZ, odd n<40): the
rank deficiencies are exactly at n with gcd(K_v, yⁿ−1) ≠ 1 (n=5,15,25,35) plus collapse rings (7,9,17,21,27,33),
and r ≥ 0.75·4n in all cases, far above L=2n.
**R3(ii) merges with (i).** For cyclic H=⟨ζ⟩, the Bourgain–Chang subfield condition is |H ∩ F'| = gcd(o, 2^e−1)
small, i.e. ord(ζ^{2^e}/ζ) ≥ |F|^ε; Bourgain's multilinear gcd conditions are ord(ζ_i/ζ_j) ≥ |F|^ε. So both
non-degeneracy conditions and the collapse condition of (i) follow from one hypothesis:
  **(H_ord⁺): every ratio of distinct Galois-conjugate eigenvalues of M(η) on the block has order ≥ |F|^δ.**
R3 is therefore: K_v ≢ 0 (or Krylov rank ≥ 3) + (H_ord⁺), outside a finite exceptional set of n. (H_ord⁺) is
the same frontier type as (H_ord⁻), applied to a finite list of algebraic functions of η.

**T5 mechanism: gliders.** χ_M(t) = (t+y)(t+y⁻¹)(t²+st+1), s = y²+1+y⁻¹+y⁻²: the 4-layer circuit has an exact
glider eigenline ℓ, M u = y u, u explicit (line.py). The two U⁴-isotropic window-6 strings XIYYZY@1 and YXIYYZ@1
both have Krylov rank 3 and span the same invariant 3-space ℓ^⊥ (their ℓ-generators differ by y²). Krylov-rank-<4
strings by window (kscan.py): 1, 0, 7, 12, 44 for windows 2..6, and most of those are certified thermal; so lying in
ℓ^⊥ is the structural ingredient (it is what a K_v ≡ 0 failure of R3(i) looks like locally), and the Cartier test on
the remaining 2-dim quotient decides the rest. A direct Chebyshev reduction (glide4.py) did not close, because the
Hermitian self-pairing ω(u,u) of the glider line is nonzero, so ℓ is not inside ℓ^⊥ and there are cross terms.

### Residue rigidity lemma — closes the T5 mechanism (2026-12-12) [P]
Let B_n(y) = v(y⁻¹)ᵀ J Mⁿ v(y) ∈ F₂[y^±], so ω(y^j v, Mⁿ v) is the coefficient of y^j in B_n (c(n) = CT B_n).
**Lemma.** For p = 2^J, the sequence (B_{pk})_k satisfies a linear recurrence of order 2m with coefficients in
F₂[y^{±p}]. *Proof.* In characteristic 2 the eigenvalues of M^p are r_i^p, so char(M^p)(t) = Π(t + r_i^p) is χ with
each coefficient raised to the p-th power, and c(y)^p = c(y^p). Cayley–Hamilton for M^p gives the recurrence. ∎
**Corollary (exact finite certificate).** Coefficients in F₂[y^{±p}] preserve exponent classes mod p, so the
residue-0 parts of B_{pk} vanish for all k iff they vanish for k = 0,…,2m−1. That condition says the group
generated by U^p and by translation by p cells is isotropic on O. On any ring with p | q this is the isotropic
group of Theorem 3, with no doubling needed, and it gives eigenvectors with ⟨O⟩ ≥ 1/p (sign condition checked
numerically: ring value exactly 1/4).
**Application (resid.py).** XIYYZY@1 and YXIYYZ@1: residue-0 parts of B_0, B_4, B_8, B_12 are all empty (and for
p = 8 too). So **YXIYYZ@1 is now proved as well**, by a 4-term check instead of an automaton. XXZXIX@1 and the
thermal XYZXY fail the check (XXZXIX's chain-CT vanishing is a weaker, non-rigid phenomenon, matching its
noncommuting ring values). This lemma replaces the Cartier-automaton search for no-go certificates by a
2m-term computation, and it is the general mechanism behind W: W is set by the shortest string passing it.

### Rigidity scan, windows 4–7, p ∈ {4, 8, 16} (2026-12-12) (windows/rscan.py)
Exact residue-rigidity certificate (4 terms B_0, B_p, B_2p, B_3p, all shifts ≡ 0 mod p) on every string, both
site offsets:
| window | rigid at p=4 | p=8 | p=16 |
| ≤5 | 0 | 0 | 0 |
| 6 | 2 (XIYYZY@1, YXIYYZ@1) | same 2 | same 2 |
| 7 | 11 | same 11 | same 11 |
Every obstruction found is already present at p = 4, and passing at p = 4 is inherited by p = 8, 16, as it must be.
So the obstruction side and the certificate side meet exactly: nothing rigid at window ≤ 5 (consistent with the
window-5 thermal certificates), and the first rigid strings are the two at window 6. W = 5 is confirmed from both
sides, and the non-thermal observables at windows 6–7 are listed explicitly.
(An earlier run of this scan had a shift-range bug (j-range not aligned to p) that gave spurious p=8 hits; fixed
before recording.)

### Is rigidity also necessary? (R1 on power-of-two rings) (2026-12-12)
**Conjecture R (single strings, rings of 2^a cells).** sup over eigenvectors of |⟨O⟩| stays ≥ ε > 0 along the ring
family ⇔ O is p-rigid for some p = 2^J (the U^p + translation-by-p group is isotropic on O).
⇐ is proved (residue rigidity lemma + Theorem 3). Evidence for ⇒ (windows/mind.py): smallest d | T for which the
U^d-orbit of O on the ring is isotropic (this is what Theorem 3 can use, lower bound ~1/d):
| string | rigid | d on rings of 32…1024 cells |
| XIYYZY@1 | yes (p=4) | 4 at every size |
| XXZXIX@1 | no | T/2 at every size |
| XYZXY@0 (thermal, certified) | no | T/8 |
| ZZZXY@0 | no | 8, 64, 128, 128, 128, 1024 (grows) |
So XXZXIX@1, the one window-6 string with no clique certificate, behaves like the thermal strings: no persistent
isotropic sub-orbit. Greedy ring cliques (ringclq.py) are not discriminating (≈4–15 for all strings).
What blocks a proof of ⇒: the ring commutation sums only the coefficients at j ≡ 0 mod q, and for fixed k this
vanishes once q exceeds the light cone, so ring isotropy for all a gives CT(R_k) = 0 for the residue-0 part, not
R_k ≡ 0. The gap is "CT-vanishing of the whole residue class ⇒ vanishing", i.e. exactly the chain-vs-rigid
distinction that XXZXIX exhibits on the chain (c(4k) = 0 up to 4096 but not rigid). Closing it needs either a
lower bound for non-rigid strings stronger than Theorem 3 can see, or the orbit-sum upper bound (Theorem 2)
evaluated on non-rigid strings; that is R1 itself.

### Conjecture R is FALSE as stated: XXZXIX@1 is non-thermal without rigidity (2026-12-12)
* Ring Lovász bound (windows/theta.py): sqrt(ϑ/T) for XXZXIX@1 = 0.3536 = 1/√8 exactly on rings of 128…512 cells,
  while thermal XYZXY decays 0.35 → 0.14. ϑ = T/8 pointed to a commuting set of density 1/8.
* Structure: on rings of 64…1024 cells, D ∩ 4Z_T = {T/4, 3T/4} only. So S = {t ≡ 0 mod 4 : t mod T/2 < T/4}
  (|S| = T/8) is pairwise commuting, and it is not a subgroup orbit.
* Theorem 3 with G = span(S) (windows/setval.py, exact stim signs): −I ∉ G and ‖Ō‖ ≥ T⁻¹Σ s(t) = **0.125 exactly**
  on rings of 32, 64, 128, 256 sites. So XXZXIX@1 is a third non-thermal window-6 observable (W = 5 unaffected).
* It is not residue-rigid. The anticommutations at T/4 and 3T/4 are global (wrap) terms. On the chain, c(4k) = 0
  (checked to 4096), which is the property that matters.
**Refined Conjecture R'.** O is non-thermal along 2^a-cell rings ⇔ there is p = 2^J with c(pk) = 0 for all k on the
infinite chain (chain-CT isotropy of the U^p-orbit). Rigidity ⇒ R' condition, and both window-6 mechanisms fit.
Checks: no string of window ≤ 5 has c(pk) = 0 for all pk < 384, p ≤ 32 (chscan.py). Ring scan (ringscan.py,
persist.py): at a fixed ring, many window-4/5 strings have |D ∩ pZ| ≤ 2 for p = 16, but the minimal such p grows
with the ring (16 → 64 → 128 → none), i.e. they are the scale-dependent no-go of Corollary A. XIYYZY@1 and
XXZXIX@1 keep p = 4 at every size. Open part of R': the ⇐ direction needs control of the global wrap terms
(here exactly two, at T/4 and 3T/4); the ⇒ direction is R1.

### Cartier descent lemma — reduces R' (⇐) to a p = 1 problem on smaller rings (2026-12-12) [P]
Λ = Cartier operator in y (keep even exponents, halve them); Λ(c(y)^2 F) = c(y) Λ F for c over F₂.
**Lemma.** Let p = 2^J and R_k := Λ^J B_{pk}. Then R_k satisfies the order-2m recurrence with the ORIGINAL
coefficients of χ_M. *Proof.* B_{pk} satisfies the recurrence with coefficients c_i(y)^p = c_i(y^p) (residue
rigidity lemma), and Λ^J pulls out c_i(y^p) as c_i(y). ∎
**Ring formula.** On a ring of q = 2^a cells, ω_ring(O, U^n O) = Σ_{j≡0 mod q} [y^j]B_n = (Λ^a B_n)(1). Hence for
n = pk: ω_ring(O, U^{pk} O) = (Λ^{a−J} R_k)(1). That is a commutation value of a "descended" M-recurrent sequence
at time k on a ring of 2^{a−J} cells. The chain condition of R' (c(pk) = 0 ∀k) says CT R_k = 0 ∀k.
So R' (⇐) is a statement about p = 1: an M-recurrent sequence with vanishing constant terms has vanishing 2-adic
class sums on rings except at O(1) times. For the 4-layer circuit, M has the glider eigenvalue y, and the two
exceptions of XXZXIX@1 sit at pk = q and 3q (k = ring size of the descended problem and 3×). That is a glider
wrapping once and three times around the ring. B_{pk} indeed carries a monomial at j = n for n = 16, 32, 64, 80,
112, 128, 144, 160 (windows/rk.py); the light cone is otherwise dense, so the exceptions are not visible from
sparsity.
Remaining to prove R' (⇐): (a) non-glider parts of R_k contribute nothing to class sums mod 2^{a−J} when CT = 0;
(b) glider wraps give ≤ 2 exceptional k per period, with sign/combinatorics as in setval.py (value 1/(2p)).

### Ring commutation automaton — exact for ALL rings of 2^a cells at once (2026-12-12) [P]
Iterating the descent lemma digit by digit: for an M-recurrent sequence S with initial tuple s = (S_0..S_3), put
D_d(s) = (ΛS_d, ΛS_{d+2}, ΛS_{d+4}, ΛS_{d+6}) (again M-recurrent, by the lemma with p = 2). Then
  ω_ring(O, U^n O) on 2^a cells = [ (D_{n_{a−1}} ∘ … ∘ D_{n_0})(B_0..B_3) ]_{⌊n/2^a⌋} evaluated at y = 1,
n_i the binary digits of n. The D_d contract degree spread, so the reachable tuples form a finite automaton
(windows/ringauto.py). Check vs direct ring orbits: 0 mismatches over all n < T for XYZXY, XXZXIX, ZZZXY on 32 and
64 cells (ringauto_chk.py).
**Theorem (XXZXIX@1, all scales).** Starting from n ≡ 0 mod 4 the automaton has 2 states. Every path containing a
1-digit gives ring value 0 for every high part; the all-zero path gives (0,1,0,1) for ⌊n/2^a⌋ = 0..3. So on every
ring of q = 2^a cells (a ≥ 2): O anticommutes with U^{4k}O iff 4k ≡ q or 3q (mod 4q). Hence S = {t ≡ 0 mod 4 :
t mod 2q < q} is a commuting set of size q/2 per 4q steps, at every scale. With the sign condition (−I ∉ G, all
s(t) = +1 on S; checked exactly by stim to 256 sites) this gives ‖Ō‖ ≥ 1/8. The sign step is the only part not
yet proved for all a.
**Consequence for R1 on power-of-two rings.** For any local O, the commutation graph Cay(Z_T, D_q) is given at every
scale by one finite automaton. So thermality along the 2^a family is decided by a 2-automatic graph family. What
remains is graph theory (independent sets vs ϑ on 2-automatic circulants) plus signs, with no more analysis of
light cones.

### Sign step for XXZXIX@1 — reduced to one rank statement (2026-12-12)
Ring of q = 2^a cells, t ↔ M, orbit vectors g^s v. Input (R): the annihilator of v in F₂[t] is (t+1)^{2q+1}
(orbit rank r = 2q+1; checked q = 4…256, windows/cyc.py). Given (R) and the automaton theorem:
1. Since (t+1)^{2q} = (t⁴+1)^{q/2} splits over residues mod 4, no orbit element g^s v with s ≢ 0 mod 4 lies in the
   span of {g^{4k}v}.
2. Take S' = {4k : 0 ≤ k < q/4} ∪ {2q}. A relation h(t)⁴ ≡ 0 needs (t+1)^{q/2+1} | h. With h = h₁ + c t^{q/2},
   deg h₁ < q/4, reducing mod (t+1)^{q/2} forces h₁ = c, and then (t+1) | c forces c = 0. So S' is linearly
   independent: −I ∉ G = ⟨S'⟩, and the signs of the generators can all be set to +.
3. The other orbit elements in ±G: mod (t+1)^{q/2+1}, t^{q/2} ≡ 1 + (t+1)^{q/2} and t^{q/2+m} ≡ t^m + (t+1)^{q/2}. So
   g^{4j}v ∈ span(S') iff j ∈ [0,q/4) ∪ [q/2, 3q/4), i.e. exactly the commuting set S. The extras satisfy
   O(2q+4m) = σ_m O(4m)·O(2q)·O(0).
4. Put X = O(0)O(2q). Its vector is (t^{2q}+1)v = (t+1)^{2q}v, and (t+1)·that = 0 by (R), so U X U† = ε₁X and
   U⁴ X U⁻⁴ = X. Then O(4m)O(4m+2q) = U^{4m}XU^{−4m} = X, which gives σ_m = +1 for every m (also ε₁ = +1 directly,
   checked to 128 cells, epsx.py).
Hence Σ_t s(t) = |S| = T/8 and ‖Ō‖ ≥ 1/8 on every 2^a ring, matching the exact value 0.125.
**Status:** XXZXIX@1 non-thermal at all scales [P modulo (R)]. (R) is a single rank identity; it reduces to
(M^{2q}+1)v ≠ 0 and M fixing (M^{2q}+1)v on the ring. On the ring M^{2q} satisfies χ(t;1) = (t+1)⁴, which bounds the
nilpotency but does not yet pin r = 2q+1.

### Correction + (R) as a valuation law (2026-12-12)
**Correction.** χ_M(t) = (t+y)·(t³ + (y²+1+y⁻²)t² + (y+y⁻¹+y⁻³)t + y⁻¹) (exact division, remainder 0). There is ONE
glider eigenvalue y. The earlier line "χ = (t+y)(t+y⁻¹)(t²+st+1)" was wrong (c₁ ≠ c₃, so χ is not palindromic in
that sense; under the Hermitian involution y ↦ y⁻¹ the root y is paired with itself). The glider eigenline u with
Mu = yu (line.py) stands. The Chebyshev remarks built on the wrong factorization are void.
**(R) reformulated.** Put u = y+1. On a ring of q = 2^a cells, F₂[y]/(y^q+1) = F₂[u]/(u^q), so with N = M+1,
(R) ⇔ val_u(N^{2q}v) < q ≤ val_u(N^{2q+1}v). Computing N over F₂[[u]] (windows/val.py), for XXZXIX@1:
  f(n) := val_u(N^n v) = ⌊(n−1)/2⌋ for all 1 ≤ n < 120.
This gives r = 2q+1 for every q < 60, not only powers of two (direct rank checks: q ≤ 256). N₀ = N mod u is a single
nilpotent Jordan block (N₀⁴ = 0, N₀³ ≠ 0), and det N = u⁶·y⁻³. The law f(n) = ⌊(n−1)/2⌋ is the "u^{1/2} per step"
growth of a ramified eigenvalue pair. A proof needs the Newton polygon of χ(t+1) over F₂[[u]], together with the
offset fixed by v's position relative to the non-split lattice. Not done; (R) remains [verified q ≤ 256].
(Other strings: XIYYZY@1 has f(n) = ⌊n/2⌋+1 pattern shifted; XYZXY has offset 2.)

### (R) PROVED — XXZXIX@1 is non-thermal on every 2^a ring (2026-12-12) [P]
χ_N(t) = χ_M(t+1) = t⁴ + a₃t³ + a₂t² + a₁t + a₀ with (times the unit y³, in u = y+1, windows/np.py):
a₀ = u⁶, a₁ = u⁴+u², a₂ = u⁶+u⁵+u⁴+u³+u, a₃ = u⁵+u³+u²+u; valuations 6, 2, 1, 1.
Write w_n = N^n v = u^{k_n} z_n with k_n = ⌊(n−1)/2⌋ (n ≥ 1). The recurrence w_{n+4} = Σ a_i w_{n+i} becomes
  n odd:  z_{n+4} = (a₃/u) z_{n+3} + (a₂/u) z_{n+2} + (a₁/u²) z_{n+1} + (a₀/u²) z_n,
  n even: z_{n+4} = a₃ z_{n+3} + (a₂/u) z_{n+2} + (a₁/u) z_{n+1} + (a₀/u²) z_n,
with all coefficients integral, so every z_n lies in the lattice. Mod u (y ≡ 1): odd: z_{n+4} ≡ z_{n+3}+z_{n+2}+z_{n+1};
even: z_{n+4} ≡ z_{n+2}. From z₁..z₄ this gives z_odd ≡ z₂+z₃+z₄ and z_even ≡ z₄ for all n ≥ 5. Exact values
(val.py): z₁ = (1,0,1,0), z₂ = z₄ = (0,1,0,1), z₃ = (1,1,1,1), z₂+z₃+z₄ = (1,1,1,1); all nonzero. Hence
val_u(N^n v) = ⌊(n−1)/2⌋ for every n ≥ 1, so on a ring of q = 2^a cells (y^q+1 = u^q) the annihilator of v is
exactly (t+1)^{2q+1}. That is (R), and with the automaton theorem and the sign argument:
**Theorem.** For the 4-layer circuit, O = XXZXIX at site offset 1 has, on every ring of 2^a cells (a ≥ 2), an
eigenbasis vector with ⟨O⟩ ≥ 1/8. It is NOT residue-rigid. So rigidity is not necessary, and the chain condition of
R' is the right one.
The same valuation-rescaling argument gives a general [P] tool: if val(a_i) ≥ (4−i)/2 (Newton slope 1/2) and the
mod-u rescaled recurrence never hits 0 from the initial four vectors (finite check), then r = 2q + const on all
2^a rings.

### The non-thermal strings at windows 6–7: a complete dichotomy (2026-12-12)
Chain condition c(4k) = 0 (checked n < 384 at window 6, n < 256 at window 7; p = 8 adds nothing): window 6 →
exactly {XIYYZY@1, YXIYYZ@1, XXZXIX@1}; window 7 → 30 strings (chscan2.py). For all 33:
* **Ring automaton [P, all a]** (auto30.py): from n ≡ 0 mod 4 the automaton has exactly 2 states. Any path with a
  1-digit gives 0. The all-zero path gives one of two patterns: (0,0,0,0) [13 strings: exactly the residue-rigid
  ones] or (0,1,0,1) [20 strings: anticommute only at n ≡ q, 3q mod 4q]. In both cases the descended tuple s
  satisfies D₀s = s and D₁s = 0. (That self-similarity implies the chain condition, and on these 33 it is what the
  chain condition produces.)
* **u-adic offset** (val33.py): val(N^n v) = ⌊(n+c)/2⌋ eventually, with c = −1 for all 20 exception-type strings and
  c ∈ {0, 2, 5, 6} for the 13 rigid ones. So the type is decided by the orbit rank: r = 2q+1 (period 4q, glider-wrap
  exceptions) versus r ≤ 2q (period 2q, no exceptions).
* **Theorem [P].** For all 20 exception-type strings, val(N^n v) = ⌊(n−1)/2⌋ for every n ≥ 1, by the rescaled
  recurrence (circuit-wide coefficient valuations 6, 2, 1, 1) plus the finite mod-u check, which passes 20/20
  (z20.py). The XXZXIX argument then applies verbatim: ⟨O⟩ ≥ 1/8 in some eigenbasis on every 2^a ring (exact 0.125
  confirmed on 3 of them to 256 sites, setval2.py).
* **Rigid type (13 strings):** ⟨O⟩ ≥ 1/4 with ring values exactly 0.25 to 256 sites. The sign step for the rigid
  family is not yet written out (needs the rank-≤2q analogue of the X-fixed argument).
So R' (⇐) holds for every string of window ≤ 7 on this circuit: fully proved for the 20 exception-type strings (XXZXIX@1 among them); for the 13 rigid ones the commutation structure is proved at all scales and only the sign step is numeric.

### Rigid family (13 strings): sign step reduced to one sign ε (2026-12-12)
* Rank [P] (rigid13.py): the rescaled recurrence with offset c (k_n = ⌊(n+c)/2⌋ from n₀) passes the mod-u check for
  all 13 strings. c = 0 (7 strings), 2 (4), 5 (ZIYYYYX@1), 6 (XZZXZIX@0). So the orbit annihilator on 2^a rings is
  (t+1)^{2q−c} (for 2q−c ≥ n₀).
* Independence [P]: S = {g^{4k}v : 0 ≤ k < q/2}. Relations need (t+1)^m | h with m = ⌈(2q−c)/4⌉ and deg h < q/2.
  For c ∈ {0, 2}, m = q/2, so S is independent and no other orbit element lies in its span (non-multiples of 4 are
  excluded by the residue argument, which only needs ⌊r/4⌋ ≥ 1). For c ∈ {5, 6}, m = q/2 − 1: one relation per
  period, costing at most 2 in Σ s(t).
* Period and sign: (t+1)^{2q−c} v = 0 gives U^{2q} O U^{−2q} = ε O. If ε = +1, the vector period is the Pauli
  period T = 2q, −I ∉ G, all generator signs can be set to +, and ‖Ō‖ ≥ 1/4 (c ∈ {0,2}), resp. ≥ 1/4 − 1/q
  (c ∈ {5,6}). ε = +1 for all 13 strings on rings of 8…128 cells (eps13.py).
* ε at all scales is open. Note: ε is a character on ker(M^{2q} − 1). A halving recursion (O·U^qOU^{−q} is
  M^q-fixed with the same ε) reduces it to the sign of U on a U-fixed Pauli, but intermediate commutations at times
  not ≡ 0 mod 4 are not controlled. So: rigid family proved modulo ε(a) = +1.

### ε = +1 PROVED for the rigid family (2026-12-12) [P] — R' (⇐) complete through window 7
**Halving.** Let x be the vector of O on a ring of q = 2^a cells, with M^{2q}x = x, and let V = U^d. If x is
M^{2d}-fixed and ω(x, M^d x) = 0, put w = (1+t^d)x = (1+t)^d x. Then w is M^d-fixed, and from
V²P_xV⁻² = εP_x and P_xP_{M^d x} = ±P_w we get V P_w V† = εP_w. So ε passes to (w, U^{d/2}...).
Iterating from d = q down to d = 4 needs ω(w_j, M^{d_j} w_j) = 0 at each level. With the adjoint t* = t⁻¹ and
(1+t)(1+t⁻¹) = t+t⁻¹, this commutator equals a sum of ring values c(d + e), where e runs over the exponents of
(t+t⁻¹)^{2q−2d}, all multiples of 2d. So every time involved is ≡ d mod 2d, hence ≡ 0 mod 4 while d ≥ 4. Those
vanish for rigid strings (automaton pattern 0000) [P].
**End of the recursion.** ε = sign of U⁴ on P_W, with W = (1+t)^{2q−4}x = N^{2q−4}v. By the valuation law
N^{2q−4}v ≡ u^{q−2+⌊c/2⌋} z mod u^q, and Lucas gives (1+y)^{q−2} = Σ_{j even} y^j and (1+y)^{q−1} = Σ_j y^j. So:
c = 0 ⇒ W is 2-cell periodic; c = 2 ⇒ W is translation invariant; c = 5, 6 ⇒ W = 0 (checked: wper.py).
For a translation-invariant circuit, the sign of U⁴ on a 2-periodic Pauli is the product of q/2 identical block
contributions and pairwise phases, each a 4th root of unity raised to a multiple of q/2. That is 1 for q ≥ 8.
For W = 0 the sign is trivially +.
⇒ **ε = +1 on every ring of 2^a ≥ 8 cells**, consistent with stim to 512 cells (eps13b.py).
**Theorem.** On the 4-layer circuit, every string of window ≤ 7 satisfying the chain condition c(4k) = 0 for all k
(33 strings: 13 rigid, 20 glider-wrap) has, on every ring of 2^a ≥ 8 cells, an eigenbasis vector with
⟨O⟩ ≥ 1/4 − 1/q (rigid) or ≥ 1/8 (glider-wrap). R' (⇐) is proved for this circuit through window 7.
Note: if ε had been −1, Ō would vanish identically. So the sign step was genuinely necessary.

### Window 7 fully classified — R' holds on every string of window ≤ 7 (2026-12-12)
Pumping-clique certificates (lazy Cartier closure, cmax 32/160; windows/g7.py, all words incl. I-free, both
offsets, 6 chunks, results in g7_results.txt): of 18,432 window-7 strings, 18,248 have a clique certificate,
154 more need the extended cap, and **exactly 30 are uncertified: precisely the 30 chain-condition strings**
(6+2+4+5+8+5). Combined with windows ≤ 6 (all certified except the 3 chain-condition strings at window 6):
**Theorem (4-layer circuit, windows ≤ 7, rings of 2^a cells).** A local Pauli string O of width ≤ 7 is
non-thermal along the 2^a ring family iff c(4k) = 0 for all k on the infinite chain. ⇐: the 33-string theorem
above (lower bounds 1/8 or 1/4 − 1/q). ⇒ (contrapositive): every other string has a pumping clique, i.e.
anticommuting orbit cliques of size growing with the scale. Clique times stay inside the light cone of rings of
size ∝ q, so the chain commutation pattern equals the ring pattern for them, giving ‖Ō‖ ≤ K(q)^{−1/2} → 0.
So R' (both directions) is a theorem for this circuit through window 7. In general R' remains open: (⇒) is R1,
and (⇐) needs the self-similarity D₀s = s, D₁s = 0 from the chain condition.

### Self-similarity across circuits (2026-12-12)
windows/gen_ss.py: a generic pipeline for any 2-qubit-cell layered circuit. It builds M from the stim layers
(Mmat_cells, reordered to (X0,X1,Z0,Z1); agrees with direct stim orbits), gets χ automatically, scans for the chain
condition c(4k) = 0 (n < 256), and tests whether the descended tuple s = D₀D₀(B₀..B₃) satisfies D₀s = s, D₁s = 0.
| circuit | chain-condition strings (window ≤ 7) | self-similar |
| four_layer_window5 | 3 at window 6 (+30 at window 7, earlier) | all |
| depth6_survivor | YXXZZZ@1, ZXYZYZY@0, ZXYXXIZ@1 | 3/3 |
| depth6_hillclimb | ZIIYZZY@0, ZIXYZZZ@0, XXZXIZX@1, YIYIXYX@1, ZZIZIIY@1 | 5/5 |
41/41 chain-condition strings over 3 circuits are self-similar.
**Self-Similarity Conjecture.** For any TI Clifford QCA, c(4k) = 0 ∀k on the chain ⇒ D₀s = s and D₁s = 0. (In
coefficient form: ω(y^{8j}v, M^{8k+4}v) = 0 and ω(y^{8j}v, M^{8k}v) = ω(y^{4j}v, M^{4k}v) for all j, k.) Given it,
the ring automaton is the 2-state machine for every chain-condition string, so the ring commutation pattern is
(0,0,0,0) or (0,1,0,1) at all scales. The lower bounds then follow from the rank law (rescaled recurrence) and the
sign arguments above, which are per-circuit finite checks. That would make R' (⇐) a theorem modulo finite checks.
Also note: the convention of circuits/four_layer_window5_circuit.pkl is the mirror (y ↔ y⁻¹) of /tmp/cl/M.pkl
(the `ln` layers); both are self-consistent and give the same 3 window-6 strings.

### Self-Similarity Conjecture REFUTED; replaced by a bounded-exception statement (2026-12-12)
* **Linear structure** (ctspace*.py). Consider M-recurrent descended tuples s with CT R_k = 0 for all k, Hermitian
  symmetry R_{−k}(y) = R_k(y⁻¹) and R₀ symmetric. In all 3 circuits this space grows with the support bound W
  (dim 3, 5, 7 at W = 10, 14, 18 for the 4-layer circuit). But **imposing R₀ = 0 leaves exactly one nonzero element
  s*, and it is self-similar** (W ≤ 18, all 3 circuits). The descended states of the window ≤ 7 strings were all
  0 (rigid) or this same s* (glider-wrap): e.g. XXZXIX@1 and XIIIZIZ@0 have identical descended sequences.
  So self-similarity ⇔ R₀ = Λ²B₀ = 0, i.e. O commutes with all its translates by 4j cells.
* **Counterexamples at window 9** (4-layer circuit, gen_ss3.py): 9 strings, e.g. ZIXIZIYXX@1 and ZIZZYZZYX@1, satisfy
  the chain condition (checked n < 1200) but have R₀ = y + y⁻¹, so they are not self-similar. Their descended
  states are the other symmetric solutions. (Windows ≤ 8: 56/56, 17/17, 6/6 self-similar in the 3 circuits;
  window 9: the 4-layer circuit has 52/61, the other two 4/4 and 18/18.)
* **But the ring behaviour is still benign** (sA.py, automaton at 2^5…2^9 cells): the anticommuting multiples of 4
  are exactly {q−4, q, q+4, 3q−4, 3q, 3q+4} (ZIXIZIYXX) or {q±4, 3q±4} (ZIZZYZZYX), independent of scale. They are
  glider wraps with O(1) dispersion. A commuting set of density ≈ 1/8 survives, so these are presumably non-thermal
  too (rank/sign not yet done).
**Revised conjecture (Bounded Exceptions).** If c(4k) = 0 for all k on the chain, then on 2^a rings the set
{k : O anticommutes with U^{4k}O} is contained in {q, 3q} + [−C, C] with C independent of a. With the per-circuit
rank and sign checks this gives R' (⇐). Evidence: all chain-condition strings found, through window 9, on 3 circuits.

### Bounded Exceptions holds for every chain-condition string through window 9, on all 3 circuits (2026-12-12) [P per string]
For each chain-condition string, take its descended state s and run the ring automaton (D₀, D₁) closure. The
number of anticommuting multiples of 4 per period on the 2^a ring is count(a) = Σ over length-(a−2) digit paths of
the values. It is computed exactly by dynamic programming over the closure (windows/bexc_all.py, a = 5…24).
| circuit | chain strings, windows 6–9 | (closure size, exception count) |
| 4-layer | 150 | (1, 0) ×63 · (2, 2) ×78 · (5, 6) ×4 · (5, 4) ×5 |
| depth6_survivor | 24 | (2, 0) ×13 · (1, 0) ×11 |
| depth6_hillclimb | 29 | (1, 0) ×16 · (2, 2) ×13 |
**Proof for all a.** count(a) = uᵀAⁿw for the closure's transition matrix A of size N ≤ 5, so it satisfies a linear
recurrence of order ≤ N. It is constant on 20 > N+1 consecutive values of a, so it is constant forever. So for
every one of these 203 strings the exception count is a fixed number E ∈ {0, 2, 4, 6} at every scale. The
commutation graph restricted to 4Z_T is then a circulant with ≤ E edges per vertex, so α ≥ (T/4)/(E+1), and with
the sign condition ‖Ō‖ ≥ 1/(4(E+1)). For ZIXIZIYXX@1 and ZIZZYZZYX@1 (the non-self-similar ones), the explicit
set S = {t ≡ 0 mod 4 : t mod 2q ≤ q−8} gives Theorem 3 values 0.094, 0.109, 0.117, 0.121 on 32…256 sites
(= |S|/T → 1/8, all signs +; setval3.py).
**Status of R' (⇐).** Proved per string by finite automaton + count recurrence, modulo the sign step (proved for the
E = 0 and E = 2 self-similar families above; numeric for E = 4, 6). General proof for all strings and circuits:
open. The finite symmetric CT-space (ctspace*.py) is the candidate mechanism: every realized descended state
found lies in it and has a ≤ 5-state closure.

### THEOREM: Bounded Exceptions for every chain-condition string of ANY width (3 circuits) (2026-12-12) [P*]
**Contraction lemma.** Let ρ = max |exponent| of the coefficients of χ_M. If a tuple s = (R₀..R₃) has support
radius r, then R₄…R₇ have radius ≤ r+4ρ, and D_d(s) has radius ≤ (r+4ρ)/2. So every closure path enters the box
of radius 4ρ after O(log r) digits. D_d preserves "CT R_k = 0 for all k" (CT Λ F = CT F). Hence every state the
ring automaton of a chain-condition string ever visits, after a bounded transient, lies in Q = {CT-vanishing
M-recurrent tuples supported in radius 4ρ}. Q is a finite F₂-space; D₀, D₁ and the value map f are linear on it.
**Finite verification** (windows/qauto.py). Compute Q (as the superset with CT R_k = 0 for k < 300, which is safe),
check D-invariance, build the full automaton on all 2^{dim Q} states, and take strongly connected components of
the live part (states that can reach a nonzero value).
| circuit | ρ | box | dim Q | live states | cyclic SCCs | branching SCCs | max cyclic SCCs on a path |
| 4-layer | 3 | 12 | 19 | 524,287 | 4 | 0 | 1 |
| depth6_hillclimb | 5 | 20 | 10 | 1,023 | 2 | 0 | 1 |
| depth6_survivor | 6 | 24 | 17 | 0 | – | – | – |
No branching SCC and at most one cycle per path ⇒ the language of digit strings with nonzero ring value is slender:
its number of words of each length is bounded. With the bounded transient (≤ 2^{O(log r)} prefixes), this gives:
**Theorem.** For each of the 3 circuits and every local Pauli string O (any width) with c(4k) = 0 for all k on the
chain, the number of k with O anticommuting with U^{4k}O on the 2^a ring is bounded independently of a.
(depth6_survivor: always 0, i.e. every chain-condition string is ring-rigid.) Consequently the commutation graph
on 4Z_T has bounded degree, and α ≥ c_O·T.
[P*: the finite checks are exact, and the box is radius 4ρ by the lemma.]
**What remains for R' (⇐) on these circuits:** only the sign step (−I ∉ G and sign bias for the commuting set).
It is proved for the E = 0, 2 self-similar families via rank law + halving/Lucas, and numeric otherwise.

### Sign-free lower bound: R' (⇐) for unipotent circuits (2026-12-12) [P]
Setting: a TI Clifford QCA with χ_M(t; y=1) = (t+1)^{2m} ("unipotent at y = 1"): 4-layer ✓, depth6_hillclimb ✓
(t⁴+1), depth6_survivor ✗ (χ(t;1) = (t²+t+1)²). Ring of q = 2^a cells, u = y+1, y^q+1 = u^q.
**Lemma A (rank is linear).** With N = M+1 nilpotent mod u, the annihilator of v in F₂[t] is (t+1)^r. Since
val_u(N w) ≤ val_u(w) + σ, where σ is the largest Newton slope of χ_N, we get val_u(N^n v) ≤ σn + C_v and
r ≥ (q − C_v)/σ. (Our circuits have explicit r = 2q − c by the rescaled recurrence.)
**Lemma B (independent sub-orbit with few extras).** Let μ' = (t+1)^{⌈r/4⌉} and choose 2^b with r/8 < 2^b ≤ r/4.
Put S₀ = {4k : 0 ≤ k < 2^b}. A relation among {g^{4k}v}_{k<2^b} is h(t)⁴ ≡ 0 mod (t+1)^r ⇔ μ' | h with
deg h < 2^b < deg μ', which is impossible. So S₀ is independent, hence −I ∉ ⟨S₀⟩ and generator signs are free.
Extras: g^{4j}v ∈ span(S₀) ⇔ t^j ≡ (deg < 2^b) mod μ' ⇔ C(j,i) even for all 2^b ≤ i < ⌈r/4⌉ (expand in powers of
t+1). By Lucas, since [2^b, 2^{b+1}) ⊆ [2^b, r/4], this forces j ≡ 0 mod 2^{b+1}. Non-multiples of 4 are never in
the span (residue argument). So the extras in one period number ≤ T/(4·2^{b+1}) = O(1) (T ≤ 8q, 2^b > r/8 ≥ cq).
**Lemma C (commuting subset).** Bounded Exceptions (proved by the finite automaton for these circuits) says the
commutation graph on 4Z_T has degree ≤ E. So S₀ contains a commuting subset S of size ≥ 2^b/(E+1). It is still
independent, and its extras are among those of S₀.
**Theorem.** Theorem 3 with G = ⟨S⟩ (signs + on S) gives ‖Ō‖ ≥ (|S| − #extras)/T ≥ (2^b/(E+1) − O(1))/(8q)
≥ c_O > 0 for all large a. No sign assumption is needed: the uncontrolled signs are O(1) in number.
**Corollary.** For the 4-layer circuit and depth6_hillclimb: a local Pauli string O of any width is non-thermal along
the 2^a ring family whenever c(4k) = 0 for all k on the chain. R' (⇐) is PROVED for these two circuits.
(Constants are worse than the sharp 1/8, 1/4 from the explicit constructions, but there are no assumptions left.)
For depth6_survivor, Lemma B needs the non-unipotent version (μ with several prime factors); open.

### CORRECTION to the "sign-free lower bound" entry above (2026-12-12): Lemma B is wrong as stated
The extras are not O(1). By Lucas, g^{4j}v ∈ span(S₀) iff j has no binary digit in positions [b, P], where
2^P ≤ r/4 < 2^{P+1}. So j = low + m·2^{P+1} with low < 2^b: every element of S₀ recurs, shifted by multiples of
Δ := 2^{P+1}. That is a positive fraction of the orbit, not O(1). The Theorem/Corollary of that entry are
WITHDRAWN. What survives, correctly:
* t^{Δ} ≡ 1 mod μ' (Δ ≥ ⌈r/4⌉ is a power of 2 and t^Δ + 1 = (t+1)^Δ), so g^{4(low+mΔ)}v = g^{4·low}v as vectors.
  Their signs are (−1)^{m·λ(x_low)}, where λ is the character "sign of U^{4Δ}" on its fixed space (an automorphism
  preserves products, so λ is linear).
* λ is constant on the U-orbit: U commutes with U^{4Δ}, so λ(Mx) = λ(x). Hence ALL extras have sign ε₀^m with the
  single sign ε₀ := sign of U^{4Δ}OU^{−4Δ} relative to O.
* So for unipotent circuits, R' (⇐) is equivalent, given Bounded Exceptions [P] and the linear rank (Lemma A [P]), to
  **ε₀ = +1** (one sign per string per scale). ε₀ = +1 gives ‖Ō‖ ≥ (2^b/(E+1))/T·(#m) ≥ c_O > 0. ε₀ = −1 would make
  the extras cancel.
* ε₀ = +1 is proved for the E = 0, 2 self-similar families (halving + Lucas; there the halving recursion's
  commutations are at exception-free times). In general the halving recursion meets the bounded exception set, so
  ε₀ is the one remaining item. All numerics so far give ε₀ = +1.

### ε₀: sign recursion, U^{4q} ∝ I, and what's left (2026-12-12)
**Sign recursion [P].** Let λ_N be the sign character of U^N on ker(M+1)^N (additive notation). For x in it, with
y = M^{N/2}x and z = (1+t)^{N/2}x: P_z ∝ P_xP_y, and conjugating gives
  λ_N(x) = λ_{N/2}(z) + ω(x, M^{N/2}x).
Iterating to N = 1:
  λ_N(x) = λ₁((1+t)^{N−1}x) + Σ_{d = N/2, …, 1} Σ_{e ∈ exps((t+t⁻¹)^{N−2d})} c_ring(d+e)   (mod 2),
with the multiset of exponents reduced mod 2 (epsform2.py). Checked against direct stim signs on 150 random
strings: all agree. (All were +1, so the check does not discriminate. The derivation is the proof.)
**U^{4q} ∝ I numerically (upow.py).** On rings of 4…64 cells, U^{4q} fixes every single-site X, Z with sign +, so
U^{4q} = phase·I. If this holds for all a, then ε₀ = +1 whenever the shift 4Δ is a multiple of 4q, i.e.
Δ ≥ q ⇔ r ≥ 2q (Δ = smallest power of 2 above r/4).
**Coverage of chain strings, windows 6–9, 4-layer (cE.py: exceptions E vs rank − 2q on 64 cells):**
* E = 0 (63 strings, any rank): ε₀ = +1 [P]. The halving terms all sit at exception-free multiples of 4, and
  W = (1+t)^{N−1}x has u-valuation ≥ q − O(1). So it is 2^{O(1)}-periodic, and its U-sign is a (q/period)-th power of a
  4th root of unity, = 1 for large q (the Lucas argument, in general form).
* E > 0 and r ≥ 2q (78 with E = 2, 4 with E = 6, 2 with E = 4): ε₀ = +1 ⇐ U^{4q} ∝ I [numeric to 64 cells].
* E = 4 and r < 2q (3 strings): ε₀ = sign of U^{2q} on O. Numerically +1 (setval3 analogues). The recursion's
  exception terms sit at fixed offsets from q, so they are computable at all scales, but this is not done.
Remaining for R' (⇐) on the 4-layer circuit: (i) U^{4q} = +phase·I for all a (one fact about the circuit,
reducible via the recursion to ring commutation values of single-site Paulis, which are automaton-computable),
(ii) the 3-string family above.

### U^{4q} ∝ I PROVED; ε₀ = +1 in all cases; R' (⇐) complete for the 4-layer circuit through window 9 (2026-12-12) [P]
**(a) Symplectic part.** N = M+1 satisfies N⁴ ≡ 0 mod u (computed earlier), so N⁴ = uK with K integral and
N^{4q} = u^q K^q ≡ 0 on the 2^a ring. Hence M^{4q} = I, and U^{4q} = phase·P_z with z M-fixed and translation invariant.
**(b) Signs.** By the sign recursion with N = 4q and x = a single-site basis vector e: for levels d ≤ q,
x_d = N^{4q−2d}e has u-valuation k ≥ q − d/2 (from N⁴ = uK). The ring pairing is Hermitian, so
ω(x_d, M^d x_d) = ⟨a, ū^k u^k M^d a⟩ with ū^k u^k = y^{−k}u^{2k}, and 2k ≥ q kills it. The end term W = N^{4q−1}e is
u^{q−1}·(const), a translation-invariant Pauli, whose U-sign is a q-th power of a 4th root of unity, = 1 for 4 | q.
So λ_{4q}(e) = ω_ring(e, M^{2q}e), the ring commutation value of a single-site Pauli at time 2q. The ring automaton
(u4q.py) gives value 0 on the whole D₀-cycle for each of X, Z at both sites, i.e. for every a ≥ 1.
⇒ **U^{4q} = phase·I on every ring of 2^a ≥ 4 cells.**
**(c) ε₀ for r < 2q** (Δ = q/2, shift 2q). Recursion with N = 2q: if val(N^n x) ≥ ⌊(n+c)/2⌋ with c ≥ 0 (lower bound
for all n by the integrality half of the rescaled-recurrence argument), all levels d ≤ q/2 vanish by the same
ū^k u^k argument. W = N^{2q−1}x is translation invariant or 0, so its sign is +. The only remaining term is c_ring(q).
For the 5 E = 4 strings of windows ≤ 9 (e4.py): c ∈ {0, 1, 3} and c_ring(q) = 0 on the whole D₀-cycle ⇒ ε₀ = +1 for all a.
**Assembly, 4-layer circuit.** For every chain-condition string of window ≤ 9:
* Bounded Exceptions [P] (finite automaton on the CT box space; holds for any width);
* linear rank (Lemma A) [P];
* ε₀ = +1 [P]: E = 0 via halving/Lucas, r ≥ 2q via U^{4q} ∝ I, r < 2q via (c).
**Theorem.** On the 4-layer circuit, every local Pauli string of width ≤ 9 satisfying c(4k) = 0 for all k on the chain has
‖Ō‖ ≥ c_O > 0 on all 2^a rings (a large), with no unproved inputs. With the window ≤ 7 thermal certificates, R' holds
in both directions through window 7, and its (⇐) half through window 9. For arbitrary width the only per-string input
left is, in the r < 2q case, c ≥ 0 and c_ring(q) = 0, a finite automaton check.

### R' (⇐) also proved for depth6_hillclimb through window 9 (2026-12-12) [P]
* N⁴ ≡ 0 mod u (hill.py), so M^{4q} = I on 2^a rings. Single-site Paulis commute with their U^{2q} images on the
  whole D₀-cycle of the ring automaton (all four), so **U^{4q} ∝ I** on every 2^a ring, by the same proof.
* χ_N(t) has coefficient valuations a₀: 4, a₁: 2, a₂: 1, a₃: 1, with the same mod-u reductions as the 4-layer circuit
  (a₃/u ≡ a₂/u ≡ a₁/u² ≡ 1, a₁/u ≡ a₀/u² ≡ 0). So the rescaled-recurrence argument is identical.
* Chain strings, windows 6–9 (e4h.py): the 16 with E = 0 are covered by halving/Lucas. All 13 with E = 2 satisfy
  val(N^n v) = ⌊(n−1)/2⌋ exactly (checked n < 100; the law at n = 5, 6 forces z₂+z₃+z₄ ≠ 0 and z₄ ≠ 0, and the mod-u
  recurrence propagates it). So r = 2q+1 ≥ 2q, and ε₀ = +1 by U^{4q} ∝ I.
⇒ every chain-condition string of width ≤ 9 on depth6_hillclimb is non-thermal on all large 2^a rings.
(depth6_survivor: Bounded Exceptions with E = 0 always holds, but χ(t;1) = (t²+t+1)² is not unipotent, so the ring
module is not u-local and the rank/sign lemmas need the multi-factor version: open.)

### Non-unipotent circuit (depth6_survivor): sign frustration on U⁴, cured by U¹² (2026-12-12) [numerical]
χ(t;1) = (t²+t+1)², so M(1) has semisimple part of order 3, and the orbit period on 2^a rings is T = 3q.
Every chain-condition string here is rigid (E = 0, Bounded Exceptions theorem), so the U⁴-sub-orbit commutes.
Theorem 3 with G = ⟨U^{4k}OU^{−4k}⟩ (surv.py, rings 16…128 cells):
* IYXXZZZ, ZXYZYZY, IYXYXZZXXY: −I ∉ G, value exactly 1/4 at every size.
* IZXYXXIZ, XXZYXIIY: **−I ∈ G at every size** (also for steps 8 and 16). But with step 12 = 4·3: −I ∉ G and
  value exactly 1/12; step 24 gives 1/24 and step 48 gives 1/48 (surv2.py).
Structure (sign homomorphism): the relation ideal R = {h : h(t⁴)v = 0} ⊂ F₂[s], s = t⁴, is principal, R = (μ'(s)). The
sign map σ: R → ±1 (sign of Π O(4k)^{h_k}) is a homomorphism invariant under h ↦ s·h (conjugate by U⁴). So it factors
through R/(s+1)R ≅ F₂, and −I ∈ G is decided by the single sign σ(μ'). Over a non-unipotent block, μ' carries
factors from the order-3 part. Passing to s' = t¹² removes them, which is why step 12 works.
**Refined R' for non-unipotent circuits:** the natural step is p·o, with o the order of the semisimple part of M(1).
The chain condition c(4k) = 0 ∀k still detects non-thermality, but the lower bound comes from the U^{4o}-sub-orbit
(here 1/12 instead of 1/4). Proof of the all-scale statement in the non-unipotent case: open (needs the multi-factor
rank law).

### depth6_survivor via U' = U³ (2026-12-12)
gen_ss.py now takes QCA_POWER (env), replacing M by M^k, and computes χ by summing principal minors (no sympy; the
sympy determinant was too slow for M³).
* M' = M³ is unipotent at y = 1 (χ(t;1) = (t²+t+1)² ⇒ M(1)³ = 1 + nilpotent), N'⁴ ≡ 0 mod u, so M^{12q} = I on 2^a rings.
  Single-site Paulis commute with their U'^{2q} = U^{6q} images on the whole D₀-cycle (cycle lengths 31/62; hill2.py).
  The same proof then gives **U^{12q} = phase·I on every 2^a ring** [P].
* Step-12 sub-orbit, all chain strings tested (surv3.py): −I ∉ G and Theorem 3 value exactly 1/12 on 32…256 sites,
  including the two strings that are frustrated at step 4.
* No extras from U-times ≢ 0 mod 3 (structural): modulo the nilradical, F₂[t]/μ_v ≅ F₂ × F₄ whenever μ_v contains the
  t²+t+1 factor, and t ↦ (1, ω) ∉ image of F₂[t³]. So U^r O(12j) ∉ ±G for r ≢ 0 mod 3. (If μ_v is a pure power of t+1,
  the orbit is effectively unipotent and the step-4 theory applies.)
* Sign homomorphism: −I ∈ G' ⇔ σ(μ') = −1, where μ' = (s+1)^m (s = U'-time 4) generates the relation ideal.
  σ((s+1)h) = σ(sh)σ(h) = +1, so σ(μ'g) = σ(μ')^{g(1)}: one sign, the sign of Π_{k ⊆ m} O'(4k) (Lucas submasks of m).
  For m = 2^c it is the sign of U'^{4m} on O, which the halving recursion with base U'⁴ handles (E = 0 ⇒ all middle
  terms vanish). For general m it is open. Numerically always +.

### ε₀ in closed form; R' (⇐) through window 10 on the 4-layer circuit (2026-12-12) [P]
**Lemma (fixed-vector signs are periodic).** Unipotent circuit with det N = u^e·unit (4-layer: e = 6). If w is
M-fixed on a 2^a ring, then w ∈ u^{q−e}·lattice: from adj(N)·N = det N, val(N w₀) ≤ e for primitive w₀. So w is killed
by u^e, hence by u^{2^{⌈log e⌉}} = 1 + y^{2^{⌈log e⌉}}, i.e. it is 2^{⌈log e⌉}-periodic (8 for the 4-layer circuit). The
U-sign of a P-periodic Pauli is a (q/P)-th power of a 4th root of unity, so λ₁ ≡ 0 on ker(M+1) once 4P | q.
**Closed form.** Use the sign recursion. On the ring (t+t⁻¹)^k = t^{−k}(t+1)^{2k}, so any level whose factor contains
(t+1)^{N} with M^N x = x vanishes. Then:
* If M^{2q}x = x (orbit rank r ≤ 2q): **λ_{2q}(x) = ω_ring(x, M^q x) = c_ring(q)** (levels d ≤ q/2 contain (t+1)^{≥2q}).
* For every x: λ_{4q}(x) = c_ring(2q), and U^{4q} ∝ I ⇒ c_ring(2q) = 0 for every Pauli.
No valuation-law input is needed.
**Consequence.** For a chain string, ε₀ = +1 is automatic when r > 2q (shift 4q). When r ≤ 2q, ε₀ = (−1)^{c_ring(q)}.
If c_ring(q) = 1 there, then U^{2q}OU^{−2q} = −O and Ō = 0 exactly (O would be thermal despite the chain condition).
**Scan** (w10.py, all chain strings, rank on 64 cells, c_ring(q) on the full D₀-cycle):
  window 9: r ≥ 2q: 47, r < 2q: 14; window 10: r ≥ 2q: 190, r < 2q: 38. **No string with r < 2q has c_ring(q) = 1.**
⇒ On the 4-layer circuit, every chain-condition string of width ≤ 10 is non-thermal on all large 2^a rings [P,
finite checks per string]. The general statement reduces exactly to: chain condition and r ≤ 2q ⇒ c_ring(q) = 0.
(For E = 0 strings this is automatic, since q is a multiple of 4.)

### λ_{2q} vanishes on the whole fixed space (4-layer circuit) (2026-12-12)
lam2q.py computes ker(M+1)^{2q} = ker(1+M^{2q}) on rings of 16, 32, 64 cells (dims 62, 126, 254 = 4q−2) and evaluates
λ_{2q}(x) = ω(x, M^q x) (linear on this space) on random combinations. Result: **identically 0** (0/60 at each size;
on random elements of im(1+M^{2q}) also 0/40 at 32, 64, 128 cells).
So U^{2q} fixes every Pauli it fixes as a vector with sign +, and in particular c_ring(q) = 0 for EVERY O with
orbit rank ≤ 2q, chain condition or not. This explains the window-9/10 scan.
Proof status: λ_{2q} vanishes on im N^{2q} for all a [P], since λ_{4q} = 0 gives λ_{2q}(N^{2q}x) = c_ring(2q)(x) = 0.
λ_{2q} is linear, translation- and M-invariant on F = ker N^{2q}, so λ_{2q} = ω(z, ·) with z translation invariant,
z = z₀·(1,…,1), z₀ ∈ F₂⁴, i.e. λ_{2q}(x) = ω(z₀, x(1)). Showing z₀ ⊥ F(1) for all a needs one more invariant
(z₀ could a priori depend on a). Verified at q = 16, 32, 64.
**Status of R' (⇐) on the 4-layer circuit:** proved for all widths ≤ 10 [finite per-string checks]; for arbitrary
width it reduces to "z₀ ⊥ F(1) for all a" (one statement about the circuit, true for q ≤ 64).
* Structure found (lam2q.py): dim ker N^{2q} = 4q−2, so im N^{2q} is only 2-dimensional, and F(1) := {x mod u : x ∈ F} =
  span{(0,1,0,1), (1,0,1,0)} (as (X0,X1,Z0,Z1) parities) at q = 16, 32, 64. Every chain string with r < 2q at
  windows ≤ 9 has v(1) ∈ {0, (0,1,0,1)} (span1.py).
* Planned all-a proof: λ_{2q} is translation-invariant and kills im N^{2q} [P]. Local witnesses v (any local string with
  r ≤ 2q at all scales and c_ring(q) = 0 on the D₀-cycle) and their translates are killed too [P per witness]. It
  would suffice that F = im N^{2q} + span{translates of witnesses} for all a. The obstacle: q is a 2-power and we are
  in characteristic 2, so a translation-invariant functional need not be represented by a translation-invariant z
  (averaging fails), and the module structure of F must be pinned down instead. Open.

### NEW IDEA 1 (works): U^{2q} = Pauli × translation-invariant transvections ⇒ λ_{2q} ≡ 0 at all scales (2026-12-12) [P]
* **Structure of M^{2q}.** For each single-site basis vector e, val_u(N^n e) ≥ ⌊(n−2)/2⌋ for all n. This is the integrality
  half of the rescaled recurrence: exact offsets c = −1 (X0, Z0) and −2 (X1, Z1), checked n < 130 (idea1c.py). Hence
  N^{2q}e ∈ u^{q−1}·lattice, i.e. it is translation invariant, and M^{2q} = 1 + A with im A ⊆ {TI vectors}. The leading
  vectors are the TI all-Y strings Y₀^TI = (1,0,1,0)·(1…1) and Y₁^TI. So im A = span{Y₀^TI, Y₁^TI}
  (dbg4.py/idea1.py: exactly these, at 8…128 cells).
* **Clifford consequence.** A symplectic map 1 + A with isotropic TI image is a product of transvections along TI
  vectors, realised by a TI Clifford T (exponentials of TI Pauli strings). So U^{2q} = phase·P_z·T with P_z a TI Pauli,
  z = z₀·(1…1). On F = ker A = {x : ω(Y_i^TI, x) = 0}, T acts with sign +, so λ_{2q}(x) = ω(z₀, x(1)), where x(1) is the
  cell sum. And F(1) = {Y₀, Y₁}^⊥ ∩ F₂⁴ = span{Y₀, Y₁} (matches the computed F(1)).
* **Two witnesses close it.** The single-site Y on qubit 0 and on qubit 1 lie in F. By the closed form,
  λ_{2q}(Y_i) = c_ring(q)(Y_i), and the ring automaton gives 0 on the whole D₀-cycle for both (idea1c.py). So
  ω(z₀, Y₀) = ω(z₀, Y₁) = 0 and **λ_{2q} ≡ 0 on F for every a ≥ 5**.
* **Consequence.** For every Pauli O with orbit rank ≤ 2q, c_ring(q) = 0 and ε₀ = +1. With U^{4q} ∝ I (r > 2q case),
  Bounded Exceptions (any width), linear rank and the corrected Lemma B extras structure:
  **THEOREM. On the 4-layer circuit, every local Pauli string O of ANY width with c(4k) = 0 for all k on the chain is
  non-thermal along the 2^a ring family (‖Ō‖ ≥ c_O > 0 for all large a).** R' (⇐) is proved for this circuit.
  (All circuit-level inputs are exact finite checks: N⁴ ≡ 0 mod u, coefficient valuations, single-site
  automaton cycles, the CT-box automaton.)

### Idea 2 prototype: R1 as a statement about the descent dynamics on the box space (2026-12-12)
quot.py, 4-layer circuit, box radius 12: V = all tuples (dim 100), V_sym = Hermitian-symmetric ones (dim 42; D₀
preserves it, D₁ does not), Q = CT-vanishing (dim 19 in V). Preimages under D₀ (chain condition at p = 8, 16 after
failing at 4):
  in V:     dim{s ∈ Q} = 19, {D₀s ∈ Q} = 54, {D₀²s ∈ Q} = 71;
  in V_sym: 4 → 20 → 29.
So in the state space, failing at p = 4 does not imply failing at p = 8 (the realised strings of width ≤ 10 never land in
these classes, but nothing forbids it). R' must quantify over p, and R1 must handle states whose D₀-orbit eventually
enters Q (then they are non-thermal by R' (⇐), consistent).
**Reduction of R1 (power-of-two rings, unipotent circuits).** Let s be the descended state of O after the transient.
R1 ⇔ if D₀^i s ∉ Q for all i, then ϑ(Cay(Z_T, D_a))/T → 0. A sufficient, checkable condition is a pumping clique:
a D₀-cycle state x and k such that the chain value of x at k(2^{mL}−1) is 1 for all m in an arithmetic progression.
That gives anticommuting geometric families {k·2^{jLP}} of size ∝ a, hence ‖Ō‖ = O(a^{−1/2}). The values along m are
eventually periodic (finite automaton), so for each s this is decidable. A uniform proof needs it for every x on every
D₀-cycle of V_sym outside Q: one linear-dynamical statement about (D₀, D₁) on the 42-dim V_sym, but the states are
2^42, so it needs the linear structure (cycle decomposition of D₀ on V_sym/Q), not enumeration. Next step.

### NEW IDEA 2 (works): Fitting decomposition of the descent map ⇒ R1 on power-of-two rings for the 4-layer circuit (2026-12-12) [P]
* **Linear structure.** On the Hermitian-symmetric box space V_sym (radius 12, dim 42), D₀ is linear and preserves
  symmetry. Rank of D₀^k: 25, 15, 11, 9, 9, … So V_sym = V_nil ⊕ V_inv (Fitting) with **dim V_inv = 9, and D₀ has period 4
  on V_inv** (quot.py). Every descended state s of a local string enters the box (contraction lemma) and then V_inv after
  ≤ 4 more D₀-steps. Its D₀-orbit is eventually a cycle x → … → x of length dividing 4.
* **Chain condition in these terms.** c(4·2^i k) = 0 ∀k ⇔ D₀^i s ∈ Q (CT-vanishing). "Fails for every p" ⇔ the cycle of
  x avoids Q.
* **Pumping cliques, proved by finite enumeration** (pump3.py). For all 2⁹ states of V_inv: 256 have CT(R₀) ≠ 0, which is
  impossible for a real string (ω(v,v) = 0, and Λ preserves CT); 1 has its cycle in Q (s*); and **every one of the remaining
  254 has a pumping clique**. That is: there are k < 2^{L'} and L' ∈ {4, 8} with CT(R^x_{k(2^{mL'}−1)}) = 1 for ALL m ≥ 1.
  This is proved by reading the block digit pattern of k(2^{mL'}−1) through the automaton until the state repeats.
* **Consequence.** The times {4·2^{i₀}·k·2^{jL'}}_{j<J} pairwise anticommute on the chain, and on the 2^a ring while
  below the light-cone wrap, so J ≍ a/L'. The clique bound gives ‖Ō‖ ≤ J^{−1/2} = O((log q)^{−1/2}) → 0.
**THEOREM (4-layer circuit, rings of 2^a cells, all local Pauli strings of any width).** O satisfies strong ETH
(sup over all eigenvectors of |⟨O⟩| → 0) **iff** for every p = 2^J there is k with c(pk) = 1 on the infinite chain.
Equivalently: O is non-thermal iff its U^p-orbit commutes on the chain for some p. Both directions are proved (⇐: chain
condition ⇒ non-thermal, earlier entries; ⇒: this entry). All circuit inputs are exact finite computations. **R1 is
settled for this circuit on power-of-two rings** (thermal rate (log q)^{−1/2}).

### depth6_hillclimb: Idea 1 goes through (R' (⇐) for all widths) (2026-12-12) [P]
idea1cp.py / wit.py: single-site valuation offsets c ∈ {−1, −2} ⇒ im(1+M^{2q}) is translation invariant. It is the
Lagrangian span{(0,0,1,1), (1,1,0,1)}·(1…1) (checked 16…64 cells). F(1) = that span. Witnesses: the single-cell strings
ZZ and XY have x(1) equal to the two generators, and c_ring(q) = 0 on their whole D₀-cycles (length 63) ⇒ λ_{2q} ≡ 0 on F
at all scales. Together with U^{4q} ∝ I, Bounded Exceptions and linear rank: **R' (⇐) holds for all widths on
depth6_hillclimb.** (The witnesses are circuit-specific: for the 4-layer circuit they were the single-site Y's.)
R1 for hillclimb: V_sym (box 20) has dim 68, Fitting part V_inv dim 12, D₀-period 126 on V_inv; the pumping
enumeration over 2^12 states is running.

### R1 for depth6_hillclimb; pumping criterion made orbit-aware (2026-12-12) [P]
* **Precision fix.** The pumping clique {k·2^{jL'}} needs the scale-j state D₀^{jL'}x to be the same state for every j,
  i.e. the condition must hold for every z in the D₀^{L'}-orbit of x. For the 4-layer circuit (period 4, L' ∈ {4, 8})
  that orbit is {x}, so the earlier result stands. Re-run with the orbit-aware check (pump5p.py): 254/254 proved,
  0 failures.
* **Hillclimb** (box 20, V_sym dim 68, V_inv dim 12, D₀-period 126 on V_inv). With L' ≤ 8 the orbit-aware check fails,
  because the orbits are long. With L' = 126 (so D₀^{L'}x = x) and k < 64 (pump6p.py): of 4095 nonzero states, 2048 are
  unphysical (CT R₀ ≠ 0), 1 is the s*-type class whose cycle meets Q, and **all 2046 others have proved pumping cliques**.
  The clique size is ≍ a/126, so ‖Ō‖ = O((log q)^{−1/2}) with a worse constant.
**THEOREM (depth6_hillclimb, 2^a rings, all local Pauli strings).** Same iff as for the 4-layer circuit: strong ETH for O
⇔ for every p = 2^J the U^p-orbit of O anticommutes somewhere on the chain. Both directions proved.
So the complete local-observable classification on power-of-two rings now holds for 2 of the 3 test circuits.
The non-unipotent depth6_survivor still needs the σ(μ') sign for general m (and the U³ route for R1).

### depth6_survivor through U' = U³ (2026-12-12)
* For N' = M³+1: val_u(N'^n e) = 3⌊n/2⌋ for all single sites (slope 3/2, idea1cp.py with QCA_POWER=3). So
  N'^{2q} ≡ 0 and **M^{6q} = I** on 2^a rings (im(1+M'^{2q}) = 0 at 16…64 cells). U^{6q} is then a translation-
  invariant Pauli times a phase. The single-site X, Z on both qubits (and the Y's) have c'_ring(q) = 0 on their whole
  D₀-cycles (wit2.py; cycle lengths 31/62), so by the closed form **U^{6q} = phase·I** on every 2^a ring [P].
* (⇐) for survivor, via U'. Every x is M'^{2q}-fixed, so ε₀(U') = λ'_{2q}(x) = 0 for all strings. Together with E = 0
  (Bounded Exceptions), linear rank and the extras structure, ‖Ō_{U'}‖ ≥ c. Transfer to U: in Theorem 3 with G' =
  ⟨U^{12k}OU^{−12k}⟩, the U-times ≢ 0 mod 3 contribute 0 (F₂ × F₄ argument, when μ_v has the t²+t+1 factor), and the
  times 12k+4, 12k+8 likewise. So ‖Ō_U‖ ≥ ‖Ō_{U'}‖/3 [P modulo the t²+t+1 factor being present; matches the
  numerical 1/12].
* **Correct criterion for non-unipotent circuits:** non-thermal ⇔ ∃p: c(p·o·k) = 0 ∀k, with o = 3 the order of the
  semisimple part of M(1). The chain condition at p alone is not the right test here, since U-anticommutations at
  times ≢ 0 mod 3 are invisible to the U'-witness. R1 transfers from U' to U (a clique in the U'-orbit is a clique in
  the U-orbit).
* R1 for U' needs the box automaton at radius ≈ 4ρ' = 72 (ρ' = 18). Radius 30 is not invariant. That is a ~580-dim
  linear-algebra problem: it needs a bit-packed implementation, not done.

### Survivor R1 via U³: bit-packed box automaton (2026-12-12) [numerical, sampled]
bigbox.py: box radius 72 = 4ρ' (D₀-invariant on V_sym, checked), V dim 580, V_sym dim 237, ranks of D₀^k on V_sym:
140, 84, 56, 42, 35, 31, 29, 29, 29 ⇒ dim V_inv = 29, and the D₀-period on V_inv is 2108 (= 4·17·31; lcm over samples).
bigpump.py: random states of V_inv, pumping cliques with L' = 2108 (so D₀^{L'}x = x) and k < 40, proved for all m
by cycle detection. Sample of 256: 130 unphysical (CT R₀ ≠ 0), **127/127 physical states have pumping cliques**.
Full enumeration (2^28 physical states) is out of reach this way. A complete proof would use linearity: for each k the
pumping set is an affine subspace {x : Φ_k x = 1}, with Φ_k the eventually periodic family of functionals
CT₀∘D_{digits}. The claim is that these affine subspaces cover all physical states whose cycle avoids Q. That is a
covering check over a 29-dim space (C enumeration with popcounts, ~10^11 bit-ops), not done.
**Status of the classification on power-of-two rings:** 4-layer and hillclimb: full iff [P]. Survivor (step p·3):
(⇐) [P modulo the t²+t+1-factor condition], (⇒) [sampled evidence].

### Universality test on random circuits; the criterion needs odd steps too (2026-12-12)
mkrand.py: 12 random 4-layer circuits (random 2-qubit Cliffords, offsets 0,1,0,1); unipotent at y = 1: rand_1, 3, 4, 7.
Pipeline (box 4ρ):
| circuit | V_sym dim | V_inv dim, D₀-period | R1 pumping (orbit-aware, L' ∈ {P, 2P, 4P}, k < 64) |
| rand_7 | 16 | 3, 2 | 0 proved, 2 without pumping, 1 hits Q |
| rand_4 | 29 | 3, 2 | all physical classes hit Q |
| rand_1 | 55 | 6, 4 | 16/16 proved |
| rand_3 | 55 | 5, 4 | 14/14 proved |
Bounded Exceptions (CT box enumeration) passes for rand_7 and rand_3; rand_4 and rand_1 have dim Q = 38, 69, so
enumeration is impossible and a linear-algebra version of the slenderness test is needed.
**The two unpumped rand_7 classes are NOT thermal.** Strings like XX@0, Y@1, XXY@0, YXZ@0 fail the chain condition at
every power of 2, but anticommute exactly at n ≢ 0 mod 3 (2731 of n ≤ 4096; r7b.py). They commute at every multiple of
3, so the U³-sub-orbit is isotropic, and the Lovász bound stays at 0.41 ≈ 1/√6 on 32…256 cells (r7.py) while the true
thermal strings decay.
**Corrected general criterion R'':** O is non-thermal along 2^a rings ⇔ there is a step s ≥ 1 (s = 2^J·o, o odd) with
c(s·k) = 0 for all k on the chain. Power-of-two steps alone are not enough, even for circuits unipotent at y = 1 (the
odd order here comes from the y-dependence, not from M(1)). In the automaton picture, odd steps are not visible to
the Cartier descent (which sees 2-adic structure), so the pipeline must be run for U^o for each odd o dividing the
relevant orders. For the 4-layer and hillclimb circuits all physical cycle classes were pumped, so no odd-step
non-thermal strings exist there, and their theorems stand.

### Odd steps: where they come from, and how to handle them (2026-12-12)
* **Not from eigenvalues.** For rand_7, χ = t⁴ + (1+y)t³ + (1+y⁻¹)t + 1 shares no root with t^o − y^m (o ≤ 7, |m| ≤ 4;
  resultants mod 2). The step-3 commutation is a property of the CT-level sequence c(n), not of a translation-like
  eigenline.
* **General structure [P].** c(n) is 2-automatic (ring/chain automaton), so "∃s ∀k c(sk) = 0" is a sentence of Büchi
  arithmetic ⟨ℕ, +, V₂⟩. **R'' is therefore decidable for every (U, O).** (Correction: an earlier draft of this line claimed that the odd part o of a witnessing step must divide 2^j − 1
  with j ≤ #states. That is not justified, since every ultimately periodic set is 2-automatic by Cobham, so the bound
  is withdrawn. Which o to try is decided per string by the Büchi sentence; per circuit it remains open.)
* **One odd power suffices for the dichotomy.** If for U^o every physical cycle class either meets Q (⇒ non-thermal for
  U^o at some 2^J, hence for U at step o·2^J, given the transfer) or has a pumping clique (⇒ thermal for U^o, hence
  for U, since cliques in the U^o-orbit are cliques in the U-orbit), then every string falls into one of the two cases.
* **rand_7 with o = 3** (QCA_POWER=3): U³ is unipotent at y = 1 (ρ = 3, box 12), V_sym dim 42, V_inv dim 5, D₀-period 6.
  All 15 physical classes: 3 meet Q, **12/12 others have proved pumping cliques**. So on rand_7 every local string is
  either thermal or non-thermal through a step 3·2^J sub-orbit. The (⇐) half for the U³ classes still needs the sign
  and transfer steps written out, as for survivor.

### GENERAL THEOREM (circuit-independent form of Idea 1) (2026-12-12) [P, with the standard non-archimedean input]
Setting: any TI Clifford QCA with 2-qubit cells, unipotent at y = 1, so that over Λ = F₂[[u]]⁴ (u = y+1) N = M+1 is
nilpotent mod u.
1. **Frobenius Cayley–Hamilton.** F₂[[u]][N] is commutative of characteristic 2, so χ_N(N)^{2^b} = 0 gives
   Σ a_i^{2^b} N^{i·2^b} = 0. In particular N⁴ ≡ 0 mod u and N^{4q} ≡ 0 mod u^q, i.e. **M^{4q} = I on every 2^a ring**, for
   every such circuit.
2. **Newton-polygon growth.** Let σ be the smallest slope of the Newton polygon of χ_N over F₂[[u]] (σ ≥ 1/4, since N₀⁴ = 0).
   Over a finite ramified extension N is triangularizable with eigenvalues of valuation ≥ σ, and the change of basis
   has bounded denominators. Hence **N^n Λ ⊆ u^{⌈σn⌉ − C}Λ for all n**, with C depending only on the circuit (the conductor).
   (Examples: 4-layer and hillclimb have σ = 1/2 and C = 2; survivor's U³ has σ = 3/2, C = 0, matching the measured
   valuation laws.)
3. **Pauli × short-period transvections.** Take n* = 2^b ≥ q/σ. Then im(M^{n*} − 1) on the ring lies in u^{q−C}Λ/u^qΛ:
   vectors killed by u^C, i.e. P-periodic with P = 2^{⌈log₂ C⌉}. This image is isotropic (M^{n*} symplectic), so
   M^{n*} is a product of transvections along P-periodic vectors, realized by a P-periodic Clifford T. Then
   **U^{n*} = phase · P_z · T with z P-periodic.**
4. **Signs reduce to finitely many witnesses.** On F = ker(M^{n*} − 1), T acts with sign +, so λ_{n*}(x) = ω(z, x) depends only
   on x mod (u^P), a space of dimension ≤ 4P independent of q. So λ_{n*} ≡ 0 on F for all large a iff it vanishes on a finite
   set of local witnesses spanning F mod u^P, and each witness is checked at all scales by the ring automaton (closed
   form λ = c_ring(n*/2)).
**Consequence.** For every unipotent circuit, the sign step of R'' (⇐) is a finite computation (σ, C, witnesses). The
4-layer and hillclimb proofs are instances (P = 1 after the finer valuation offset). Together with the decidability of
R'' this makes "the (⇐) half of R'' for a given circuit" a terminating algorithm, except for Bounded Exceptions, which is
still a per-circuit enumeration.

### Bounded Exceptions via the dead-subspace quotient (2026-12-12) [P*]
linbe.py: Q = largest (D₀, D₁)-invariant subspace of ker CT₀ in the box (bit-packed; this equals the CT-vanishing space,
since CT(R_k) = CT₀ of the state after reading k's digits). N = largest invariant subspace of ∩_h ker φ_h (φ_h = parity of
component h = the ring value), i.e. the states that can never produce an exception. Exceptions only depend on x mod N,
so the slenderness test (no branching SCC, no two cycles on one path) runs on Q/N (linbe2.py).
(An earlier run returned dim Q = 0: the reduction routine was not a canonical normal form. Fixed: reduce by every
pivot in descending order. The dims now match the earlier independent computation: 19, 10, 38, 69, 14, 6.)
| circuit | dim Q | dim N | dim Q/N | result |
| 4-layer | 19 | 0 | 19 | bounded |
| depth6_hillclimb | 10 | 0 | 10 | bounded |
| rand_4 | 38 | 32 | 6 | bounded |
| rand_1 | 69 | 64 | 5 | bounded |
| rand_3 | 14 | 0 | 14 | bounded |
| rand_7 | 6 | 0 | 6 | bounded |
**Bounded Exceptions now holds for all 6 unipotent circuits tested**, including the two that were out of reach by
enumeration. The dead subspace absorbs almost all of Q in the generic random circuits.

### Linear pumping ⇒ R1 for depth6_survivor (via U³) (2026-12-12) [P*]
**Reformulation.** For fixed k and block length L, the pumping condition is ℓ_{k,m}(x) = 1 for all m, where
ℓ_{k,m} = CT₀ ∘ D_{digits(k−1)} ∘ (D₁^L)^{m−1} ∘ D_{digits(2^L−k)} is a linear functional on the box. The functionals are
computed exactly in the dual (bit-packed; D₁^L by repeated squaring), and the m-sequence is eventually periodic, so the
pumping set for k is an affine subspace. Covering is then linear algebra, not enumeration.
**Survivor U³** (box 72, V_inv dim 29, L = 2108 = D₀-period; linpump.py): for every k < 40 the m-sequence has a
single functional (g ∘ D₁^L = g), so pumping for k ⇔ ℓ_k(x) = 1, an affine hyperplane. The 39 functionals have rank 28
on V_inv. So the only non-pumped states form W = {0, w}. And w is physical, D₀-fixed, and in Q (CT R_k = 0 for k < 150;
wcheck.py): it is the s*-type non-thermal class. **Every physical state of V_inv either has a pumping clique (proved
for all m) or is w.**
⇒ **R1 for depth6_survivor:** if no step 3·2^J sub-orbit commutes on the chain, O is thermal on 2^a rings. With the (⇐)
half (U^{6q} ∝ I etc.), the survivor iff holds modulo the t²+t+1-factor condition in the U³→U transfer and the exact
(rather than k < 150) Q-membership of w.

### Corrections and new checks (2026-12-12, late)
* **Survivor:** w ∈ Q holds EXACTLY (largest invariant subspace of ker CT₀ at box 72: dim Q = 41; wexact.py). That caveat
  is removed.
* **Exact Bounded-Exceptions test (dual functional automaton).** "#exceptions bounded for all x" ⇔ the number of digit
  words w with φ∘A_w ≠ 0 on Q/N is bounded. This is a slenderness test on the finite set of distinct functional tuples
  φ∘A_w (linbe4.py; 20–160 states). 4-layer, hillclimb, rand_3: bounded (all states at once). This avoids the 2^{dim}
  enumeration entirely.
* **rand_7, CORRECTION of the "R'' with odd steps" entry.** On 2^a rings the orbit period of these strings is T = 2q or 4q,
  a power of 2 (r7c.py). So "commute at every multiple of 3 on the chain" has no ring counterpart: 3 is invertible
  mod T, and the only isotropic ring sub-orbit is the trivial step T/2. Consistently, the exceptions of U³ at multiples of
  4 grow like 2^a/6 (bx7.py, 218 of the U³-chain strings), and the U³ dual automaton is not slender. **So these
  strings are NOT shown non-thermal on 2^a rings, and R'' as stated is withdrawn for power-of-two rings.** Odd steps
  matter only when T has odd factors (e.g. survivor, T = 3q). For rand_7 on 2^a rings the strings XX@0, Y@1, XXY@0,
  YXZ@0 have neither a ring-isotropic sub-orbit nor a pumping clique. The Lovász bound stays ≈ 0.41 (32…256 cells) and
  the exact ‖Ō‖ at q = 4, 6, 8 (exactnorm.py) is 0.50 / 0.27 / 0.42 (not decisive). **These are genuine test cases for
  the gap between Theorem 3 and Theorem 2, i.e. for R1 itself.** The 4-layer, hillclimb and survivor theorems are
  unaffected: there every physical class is pumped or meets Q.

### rand_7 resolved: the odd-step strings ARE non-thermal (light-cone-window mechanism); R'' reinstated (2026-12-12)
* Exact independence numbers of Cay(Z_T, D) (MILP, alpha.py): XX@0: α/T = 0.188, 0.188, 0.172, 0.172 at T = 32…256;
  Y@1 the same. Theorem 3 with G = span(maximum independent set), with exact stim signs (alpha2.py): **⟨O⟩ ≥ 0.1719** at
  32, 64 and 128 cells (−I ∉ G, all signs +). So these strings are non-thermal on 2^a rings, and the previous entry's
  "status open" is resolved in that direction.
* **Mechanism** (alpha3.py, T = 256): the optimal set is S = {0, 3, …, 57} ∪ {122, …, 185} ∪ {250, 253}. These are
  step-3 progressions inside windows of length < q, where chain = ring (no light-cone wrap yet). In between there are
  bands where the wrapped contributions anticommute (3k ∈ [66, 123]). So the odd-step chain condition does survive on the
  ring, as a commuting set that is not a subgroup orbit. Bounded Exceptions fails (the bands have positive density), but
  the independent set still has density ≈ 1/6.
* **General light-cone-window lemma [P for the commutation part].** If c(sk) = 0 ∀k on the chain and the ring shows the chain
  pattern for |n| < W (W ≍ q/v, v = light-cone speed), then S = {sj : sj < W} is pairwise commuting on the ring. Since
  T = O(q) (M^{4q} = I for unipotent circuits), |S|/T ≥ c/s > 0. Remaining for a proof: independence/extras and the sign
  bias for S (numerically exact here).
* **Criterion R'' is reinstated** (steps s of any form, including odd ones). Its (⇐) direction is supported by this
  mechanism in general, and by the bounded-exception machinery for powers of 2.

### Literature check for (H_ord) (2026-12-12)
Known unconditional lower bounds for multiplicative orders of explicit elements of F_{2^d} generated by a root of unity
(Gauss periods β+β⁻¹, elements θ^e(θ^f+a), "all elements of extensions generated by a root of unity": von zur
Gathen–Shparlinski 1998; Ahmadi–Shparlinski–Voloch 2010; Popovych 2013/2020; Chang) are of size exp(c√d), coming from
partition-function counts. Our eigenvalues ζ(η) are of this type (bounded-degree rational functions of a primitive
n-th root η), so ord ζ ≥ exp(c√d) is plausibly provable by the same partition argument.
But Theorem U needs sums over ⟨ζ⟩ with nontrivial cancellation. Bourgain–Chang (arbitrary finite fields) requires
|⟨ζ⟩| ≥ |F|^δ. Bourgain's small-subgroup results (|H| > exp(C log p/log log p)) are for PRIME fields only. For
subgroups of size exp(c√d) in F_{2^d}, no cancellation theorem is known. So:
* (H_ord⁻) at the |F|^δ level is genuinely beyond current methods (as recorded), and the exp(c√d) bounds do not suffice.
* What would suffice: even a qualitative bound max_{a≠0} |Σ_{x∈⟨ζ⟩} ψ(Tr ax)| = o(|⟨ζ⟩|) (any rate) gives ‖Ō‖ → 0 via
  Theorem U with k → ∞. This is the minimal number-theoretic input, a "small-subgroup equidistribution in F_{2^d}"
  statement. It is open in this generality.
* The density-one route would need ord ζ(η) ≥ 2^{δd} for almost all n. That is a function-field analogue of
  Kurlberg–Pomerance-type results; no reference found.

### Light-cone-window lower bound: broad verification (2026-12-12) [N, exact signs]
lcw.py, rand_7, ALL strings of width ≤ 4 (both offsets) with c(sk) = 0 for some s ≤ 32 (checked n < 300): 332 strings,
smallest steps s ∈ {1, 2, 3, 4, 6, 8, 12, 16, 24} (power-of-2 AND odd-part steps). For each string, the window set
S = {sj : sj < q/2} on rings of 16, 32, 64 cells:
* S is pairwise commuting on the ring in every case (996/996): the commuting part of the lemma.
* −I ∉ ⟨S⟩ in every case, and the exact Theorem-3 value (stim signs) is ≥ |S|/T in **all 996 checks** (min 0.0078,
  i.e. ≈ 1/(8s) as predicted by T ≈ 4q).
So "chain condition at step s ⇒ ⟨O⟩ ≥ ≈1/(8s) on all 2^a rings" holds uniformly, with no exceptions. This one
mechanism covers power-of-two and odd steps alike, without Bounded Exceptions. The only unproved piece is why the
signs never hurt: −I ∉ ⟨S⟩ and no negative extras. Proof sketch: S lies inside the light-cone window, where ring = chain,
so ⟨S⟩ is the folding of a chain group that is free on S when the chain orbit is F₂-free. Extras must have support in
the window cone, and such orbit elements at times outside S would give a chain relation. The gap is to rule out
"refocusing" orbit elements at large times whose ring support collapses into the window.
**This reduces R'' (⇐) in general to a single no-refocusing / sign statement.**

### The support-based route to the window sign step fails: refocusing exists (2026-12-12)
refocus.py: with window W = q/8 (cone ≈ q/4), many orbit elements at intermediate times n ∈ [W, T−W] have ring support
no larger than the window cone. rand_7 XX@0: min support 8, 18, 37 at q = 64, 128, 256, with 14, 24, 48 such times.
The 4-layer XXZXIX@1 / XIYYZY@1: 3–8 such times. (With W = q/2 the cone covers the whole ring, so the test is vacuous.)
So "no refocusing" is false as a support statement. Clifford orbits on 2^a rings genuinely refocus. Any proof of the
window sign step must be algebraic: control the signs of extras through the relation module of {g^n v} (the
σ-homomorphism structure used for survivor), not through light-cone support. The numerics (996/996 with value ≥
|S|/T) say the signs always work out. Status: open, with a precise target.

### Toward the algebraic window sign step (2026-12-12)
**Lemma (odd powers generate) [P].** Unipotent circuit, 2^a ring, orbit annihilator (t+1)^r. For odd o, τ := t^o satisfies
τ + 1 = (t+1)·(1 + t + … + t^{o−1}) and the second factor ≡ o ≡ 1 mod (t+1), so it is a unit. Hence (τ+1) and (t+1) generate the same
ideal and F₂[τ] → F₂[t]/(t+1)^r is surjective (equal (t+1)-adic filtrations). **The U-orbit span equals the U^o-orbit span on
every 2^a ring.** Consequences:
* An odd-step window S = {o·2^J·j} for U is a power-of-two window for U' = U^o, which is again unipotent. So the transvection
  theorem, U'^{4q} ∝ I and the closed-form sign λ = c_ring apply to U'.
* What is NOT covered: U-orbit elements at times n ≢ 0 mod o that happen to lie in ⟨S⟩ (they are in the U^o-span by the lemma,
  but in ⟨S⟩ only if their τ-expansion is supported on the window). Their signs are not controlled by the U'-characters.
**Sign-character structure.** For relations p (vector identities Σ p_i g^i v = 0) whose terms pairwise commute, σ(p) := sign of
Π O(i)^{p_i} is shift-invariant (U-conjugation) and multiplicative on mutually commuting relations. The generator μ = (t+1)^r
of the relation ideal has terms spread over [0, r] ≈ [0, 2q], which leave the window. So σ(μ) is not defined, and the
survivor-style "one sign decides everything" argument does not transfer directly. A proof needs either (i) a generator of
the window's relation module with commuting support, or (ii) the λ-character route applied to the products
O(n)·Π_{j∈J}O(sj) via a fixed-Pauli argument. Neither is done. Numerics: 996/996.

### Window sign step: exact reduction to ONE commutation value, and the antiperiodic case (2026-12-12) [P for unipotent U^o]
Work with U' = U^o (unipotent; same orbit span by the odd-powers lemma) and a dyadic window S = {s·j : j < 2^b} in U'-time,
s = 2^J. In the (τ+1)-adic basis, τ^k lies in span{τ^{sj}} iff C(k, i) is even for every i in [2^b, ⌈r'/s⌉) (Lucas). So the
U'-orbit elements in ⟨S⟩ are exactly the copies of S shifted by multiples of Δ = s·2^{P+1}, where 2^{P+1} > ⌈r'/s⌉. Since the
vector period is ≤ 2r', at most one nontrivial copy fits per period (m ∈ {0, 1}).
Each copy is O(t+Δ) = ε₀·O(t) with ONE sign ε₀ = sign of U'^Δ on O, the same for all t (λ is U-invariant). By the closed form
(fixed vector, levels below vanish), **ε₀ = (−1)^{c_ring(Δ/2)}**.
* ε₀ = +1 ⇒ Theorem 3 value ≥ |S|/T (no cancellation), i.e. the window lower bound.
* ε₀ = −1 ⇒ O(t+Δ) = −O(t) for all t, so **Ō = 0 identically**: O is exactly thermal (every eigenvector has ⟨O⟩ = 0), whatever
  the chain says.
U-times n ≢ 0 mod o: by the odd-powers lemma, O(n) lies in the U'-span. Its membership in ⟨S⟩ is the same τ-expansion
condition, so the same Lucas count applies, with signs again governed by U-invariant characters. (Written out for o = 1;
the o > 1 bookkeeping follows the same pattern, and numerics agree.)
**Corrected criterion (R'''), power-of-two rings, unipotent circuits:** O is non-thermal ⇔ ∃ s with c(sk) = 0 ∀k on the chain
AND O is not antiperiodic (c_ring(Δ/2) = 0 at the relevant Δ). Both conditions are single automaton computations per string,
so the classification is exact and decidable per string. Numerically the antiperiodic case never occurred together with the
chain condition (996/996, plus all earlier circuits); whether it can is open.

### When can a chain string be antiperiodic? (2026-12-12)
* **Sign characters λ_Δ on Fix(M^Δ)** (4-layer, lamD.py; q = 32, 64): λ ≡ 0 for Δ = 4q, 2q, q/2, q/4, but **λ ≢ 0 for Δ = q**
  (about half of the random fixed vectors give λ = 1). So antiperiodicity at shift q is real for some Paulis.
* **Which Δ is relevant for a string:** Δ = smallest power of 2 above the orbit rank r (copies in the window analysis).
  r > q ⇒ Δ ≥ 2q ⇒ ε₀ = +1 by λ_{2q} ≡ 0 on Fix(M^{2q}), proved via the Idea-1 witnesses. So **antiperiodicity is impossible for
  every string with rank > q** [P, per circuit via the witness check].
* r ≤ q means the string's vector has no component of Newton slope 1/2 (it lives in the slope ≥ 1 part, e.g. glider-type
  directions). Scans (anti.py): every chain string has r > q (4-layer windows ≤ 7: 103/103; rand_7 windows ≤ 5: 727/727), so
  no antiperiodic chain string exists in these ranges.
**Status:** R''' = R'' except possibly for slow strings (rank ≤ q). For those the extra condition is the single value
c_ring(Δ/2), and the shift-q character is genuinely nonzero, so the extra condition is not vacuous in general.

### Slow chain strings exist: glider eigen-strings (2026-12-12)
The 4-layer circuit's glider eigenvector u (M u = y u, a Laurent polynomial of width 9 cells) is a finite Pauli string G.
On rings of 16, 32, 64 cells (glid.py, stim): **U G U† = +T G exactly** (T = one-cell translation, sign +). So the U-orbit of G is
its translates, with period q and no sign flips. Properties:
* rank ≤ q: a **slow** string (no slope-1/2 component), the case left open above;
* chain condition holds at every step p ≥ ~2·width, since far translates commute;
* not antiperiodic (U^q G U^{−q} = +G).
So G is non-thermal: the window S = {translates by pj} gives ⟨G⟩ ≳ 1/p. It is consistent with R'' and does not trigger the
antiperiodic clause. **General fact [P]:** whenever χ_M has a factor t − y^k (a rational glider eigenvalue), the eigenvector is a
local Pauli string G with U G U† = ±T^k G, and its orbit is translates up to signs. With sign + it is non-thermal ("Clifford
gliders are scar operators"). With sign − the signs alternate (−1)^n and the R''' antiperiodicity clause is exactly what
decides it.
Remaining question: can a slow chain string have sign −? It needs a glider whose Clifford lift carries a sign. Not seen.
* Sign-− gliders are non-thermal too: if U G U† = −T^k G, the orbit is (−1)^n T^{kn} G. Use the window S = {2pj} (even
  multiples): all its signs are +, odd translates are linearly independent of even ones on 2^a rings, and U^q G U^{−q} =
  (−1)^q G = +G for even q, so G is not antiperiodic. ⇒ ⟨G⟩ ≳ 1/(2p). **Every glider eigen-string is non-thermal on 2^a rings.**

### General pumping (R1): structure of the covering problem (2026-12-12)
linpump.py on 5 circuits (L' = D₀-period P, k < min(2^P, 40)):
* survivor U³: the m-sequence is constant for every k (single affine hyperplane per k). Non-pumped set W = {0, w}, w ∈ Q.
* rand_7 (P = 2): single-row, but every pumping functional vanishes on V_inv (rank 0), so nothing pumps. This matches: its
  non-Q physical classes are exactly the odd-step (step-3) non-thermal strings, non-thermal via light-cone windows.
* 4-layer, rand_1, rand_3, hillclimb: the m-sequences have period > 1, so the pumping sets are affine subspaces of codim > 1.
  Covering is then a union-of-affine-subspaces problem (it is satisfied: the earlier enumerations proved full coverage).
**Reformulated R1 conjecture (power-of-two rings):** for every circuit and every physical cycle class x ∈ V_inv (of the
relevant power U^o), either x is pumped (thermal) or x satisfies the chain condition at some step (Q for 2-power steps, or an
odd-step chain property, then non-thermal by windows). For the single-row case the non-pumped set is exactly
{x : CT(R^x_{k(2^P−1)}) = 0 ∀ k < 2^P}, i.e. a chain condition at the odd step 2^P − 1 restricted to k < 2^P. This is the
mechanism linking pumping failure to odd-step commutation. A general proof would have to show that this restricted odd-step
vanishing upgrades to the full chain condition (all k). That is the precise remaining core of R1.

### NEW IDEA 3: the Lucas / Boolean-cube representation of Clifford orbits (2026-12-12) [P]
**Lemma (Lucas).** With M = 1+N, M^t = Σ_i C(t,i) N^i, and C(t,i) ≡ [i ⊆ t] bitwise mod 2. So for every t,
  g^t v = Σ_{i ⊆ t} N^i v   (on the chain; on a 2^a ring the sum stops at i < r since N^r v = 0).
Checked exactly on rings of 16 and 32 cells for XXZXIX@1 and XYZXY@0 (lucas.py).
**Consequence: commutation is a Boolean function of the bits of time.** Put β_i := ω(v, N^i v). Then
  c(t) = ω(v, g^t v) = Σ_{i ⊆ t} β_i,
i.e. c is the subset-sum (zeta) transform of β over the Boolean lattice of binary digits, and β = Möbius transform of c:
β_i = Σ_{n ⊆ i} c(n). β is the ANF (algebraic normal form) of the Boolean function t ↦ c(t).
**Chain condition, exactly:** c(2^J k) = 0 ∀k ⇔ the ANF of c vanishes on the subcube {low J bits = 0} ⇔
  **β_i = 0 for every i ≡ 0 mod 2^J.**
Descent is relabelling: c(2^s n) = Σ_{i ⊆ n} β_{2^s i}, so the Cartier descent D₀^s is β ↦ β^{(s)} := (β_{2^s i})_i, and a D₀-cycle of
period P means β_{2^P i} = β_i. Q (CT-vanishing) = {β ≡ 0 on 2^J ℤ for some J}.
Theorem U becomes Boolean analysis: for any a, ω(a, g^t v) = Σ_{i⊆t} α_i(a) with α_i(a) = ω(a, N^i v), so the orbit sums S(a) are
biases of Boolean functions on {0,1}^b (T = 2^b) with prescribed ANF support {i < r}. a ↦ α is linear and onto F₂^r.
**R1 restated combinatorially:** for β with β_{2^P i} = β_i (cycle) and β ≢ 0 on 2^J ℤ for every J, show that the zeta transform
c = ζβ has anticommuting geometric families: c(k·2^{iL}(2^{mL}−1)) = 1 for all i < j. For k < 2^L, the binary expansion of
k(2^{mL}−1) is (2^L−k) | 1^{(m−1)L} | (k−1), so c there is a sum of β over submasks of this block pattern, and the self-similarity
β_{2^L i} = β_i makes the middle blocks factor. This turns R1 into a statement about subset sums of a 2^P-self-similar
F₂-array β. That is a finite combinatorial problem on the P-bit "digit alphabet", and it is where the proof should be attempted.

### R1 core: restricted odd-step vanishing ⇒ full odd-step chain condition, PROVED exactly per circuit (2026-12-12) [P*]
Carry-automaton closure (restr2.py). For s = 2^P − 1 and κ ∈ [0, s), let Z_κ = span{ℓ_{sk+κ} : k ≥ 0} ⊂ V* (ℓ_n = CT₀ ∘ D_{digits(n)}).
Splitting k = 2k' + b gives sk + κ = 2(sk' + κ') + e with κ' = ⌊(sb+κ)/2⌋ and e = (sb+κ) mod 2, and ℓ_{2m+e} = ℓ_m ∘ D_e. So the Z_κ are
the least solution of Z_κ = ⟨ℓ_κ⟩ + Σ_b Z_{κ'(b)} ∘ D_{e(b)}. This is a finite fixed-point iteration on subspaces of the box dual
(6–7 rounds), and it gives the EXACT span of {ℓ_{sk} : all k ≥ 0}. Comparing on V_inv, together with the physical functional
CT(R₀):
| circuit | P | rank(all k, + CT₀) | rank(1 ≤ k < 2^P, + CT₀) | equal |
| rand_7 | 2 | 1 | 1 | yes |
| 4-layer | 4 | 8 | 8 | yes |
| rand_1 | 4 | 2 | 2 | yes |
| rand_3 | 4 | 4 | 4 | yes |
**So on physical cycle states, c(sk) = 0 for 1 ≤ k < 2^P already forces c(sk) = 0 for EVERY k** (the full chain condition at the odd
step s = 2^P − 1). With the light-cone-window lemma this closes the R1 dichotomy in the single-row case: a cycle class either
pumps (thermal) or satisfies the chain condition at s (non-thermal). It also confirms (exactly, not just to n ≈ 4096) that
rand_7's unpumped strings commute at every multiple of 3.
R1 is now decided for each circuit by two exact finite linear-algebra computations (affine pumping covering + carry
closure), and both pass on every circuit tested. A circuit-independent proof that the carry closure never adds rank is
the last general piece.

### Universality sweep: 12 more random unipotent circuits, full R1 dichotomy holds in every one (2026-12-12) [P* per circuit]
Seeds 13–40 give 12 circuits unipotent at y = 1. Pipeline (driver.sh): box 4ρ, V_inv/period P, dual-automaton Bounded Exceptions,
orbit-aware pumping (L' ∈ {P, 2P}, extended to L' ≤ 12 when needed), and the carry-closure odd-step test (oddchk.py: exact span
over all k ≥ 1 of ℓ_{sk}, s odd up to 127) for every unpumped physical class.
| circuit | dim V_inv | P | Bounded Exc. | pumped | hits Q | unpumped → exact odd-step chain |
| rand_14 | 4 | 1 | yes | 4 | 3 | – |
| rand_16 | 7 | 4 | yes | 48 | 15 | – |
| rand_20 | 4 | 1 | no | 4 | 1 | 2 → step 3 (and 9, 15, 21, 63) |
| rand_21 | 4 | 2 | yes | 6 | 1 | – |
| rand_22 | 6 | 2 | no | 0 | 15 | 16 → step 3 |
| rand_27 | 1 | 1 | yes | 0 | 0 | – |
| rand_28 | 4 | 1 | no | 4 | 1 | 2 → step 3 |
| rand_29 | 4 | 2 | yes | 6 | 1 | – |
| rand_31 | 3 | 2 | yes | 0 | 1 | 2 → step 3 |
| rand_34 | 8 | 30 | yes | 126 | 1 | – |
| rand_35 | 5 | 2 | yes | 14 (with L' ≤ 12) | 1 | – |
| rand_40 | 4 | 1 | no | 4 | 1 | 2 → step 3 |
In EVERY circuit, every physical cycle class either (i) meets Q (non-thermal at a 2-power step), (ii) has a proved pumping clique
(thermal), or (iii) satisfies the chain condition at odd step 3 for all k, exactly (non-thermal via light-cone windows).
Bounded Exceptions fails exactly in the circuits that have step-3 classes (rand_20, 22, 28, 40), as expected: there the window
mechanism is what applies. Together with the earlier 6 circuits, that is 18 unipotent circuits with the full classification
verified by exact finite computations. The step-3 classes also appear only in circuits with D₀-period P ∈ {1, 2}.

### Why the odd step is 3: the digit maps generate S₃ = GL₂(F₂) (2026-12-12)
mod3.py: for an unpumped (step-3) class x, take the module V_x = span{D_w x} and the restrictions of D₀, D₁.
* rand_31, rand_40: dim V_x = 2, D₀ = [[1,1],[0,1]] and D₁ = [[0,1],[1,0]]: two DISTINCT involutions of GL₂(F₂) ≅ S₃, so they generate
  all of S₃ and D₀D₁ has order 3. Reading the binary digits of n through two involutions that generate S₃ with D₀x = x
  computes n mod 3: the weights 2^i ≡ ±1 mod 3 alternate exactly like composing alternating transpositions. So c(n) depends only
  on n mod 3, which is the step-3 chain condition.
* rand_20 (dim 3) and rand_22 (dim 8): larger, non-invertible modules, but the same mod-3 quotient appears (carry closure proves
  c(3k) = 0 for all k).
**Structural picture.** An odd period o of a 2-automatic commutation sequence needs the digit action to realize the affine group
ℤ_o ⋊ ⟨2⟩. For o = 3 this is S₃ = GL₂(F₂), which already fits in a 2-dim F₂-module, the smallest possible. Hence step 3 is the
generic odd step in small circuits. o = 7 (ℤ₇ ⋊ ℤ₃ ⊂ GL₃(F₂)) needs a 3-dim module, and o = 5 (ℤ₅ ⋊ ℤ₄) needs dim 4. Those can occur
in larger circuits but were not seen in the 18 tested.
**Heuristic for the dichotomy:** a cycle class either has its digit action factor through a finite affine group ℤ_o ⋊ ⟨2⟩
(periodic sequence ⇒ chain condition at step o or a 2-power step) or it does not (and then the geometric pumping finds
anticommutation at k(2^{mL}−1) for all m). Making "does not factor ⇒ pumps" rigorous is the remaining core of R1.

### CORRECTION to the S₃ entry + Thue–Morse obstruction to the dichotomy (2026-12-12)
tm.py checks the digit-map sequences c(n) = ℓ·D_{digits(n)}x directly.
* **S₃ module, MSB-first reading:** every ℓ gives a sequence of period 3. **LSB-first reading with ℓ = (1,0):** the sequence is
  NOT periodic (001011001101101011…). So "D₀,D₁ generate S₃ ⇒ mod 3" holds only for one reading order or for special ℓ. The
  step-3 explanation must use the actual reading order and output functional of the carry automaton, not the group alone.
  (The carry-closure proofs of c(3k)=0 for rand_20/22/31/40 stand.)
* **A finite group image does not imply periodicity.** Take D₀ = I, D₁ = swap, x = e₁, ℓ = e₁. This gives exactly the
  Thue–Morse sequence t(n) = s₂(n) mod 2, whose image group is ℤ₂. It vanishes on no progression sℕ (t(21)=1, and in general t
  is not 0 on any sℕ), so the chain test fails. The pumping clique {2^{jL}} has c(2^{jL}−2^{iL}) = (j−i)L mod 2, so there is no
  anticommuting clique of size 3. **The heuristic "not periodic ⇒ pumps" is therefore false as stated for abstract 2-automatic
  sequences.** A Thue–Morse-type class is neither chain-type nor pumpable.
* **Consequence for R1.** Exhaustiveness of (Q / pumping / chain) cannot be a purely automata-theoretic fact. It must use
  physics: symplectic/Hermitian structure of B_n, the Fitting split, the TI constraints. The concrete open question is:
  **can a Thue–Morse-type digit module (non-periodic, finite or infinite image, no clique) arise as an unpumped class of a TI
  Clifford QCA?** None arises in the 18 circuits tested. Either rule it out via the symplectic pairing (c(n) = ω(v, M^n v) is
  antisymmetric-compatible: c(n) = c(−n)), or such a class is a genuinely new middle regime (thermal or not to be decided by the
  value computation, not by R'').

### Search for Thue–Morse-type classes in 1-qubit-per-cell TI Cliffords (2026-12-12)
tmsearch1q.py: 600 random 2×2 TI Clifford QCAs, built as products of 2–4 palindromic shears [[1,f],[0,1]] and [[1,0],[f,1]] with
deg f ≤ 2, and two seed strings v. Exact Laurent arithmetic (no truncation; an earlier truncated run gave spurious "no-chain" hits).
For c(n) = CT ω(v, Mⁿv), n ≤ 48:
* 311 sequences are nonzero, and **all 311 have a chain step s ≤ 12** (c(sk) = 0 for all sk ≤ 48).
* **Zero Thue–Morse-type sequences.** This is consistent with the conjecture that the symplectic/TI structure excludes them.
Next: the 2×2 case should be provable by hand. M ∈ SL₂(F₂[y^±]) with palindromic structure; χ_M = t² + τt + 1 with τ = tr M
palindromic, and the Chebyshev-type recurrence B_{n+1} = τB_n + B_{n−1}. Aim: show the constant-term sequence of a
palindromic Chebyshev recurrence always vanishes on some sℕ.

### 1-qubit TI Cliffords: the minimal chain step is always 2 or 3 (2026-12-14)
tmsearch1q_steps.py, run on the same 600 circuits. Of the 311 nonzero sequences, **251 have minimal step 2 and 60 have minimal step 3.**
No other step occurs. The step-3 examples have tr M = 1.
**Proved.** Let τ = tr M. M ∈ SL₂ in char 2, so M² = τM + 1.
* τ = 1 ⇒ M² + M + 1 = 0 ⇒ M³ = I ⇒ c(3k) = CT ω(v,v) = 0, since ω(x,x) = x̄₀x₁ + x̄₁x₀ has zero constant term.
* τ = 0 ⇒ M² = I ⇒ c(2k) = 0.
* For any symplectic 2×2 A: A⁻¹ = tr(A)·I + A. Hence ω(v, A²v) = ω(A⁻¹v, Av) = t̄_A·ω(v,Av) + ω(Av,Av), which gives the
  **reduction c(2k) = CT[ D_k(τ) · B_k ]**, where D_k(τ) = tr M^k is the Dickson polynomial (palindromic).
**Remaining lemma (1-qubit case of R1).** For τ ≠ 1: CT[D_k(τ) B_k] = 0 for every k. The data says this always holds. Proving it
would show that 1-qubit TI Cliffords have no Thue–Morse-type classes: every nonzero class is chain-type with step 2 or 3.

### CORRECTION + THEOREM: 1-qubit reflection-symmetric case (2026-12-14)
**Correction.** "Step 3 ⇔ tr M = 1" is false. tmsearch1q_trace.py: step 3 occurs for non-constant τ as well. In 600 circuits the
data split as: τ(1) = 0 → always step 2 (213); τ(1) = 1 → step 3 (60) or step 2 (38). Also, the earlier 600-circuit sample was
**biased**. It used only palindromic shears, which are reflection-symmetric with zero momentum, and no translation.
**Theorem (reflection-symmetric 1-qubit TI Cliffords).** Suppose M(y^{-1}) = M(y) and the seed is palindromic, v(y^{-1}) = v(y).
Then B_n is palindromic. For palindromic B over F₂ the pairs y^k + y^{−k} vanish at y = 1, so CT B = B(1). Hence
c(n) = ω(v(1), M(1)ⁿ v(1)) with M(1) ∈ SL₂(F₂) ≅ S₃, of order 1, 2 or 3. **So c is periodic with period 1, 2 or 3, and c(0) = 0
gives the chain step 2 or 3** (or c ≡ 0). This is the first proof that the odd step 3 comes from an order-3 element of SL₂(F₂):
it is M evaluated at y = 1, i.e. the zero-momentum block. The same mechanism is the natural guess for the 2-qubit GL₂/Sp₄
picture.
**With translations (tmsearch1q_shift.py, M → y^m M).** The structure breaks. Among nonzero sequences there are all-ones
sequences (c(n) = 1 ∀n ≠ 0, an infinite anticommuting clique ⇒ pumped, fine) and irregular sequences such as
101111101011111101110101110111000001 with no chain step ≤ 12. These moving cases need the clique test and the ring analysis.
They are the real 1-qubit test bed for the Thue–Morse question. Steps ≥ 5 in that run are only checked to n ≤ 36 and are not
reliable.

### Moving 1-qubit circuits: the irregular classes carry growing Cantor-type cliques (2026-12-14)
tmsearch1q_clique.py takes the first 8 moving circuits (M → y^m M) whose sequence had no chain step ≤ 12. It extends c(n) to
n ≤ 160 and runs a greedy anticommuting-clique search in [0,160].
* Apparent "chain" steps 26–35 are artifacts: only 4–6 multiples are checked. No genuine short chain step was found.
* **Every case has a clique of size 7–15**, and the cliques are digit-structured. For example, trial 182 has
  {0,2,8,10,32,34,40,42,…} = {sums of distinct 2·4^j}. Trial 26 has {0,1,4,5,16,…} = base-4 digits in {0,1}. These are exactly
  the Cantor/pumping cliques {Σ ε_j k·2^{jL}} with L = 2.
* So the moving irregular classes look **pumped (thermal-type)**, not Thue–Morse-type. Consistent with the conjecture.
**Next, to make it a proof.** Show that for M = y^m M₀ with m ≠ 0, a sequence that fails the chain test always admits the
L-adic Cantor clique. Concretely, c(k·2^{jL}(2^{dL}−1)) = 1 should follow from a Cartier/Frobenius identity on
B_{2^{L}n} vs B_n. This is the moving-frame analogue of the palindromic y = 1 evaluation.

### Moving 1-qubit circuits: full pumping test (CORRECTION to the previous entry) (2026-12-14)
tmsearch1q_pump.py takes the same 8 moving circuits and extends c(n) to n ≤ 600. It tests the full pumping clique
{Σ ε_j k·2^{jL}}, i.e. c(Σ δ_j k·2^{jL}) = 1 for every nonzero δ ∈ {−1,0,1}^J within range, for L ≤ 3 and k ≤ 7.
* **Pumped: 3 of 8** (trials 71, 181, 182; L = 2, k = 2 or 4, plus L = 3, k = 3 for trial 71).
* **Not pumped by any (L ≤ 3, k ≤ 7): 5 of 8** (trials 26, 41, 106, 119, 137). Their greedy cliques of size 7–10 found earlier
  are not pumping cliques. So the claim in the previous entry, "moving irregular classes are pumped", is **withdrawn for these 5**.
* **Status.** The 5 are the first concrete candidates for a non-chain, non-pump ("middle") class. Before taking them seriously,
  three checks are needed: (i) larger L, k, and affine/linear pumping (linpump-style covers), not just geometric cliques;
  (ii) whether greedy clique size grows unboundedly with N (thermal) or saturates; (iii) on 2^a rings, the exact ring
  commutation via the automaton, since the infinite-line sequence may not be the operative one for moving circuits.

### Ring check of the 8 moving 1-qubit circuits (2026-12-14)
Exact ring commutation c_q(n) = [y⁰] B_n mod (y^q − 1), for q = 16, 32, 64, 128 and n ≤ 8q (ring1q_out.txt).
* **No q-independent chain step for any of the 8.** The steps found (4, 8, 16, …) all scale like q/4 or q/2 and are period
  artifacts on a fixed ring, not a uniform chain. Trials 26, 41, 119 have no step at all on any ring.
* Pumped trials 71, 181, 182 have ring period q/2. Trials 106, 137 have periods 8q and q with steps q/4. Trials 26, 41, 119 have
  period 8q and no step.
* So on 2^a rings, **R''** puts all 8 on the thermal side (no chain). The 5 "unpumped" ones are therefore not a non-thermal
  middle regime. They are thermal cases where **geometric pumping is not the certificate**. The real gap is the proof direction
  "no chain ⇒ thermal". It was proved via pumping or linear pumping. For trials 26, 41, 106, 119, 137 a different thermalization
  certificate is needed: linear/affine pumping covers on the ring, or a direct value computation.
* **Task.** Run linpump-style affine covers on these 5. If they pass, the 1-qubit case reduces to (palindromic ⇒ step 2/3
  theorem) + (moving ⇒ affine pumping). If not, R''(⇐) needs a new thermalization mechanism.

### Linear-pumping covers on rings fail for the 5 candidates (2026-12-14)
Greedy search for generator sets G with every nonzero ±-combination anticommuting, i.e. c(Σ δ_g g) = 1 on the ring. Seeds
start < 64; q = 16, 32, 64, 128. Max |G| for q = 16→128:
* 26: 1,2,2,2   41: 1,2,2,2   106: 1,2,2,2   119: 2,2,2,2   137: 2,3,2,3
* controls: 71: 3,3,3,3 (infinite-line pumped, yet flat on rings under greedy); 181: 2,3,5,5 (grows).
**Reading.** For the 5 candidates no growing linear-pump clique exists on rings, at least under greedy search. Greedy is weak
(control 71 also stays flat), so this is not a proof. But no pumping certificate is available for these classes, and R''(⇐)
"no chain ⇒ thermal" is not established for them. **These 5 moving 1-qubit classes are now the sharpest open test of R1.**
Next: compute their actual ring value directly (the light-cone/value functional used for Theorem 3) for q = 16…128. A value
→ 0 means thermal via a new mechanism; a value bounded below means a genuine third regime and R'' is false as an iff.

### NEW IDEA: a Lovász-theta thermalization certificate (replaces pumping) (2026-12-14)
**Lemma (de Gois–Hansenne–Gühne, arXiv:2207.02197; Xu–Schwonnek–Winter, arXiv:2308.00753).** For Pauli strings S_i with
anticommutation (frustration) graph G and any state ρ: Σ_i ⟨S_i⟩²_ρ ≤ ϑ(G).
**Corollary (value bound).** Let O have exact orbit O, O_1, …, O_{P−1} under U on the ring, with P strings, distinct up to
sign. The diagonal-ensemble average is Ō = (1/T) Σ_t ±O_t, with T a multiple of P, so each string has |coefficient| ≤ 1/P. By
Cauchy–Schwarz, for every state ⟨Ō⟩ ≤ (1/P)·√P·√ϑ(G_P), i.e.
  **‖Ō‖ ≤ √(ϑ(G_P)/P),**
where G_P = Cayley graph on ℤ_P with connection set {d : c(d) = 1}. For Cayley graphs on abelian groups, ϑ is a **linear
program** over even functions f on ℤ_P: maximize Σ_d f(d) subject to f(0) = 1, f(d) = 0 where c(d) = 1, and f̂ ≥ 0
(Delsarte/Schrijver symmetrization). So the certificate is exact and cheap.
**Consequence.** O is thermal along the 2^a rings if ϑ(G_{P_q})/P_q → 0. Conversely, a chain step s gives an independent set of
size P/s, so ϑ ≥ P/s. **So the R'' dichotomy becomes: chain step ⇔ ϑ(G_P) = Θ(P); no chain ⇔ ϑ(G_P) = o(P)** (the second is
conjectured, and is now the precise statement to prove). Pumping cliques were just one way to bound ϑ from above; theta is the
natural certificate.
**Computation (all 7 moving 1-qubit classes, q = 16 → 256, P up to 768):** √(ϑ/P) decreases for every one:
 26: .51 .34 .33 .26 .24   41: .58 .31 .34 .23 .22   106: .54 .35 .32 .25 .20   119: .43 .35 .29 .23 .19   137: .50 .35 .33 .27 .26
 controls 71: .35 .35 .27 .26 .19   181: .50 .35 .25 .25 .22
The decay is roughly ϑ ~ P^{0.5–0.6}, and the 5 "unpumped" candidates behave like the pumped controls. **They are thermal; no
third regime is visible.** (Hoffman's bound is too weak here and stays at ≈0.35; the LP for theta is needed.)
**Next (the theorem to prove).** For a 2-automatic ±commutation sequence c on ℤ_P with no uniform chain step, ϑ(Cay(ℤ_P, c^{-1}(1)))
= o(P). Route: the LP dual is a nonnegative Fourier certificate. Use the Cartier/automaton self-similarity of c to build dual
certificates recursively in q (a "renormalized Delsarte LP"). This would prove R''(⇐) in full, for all circuits at once.

### Theta resolves the Thue–Morse obstruction; dual certificates = generalized Riesz products (2026-12-14)
**Dual lemma (proved; weak LP duality).** Let A = {d : c(d) = 1} ⊂ ℤ_P, symmetric. Take an even w ≥ 0? (no: any even real w)
supported on A with p(k) := 1 + ŵ(k) ≥ 0 for all k. Then for every feasible f, f̂(0)p(0) ≤ Σ_k f̂(k)p(k) = P. So
  **ϑ(G_P)/P ≤ 1/(1 + Σ_{a∈A} w(a)).**
Thermality along the rings therefore follows from **a family of nonnegative trigonometric polynomials p = 1 + ŵ, with frequencies
in the anticommuting set A and total mass → ∞.**
**Pumping = Riesz products (proved).** For a geometric clique {Σ ε_j g·2^{jL}}, take p(k) = Π_{j<J}(1 + cos(2πk g 2^{jL}/P)) ≥ 0.
Its support is {Σ δ_j g 2^{jL} : δ ∈ {−1,0,1}^J}, its constant term is 1 (lacunary), and the rest lies in A exactly by the
pumping condition. The mass is 2^J − 1, giving ϑ/P ≤ 2^{−J}. So every earlier pumping argument is a special Riesz-product dual
certificate. Theta allows far more general nonnegative p.
**Thue–Morse test (tmth.py).** Ring sequences c(d) = t(d) OR t(P−d), and AND, on ℤ_{2^a}, a = 4…10:
 OR: ϑ/P = .125 .125 .0625 .0625 .031 .031 .0156 (≈ P^{-1/2});  AND: .43 .29 .29 .19 .19 .12 .12 (≈ factor .65 per two doublings).
**Both → 0.** The Thue–Morse-type class, which has no chain and no clique (entry b85897f), is **thermal by theta**. The
"middle regime" worry is dissolved at the level of certificates: theta sees thermalization where pumping cannot.
**Conjecture (sharp form of R'').** For a ring commutation sequence c from a TI Clifford QCA:
 ϑ(G_{P_q})/P_q → 0  ⇔  there is no uniform chain step.
Note the self-similar decay: ϑ/P is constant over pairs of doublings (a period-2 renormalization in a). **Proof plan:** the
automaton gives c_{2^2 q} from c_q via the digit maps. Build p_{4q} = p_q(4·)·r(·), a renormalized Riesz step, where r is a fixed
nonnegative polynomial supported on A_{4q} ∩ (stuff), so each double-doubling multiplies the mass by a factor > 1 unless the
automaton has a chain. This is the "renormalized Delsarte LP".

### Subgroup monotonicity of theta, and the renormalization skeleton (2026-12-14)
**Lemma S (proved).** Let H ≤ Γ be finite abelian groups, A ⊂ Γ symmetric. Then ϑ(Cay(Γ,A))/|Γ| ≤ ϑ(Cay(H, A∩H))/|H|.
*Proof.* Take a dual certificate on H: an even w supported on A∩H with 1 + ŵ_H ≥ 0. Extend it by zero to Γ. For a character χ
of Γ, Σ_x w(x)χ(x) = ŵ_H(χ|_H) ≥ −1, so the extension is a Γ-certificate with the same mass. Apply the dual lemma
(entry e1ff89a). ∎
**Consequences.**
(a) A chain-free class needs only *some* subgroup sℤ_P on which the restricted sequence d ↦ c(sd) has small theta. So a
certificate may be built on the sublattice of times divisible by s, where the automaton is simpler.
(b) **Renormalization monotonicity.** If the ring family satisfies a descent identity c_{2q}(2d) = c_q(d) (as Thue–Morse does),
then ϑ_{2q}/P_{2q} ≤ ϑ_q/P_q. So ϑ/P is non-increasing in a. Checked numerically on the Thue–Morse (AND) rings (theta_subgroup.py):
equality on one step, a strict drop .29 → .19 → .12 on the next.
**What remains (the Strict Contraction Lemma).** Under descent, show that within a bounded number of doublings ϑ/P drops by a
factor ≤ ρ < 1 unless the automaton has a uniform chain step. Mechanism to formalize: a non-chain automaton state must emit
anticommutations at both residues mod 2 on the sublattice, which lets one multiply the lifted certificate by one Riesz factor
(1 + cos(2πk·g/P)) with g of the new scale, multiplying the mass by ≥ 1 + η.
**Caveat for the Clifford case.** The Clifford ring sequences satisfy Cartier descent (R_k = Λ^J B_{pk}), not literal
c_{2q}(2d) = c_q(d). Step (b) must be redone with the Cartier-twisted relation: c_{2q}(2d) is the commutation for the Cartier
image state of v on ring q. Monotonicity then holds over the finite family of automaton states (max of ϑ/P over states), which
suffices.

### Compactness reduction of R''(⇐) to a 2-adic Turán/Delsarte problem (2026-12-14)
Let θ_a = max over automaton states σ of ϑ(G_{a,σ})/P_a. By Lemma S and Cartier descent (each state's even-time sublattice
sequence is the ring-q sequence of a successor state), **θ_{a+1} ≤ θ_a**. So the limit θ* exists. Suppose θ* > 0.
**Limit object.** Take primal optimisers f_a: positive definite, f_a(0) = 1, |f_a| ≤ 1, f_a = 0 on A_a. The normalised measures
ν_a = P_a^{−1} Σ_x f_a(x) δ_x on ℤ_{P_a} → ℤ₂ (× odd part) have density ≤ 1 and total ≥ θ*. A weak-* limit is
**g·Haar with g ∈ L^∞, |g| ≤ 1, g positive definite, ∫g ≥ θ* > 0, and g = 0 a.e. on the limit anticommuting set A_∞.**
For every open subgroup U = 2^bℤ₂: ∫_U g = [ℤ₂:U]^{−1} Σ_{χ⊥U} ĝ(χ) ≥ ĝ(0)/[ℤ₂:U] > 0. So **every subgroup 2^bℤ₂ meets the
zero set C_∞ in positive measure.** This is necessary for a chain but weaker than one.
**The remaining statement (2-adic Turán problem for regular sets).** If C ⊂ ℤ₂ is a symmetric set cut out by a finite automaton
(reading 2-adic digits) and carries a bounded positive-definite density g with ∫g > 0, then C ⊇ 2^bℤ₂ for some b, i.e. a chain
step 2^b (×odd).
* This is false for arbitrary measurable C (Steinhaus-type examples), so finite-stateness must be used.
* Plan: the automaton partitions ℤ₂ into finitely many self-similar pieces. Averaging g over the digit-shift semigroup (as an
  ergodic average) produces a p.d. g′ that is *constant on automaton cells*. A p.d. function constant on cells of a
  2-automatic partition is a finite-dimensional object: its Fourier coefficients satisfy the transfer-matrix recurrence. Show
  that such a g′ with ∫g′ > 0 and g′ = 0 on A forces the cell of 0 to contain a subgroup.
* Thue–Morse is consistent with this (ϑ/P → 0 numerically, so no such g exists there).

### Random-automaton test of the theta dichotomy: the right notion of chain is "almost everywhere" (2026-12-14)
* theta_valuation.py: c(d) = [v₂(d) odd] and c(d) = [v₂(d) even] (no chain step) have ϑ/P = .25 → .031 (≈ P^{−1/2}). Thermal, as
  conjectured.
* theta_automata.py: 120 random LSB automata (2–4 states), symmetrised AND/OR on ℤ_{2^a}, a = 6, 8, 10. There are **12 cases
  with no exact chain step and ϑ/P not → 0**. Some stay at exactly 0.5 (e.g. T = [[1,0],[1,0]], out = [1,0], AND, where
  c = 1_{P/2}). Others decay slowly (.41 → .32 and .39 → .35).
**Diagnosis.** In these cases c is driven by the *top* digits, i.e. the ring-scale points P/2, P/4, … (a fixed finite digit
pattern at the MSB end). The anticommuting set has density → 0, but it hits every subgroup sℤ_P at a ring-scale point, which
kills the exact chain. **So "exact chain ⇔ ϑ = Θ(P)" is FALSE as an abstract statement.** The correct statement is
measure-theoretic. In the 2-adic limit these exceptional sets are null, g ≡ 1 a.e. is admissible, and the zero set contains a
subgroup a.e.
**Corrected conjecture (theta form of R'').** ϑ(G_P)/P → 0 ⇔ there is no **a.e.-chain**, i.e. no s with
density{k : c(sk) = 1} → 0 along the rings.
**Link to the Clifford theory.** This is exactly the role of the already-proved **Bounded Exceptions** lemma (dead-subspace
quotient) and the **antiperiodicity clause**: they say the ring-scale exceptions of a Clifford chain are finitely many shifted
copies whose sign is controlled by ε₀. So for Clifford circuits, a.e.-chain = R'' chain modulo Bounded Exceptions, and
antiperiodicity decides whether those exceptional points flip Ō to zero. The full R'' then reads:
 **thermal ⇔ (no a.e.-chain) or (a.e.-chain but antiperiodic).**
The 2-adic Turán statement of entry eea00a1 is the correct target in this a.e. form. The new random-automaton cases are not
counterexamples to it: their limit zero sets contain 2^bℤ₂ up to null sets.

### a.e.-chain test: automaton #91 plateaus at ϑ/P ≈ 0.32 with no a.e.-chain, via a light-cone WINDOW (2026-12-14)
ae.py / ae2.py / ae3.py, using the cases of theta_automata.py.
* #22: anticommuting density along s = 1 → 0 (an a.e.-chain), ϑ/P = 0.5. Consistent.
* #19: ϑ/P .33 → .21 → .135, decaying. Densities ≈ 0.11 for all s. Consistent (thermal, no a.e.-chain).
* **#91: anticommuting density ≈ 0.14 along every s ∈ {1,2,4,8,16,3}, so no a.e.-chain. Yet ϑ/P = .41, .34, .322 (a=10),
  .3224 (a=11): a plateau.** So the corrected a.e.-chain conjecture is **also false** in the abstract.
* **Structure (ae3.py).** The greedy commuting set has size ≈ P/4 and is the **interval [0, P/4)**. So c vanishes on a
  ring-scale window: differences of small numbers commute. This is exactly the **light-cone-window** mechanism already in the
  theory (S = {sj : sj < W} commutes on the ring, Theorem 3 value ≥ |S|/T for rand_7).
**Refined dichotomy (conjecture).** For ring commutation sequences, ϑ(G_P) = Θ(P) ⇔ there is a positive-density commuting
structure of one of two types:
 (I) an **a.e.-chain**: a progression sℤ_P, up to density-0 exceptions (handled by Bounded Exceptions);
 (W) a **window**: s·[0, βP) with β > 0 (top-digit structure; handled by the light-cone-window lemma).
More generally the conjectured form is a "Bohr-set" type, s·{k : ‖k·x/P‖ small}, combining both. Both types are already
non-thermal mechanisms in the Clifford theory, with sign/value control by ε₀/antiperiodicity and by the window lemma
respectively.
**Mathematical target.** For automaton-defined c on ℤ_{2^a}: ϑ/P bounded below ⇒ c vanishes a.e. on a Bohr set
B(s; β) = {sk : |k| < βP} ∪ (subgroup cosets). The natural tool is the 2-adic × real ("adelic") limit: low digits → ℤ₂
(chains), high digits → ℝ/ℤ (windows). The limit p.d. density lives on ℤ₂ × ℝ/ℤ, and positivity near 0 in either factor gives
(I) or (W).

### Numerical test of the chains-or-windows dichotomy on 120 random automata (2026-12-14)
bohr.py. At a = 9, compare ϑ/P with the best explicit commuting structure: a window s·[0,W) (density W/P) or an a.e.-chain
(commuting density > 0.97 on sℤ_P), for s ∈ {1,2,4,8,16,32,3,6,12}.
* 59/120 cases have ϑ/P > 0.08. All but 8 are explained within a factor 3 by a chain or a window.
* bohr2.py: the 8 unexplained cases (5, 16, 19, 21, 54, 78, 107, 118) **all decay** in a:
  e.g. 107: .43 → .22 → .11 → .036;  54: (1.0) → .24 → .23 → .086;  78: .44 → .32 → .29 → .135;  21: .23, .43, .145, .182
  (parity oscillation, overall down). They are slow transients, not plateaus.
**Status.** No counterexample to "ϑ/P bounded below ⇔ chain or window" among 120 random automata. The conjecture stands as the
precise remaining statement. Its proof target is the adelic (ℤ₂ × ℝ/ℤ) Turán problem for automaton-defined sets: a bounded p.d.
density with positive integral, vanishing on A, forces A to miss a neighbourhood of 0 in one of the two factors. The window
factor ℝ/ℤ is the easy one, where continuity at 0 comes from the MSB-digit structure being "eventually constant". The ℤ₂
factor is where finite-stateness must be used.

### THEOREM (2-adic half of the chains-or-windows dichotomy) (2026-12-14)
**Setting.** c_a(d) = Out(state after reading the a LSB-first digits of d ∈ ℤ_{2^a}) for a finite automaton (S, δ, σ₀, Out),
with c symmetric (c(−d) = c(d), automatic for Clifford: c(n) = ω(v, Mⁿv) = c(−n)). Let A_a = c_a^{-1}(1). Under uniform random
digits the run is a finite Markov chain; call a recurrent class R **stable** if Out is constant on R.
**Theorem.** Suppose every recurrent class reachable after some valuation prefix is stable. Then exactly one holds:
 (C) there is v₀ such that A_a ∩ 2^{v₀}ℤ_{2^a} has density → 0 (an a.e.-chain at step 2^{v₀}); or
 (T) ϑ(G_a)/2^a ≤ 2^{−J(a)} with J(a) ≥ a/(p + m + 1) → ∞, so the class is thermal.
Here p is the eventual period of v ↦ δ^v(σ₀, 0), and m bounds the prefix length needed to enter a recurrent class.
**Proof.**
1. *Shells.* Write d = 2^v u with u odd. Reading v zeros from σ₀ gives τ_v = δ^v(σ₀,0), which is eventually periodic with
   period p. So for v ≥ v₁ the shell structure depends only on v mod p.
2. *Dichotomy per shell class r ∈ ℤ_p.* From τ_r, read the odd part u. Either (a) some finite prefix w (length ≤ m) carries
   τ_r·1 into a stable recurrent class R with Out ≡ 1, or (b) almost every u leads into stable classes with Out ≡ 0.
3. *(a) ⇒ cylinders in A.* Every continuation of w stays in R, since recurrent classes are closed, and Out stays 1. So the full
   cylinder Z_r(v) = 2^v·(u_w + 2^{m+1}ℤ) ⊂ A for all v ≡ r (mod p) with v + m + 1 ≤ a. By symmetry, −Z_r(v) ⊂ A too.
4. *Riesz product.* Pick v_1 < v_2 < … < v_J, all ≡ r (mod p), gaps ≥ m + 1, v_J ≤ a − m − 1, so J ≈ a/(p + m + 1).
   Set g_j = 2^{v_j}u_w. Every nonzero Σ δ_j g_j (δ ∈ {−1,0,1}^J) has 2-adic valuation v_{j₀} (first nonzero δ) and odd part
   ≡ ±u_w (mod 2^{m+1}), because the gaps are ≥ m + 1. So it lies in ±Z_r(v_{j₀}) ⊂ A. Then p(k) = Π_j(1 + cos(2πk g_j/2^a))
   ≥ 0 is a dual certificate of mass 2^J − 1. By the dual lemma, ϑ/2^a ≤ 2^{−J}. This is (T).
5. *(b) for every r ⇒ (C).* Every shell v ≥ v₁ meets A in a set of relative measure → 0 as the ring grows (the transient mass
   decays geometrically). So A ∩ 2^{v₁}ℤ has density → 0. ∎
**What the theorem says.** In the stable (purely 2-adic) regime, every non-chain class is thermal *by an explicit geometric
pumping clique*. So pumping was the right certificate there all along. The failure of pumping on the moving 1-qubit
circuits and on automaton #91 comes entirely from **unstable** recurrent classes. There Out oscillates along the run, so c_a
depends on the ring size, i.e. on the top digits. That is exactly the **window (ℝ/ℤ) regime**.
**Remaining for full R''.** (i) The unstable-class / window half: show that unstable classes give ϑ/P → 0 unless a ring-scale
window exists. In the limit, a top-digit function on ℝ/ℤ is a "digit-driven" function, and its p.d. densities must be continuous
at 0 (to be checked). (ii) Link to Clifford: show that the Clifford ring automaton (D_d(s), Cartier descent) is an LSB automaton
of this form. Its stable/unstable classes should correspond to the Fitting split V_inv ⊕ V_nil of D₀.

### Window half: reduction of unstable classes to ordinary automatic sequences on ℕ (2026-12-14)
Let Z = δ(·,0) be the zero map and ℓ(x) the bit length of x. For x < 2^{a−t₀}, the LSB run on ℤ_{2^a} reads the digits of x and
then a − ℓ(x) zeros. So
  c_a(x) = Out(Z^{a−ℓ(x)} s(x)),  where s(x) is the state after reading x's own digits.
For t₀ ≥ the pre-period of Z, this depends only on s(x) and the phase (a − ℓ(x)) mod p_Z. **Fix the residue of a mod p_Z.**
Then on the bottom window [0, 2^{a−t₀}) (and by symmetry the top one), c_a(x) = c̃(x), a **fixed 2-automatic sequence on ℕ**
(standard, MSB-terminated). More generally, for each top-digit pattern τ ∈ {0,1}^{t₀}, c_a restricted to that block is a fixed
automatic sequence c̃_τ of the low part. So the ring sequence is a **t₀-level hierarchy of fixed automatic sequences**, which is
the ℝ/ℤ ("window") coordinate of the adelic picture.
**Consequences.**
* Stable classes, i.e. Out constant on the zero-cycles reached, make c̃_τ independent of τ, which brings us back to the 2-adic
  theorem (087a896).
* Unstable classes: (i) if c̃_{0^{t₀}} ≡ 0 on ℕ for some residue of a, then [0, 2^{a−t₀}) is a commuting **window**, so ϑ ≥ P/2^{t₀}
  (non-thermal mechanism W). (ii) Otherwise c̃ has a 1 somewhere, and one needs pumping cliques *inside the bottom window* for a
  fixed automatic sequence on ℕ.
**Open lemma (W).** For a symmetric-extended 2-automatic sequence c̃ on ℕ with c̃ ≢ 0 on every sℕ (no chain): the circulant
theta on [0,N) has ϑ = o(N). Tool: use the MSB-reading automaton of c̃ (reversal closure of automatic sequences). The Riesz
generators should be placed at the TOP of the window, with spacing ≥ the synchronising length of the reversed automaton, so that
the leading digits of every ±-sum lie in a fixed "anticommuting prefix cylinder", the mirror image of step 3 of the 2-adic proof.
The difficulty is that ±-sums create borrows at the top. Handle it by restricting to δ ∈ {0,1} sums with the largest generator
always present (a one-sided Riesz / Cantor set), which is still a clique if the prefix cylinder is closed under the borrow-free
additions.

### Lemma W attack: Riesz certificates cannot do Thue–Morse; a SPECTRAL (Fejér) certificate can (2026-12-15)
**Obstruction.** The MSB-side mirror of the 2-adic proof works when the most-significant-digit automaton has stable recurrent
classes. The prefix cylinders are then intervals, and one-sided Riesz products give the clique. But Thue–Morse-like sequences
(permutation automata, digit maps invertible) are **unstable in both readings**. They have no chain, no window and no clique,
yet ϑ/P → 0 numerically (tmth.py). So *any* proof of Lemma W must use certificates that are not Riesz products.
**Spectral certificate lemma (proved).** Let A ⊂ ℤ_P be symmetric, L ≤ P/2, and F_L(k) = Σ_{x∈A, |x|<L} e(xk/P) (real by
symmetry). Put w = ε·1_{A∩(−L,L)}. Then 1 + ŵ ≥ 0 iff ε ≤ 1/N_L, where N_L = max(0, −min_k F_L(k)). The mass is
ε·|A∩(−L,L)|. Hence
  **ϑ/P ≤ N_L / |A ∩ (−L,L)|.**
So if A has density ≥ d in windows and its **negative Fourier mass** satisfies N_L = o(L) along L → ∞ (with L = o(P) allowed),
then ϑ/P → 0. A Fejér taper instead of a sharp window improves constants.
**When is N_L = o(L)?** Write F_L = (Bohr/discrete part) + (rest). For automatic sequences the Fourier–Bohr spectrum is
contained in rationals with denominators 2^i·(bounded odd) [literature input to verify: Queffélec; Allouche–Mendès France]. The
"rest" should be o(L) uniformly in θ (a Wiener–Wintner-type uniformity for automatic sequences; also to verify and cite before
use). The Bohr part at θ = r/s equals (L/s)·Σ_ρ d_ρ e(ρr/s), where d_ρ is the density of A in residue class ρ mod s. It can
be very negative only if the residue densities are unequal.
**Reduction.** If some residue densities mod s differ, pass to the sublattice sℤ_P (Lemma S) and recurse. This can only recurse
along 2-power denominators (the odd parts are bounded), and that 2-adic descent is exactly the regime of the 2-adic theorem
(087a896). Recursion ends either in (a) a residue class mod s where A has density 0, i.e. an a.e.-chain, or (b) a sublattice
where the Bohr part is non-negative definite, so N_L = o(L) and the class is thermal by the spectral certificate.
**Thue–Morse check (heuristic).** TM has no Bohr spectrum except at 0, since its spectral measure is singular continuous apart
from the atom of the mean. Its Fourier sums are uniformly o(L) (the classic Gelfond bound, ≪ L^{log3/log4}). So N_L = O(L^{0.79})
and ϑ/P ≲ L^{−0.21}. This is consistent with the observed decay (.43 → .12 over a = 4…10, roughly P^{−0.3}).
**Status.** The architecture of the full proof of R''(⇐) is now:
 2-adic stable classes → Riesz/pumping (proved);  window/unstable classes → spectral certificate + Bohr-spectrum recursion
 (needs the two literature inputs above, plus bookkeeping);  residual → a.e.-chain or window (non-thermal mechanisms already
 in the theory).

### Literature inputs verified for Lemma W; invertible (permutation-automaton) case now PROVED (2026-12-15)
Source: T. Eisner, J. Konieczny, "Automatic sequences as good weights for ergodic theorems" (arXiv:1710.08643).
* **Prop 9.2.** An invertible k-automatic sequence (every digit map δ(·,j) a bijection) splits as a = a_per + a_bal, with a_per
  (k−1)-periodic and a_bal totally balanced. **For k = 2 the periodic part is constant.**
* **Prop 8.1.** A real totally balanced k-automatic sequence satisfies sup_α |E_{n<N} a(n)e(nα)| ≪ N^{−c} for some c > 0.
  (Lemma 8.2 extends the bound from N = k^L to all N, with exponent c′ = 2c/3.)
* Without invertibility the split can fail (e.g. (−1)^{ν₂(n)}). For general automatic sequences one needs Müllner's dichotomy
  (Besicovitch rationally almost periodic vs uniform; cited as Thm 1.3 of ref. [5] in arXiv:1811.00594). That is to be pulled
  and checked next.
**Theorem W_inv (invertible case, proved modulo bookkeeping).** Let the window sequence c̃ (entry 13bbf1c) be 2-automatic and
invertible with anticommuting density d > 0. Then the class is thermal.
*Proof.* 1_A = c̃ = d + a_bal by Prop 9.2 with k = 2. With a Fejér taper K_L of width L,
F(k) = d·(K̂_L-part, which is ≥ 0, a Fejér kernel) + Σ K_L(x) a_bal(x) e(xk/P). The second term is ≪ L^{1−c′} uniformly in k by
Prop 8.1 + Lemma 8.2 plus partial summation against the Fejér weights. So N_L ≪ L^{1−c′}, while |A ∩ window|_K ≍ dL. The
spectral certificate gives ϑ/P ≪ L^{−c′} → 0 (taking L = P/4). ∎
**This covers Thue–Morse rigorously** and every permutation-automaton class: the S₃ modules, the ℤ₂ Thue–Morse module. These were
exactly the classes where pumping was impossible.
**Remaining for full Lemma W.** Non-invertible, unstable automata. Plan: Müllner's structure theorem says a general automatic
sequence is, after passing to a synchronising prefix, a combination of rationally-almost-periodic and uniform parts. The RAP part
with denominator s triggers the residue recursion via Lemma S. The uniform part feeds the spectral certificate.

### General Lemma W input found: Byszewski–Konieczny–Müllner structure theorem (2026-12-15)
J. Byszewski, J. Konieczny, C. Müllner, "Gowers norms for automatic sequences", Discrete Analysis 2023:4 (arXiv:2002.09509).
* Every automatic sequence decomposes as a = a_str + a_uni, with a_uni **highly Gowers uniform** (power-saving U^d bounds for
  all d) and a_str = F(a_per, a_fs): a function of a **periodic** sequence and a **forward-synchronising** automatic sequence.
  For strongly connected prolongable automata the structured part is rationally almost periodic.
* Corollary: automatic sequences orthogonal to all periodic sequences are Gowers uniform.
* Since sup_α |Ê f(α)| ≤ ‖f‖_{U²} (standard), **a_uni has uniformly power-small Fourier coefficients.** This is exactly the
  input the spectral certificate needs.
**The three pieces of BKM match the three regimes of our dichotomy exactly:**
 a_per → residue structure mod s → Lemma S recursion → **a.e.-chain** or descent (2-adic theorem, 087a896);
 a_fs (forward-synchronising: the output is determined by the leading digits once synchronised) → **ring-scale / window**
  structure (entry 13bbf1c);
 a_uni → spectral (Fejér) certificate → **thermal** (generalises W_inv, f21ff58).
**Full proof plan for R''(⇐) (each step now has a citable input):**
1. Apply BKM to the window sequence c̃ = 1_A (real 0/1).
2. If a_str is not constant on some residue/prefix cell, either (i) a cell has A-density 0, giving an a.e.-chain or a window
   (non-thermal, handled by Bounded Exceptions / the window lemma), or (ii) restrict via Lemma S / prefix restriction to a cell
   on which a_str ≡ const = d > 0.
3. On that cell, 1_A = d + a_uni (+ an o(1)-in-L² error from the cell restriction). The spectral certificate with a Fejér taper
   gives N_L ≪ L^{1−c}, so ϑ/P → 0.
**Gap to check carefully.** Step 2(ii) restricts to a prefix cell (an interval of the window, not a subgroup). Lemma S covers
subgroups only. An *interval* restriction of the dual certificate is still fine: supp w ⊂ cell ∩ A ⊂ A, and the spectral bound
only needs N_L for the restricted set, whose Fourier sums are again governed by a_uni restricted to an interval. Intervals of
length ≍ L are harmless for uniform Fourier bounds. So this works, but the bookkeeping must be written out.

### Bookkeeping check of step 2(ii): a real obstruction, and the forward-synchronising piece isolated (2026-12-15)
**The interval-restriction step in 8056ed8 is WRONG as written.** If the dual weight is supported on a prefix cell J = [x₀, x₀+ℓ)
(and −J) with x₀ ≠ 0, its constant part is d·2Re Σ_{x∈J} e(xk/P). That is a shifted Dirichlet kernel and reaches ≈ −dℓ at some
k. So the negative mass is as large as the total mass and the certificate is useless. The constant part is only positive
definite on cells **centred at 0** (or more generally for weights of the form K·(1_E * 1_{−E}), by Schur products).
Consequence for the BKM plan:
* a_per pieces: fine. Residue classes are subgroups (Lemma S) and the sublattice is centred at 0.
* a_uni: fine (spectral certificate).
* **a_fs (forward-synchronising) is the genuinely remaining piece.** For x ∈ [2^j, 2^{j+1}), a_fs(x) = φ_{j mod p}(x/2^j), a
  function of the leading digits that is log-periodic across dyadic scales. Any certificate must live on difference sets E − E,
  which near 0 span *all* scales. So positivity has to be arranged across scales.
**Numerical evidence that the a_fs regime is still thermal (theta_leading_digits.py).** Leading-digit sets
A = {x or −x has leading binary digits w}, ϑ/P for a = 5…10:
 w = 10: .115 .085 .056 .039 .029 .020;  w = 11: .096 .051 .027 .014 .007 .0035 (≈ halves per doubling);  w = 100: .20 .15 .12 .084
 .055 .042.  **All → 0.**
**Target lemma (W_fs).** Let A ⊂ ℤ_P be symmetric and log-periodic (membership of x ∈ [2^j, 2^{j+1}) depends only on
(j mod p, x/2^j)), with positive density in every dyadic shell. Then ϑ/P → 0.
Proof idea: build the dual weight as a sum over shells, w = Σ_j ε_j·1_{A∩S_j}·(Fejér at scale 2^j), with ε_j chosen so that the
negative lobes of shell j are dominated by the positive Fejér bump at k ≈ 0 of the coarser shells (a multiscale/Littlewood–Paley
positivity argument). The mass then grows like the number of shells ≈ log P. This would give ϑ/P ≲ 1/log P, possibly better.

### Lemma W_fs PROVED (pure forward-synchronising case) via a leading-digit "borrow clique" (2026-12-15)
**Lemma (clique ⇒ theta).** If K ⊂ ℤ_P is an anticommuting clique (all nonzero differences in A), then w = (1_K * 1_{−K} − |K|δ₀)/|K|
is a dual certificate (1 + ŵ = |1̂_K|²/|K| ≥ 0) of mass |K| − 1. Hence **ϑ/P ≤ 1/|K|.**
**Lemma W_fs.** Let A ⊂ ℤ_P be symmetric. Suppose there are a binary word w, a period p and a residue r such that every x with
bit-length ℓ(x) ≡ r (mod p) whose leading digits are w lies in A. Then ϑ/P ≤ (|w| + p + 1)/(log₂P − O(1)) → 0.
*Proof.* Put g = (w, 1, 0^m) in binary, with m chosen so that ℓ(g) ≡ r (mod p). Let L be a multiple of p with L ≥ ℓ(g), and
K = {g·2^{iL} : 0 ≤ i < J}, J ≈ (log₂P − ℓ(g))/L, so all elements and differences are < P/2. For i < j, the difference
x = g·2^{iL}(2^{(j−i)L} − 1) = 2^{iL}(g·2^{dL} − g). The binary expansion of g·2^{dL} is w 1 0^m 0^{dL}. Subtracting
g < 2^{dL} borrows exactly from the marked "1", giving leading digits **w 0 1^m …**. So the leading digits are still w. The bit
length is ℓ(g) + (i+d)L ≡ r (mod p). Hence x ∈ A, and −x ∈ A by symmetry. So K is a clique of size J. ∎
**What it covers.** Every forward-synchronising cell (prefix cylinder at a residue class of scales) inside A gives a clique of
logarithmic size. In particular the leading-digit sets of 00ed2cd are thermal with ϑ/P ≲ 1/log P. (The data decay faster;
cliques are not optimal certificates.)
**Remaining: the MIXED case.** When the cells are not pure (1_A = a_str + a_uni with a_uni ≠ 0 on the cell), exact cliques fail.
Planned hybrid certificate: w = ε·1_A·(1_K * 1_{−K}), the Schur product of the indicator with the clique kernel. Its structured
part is d·|1̂_K|² ≥ 0. Its uniform part needs Σ_{x ∈ K−K} mult(x)·a_uni(x)·e(xθ) = o(|K|²·…) uniformly in θ, i.e. a_uni must not
correlate with the Riesz-type weight on K − K. K − K is a J-dimensional "2-power GAP", so one expects Gowers U^{J+1}-type control.
BKM's *high* uniformity (all orders, power saving) may suffice if J grows slowly (J ≈ log log P suffices for ϑ/P → 0). To check.

### Mixed case (structured + uniform on a forward-synchronising cell): attempts and constraints (2026-12-15)
**Useful extension (proved).** The borrow lemma holds for *every* g with prefix w·1 (arbitrary low bits y), provided dL ≥ ℓ(g):
g·2^{dL} − g = (g−1)·2^{dL} + (2^{dL} − g), and g − 1 still has prefix w (prefix w0… if y = 0). So the whole cylinder
Cyl = {g : prefix w1, ℓ(g) ≡ r} gives cliques K_g, and averaged kernels S = E_{g∈Cyl}(1_{K_g} * 1_{−K_g}) are positive definite.
**Attempt 1: hybrid weight w = ε·1_A·S.** The structured part is d·S, which is p.d. ✓. The uniform part needs, for each
(i, d), sup_θ |E_{g∈Cyl} a_uni(m g) e(θ m g)| = o(1) with m = 2^{iL}(2^{dL} − 1). **Killed.** Cyl is an interval of length
≤ 2^{ℓ(g)} ≤ 2^L, while m is up to 2^a. Gowers/U² control of a progression of density 1/m costs a factor m, which beats BKM's
power saving N^{−c} once m > N^c. A clique needs J·L ≲ a with L ≥ ℓ(g), so the cylinder is always too short relative to m.
**Constraint learned.** Any certificate built on 2-power-geometric cliques must handle a_uni along *dilations by (2^{dL} − 1)·2^{iL}*,
which are not short-range. Generic Gowers uniformity is the wrong tool.
**Attempt 2 (promising, not finished): use automaticity instead of uniformity.** The factor 2^{iL} is just iL leading zeros in
LSB reading, i.e. a descent to the state τ_{iL} (periodic in i). And n ↦ a((2^{dL} − 1)n) is again automatic: its LSB run reads
the two's complement of n padded to dL digits, then n − 1. So each "difference sequence" b_{i,d}(g) = a_uni(m g) belongs to a
*finite* family of automatic sequences, uniformly in (i, d) after periodicity. Uniformity of each (BKM: orthogonal to periodic ⇒
uniform) then needs **only that b_{i,d} is orthogonal to periodic sequences on Cyl**, which is a finite check on the automaton
(rational Bohr spectrum). If that check passes, the averaged hybrid certificate works with mass ≍ J²·d and error o(J²), giving
ϑ/P ≲ 1/J ≍ 1/log P.
**Status.** The pure cases are proved: 2-adic stable (Riesz), invertible (spectral, via Eisner–Konieczny) and pure forward-
synchronising (borrow clique). The mixed case is reduced to a finite orthogonality check on derived automata (Attempt 2), not
yet carried out in general.

### Mixed case for CLIFFORD sequences: linearity turns the orthogonality check into a transfer-operator spectral radius (2026-12-15)
gkc round on Attempt 2:
* **Killed: "a_uni ⟂ periodic ⇒ b_{i,d} ⟂ periodic".** Multiplying by the unit (2^{dL} − 1) permutes residues mod odd s, but
  the cylinder is sparse inside the dilated range, so global orthogonality does not transfer. No general implication.
* **Killed: generic automata.** The finite check really is automaton-specific. There is no free lemma.
* **Kept: Clifford linearity.** c(n) = ℓ(D_{w_{a−1}} ⋯ D_{w_0} x) with F₂-linear digit maps (ring automaton D_d), so
  (−1)^{c(n)} = χ_x(ℓ_n), where ℓ_n = D_{w_0}^T ⋯ D_{w_{a−1}}^T ℓ (dual action, MSB first). Hence every twisted Fourier sum,
  including those of the dilated sequences b_{i,d} and of cylinder restrictions, is a matrix product
   Σ_{n<2^a} e(nθ)(−1)^{c(n)} = ⟨χ_x, T_{a−1}(θ) ⋯ T_0(θ) δ_ℓ⟩,  T_k(θ) = Σ_{d∈{0,1}} e(d 2^k θ) Π_{D_d^T}
  on ℂ^{V*} (|V*| = 2^{dim V}; Π = push-forward of point masses). Dilation by 2^{dL} − 1 and prefix restriction just insert
  fixed finite matrices into the product.
* **Precise remaining statement (Clifford mixed case).** Let ρ = lim sup_a sup_θ ‖T_{a−1}(θ)⋯T_0(θ)‖^{1/a} on the subspace
  orthogonal to the structured (periodic / forward-synchronising) components, which are the invariant subspaces where some
  orbit of θ under ×2 gives modulus 2. **If ρ < 2, then the mixed case holds** (power saving 2^{−a(1 − log₂ρ)} feeds the averaged
  clique certificate). This is a computable joint-spectral-radius condition on finitely many matrices, of Mauduit–Rivat/Müllner
  type, and checkable per circuit. Proving ρ < 2 *uniformly for all TI Cliffords* would use the symplectic structure (c(n) =
  c(−n), Fitting split V_inv ⊕ V_nil). That is the next mathematical target.

### Clifford examples need no structured/mixed machinery: the plain spectral (Hoffman) certificate already decays (2026-12-15)
cliffdft.py. DFT of the ring commutation indicator for the 5 moving 1-qubit candidates, q = 64 → 256. The three most negative
Fourier coefficients F(k)/P:
 26: −.104 (k/P = 1/2, ±1/24) → −.059 (5/96, 121/128)    41: −.076 → −.077 (1/192: flat)    106: −.090 → −.055
 119: −.095 → −.049    137: −.139 → −.093
* The most negative frequencies have **denominators growing with P** (1/24 → 5/96, 1/64 → 1/192, …). There is no fixed rational
  frequency carrying persistent negative mass, so **no periodic or forward-synchronising component on the negative side.**
* Flat-weight certificate (= Hoffman for Cayley graphs): ϑ/P ≤ |min F|/(|A|/P + |min F|/P). For example 26 gives ≈ .18 → .12,
  decaying. (Correction of reading: the earlier "Hoffman stuck at ≈ .35" table listed √(Hoffman/P); Hoffman/P itself decays
  .37 → .11.) Trial 41 is the slow one (flat at q = 64 → 256 for the top coefficient) and is worth extending to larger q.
**Spectral form of R'' for Clifford (conjecture, sharp and checkable).** For a TI Clifford QCA and string O, along 2^a rings:
 either a chain/window commuting structure exists (non-thermal), or **sup_{k≠0} (−F_P(k))/P → 0**, i.e. the anticommutation
 Cayley graph has no large negative eigenvalue (thermal by the plain Hoffman certificate).
In the transfer-operator language (5ddb18a) this is ρ < 2 on the non-structured part, with the structured part forced to be
positive (chains/windows). Evidence: all 5 candidates plus the pumped controls. Next: prove that the Clifford digit-transfer
operators have no unimodular eigen-structure on the negative side, using c(n) = c(−n) (real, symmetric spectrum) and the
Fitting split.

### Trial 41: a persistent low-frequency negative coefficient (window-type structure), yet theta still decays (2026-12-15)
c41.py, q = 128 … 1024 (P = 3q). The most negative coefficient sits **at the fixed frequency k = 4** (k/P = 1/96, 1/192, 1/384,
1/768). Its value F/P = −.105, −.077, −.096, −.082 does **not** decay. So the plain Hoffman certificate fails for trial 41, which
refutes the "spectral R''" conjecture of 5bb43d1 in its plain form. A fixed low frequency k means a ring-scale modulation:
A is denser near odd multiples of P/8. That is a forward-synchronising (window-type) structured component, sitting on the
negative side.
t41.py, the exact LP: ϑ/P = .049 (q=256) → .0304 (q=512). **Still decays**, so trial 41 is thermal, but the certificate must be
window-aware (the LP finds one; Hoffman does not).
**Corrected picture.** The negative side *can* carry forward-synchronising structure in genuine Clifford examples, so the
mixed case (178e9d0 / 5ddb18a) is needed for Clifford too. The right certificate is a *multiscale* weight (Lemma W_fs style)
times the uniform part, i.e. the averaged borrow-clique hybrid. Next: extract the LP's optimal dual weight for trial 41 and read
off its shape (is it concentrated on a leading-digit cell / clique-like?). That will show which certificate class to prove.

### Optimal dual certificate for trial 41 (q = 256, P = 768) (2026-12-15)
dual41.py solves the dual LP directly: maximise Σ w subject to supp w ⊂ A, w even, 1 + ŵ ≥ 0. It gives mass 19.4, so
ϑ/P = 1/(1 + mass) = 0.049, matching the primal (LP duality is tight, as expected for Cayley graphs).
**Shape.** 147 nonzero weights (132 positive, 15 negative). It is **not** clique-like or Riesz-like. Two components:
* **short range:** d = 1, 4, 5, 6, 28 (weights .15–.25), small differences in A;
* **ring-scale band:** d/P ∈ [0.20, 0.41] (e.g. 155, 159, 160, 208, 209, 214, 220, 237, 242, 261, 265, 270, 287, 309, 314), with
  weights .12–.26, spread fairly evenly. The band sits around the dense region of A near 3P/8 that produced the k = 4 negative
  coefficient. The band weights *add* positive Fourier mass at k = 4 and cancel the dip.
**Reading.** The certificate is a **two-scale** object: a local Fejér-type piece plus a smooth ring-scale bump whose Fourier
transform fills in the low-frequency negative lobes. The proof ansatz for the mixed / forward-synchronising Clifford case should
therefore be
  w = ε₁·1_A·K_short + ε₂·1_A·Φ(x/P),
with K_short a Fejér kernel and Φ a smooth bump on the window band, chosen so that the k-small Fourier mass of the second term
offsets the structured negative coefficient of the first. The uniform part is handled spectrally in both. This replaces the
borrow-clique hybrid for Clifford, which avoids the dilation obstruction of 178e9d0, since no long dilations appear.

### Testing certificate ansätze on trial 41 against the true theta (2026-12-15)
True ϑ/P (LP): .049 (P = 768), .030 (P = 1536).
* **Two-scale ansatz** (ans41.py: ε₁·1_A·Fejér + ε₂·1_A·band bump, best over widths/bands): mass 7.2 → 7.8 → 8.2,
  ϑ/P ≤ .122 → .114 → .109. **Too weak:** nearly flat in P. Killed as the proof ansatz.
* **Multiscale flat ansatz** (ans41b.py: free coefficient per dyadic shell × 4 sub-bands, i.e. 21–28 parameters, weights = 1_A
  on each band): mass 12.5 → 11.9 → 15.7, ϑ/P ≤ .074 → .077 → .060. Better and slowly decaying, but still ≈ 2× the true value
  and with a much slower rate.
**Constraint learned.** Weights that are *flat* on 1_A inside spatial bands cannot reach the true decay. The optimal dual
(a9d23d1) chooses *which* points of A to weight within a band. So the certificate must use the internal (automatic) structure of
A inside each band. The natural candidate is **weights that are functions of the automaton state**: w(x) = Σ_s λ_{s, band(x)}·
[state(x) = s]·1_A(x). Its Fourier transform is again a transfer-operator product (5ddb18a), so positivity reduces to a finite
matrix inequality per scale. Next test: the state-indexed ansatz on a 2-qubit circuit where the ring automaton D_d (ringauto.py)
is explicit. For 1-qubit moving circuits we do not yet have the automaton.

### Certificate shape found: ADELIC weights (scale band × low-digit residue) nearly attain theta (2026-12-15)
Test on random automata #19, #78, #107 (AND), a = 8, 9, 10. Optimise over a restricted family of dual weights and compare with
the true ϑ/P:
| family | #19 a=10 | #78 a=10 | #107 a=8 / 9 / 10 |
| true ϑ/P | .135 | .135 | .072 / .108 / .036 |
| flat 1_A per (dyadic shell × 4 sub-bands) | .173 | .179 | .111 / .209 / .104 |
| + index by automaton state of x's own digits (stateidx2.py) | .173 | .178 | .110 / .209 / .104 (no gain) |
| **+ index by x mod 8 (stateidx3.py)** | **.147** | **.150** | **.072 (exact) / .115 / .056** |
* Indexing by automaton state: **killed** (no gain).
* **Indexing by low-digit residue mod 8: nearly optimal** (exact at a = 8). The remaining gap at a = 10 shrinks with finer
  residues (mod 16 expected).
**Interpretation.** The optimal certificate factors through the **adelic coordinates**: the real scale/band coordinate x/P (the
window factor ℝ/ℤ) and the 2-adic residue x mod 2^r (the chain factor ℤ₂), exactly as in the ℤ₂ × ℝ/ℤ limit picture (c8a3e3b).
**Proof ansatz (now data-driven).** w = Σ_{b,ρ} λ_{b,ρ}·1_A·1_{band b}·1_{x ≡ ρ (2^r)}. Then ŵ(k) = Σ λ·(band transform ∗ residue
transform). The residue indicator has Fourier support on multiples of P/2^r, so 1 + ŵ ≥ 0 splits into 2^r interleaved
low-frequency conditions. These are finite-dimensional positivity conditions whose coefficients are the *densities of A on
(band, residue) cells*. For automatic A these densities converge (Lemma: cylinder densities of automatic sets exist), up to the
uniform part, which is handled spectrally. So **the mixed-case lemma reduces to a finite LP on the limiting cell densities**,
plus the error control of the uniform part on (band × residue) cells. Cells are now intervals of residue classes, i.e. arithmetic
progressions of bounded difference 2^r inside intervals, and BKM's Gowers bounds *do* control these (no long dilations).

### The cell-density LP is theta of the "cell closure"; the dichotomy becomes an adelic Bohr-set statement (2026-12-15)
**Observation (proved modulo uniform-part error).** In the adelic family w = Σ λ_{b,ρ}·1_A·1_{cell(b,ρ)}, replace 1_A by its
cell density δ(b,ρ) (the error is the uniform part, controlled on cells by BKM since cells are short-difference APs). Then
w ≈ g := Σ λ_{b,ρ}·δ(b,ρ)·1_{cell}, and the constraints are 1 + ĝ ≥ 0. Since λ is free, **g ranges over all cell-step functions
supported on A′ := ∪{cells with δ > 0}.** So the limiting cell LP *is* the theta dual for Cay(ℤ_P, A′), the **cell closure** of
A. Hence, up to the uniform error:
  ϑ(A)/P → 0  ⇔  ϑ(A′)/P → 0.
**Consequence.** The problem is now purely about the *structured* set A′ (finite union of band × residue cells at each
resolution, self-similar by automaticity). Its complement C′ = {cells where A has density 0}. Conjectured dichotomy, now in
sharp adelic form:
  ϑ(A′)/P bounded below ⇔ C′ ⊇ a **Bohr neighbourhood** B(r, ε) = {x ≡ 0 (mod 2^r), |x| < εP}.
B(r, ε) is a chain (r) and a window (ε) at once, and both are already non-thermal mechanisms in the theory.
(⇐) is trivial: B is an independent set of size εP/2^r.
(⇒) **What is proved so far.** For a primal optimiser f (p.d., f = 0 on A′, ∫f ≥ θ*·P) and any symmetric cell U ∋ 0:
⟨f, 1_U ∗ 1_{−U}⟩ = Σ f̂|1̂_U|² ≥ (∫f)|U|²/P > 0. So C′ meets every U − U in positive measure. That is a Steinhaus-type
statement, weaker than containment.
**Remaining (the adelic Turán problem for self-similar cell sets).** Upgrade "C′ meets every U − U" to "C′ ⊇ some B(r, ε)",
using the finite-state self-similarity of C′ under the zoom maps x ↦ 2x (residue descent) and x ↦ x/2 (scale descent). Plan:
zoom toward 0 along the recurrent part of the zoom dynamics. If no zoom-state's cell structure contains a full neighbourhood of
0, then some zoom-state has an A′-cell through 0 at every resolution. That gives an explicit clique by the borrow construction
(W_fs) or the Riesz construction (2-adic), hence θ* = 0, a contradiction.

### Zoom argument written out: the dichotomy is PROVED for the cell closure A′; the transfer A′ → A is the last gap (2026-12-15)
**Labels.** For x ∈ ℤ_{2^a}, put v = v₂(x), u = odd part mod 2^m, ℓ = bit length, w = top K digits, and t = a − ℓ (tail length).
Call λ(x) = (v mod p, u, w, ℓ mod p′, t mod p_Z, middle-length mod p_M) the **label** (finitely many values).
**Label stabilisation lemma (proved, Markov-chain argument).** For v ≥ r₀ and t ≥ t₀ (i.e. x ∈ B(r₀, 2^{−t₀})), the density of
A in the label cell {x : λ(x) = λ} converges as the middle length grows. The low run descends to the zero-loop (period p); the
middle digits are uniform and the finite chain converges along classes mod its period p_M; the tail reads t zeros into the
zero-loop (period p_Z). Hence **A′ ∩ B(r₀, 2^{−t₀}) is a union of label cells**, eventually independent of a.
**Dichotomy for A′ (proved).**
* If no label cell in B(r₀, 2^{−t₀}) lies in A′, then C′ ⊇ B(r₀, 2^{−t₀}). This is a Bohr neighbourhood, i.e. chain + window,
  non-thermal.
* Otherwise pick a label cell Λ ⊂ A′ inside B. The **combined borrow–Riesz clique** applies. Take g with top prefix w·1, odd
  part u at valuation v, and lengths in the right classes. For L ≡ 0 (mod lcm(p, p′, p_Z, p_M)) and dL ≥ ℓ(g), each difference
  2^{iL}(g·2^{dL} − g) has the same top prefix w (borrow lemma), odd part ≡ −u mod 2^m (low digits are −g mod 2^{dL}), and
  valuation, length, tail and middle-length classes unchanged mod the periods. So it lies in ±Λ ⊂ A′, and K = {g·2^{iL}} is a
  clique in A′ of size ≍ a/L. **Hence ϑ(A′)/P ≲ L/a → 0.**
**Remaining gap: transfer from A′ to A.** A′ ⊋ A on cells where A has density δ ∈ (0,1). A clique in A′ is not a certificate for
A. The averaged Schur weight E_g[1_A·(1_{K_g} ∗ 1_{−K_g})] has structured part δ·E_g|1̂_{K_g}|² ≥ 0. Its error is
E_g Σ_{pairs}(1_A(m g) − δ)e(θ m g) with m = 2^{iL}(2^{dL} − 1): the **same long-dilation correlation** that killed 178e9d0.
The adelic cell LP (870948d) avoided dilations numerically because the optimal certificates use *all* points of a cell (no
clique). That suggests the correct transfer: certify A on each label cell by the **spectral** certificate (uniform part,
short-range), and use the A′-clique only to organise the *structured* positivity. Concretely, put w = Σ_Λ λ_Λ·1_A·1_Λ with λ_Λ
taken from the A′-clique dual (supported on the label cells the clique uses). Then ŵ = Σ λ_Λ δ_Λ 1̂_Λ + (uniform error on
cells), and the first sum is the A′ certificate (positive), while the error involves only cell-restricted Fourier sums (short
APs, BKM-controlled). **This is the precise statement left to check:** cell-restricted Fourier sums of a_uni over label cells
inside B(r₀, ε) are o(|cell|) uniformly in θ.

### Closing the A′ → A transfer: cell-restricted Fourier sums reduce to BKM on aligned blocks (2026-12-15)
**Cell structure.** A label cell at fixed (v, ℓ) is {x = 2^v(u + 2^m y) : y ∈ [y₀, y₀ + 2^M)}, with the top digits w fixed. It is
an **aligned dyadic block**: y runs over *all* M-digit middle strings. On it, 1_A(x) = a(y) := F(state after reading y's M
digits from s_in), where s_in is the state after the low part (v zeros, then u) and F is the output after the fixed top digits
and the tail zeros. So a is an M-digit full-length automatic block sequence, exactly the ring-type object.
**Error term.** Σ_y (a(y) − δ)·e(θ 2^{v+m} y) is a product of M transfer matrices T(θ′2^k) = Σ_d e(dθ′2^k)Π_d on ℂ^S.
**Refinement removes the structured part.** Large values occur only where a − δ has structure:
* dependence on the low middle digits (2-adic) → absorb into u (increase m);
* dependence on the high middle digits (forward-synchronising) → absorb into w (increase K);
* odd periodicity (e.g. the S₃ / mod 3 modules) → add x mod s to the label, for the finitely many odd s with
  ord_s(2) ≤ |S| (residue classes are subgroup cosets, so Lemma S applies).
After finitely many refinements, the cell sequence a − δ is the **uniform part in the BKM decomposition**. BKM prove its Gowers
(hence Fourier) bounds with power saving on aligned blocks [k^l, k^{l+1}), which is exactly our cells. So
sup_θ |cell sum| ≪ |cell|^{1−c}.
**Conclusion (proof sketch complete for the abstract theorem).** Let c be the ring commutation sequence of a finite LSB automaton
family (symmetric). Then:
  ϑ/P ↛ 0  ⇔  A has density 0 on some Bohr neighbourhood B(r, ε) (an a.e.-chain-and-window).
(⇐) independent set. (⇒) zoom + labels give either the Bohr set, or a label cell Λ ⊂ A′. The A′ borrow–Riesz clique dual with
weights spread over full cells, w = Σ λ_Λ 1_A 1_Λ, has structured part equal to the A′ certificate (≥ 0, mass → ∞) and error
≪ Σ|Λ|^{1−c}. Choosing ε in 1 + ŵ ≥ 0 gives ϑ/P → 0.
**Items still to verify before calling it a theorem.**
(i) Exact BKM statement: power-saving uniformity on aligned blocks for each cell's uniform part, *uniformly over the finitely
many (s_in, F) pairs*. This should be fine, since there are finitely many automata.
(ii) The refinement terminates. Needs: the structured part of a block sequence is captured by finitely many low/high digits plus
odd residues (BKM: a_str = F(a_per, a_fs), so yes, if a_per has bounded period and a_fs bounded synchronisation delay).
(iii) The Clifford ring automaton D_d is a finite LSB automaton family of this type. It is, by construction, over F₂ with
finitely many reachable states (the D_d closure was always finite in the computations). This needs a general finiteness proof,
which follows from the Cartier contraction to box radius 4ρ (already proved).
(iv) Bohr-set conclusion ⇒ physical non-thermality: chain part via Bounded Exceptions + antiperiodicity clause; window part via
the light-cone-window lemma. The combined Bohr case should follow from the same sign analysis.

### Verification items (i)–(iv): status after reading BKM's main theorems (2026-12-15)
**(i)+(ii) BKM Theorem C (arXiv:2002.09509, Discrete Analysis 2023:4).** Every automatic a = a_str + a_uni, with a_uni highly
Gowers uniform (‖a_uni‖_{U^d[N]} ≪_d N^{−c_d}) and a_str **weakly structured**: a_str(n) = F(a_per(n), a_fs(n), a_bs(n)), where
a_per is periodic with **period coprime to k** (so odd for k = 2), a_fs is forward synchronising (MSB-first), and a_bs is
backward synchronising (LSB-first).
**This is exactly our label refinement:** a_per ↔ odd residues x mod s; a_fs ↔ top prefix w; a_bs ↔ low digits (v, u).
Synchronising automata are determined by a bounded number of digits after a synchronising word. The proportion of
non-synchronised length-ℓ words is ≤ k^{ℓ(1−c)}, an exponentially small exceptional set, which goes into the error term. So
**the refinement is finite and the leftover is a_uni.** (Status: matches the paper's statements; the per-block form of their
U^d bounds still needs to be confirmed in §4, where they cover [k^L] by blocks [k^l, k^{l+1}).) **Items (i) and (ii): essentially
verified.**
**(iii) Finiteness of the Clifford ring automaton.** The states of D_d are 4-tuples of Laurent supports. The already-proved
**contraction to box radius 4ρ** puts every state reached after a bounded number of digits inside a fixed finite box. So the
reachable set is finite. **Verified by an existing lemma.**
**(iv) Bohr set ⇒ physical non-thermality.**
* A density-0 set of anticommuting differences inside B(r, ε) is in fact *empty* for small ε. By **Bounded Exceptions**, the
  exceptions to a Clifford chain are finitely many shifted copies located at *ring-scale* differences (P/2^j·…), and those lie
  outside B(r, ε) once ε is below the smallest exception scale. So the times in B(r, ε/2) are pairwise exactly commuting.
* The value bound ⟨Ō⟩ ≥ |S|/T − (sign losses) for an exactly commuting time set S is the argument of Theorem 3
  (light-cone windows). The only obstruction is a forced sign flip inside the stabiliser group, which is exactly the
  **antiperiodicity clause**. So Bohr set + not antiperiodic ⇒ non-thermal. **Status:** this follows the existing proofs. It
  should be written out once for the combined (chain × window) case, but no new mechanism appears.
**Net status of R''(⇐) on 2^a rings.** Complete proof architecture, each step either proved here or resting on a cited theorem
(Eisner–Konieczny; Byszewski–Konieczny–Müllner; Lovász/de Gois–Hansenne–Gühne/Xu–Schwonnek–Winter theta bound). Still to do: a
careful, linear write-up checking constants and uniformities, especially (a) the uniform-part error summed over all label
cells used by the certificate, and (b) the exceptional non-synchronised words.

### Technical checks (a), (b) done: GUARDED CELL RIESZ PRODUCTS give a cell-spread certificate (2026-12-15)
**Problem found in 1173288.** "Spread the A′ clique dual over full cells" does *not* preserve positivity. Replacing a point mass
by the uniform measure on its cell changes ŵ completely. So we need a certificate that is cell-spread from the start.
**Guarded cells.** Fix a label cell Λ ⊂ A′ with top prefix of the form w·1 (the guard bit). For scales j = 1…J choose cells Λ_j
with this label, valuations v_j and lengths ℓ_j increasing lacunarily: gaps ≥ m + 1 at the bottom, ≥ K + 1 at the top, and all
periods respected.
**Sumset lemma (proved).** Every nonzero signed sum z = Σ_j δ_j z_j with z_j ∈ Λ_j (δ ∈ {−1,0,1}^J) lies in ±Λ-type cells of A′.
Let j₊ be the largest and j₋ the smallest index with δ ≠ 0.
* Top: the leading digits come from z_{j₊}. Lower terms can borrow, but at most into the guard bit, so the prefix w is kept
  (borrow lemma) and the length is unchanged.
* Bottom: the valuation is v_{j₋}, and the odd part ≡ ±u (mod 2^m) because the gaps are ≥ m + 1.
* Middle-length and period classes: aligned by choosing every scale step a multiple of the lcm of the periods.
So z lies in a cell with label in A′ (or its negative).
**Cell Riesz product.** Let μ_j be the uniform probability on Λ_j and p(k) = Π_j(1 + Re μ̂_j(k)) ≥ 0. Expanding, p = 1 + ŵ′ with
w′ = Σ_{δ≠0} 2^{−#δ} μ_δ (μ_δ = signed convolution), supported on the sumsets, hence on A′. Lacunarity keeps 0 out of every
nonzero sumset, so the constant term is exactly 1. Mass 2^J − 1. **This is a cell-spread certificate for A′.**
**Transfer to A.** Put w_A = Σ_δ 2^{−#δ}·(μ_δ·1_A)/d_δ, where d_δ is the limiting A-density of μ_δ's support (positive, since the
support is in A′). Then ŵ_A = ŵ′ + E with |E(k)| ≤ Σ_δ 2^{−#δ}|⟨(1_A − d)μ_δ/d, e(k·)⟩| ≤ 2^J·η_P. Here η_P bounds the
correlation of 1_A − d (the a_uni part plus the non-synchronised remainder) with a convolution density times a phase. μ_δ has
a piecewise-polynomial (tent-type) density of bounded total variation on each cell, so by summation by parts η_P ≪ sup_θ
|cell Fourier sum of a_uni|/|cell| + (non-synchronised fraction) ≪ P^{−c} + 2^{−c·(scale gaps)} → 0 (BKM Theorem C + the
synchronisation estimate). This is check (b).
**Certificate.** w = t·w_A with t = 1/(1 + 2^Jη_P): 1 + ŵ ≥ 1 − t + t(p − 1) − t·2^Jη_P ≥ 0. Mass ≈ 2^J/(1 + 2^Jη_P). Take
J = ⌊log₂(1/η_P)⌋ → ∞. Then **ϑ(A)/P ≲ η_P^{1−o(1)} + 2^{−J} → 0**, with a power rate in P whenever the scale budget allows
J ≍ c·log P.
**Status.** R''(⇐) on 2^a rings: proof complete at the level of a detailed sketch. All steps are proved here or cited
(BKM Thm C; Eisner–Konieczny for the invertible special case; theta bound). The structure is: theta bound → zoom/labels →
Bohr set (non-thermal via Bounded Exceptions + Thm 3 + antiperiodicity) **or** guarded cell Riesz product (thermal).

### Scrutiny of the transfer step (865a3c4): two corrections, conclusion survives with a weaker rate (2026-12-15)
1. **Densities under μ_δ.** The middle digits of z = Σδ_j z_j are a carry-sum of independent uniform digit blocks with heavily
   overlapping ranges (cells have long middles; the gaps are only m + 1 and K + 1). So they are uniform up to boundary effects of
   relative size O(2^{−gap}). Hence d_δ = (cell density of A for z's label) + O(2^{−gap}) > 0. ✓
2. **Partial-interval sums.** Summation by parts against the BV spline density of μ_δ needs Fourier sums of (1_A − d) over
   *sub-intervals* of a cell, not only aligned blocks. Standard: sup over sub-intervals ≤ O(log N)·sup_θ over the full block. ✓
3. **Meaning of fs/bs, corrected.** A *backward* (LSB-first) synchronising sequence is determined by the digits read *after*
   the last synchronising word, i.e. the **top** digits. A *forward* (MSB-first) one is determined by the **low** digits. Either
   way the dependence is on a bounded number of extreme digits, except on the non-synchronised words, of fraction ≤ 2^{−cK}
   (resp. 2^{−cm}). The label refinement by (w, u) absorbs both. ✓
4. **CORRECTION: η_P does not → 0 at fixed resolution.** The non-synchronised fraction 2^{−c·min(K,m)} is independent of P. So
   at fixed label resolution, η ≈ P^{−c} + 2^{−c·min(K,m)}, and J ≤ log₂(1/η) stays bounded. **Fix:** let the resolution grow,
   K = m ≍ J/c. Lacunarity then needs J(K + m + L) ≲ log₂P, so J ≍ √(log P). The dichotomy at each resolution K holds as
   before, and A′_K decreases in K. If A′_K ∩ B is eventually empty for some fixed Bohr neighbourhood, we are in the Bohr case
   (A has density → 0 there, i.e. a.e.). Otherwise an A′_K cell exists at every resolution and the construction runs.
**Corrected rate.** ϑ/P ≲ 2^{−c′√(log P)} → 0 (super-polylogarithmic, sub-power). The earlier claim of a "power rate in P" is
withdrawn in general. The numerics (≈ P^{−0.2…0.3}) suggest better rates are true. The thermal conclusion stands.

### Odd rings through the theta lens: the "small-subgroup" regime is thermal numerically (2026-12-15)
theta_oddrings.py: the moving 1-qubit candidates on odd rings q = 31, 63, 127, 255, 511. The orbit period is P = 8q, i.e. tiny
compared with the field sizes 2^{ord_q(2)}, so this is exactly the small-subgroup regime where Bourgain-type exponential-sum
bounds are unavailable.
 26: ϑ/P = .065 .039 .029 .022 .016    41: .063 .049 .032 .023 (q = 511 not reached in the time limit)
**Decays steadily (≈ q^{−0.4}), like the 2^a rings.**
**Why this matters for the frontier.** The theta route needs much less than the classical route:
* the classical route needs *uniform* cancellation of Σ_{x∈H} ψ(αx) over small subgroups H ⊂ F_{2^d}^× (open for
  |H| = 2^{o(d)});
* theta needs only that the **negative** Fourier mass of the commutation indicator is o(P) **after** removing structured
  (Bohr) parts, and it accepts *any* positive-definite certificate (cliques, Riesz products, multiscale weights).
Since on odd rings P = O(q) and c_q(n) = Σ_{j ≡ 0 (q)} [y^j]B_n is the q-periodisation of the infinite-line 2-automatic sequence's
generating data, the natural conjecture is: **odd-ring thermality reduces to the same automatic/BKM machinery applied to the
infinite-line sequence B_n, periodised.** The small-subgroup character sums appear only if one insists on the flat (Hoffman)
certificate.
**Next.** Make this precise. Write c_q(n) = Σ_{k mod q} (1/q)·Σ_j [y^j]B_n ζ_q^{kj} (DFT in the ring variable). Then
determine whether the theta certificate can be built from infinite-line (automatic) cells, which would bypass the
exponential-sum frontier entirely.

### TRANSPLANT LEMMA: thermality on ALL rings (odd and even) follows from the infinite line (2026-12-15)
**Lemma (proved).** Let c_∞(d) = CT ω(v, M^d v) be the infinite-line commutation sequence, A_∞ = {d ≠ 0 : c_∞(d) = 1}, and ρ the
light-cone speed. Let w be an even, finitely supported function on ℤ with supp w ⊂ A_∞ ∩ [−W, W] and 1 + ŵ(θ) ≥ 0 for all
θ ∈ ℝ/ℤ, with mass M = Σ w. Then for every ring size q with W < q/(2ρ) (any parity of q), and every orbit length P > 2W:
  **ϑ(G_q)/P ≤ 1/(1 + M).**
*Proof.* By the light-cone-window lemma, c_q(d) = c_∞(d) for |d| < q/(2ρ), so supp w ⊂ A_q after embedding [−W, W] ↪ ℤ_P.
The ℤ_P-Fourier transform at k is ŵ(k/P), a sample of the ℤ-transform, so it is ≥ −1. Apply the dual lemma. ∎
**Consequence.** Define the **line Delsarte number** M_∞ = sup{mass of such w}. If M_∞ = ∞, then O is **thermal on every
large ring, of any parity**, with ϑ/P ≤ 1/(1 + M(W)) and W ≍ q/(2ρ). **No exponential sums over small subgroups are needed.**
For the thermal direction this bypasses the odd-ring frontier.
**Numerics (theta_line.py).** Line certificates for the moving 1-qubit classes, via an LP on a fine θ-grid (to be made rigorous
by a small margin + Fejér–Riesz):
 26: W = 30, 60, 120, 240 → M = 9.1, 11.7, 15.3, 19.6 (ϑ/P ≤ .099, .079, .061, .049)
 41: M = 8.2, 8.8, 12.2, 17.0 (ϑ/P ≤ .109, .102, .076, .056)
M grows like W^{≈0.35–0.45}, and the bounds match the ring LP values (41 at q = 256: .049). So the line certificate is
essentially optimal.
**New shape of the whole theory.**
1. **Thermal side:** M_∞ = ∞ ⇒ thermal on all rings. This is a property of the single 2-automatic sequence c_∞ on ℤ. The
   label/BKM/guarded-Riesz machinery (865a3c4, beb4198) applies *on ℤ*, which is simpler: no ring wrap, no tail phase.
2. **Non-thermal side:** M_∞ < ∞ ⇔ (line version of the Bohr dichotomy) A_∞ has density 0 along some sℤ (an a.e.-chain; there
   are no windows on ℤ). Then ring-specific analysis (Bounded Exceptions, antiperiodicity, Thm 3 windows) decides, ring by ring.
   This is the only place ring parity can matter.
3. The odd-ring frontier is thereby confined to **chain classes**: deciding the value when c_∞ has an a.e.-chain but the ring
   wrap may break it. For 2^a rings that is done. For odd rings it is the remaining open part.

### Chain classes on odd rings: reflection-symmetric case settled on ALL rings, including long orbits (2026-12-15)
**Lemma (proved).** If M(y^{-1}) = M(y) and v is palindromic, then for every ring size q (any parity),
c_q(n) = c_∞(n) = ω(v(1), M(1)ⁿ v(1)).
*Proof.* B_n is palindromic: b_j = b_{−j}. The ring constant term is Σ_{q|j} b_j = b₀ + Σ_{j>0, q|j}(b_j + b_{−j}) = b₀. Also
B_n(1) = b₀ + Σ_{j>0}(b_j + b_{−j}) = b₀ over F₂, and b₀ = c_∞(n) = B_n(1) by the earlier theorem. ∎
**Consequence.** The chain step is 2 or 3 (period of M(1) ∈ SL₂(F₂)) **exactly on every ring**, however long the orbit is.
oddlong.py, q = 31: orbit lengths P = 1023, 2046 (≫ q; these are the long-orbit, small-subgroup cases), with exact chain steps
{2,4,6} or {3,6} on the whole ring ℤ_P, densities 0.5 / 0.667, plus classes with c ≡ 0. oddchain.py, q = 15…127: short-orbit
examples with ϑ/P = 1/2 or 1/3 exactly.
So for reflection-symmetric chain classes **the odd-ring exponential-sum frontier does not arise**: the commuting set is the full
sublattice sℤ_P (density 1/s), with no window restriction. Non-thermality then follows from the Theorem-3 value argument on an
exactly commuting sublattice, unless the antiperiodicity clause kills it.
**Remaining open part of the odd-ring theory (now very specific).** Chain classes that are **not** reflection-symmetric (moving
circuits, or circuits whose c_∞ has an a.e.-chain) on odd rings with **P/q → ∞**. There the chain may hold only inside the
light-cone window, |S| ≍ q/s ≪ P, so whether ϑ/P → 0 genuinely depends on ring-scale pseudo-randomness of c_q(n) for n ≫ q.
That is the small-subgroup equidistribution question, now confined to this sub-case.

### The last odd-ring case: long-orbit moving chain classes look pseudo-random, hence thermal (2026-12-15)
oddmov.py, q = 31, moving 1-qubit circuits whose sequence commutes along sℤ inside the light-cone window (small window, q/4 ≈ 7
points, so "window-chain" is weak evidence), and whose orbits are long: P = 1023 = 2^{10} − 1 ≈ 33q.
* On the **whole ring**, the anticommuting density along sℤ_P is ≈ 0.43–0.54, i.e. **≈ 1/2: pseudo-random.**
* ϑ/P = 0.030–0.036. That is about the size of the window commuting set (q/(2ρs))/P ≈ 0.01–0.02 plus the optimisation slack, so
  these classes are **thermal**, with value ≍ q/P → 0 when P/q → ∞.
**Conjecture (sharp form of the odd-ring frontier).** For a TI Clifford QCA and an odd-ring family with P_q/q → ∞:
ϑ(G_q)/P_q ≍ (light-cone window chain density)·q/P_q → 0. Equivalently, outside the light-cone window the ring commutation
sequence is Delsarte-pseudo-random (no positive-density commuting structure).
**Why this is exactly the exponential-sum frontier.** On F₂[y]/(y^q − 1) ≅ ⊕ F_{2^d}, c_q(n) = Σ_i Tr(α_i λ_i^n + β_i λ_i^{−n}),
with λ_i in quadratic extensions. Positive-density commuting structure beyond the window would mean ψ(c_q(n)) correlates with a
Bohr set in n. That is a large character sum over the cyclic subgroup ⟨(λ_i)_i⟩ of a product of fields, which is the small-subgroup
equidistribution problem (Bourgain–Glibichuk–Konyagin-type, open below |H| = 2^{δd}).
**Where things stand overall.** Theta + transplant + BKM give a complete theory (modulo write-up) for 2^a rings, and for all
thermal classes on all rings. The reflection-symmetric chain classes are settled on all rings. **The single remaining open
problem of the Clifford theory is the conjecture above:** pseudo-randomness of moving chain classes on odd rings with
super-linear orbits. It is a genuine small-subgroup equidistribution statement, but in the *weak* (o(P), Delsarte) form, not
the uniform square-root form.

### Attack on the odd-ring open problem: the moment method ↔ low-weight codewords of a cyclic code (2026-12-15)
**Setup.** Orbit vectors x_t = M^t v ∈ F₂^{2q}, t ∈ ℤ_P. Ō = (1/P)Σ_t ε_t O_t (signs ε_t). μ_v = minimal polynomial of M on v,
of degree D ≤ 2q.
**Moment bound (proved).** ‖Ō‖^{2k} ≤ 2^q·tr(Ō^{2k})/2^q ≤ 2^q·N_{2k}/P^{2k}, where N_{2k} = #{(t₁…t_{2k}) : Σ x_{t_i} = 0}
(signs only help). Σ x_{t_i} = 0 ⇔ f(M)v = 0 for f = Σ x^{t_i} (mod x^P − 1) ⇔ **μ_v | f**. So N_{2k} = (trivial pairings
≈ (2k−1)!!·P^k) + (contributions of codewords of weight ≤ 2k in the cyclic code 𝒞 = ⟨μ_v⟩ ⊂ F₂[x]/(x^P − 1)), whose
co-dimension is D.
**If 𝒞 is binomial-like at low weight**, N_w ≲ C(P,w)·2^{−D} + trivial. Then with 2k ≈ D/log₂(P/2k):
‖Ō‖ ≲ 2^{(q−D)/2k} + O(√(k/P)·2^{q/2k}). For a cyclic vector (D = 2q), ‖Ō‖ ≲ (P/q)^{−1/4} → 0 **exactly when P/q → ∞**. This
matches the conjectured threshold (781735f) and explains it: the value is governed by low-weight codewords of the orbit code.
**What binomial-likeness costs (MacWilliams/Krawtchouk).** The dual of 𝒞 is the trace code {(Tr(αλ^t))_t}, whose nonzero
codewords are commutation-type sequences. If every nonzero dual codeword has weight P/2 ± Δ, then
|N_w − C(P,w)2^{−D}| ≤ C(P,w)·(2Δ/P)^w roughly. With w ≈ D/log(P/q) this needs **Δ ≲ q**, i.e.
|Σ_{t∈ℤ_P}(−1)^{Tr(αλ^t)}| ≲ q for all α ≠ 0. That is cancellation down to *logarithmic* size in the field, over a subgroup of
size P. **Killed as a route.** It needs far more than square-root cancellation, and the known bounds give nothing below
|H| = 2^{δd}.
**Constraints learned (gkc).**
1. The factor 2^q (trace → norm) is the enemy of every moment method. It forces k ≍ q, hence an extremely strong
   exponential-sum input. Moment methods are dead for this problem.
2. Theta avoids 2^q entirely (it bounds Σ⟨O_t⟩² directly). So the right target stays the **weak Delsarte statement**: a
   positive-definite certificate of unbounded mass on the ring anticommuting set beyond the window.
3. A certificate beyond the window must use pairs (t, t′) with |t − t′| ≫ q. Their commutation is ω(x_t, x_{t′}) = c(t′ − t),
   i.e. evaluation of the trace sequence. So a certificate is a **positive-definite test function whose average against the
   trace sequence is large**: Σ_d w(d)c(d) = mass, with 1 + ŵ ≥ 0. Equivalently we need c to have **positive correlation with
   some p.d.-generated weight of unbounded mass**. Fejér windows around 0 give the window part. Beyond the window, the natural
   candidates are the **multiplicative** structure of t (t ↦ λ^t is a homomorphism ℤ_P → F^×): w supported on the subgroup
   P/ord·ℤ_P (Lemma S) where λ^t lies in a subfield. On such sublattices the trace sequence reduces to a smaller field,
   possibly with *larger* relative subgroup size. **Next idea to test:** a subfield descent. Restrict to t ∈ eℤ_P with λ^e in
   the smallest possible subfield F_{2^{d′}}, where |⟨λ^e⟩| ≥ 2^{δd′} may hold, and apply Bourgain–Glibichuk–Konyagin there.
**Correction of the framing (same day).** In the q = 31 examples, P = 1023 = |F_{2^{10}}^×|: each single eigenvalue component
has *full* order, so there is no small-subgroup problem inside one field. The genuine difficulty is the **product**: c_q(t)
involves all (q−1)/d components at once, and H = ⟨(λ_i)_i⟩ is a cyclic subgroup of size P inside Π_i F_{2^{2d}}^×, whose size is
≈ 2^{2q}. So H is tiny *in the product*, and the needed statement is **joint equidistribution of t ↦ (λ_i^t)_i** against the
specific product character ψ(Σ_i Tr(α_iλ_i^t + β_iλ_i^{−t})). Subfield descent does not help with this (dropped). The open
problem is: a Delsarte-weak (o(P)) bound for one fixed product character along one cyclic orbit of length P ≫ q, where the
components are the Galois-conjugate eigenvalue data of a single matrix M(y) at the q-th roots of unity. The Galois structure
(λ_{σζ} = σ(λ_ζ)) is the extra rigidity to exploit. The components are not independent; they are conjugates, so the product
character collapses to a trace from one field of degree ≈ ord_q(2)·2, and P is the order of a *single* element. That brings
it back to a single-field subgroup sum, which in the examples is a full-group (Gauss-type) sum. **To check next:** whether
c_q(t) = Tr_{F_{2^{2d}}/F₂}(α λ^t + β λ^{−t}) summed over the (q−1)/d orbit representatives really reduces to one field, in
which case the small-subgroup issue arises only when ord(λ) ≪ 2^{d}.

### The collapse check: c_q is a SPARSE character sum, not a single-field trace (2026-12-15)
**Exact formula (proved).** For q odd, 1/q = 1 in F₂, so the ring constant term is CT(B mod y^q − 1) = Σ_{ζ^q=1} B(ζ). Grouping
the q-th roots of unity into cyclotomic cosets C (fields K_C = F_{2^{d_C}}):
  c_q(n) = Σ_C Tr_{K_C/F₂}( B_n(ζ_C) ),  B_n(ζ) = v̄(ζ)^T J M(ζ)ⁿ v(ζ),  M(ζ) ∈ SL₂(K_C).
With λ_C, λ_C^{−1} the eigenvalues of M(ζ_C) (in K_C or its quadratic extension):
  **c_q(n) = Σ_C Tr(a_C λ_Cⁿ + b_C λ_C^{−n}).**
Galois conjugation acts *within* each coset and is already absorbed by the trace. **Distinct cosets are not conjugate, so there is
no collapse** (the guess at the end of 3296895 is wrong).
**Two regimes.**
* **Many small cosets** (d = ord_q(2) small, e.g. Mersenne-type q). All λ_C live in one field F_Q with Q = 2^{2d} ≈ q², and
  λ_C = g^{e_C}. Then (−1)^{c_q(n)} = ψ(Tr f(gⁿ)) with f(x) = Σ_C(a_C x^{e_C} + b_C x^{−e_C}), a **sparse Laurent polynomial with
  r ≈ 2q/d terms** on a cyclic group of order P ≤ Q − 1 (q = 31: Q = 1024, P = 1023, r ≈ 12). Weil is useless (exponents up to Q).
  Bourgain's sparse-polynomial bounds need r fixed as Q → ∞. Here r ≍ q/d ≫ log Q. **Open.**
* **Few large cosets** (e.g. ord_q(2) = q − 1). Then c_q(n) = Tr(aλⁿ + bλ^{−n}) over F_{2^{2(q−1)}}: a Kloosterman-type sum
  over the subgroup ⟨λ⟩. If ord(λ) = P is small compared with 2^{2q}, this is the small-subgroup Kloosterman problem
  (Bourgain-type bounds need P ≥ Q^δ). **Open below that.**
**What is needed is weaker than either.** The Delsarte form needs only a p.d. certificate of unbounded mass, i.e. *some*
correlation structure, not uniform cancellation. In the sparse regime, the exponents e_C come from a single matrix M(y) at the
roots of unity, so they are highly structured (e.g. e_C ↦ 2e_C permutes the terms). **Candidate certificate to test next:** weights
supported on t with g^t in a multiplicative coset of a large subgroup, combined across the ×2 symmetry. These are the "Bohr sets
of the exponent map". Their mass is controlled by how often f(g^t) has trace 1 on such cosets. This is a finite computation for
each q, and the q = 31, 63, 127 data (781735f) can be revisited with these certificates.

### Odd-ring certificate tests at q = 31 (P = 1023): subgroup certificates killed; the data show square-root cancellation (2026-12-15)
* **Subgroup / multiplicative-coset certificates (subg31.py): killed.** For H = dℤ_P (d = 3, 11, 31, 33, 93), ϑ(H)/|H| = .05–.50,
  always *worse* than the whole ring (.031–.033). This is consistent with Lemma S (whole ≤ subgroup) and shows that the
  certificate must be global.
* **Hoffman / flat certificate (hof31.py).** The nontrivial Fourier coefficients satisfy max_{k≠0}|F(k)|/P ≈ 0.05, i.e.
  |F(k)| ≈ 1.6·√P (√P ≈ 32). That is **square-root cancellation**, Gauss-sum-like. The Hoffman bound gives ϑ/P ≤ .087–.093,
  within a factor ≈ 3 of the true .031–.033.
**Consequence.** In the many-small-cosets regime with P ≍ Q (full multiplicative group), the plain Hoffman certificate suffices
if one proves **max_{k≠0}|Σ_{t∈ℤ_P}(−1)^{c_q(t)}e(kt/P)| = o(P)**, i.e. the sparse-Laurent-polynomial sum
Σ_{x∈F_Q^×}ψ(Tr f(x))·χ_k(x) = o(Q) (χ_k a multiplicative character). Observed size: ≈ 1.6√Q.
**Why known bounds do not apply.** Weil gives (max exponent)·√Q, but the exponents e_C (λ_C = g^{e_C}) are generic up to Q. So
Weil gives nothing. Sparse-polynomial bounds (Bourgain; Cochrane–Pinner type) need r = O(1) or r ≪ log Q terms, whereas
r ≈ 2q/d ≈ √Q/log Q here. The extra structure is that λ_C are the eigenvalues of M(ζ) at ζ ∈ μ_q, i.e. points on the curve
X: λ² + τ(ζ)λ + 1 = 0, ζ^q = 1. But (−1)^{c(n)} is a *product* over these q points, not a sum, so curve Weil bounds do not apply
directly.
**Status.** The odd-ring open problem is now pinned to a clean exponential-sum statement in each regime: a sparse polynomial
with ≈ √Q/log Q structured terms on F_Q^×, or a small-subgroup Kloosterman sum. Both are beyond current technology in general.
The numerics show square-root cancellation. The weak o(P) form is all that is needed.

### Odd-ring scaling: the commutation signs behave like a RANDOM ±1 sequence (2026-12-15)
sqrtq.py. Moving chain-window classes 5 and 13, q = 31, 63, 127, 255. Sign sequence (−1)^{c_q(t)} on ℤ_P:
| q | P | P/q | max_{k≠0}|F(k)|/√P (trial 5 / 13) |
| 31 | 1023 | 33 | 3.27 / 3.54 |
| 63 | 8190 | 130 | 4.31 / 5.35 |
| 127 | 16383 | 129 | 4.49 / 3.86 |
| 255 | 131070 | 514 | 7.85 / 4.85 |
Means are ≈ 0 (|mean| ≤ .02). For a random ±1 sequence of length P, max|F| ≈ √(2P ln P), i.e. ratio ≈ √(2 ln P) = 3.7, 4.2,
4.4, 4.85 for these P. **The observed values match random behaviour** (trial 5 at q = 255 is a little high at 7.85, still
≪ √P).
**Consequence (conditional theorem).** If max_{k≠0}|F_q(k)| ≤ P_q^{1−η} for some η > 0 (anything o(P) suffices), then
Hoffman gives ϑ/P ≲ P^{−η} → 0, so these classes are thermal, with value ≍ q/P from the light-cone window.
**Open problem, final form (the only remaining gap in the Clifford theory).** For TI Clifford QCAs on odd rings, prove
max_{k≠0}|Σ_{t∈ℤ_P}(−1)^{c_q(t)}e(kt/P)| = o(P) for moving classes whose orbit length P ≫ q. Numerically the truth is
O(√(P log P)), as for a random sequence. Equivalently: a sparse structured Laurent polynomial on F_Q^× (many small cosets), or a
small-subgroup Kloosterman sum (few large cosets), must not correlate with any multiplicative character beyond o(Q).
**Possible routes, not yet tried.** (a) Average over q: a large-sieve type argument could give the bound for a density-one set of
odd ring sizes, which is physically adequate (ETH along most system sizes). (b) Exploit the ×2 Frobenius symmetry of the
exponents e_C (orbits of length d), which turns the sparse polynomial into a trace of a much smaller one over F_{2^d}.

### gkc on the final gap (2026-12-15)
* **Route (b), Frobenius reduction: killed.** The cyclotomic cosets *are* the Frobenius orbits, so the trace already uses the
  ×2 symmetry. Writing c_q(n) = Tr_{F_{2^d}/F₂}(Φ_n) with Φ_n = Σ_C(a_Cλ_Cⁿ + b_Cλ_C^{−n}) leaves one distinct λ_C per coset.
  The sparsity (≈ 2q/d terms) is unchanged.
* **Van der Corput differencing: killed.** |F(k)|² = Σ_h e(kh)·A(h), with autocorrelation A(h) = Σ_n(−1)^{c(n)+c(n+h)} and
  c(n) + c(n+h) = ω(v, Mⁿ(1 + M^h)v), a cross-commutation sequence of the same sparse type. Differencing does not reduce the
  number of terms. (When all the relevant eigenvalues lie in *one irreducible component* with P ≈ 2^D, the Gauss-period bound
  |A(h)| ≤ 2^{D/2} would give square root. That is the single-coset case only; the many-coset product is untouched.)
* **Route (a), averaging over ring sizes: not killed, but no mechanism yet.** Different q use different fields F_{2^{ord_q 2}}, so
  a classical large sieve does not apply directly. A possible framework is the Mersenne-type family q | 2^d − 1 with d → ∞, where
  all components live in F_{2^d} (or its quadratic extension) and the sum over ζ ∈ μ_q becomes a sum over points of the fixed
  curve X: det(λ − M(ζ)) = 0. Uniformity over that family might come from Deligne-type equidistribution of Frobenius traces on
  the curve's cohomology. This is speculative, and the obstacle is the *product* (sign of a sum over points) rather than a
  single sum.
**Assessment.** The last gap is a genuine analytic-number-theory problem: cancellation for a structured sparse exponential sum
with ≈ √Q/log Q terms, or a small-subgroup Kloosterman sum. The numerics strongly support square-root cancellation. I see no
route that uses only Clifford/automaton structure. Everything else in the Clifford theory is reduced to cited theorems plus
write-up.

### MECHANISM PINNED for odd rings: split torus × non-split torus, coupled by the glider momentum (2026-12-15)
oddring_mechanism.py, q = 31, trial 5 (moving, m = 1). It evaluates M(ζ) at every 31st root of unity in F_{1024} and verifies the
formula c_q(n) = Σ_{ζ^q=1} v(ζ^{-1})^T J M(ζ)ⁿ v(ζ) **exactly** against the direct ring computation (40/40 terms).
**Structure found.**
1. M(ζ) = ζ^m·M₀(ζ) with M₀(ζ) ∈ SL₂(F_{2^d}) (d = ord_q 2 = 5); det M(ζ) = ζ^{2m} (an earlier root computation wrongly assumed
   det = 1). The eigenvalues of M₀(ζ) lie either in the **split torus** F_{2^d}^× (order | 2^d − 1 = 31) or in the **non-split
   torus** U = ker(N: F_{2^{2d}}^× → F_{2^d}^×) (order | 2^d + 1 = 33). This is the standard dichotomy for SL₂(F_{2^d}),
   determined by whether Tr(1/τ(ζ)²) = 0.
2. The orders of M(ζ) observed: 31 (split cosets) and 341 = 11·31 (non-split cosets, where ζ^m of order 31 multiplies λ₀ of order
   11 | 33), and 3 at ζ = 1.
3. **Orbit length law (explains every P measured so far).** P | (2^{2d} − 1)·(1 or 2): q = 31 → 1023 = 31·33; q = 63 → 8190 =
   2·63·65; q = 127 → 16383 = 127·129; q = 255 → 131070 = 2·255·257. The factor 2 comes from the unipotent block at ζ = 1. So
   **P ≈ Q := 2^{2d}**, and for Mersenne-type q, P/q ≈ q.
**Normal form.** Via CRT, ℤ_{Q−1} ≅ ℤ_{2^d−1} × ℤ_{2^d+1}, n ↔ (n₁, n₂):
  c_q(n) = F(n₁) + G(n₁, n₂),
  F(n₁) = Σ_{split C} Tr(a_C(ζ_C^m λ_C)^{n₁} + b_C(ζ_C^m λ_C^{−1})^{n₁})   (function of n₁ only),
  G(n₁,n₂) = Σ_{non-split C} Tr(a_C ζ_C^{m n₁} λ_C^{n₂} + b_C ζ_C^{m n₁} λ_C^{−n₂}).
* **Static circuits (m = 0):** G depends on n₂ only, so c = F(n₁) + G(n₂) is **additively separable**. Then (−1)^c is a tensor
  product on ℤ_{2^d−1} × ℤ_{2^d+1}, its Fourier transform factorises, and thermality reduces to the two one-torus problems
  separately.
* **Moving circuits (m ≠ 0):** the **momentum phase ζ^{m n₁} couples the two tori** in the non-split terms. (Separability test on
  the q = 31 moving example: 552/1023 violations, as predicted.) This coupling is the source of the observed random-like
  behaviour.
**Restated open problem (now explicit).** For f₁ (split) and the coupled non-split sum G, prove that
Σ_{n₁,n₂} e(k₁n₁/(2^d−1) + k₂n₂/(2^d+1))·ψ(F(n₁) + G(n₁,n₂)) = o(Q) for (k₁,k₂) ≠ 0. For fixed n₁ the inner sum is over the
non-split torus U of a sparse Laurent polynomial with rotating coefficients a_Cζ_C^{mn₁}. Summing over n₁ averages over these
rotations, which is a **twisted/bilinear** structure that van der Corput in n₁ may exploit, unlike the earlier single-variable
attempt.
**Van der Corput in the bilinear form (n₁, n₂): what it gives.** Cauchy–Schwarz in n₁, then expanding in (n₂, n₂′), leaves the
inner sums Σ_{n₁} ψ(G(n₁,n₂) + G(n₁,n₂′)) = Σ_{y∈μ_q} ψ(Tr h_{n₂,n₂′}(y)), where h is a polynomial of degree < q whose
coefficients are A_C(n₂,n₂′) = a_C(λ_C^{n₂} + λ_C^{n₂′}) (and the b-terms). Tr∘h is an essentially *arbitrary* Boolean function on
μ_q (every Frobenius-closed coefficient set occurs), so a single inner sum need not cancel. Only the **average over (n₂, n₂′)**
can help, and that average is the Gowers U² norm of (−1)^c. That in turn counts the balance of commutation between O and the
orbits of u_{h₁,h₂} = (1 + M^{h₁})(1 + M^{h₂})v. So the argument is circular unless an independent input controls the U² norm.
The natural independent input is the **weight-4 codeword count** of the orbit cyclic code (a95e353): U² small ⇔ few solutions of
M^{t₁}v + M^{t₂}v + M^{t₃}v + M^{t₄}v = 0 beyond the trivial ones ⇔ the code ⟨μ_v⟩ has few weight-4 words. **Next concrete step:**
count weight-4 multiples of μ_v in F₂[x]/(x^P − 1) using the torus structure (μ_v = product of minimal polynomials of the μ_i).
A weight-4 word x^{t₁} + … + x^{t₄} vanishing at all μ_i is a 4-term relation among the points (μ_i^t) in the product of tori, which
can be counted by Weil on the *curve* (only 4 terms, so the degrees are bounded). This finally uses curve Weil bounds where they
apply.
**Precision (same day).** U²(−1)^c ⁴ = E_{h₁,h₂}[E_n(−1)^{ω(v, Mⁿ u_{h₁,h₂})}]. The terms with u_{h₁,h₂} = 0 (genuine weight-4
relations) contribute fully. For **u ≠ 0** one still needs the orbit-average of (−1)^{ω(v, Mⁿu)} to be small *on average over u in
the family {u_{h₁,h₂}}*. So the weight-4 count is necessary but not sufficient. The averaged first moment over the 2-parameter
family is the actual remaining input. It is an average of character sums over a large family, which is where large-sieve /
equidistribution-on-average arguments have their best chance.

### U² and the cross sums, measured (2026-12-15)
* **u2.py.** ‖(−1)^{c_q}‖_{U²} for trials 5 and 13 at q = 31, 63, 127, 255: .241/.235, .142/.145, .118/.116, .074/.071, against the
  random prediction (3/P)^{1/4} = .233, .138, .116, .069. **They agree to within ≈ 5%.** So U²⁴ ≈ 3/P, which is exactly the
  diagonal contribution (h₁ = 0, h₂ = 0, h₁ + h₂ = 0). The off-diagonal cross sums average out completely.
* **cross.py.** The individual off-diagonal cross sums X(h₁,h₂) = Σ_n(−1)^{c(n)+c(n+h₁)+c(n+h₂)+c(n+h₁+h₂)} are *not* zero. They are
  of size ≈ √P and **quantised in a lattice**: at q = 31 every value seen is ≡ 3 (mod 12) (−9, 15, 27, −21, 3, −33, 39, −45); at
  q = 63 every value is ≡ 6 (mod 8). Max |X| = P occurs only on degenerate pairs (u_{h₁,h₂} in the commuting subspace).
**Mechanism reading.** Each X is a point count. X = P − 2·#{n : f_{h}(n) = 1}, where f_h is a trace function on the torus product,
so #{…} counts points of an Artin–Schreier cover of the tori. The fixed congruences are the 2-adic divisibility of such point
counts (Ax–Katz type). The √P size is the Weil/Deligne size *per variety*. But the varieties have complexity ≍ (number of
terms ≈ q/d), so the proved bounds are genus·√Q, which is useless. The numerics show the cross sums behave like independent
Gauss-period-type values with **mean zero across the family**. That is exactly what makes U² random-like.
**Sharpest form of the open problem.** Show E_{h₁,h₂} X(h₁,h₂) = o(P) (only the *average* over the 2-parameter family). This is a
"vertical" equidistribution statement for a family of Artin–Schreier point counts, of Katz–Sarnak / Deligne-equidistribution
type. It is the natural target for the averaging route (a). It still needs a monodromy computation for the family, which is
beyond what can be done by computation here.

### Two facts about the averaged problem: the Parseval circle, and a provable "typical string" theorem (2026-12-15)
**The circle (why the specific-string problem resists).** Every averaged quantity reduces to U² by Parseval:
E_{h₁}X(h₁,h₂) = A(h₂)²/P and E_{h₂}A(h₂)² = P³‖f‖_{U²}⁴, with A(h) = Σ_n(−1)^{ω(v, Mⁿ(1+M^h)v)}. So no averaging over shifts gives an
independent input. One must average over a family *not* generated by the orbit itself.
**Typical-string theorem (provable; sketch).** Let W ⊂ F₂^{2q} be any M-invariant subspace (e.g. the whole phase space of the
ring). Draw γ ∈ W uniformly. For the self-commutation sequence c_γ(n) = ω(γ, Mⁿγ):
 E_γ|F_γ(k)|² = Σ_{n,n′} e(k(n − n′)/P)·E_γ(−1)^{Q_{n,n′}(γ)},  Q_{n,n′}(γ) = ω(γ, (Mⁿ + M^{n′})γ).
Q is a quadratic form on W. Its Gauss average satisfies |E_γ(−1)^Q| ≤ 2^{−rank(Q)/2}, and rank(Q) ≥ rank(Mⁿ + M^{n′}) − dim(rad) ≥
2q − O(#components where M(ζ)^{n−n′} = I). For n ≠ n′ (mod P) only components whose orbit order divides n − n′ contribute to
the defect. On odd rings with the torus structure (22044f0), each torus order divides n − n′ for a proportion ≤ 1/(smallest torus
order) of the differences. Hence E_γ|F_γ(k)|² ≤ P + P²·2^{−c·q} + (lower-order terms from small-order differences). A union bound
over k ∈ ℤ_P then gives: **for all but a 2^{−c′q} fraction of strings γ ∈ W, max_{k≠0}|F_γ(k)| ≤ P^{1/2+o(1)}**. So typical
strings are thermal on every odd ring (and every 2^a ring) by the Hoffman certificate.
**Limitation.** Uniform γ is a highly nonlocal string. The physically interesting strings (finite support, independent of q) form a
measure-zero family, and the theorem says nothing about any one of them. The specific-string statement is the Deligne-type
vertical equidistribution problem of a053423, and it remains open.
**Status of the Clifford theory, summarised.**
* 2^a rings: complete classification (modulo write-up).
* All rings, thermal direction: transplant lemma from the infinite line.
* Reflection-symmetric chain classes: settled on all rings.
* Typical (random) strings: thermal on all rings (theorem above).
* **Open:** specific local strings of moving circuits on odd rings with P ≫ q, i.e. vertical equidistribution of a family of
  Artin–Schreier point counts on split × non-split tori. Numerically they behave exactly like random sequences.

### Is the odd-ring sequence automatic in n? NO. This is the structural reason odd rings are hard (2026-12-15)
Idea tested: for Mersenne q = 2^d − 1, the ring relation y^{2^d} = y is Frobenius-compatible. So one might hope a Cartier
automaton computes c_q(n) from the binary digits of n, putting odd rings back into the BKM/transfer-operator machinery.
kern.py counts distinct 2-kernel subsequences n ↦ c(2^j n + r), r < 2^j, n < P/2^j (no wrap):
| ring | j = 1…8 (out of 2^j) |
| q = 64 (2^a) | 2, 3, 5, 7, 8, 3, 2, 1 → **bounded (≤ 8): automatic** |
| q = 128 (2^a) | 2, 3, 5, 7, 8, 8, 4, 2 → **bounded: automatic** |
| q = 31 (Mersenne) | 2, 4, …, 32, 62, 73, 8 (the last values are limited by short length) → full |
| q = 127 (Mersenne) | 2, 4, 8, …, 256 → **full 2^j: not automatic** |
**Killed:** the Mersenne-Cartier automaton route. The ring Frobenius y ↦ y² does not turn into a digit automaton in the *time*
variable n, because M^{2n} ≠ M^{(2)}(…)^n: squaring a matrix over F₂[y]/(y^q − 1) is not the Frobenius of its entries.
**Pinned distinction.** On 2^a rings, y^{2^a} = 1 makes (y+1)^{2^a} = 0, so M is unipotent mod u-adic filtration and the time
evolution has a 2-adic (digit) structure. The 2-kernel is bounded, the sequence is automatic, and BKM/Delsarte certificates
apply. On odd rings, F₂[y]/(y^q − 1) is semisimple (a product of fields). The time evolution is a product of torus rotations of
orders dividing 2^{2d} − 1, with no digit structure, and the 2-kernel is full. So the problem genuinely becomes equidistribution
of torus orbits (character sums), with no automaton to fall back on. **This is the precise mechanism separating the two cases.**

### Audit: dependence on m (qubits per cell) of the 2^a-ring theory (2026-12-15)
The setting (line ~174) is already general m. The 2^a-ring chain of results uses:
* **Cartier descent** (R_k = Λ^J B_{pk} satisfies the χ_M recurrence): degree 2m recurrence, so the argument is m-independent.
* **Ring automaton D_d and contraction to box radius 4ρ:** stated for 4-tuples (2m = 4). The proof only uses that χ_M has degree 2m
  and that its coefficients have exponents ≤ ρ. Replace 4-tuples by 2m-tuples. **m-independent** (re-check the constant 4ρ →
  2mρ when writing up).
* **Finiteness of reachable states:** follows from the contraction. m-independent.
* **Theta bound, transplant lemma, labels/BKM, guarded cell Riesz products:** purely about the ℤ-sequence c(n). m-independent.
* **Bounded Exceptions** (dead-subspace quotient Q/N): linear algebra over the 2m-dimensional digit modules. m-independent in
  form. The concrete pumping/clique checks were run only for m = 2 circuits.
* **Unipotence at y = 1** (period T | 4q when χ_M|_{y=1} = (λ+1)^4): for general m, T | 2^{⌈log₂ 2m⌉}·q. This changes constants
  only.
**Conclusion.** The 2^a-ring classification (R'' via theta + BKM + Bounded Exceptions) should hold verbatim for every m, with
2m-tuples in the automaton. No step uses m = 2 essentially. **To do:** one m = 3 numerical sanity run of the ring automaton
finiteness and theta decay, once a 3-qubit-per-cell circuit generator exists (gen_ss.py is m = 2).

### Head-on attack on the odd-ring problem: space-time decoupling, and why it closes up on itself (2026-12-15)
**Physical normal form (proved, verified).** For a moving circuit U = T^m·U₀ (U₀ static, T translation), on a Mersenne ring
q = 2^d − 1 with n ↔ (n₁, n₂) ∈ ℤ_{2^d−1} × ℤ_{2^d+1}:
  c(n) = S(n₁)[m n₁] + N(n₂)[m n₁],
where S(t)[p] (resp. N(t)[p]) is the commutation, at time t of the static evolution U₀, between O translated by p and the
split-torus (resp. non-split-torus) projection of O. Both are F₂-valued profiles on ring positions p ∈ ℤ_q. So the momentum
turns *time* into *position*: the moving circuit reads the static profiles along the space-time diagonal p = m n₁.
oddring_decouple.py (q = 31, trial 5) builds S and N from the 31 eigen-components in F_{1024} and **reproduces c(n) exactly for
all 1023 times.**
**Decoupling lemma (proved).** Cauchy–Schwarz in n₁, using that n₁ ↦ m n₁ is a bijection of ℤ_q (gcd(m, q) = 1), gives
  |F(k)|² ≤ q·Σ_{p∈ℤ_q}|H_{k₂}(p)|²,  H_{k₂}(p) = Σ_{t∈ℤ_{2^d+1}} e(k₂t/(2^d+1))·(−1)^{N(t)[p]}.
So the two-torus problem reduces to **one-torus sums at each fixed position, averaged over positions**. (The symmetric version
with S is also available. Take the minimum.) At q = 31: max_k |F(k)|²/P² = .028 true versus .128 from the bound, a nontrivial
(< 1) bound losing a factor ≈ 4.6. For the k with 3 ∤ k₂ the bound is exactly 0, because N(t) has period 11 | 33.
**Asymptotic content.** The bound is o(P²) iff Σ_p|H_{k₂}(p)|² = o(q·(2^d+1)²), i.e. iff most pairs of non-split profiles
N(t), N(t′) (t ≠ t′) are at Hamming distance ≈ q/2. That is **spatial scrambling of the non-split sector**.
**Why it closes up on itself.** Expanding Σ_p|H|² gives Σ_{t,t′} Σ_p (−1)^{ω(T^p v′, U₀^{t′}(U₀^{t−t′} + 1)v)}, a character sum over
the orbit of the joint abelian group ⟨T, U₀⟩ acting on u = (U₀^s + 1)v. Per component this group generates
⟨ζ, λ_ζ⟩ ≤ F_{2^{2d}}^× (all of it at q = 31). But all components share the same (p, t′), so the joint orbit is the *diagonal*
image ℤ_q × ℤ_{2^d+1} → Π_ζ F^×, which is again a sparse-exponent sum of exactly the original type (position plays the role of
momentum). **The irreducible core:** sums Σ_{x∈G}ψ(Tr Σ_ζ a_ζ x^{e_ζ}) over a cyclic G ≅ ℤ_{Q−1}, with ≈ q/d terms whose
coefficients a_ζ are values of fixed algebraic functions on the curve det(λ − M₀(ζ)) = 0 at the q-th roots of unity, and whose
exponents e_ζ are the discrete logs of (ζ, λ_ζ). Every averaging available inside the system (time, translation, products) maps
this family to itself.
**Assessment.** The head-on attack produced a real reduction (decoupling lemma, physical normal form) but not a proof. Breaking
the core needs an input from outside the system: an equidistribution theorem for the discrete logs e_ζ of algebraic points
(ζ, λ(ζ)), jointly with the algebraic coefficients. That is a Deligne/Katz monodromy statement for the family over the curve, or
a sum-product-type estimate in F_{2^{2d}}. Neither is available off the shelf for ≍ √Q/log Q terms.

### gkc: external averaging families for the odd-ring core (2026-12-15)
The decoupling analysis showed that every family *inside* the system maps the core to itself. So the families have to come from
outside.
1. **Bourgain-type sums over subgroups of tori.** H = ⟨(ζ^mλ_ζ)_ζ⟩ ⊂ Π_ζ F_Q^× has |H| ≈ Q but lives in dimension r ≈ q/d. Bourgain's
   "Mordell revisited" bounds for Σ_x e(Σ_i a_i x^{k_i}) need r = O(1). **Killed** for r → ∞.
2. **Average over circuits** (random shear coefficients). This is a genuine external family, but c_M(n) has degree ≍ n in the
   coefficients, so E_M(−1)^{c_M(n)+c_M(n′)} is not a Gauss average. It would need a "random circuit ⇒ random eigen-data" theorem
   (equidistribution of (ζ, λ_ζ) as the circuit varies), which is a Chebotarev/Katz statement over the parameter space. **Open,
   no mechanism.**
3. **Average over local strings of width s** (v uniform in a window subspace of dimension 2ms). This is an external family, and the
   Gauss average gives |E_v(−1)^{ω(v,(Mⁿ+M^{n′})v)}| ≤ 2^{−rank_W(Mⁿ+M^{n′})/2}, where rank_W is the rank of the window-compressed
   form. If rank_W ≥ c·s for most pairs (n, n′), then *most* width-s strings have value ≲ 2^{−cs/4} on every odd ring:
   **near-thermality improving exponentially with width.** The input needed is a **rank lower bound** for window blocks of
   Mⁿ + M^{n′}. That is linear algebra (scrambling of operator support), which is *softer* than character-sum cancellation.
   **Kept: the most promising next target.** Note it gives "most strings, up to 2^{−cs}", not "every string".
**Verdict.** "Every fixed local string is thermal on odd rings with P ≫ q" is a genuine analytic-number-theory problem (a sparse
sum with algebraic data, r → ∞ terms). Route 3 converts it into a statement about window ranks, which may be provable from
light-cone and Cartier structure, and that would give an explicit width-dependent near-thermality theorem.
**Route 3 numerics (wrank.py, q = 31, trial 5, 150 random time pairs).** Rank of the alternating part of the window-compressed form
W^T J(Mⁿ + M^{n′})W:
 s = 2 (dim 4): ranks 0/2/4 = 11/66/73;  s = 4 (dim 8): 0/2/4/6/8 = 1/1/18/63/67;  s = 6 (dim 12): …/8/10/12 = …/14/75/57.
The rank is typically **2s − O(1)**, with a geometric defect distribution exactly like a random alternating matrix. So
E_v|·| ≈ 2^{−s+O(1)} for most pairs, and **most width-s strings are 2^{−Ω(s)}-close to thermal on odd rings**, conditional on
proving the window-rank statement. Next: prove rank_W(Mⁿ + M^{n′}) ≥ 2s − O(1) outside a sparse set of pairs. A natural approach is
the u-adic/Cartier structure of M^d + I restricted to windows; this is linear algebra over F₂[y]/(y^q − 1) with *no character
sums*.

### Route 3 analysed: the window-rank lemma also reduces to the core, at frequency k = 0 (2026-12-15)
**Simplification (proved).** The alternating part of W^T J(Mⁿ + M^{n′})W equals W^T J(C_n + C_{n′})W with C_n = Mⁿ + M^{−n} (use
(Mⁿ)^T J = J M^{−n}). It is a truncated block-Toeplitz section of the symbol C_n(y) + C_{n′}(y), and its rank is governed by the
**linear complexity** of the coefficient sequence of that symbol over the window (Berlekamp–Massey: section rank = min(s, LC)).
Full rank fails only if the window coefficients satisfy a short recurrence.
**Counting reduction (proved).** Let f(n) ∈ F₂^D be the window coefficient vector of C_n (D = O(s²)). Low-LC vectors form a set of
size ≲ 2^{D−2r} for defect r. By Fourier on F₂^D, #{(n,n′) : f(n) + f(n′) = x} = P²/2^D + O(2^{−D}Σ_{c≠0}|Σ_n ψ(c·f(n))|²). So the
rank lemma holds for all but a 2^{−2r}+o(1) fraction of pairs **provided Σ_n ψ(c·f(n)) = o(P) for every nonzero local functional c**.
Those sums are Σ_n(−1)^{ω(a, C_n b)}: balances of commutation between local strings a, b over the orbit. That is **the core at
frequency k = 0** (no phase twist).
**Conclusion.** Route 3 is *not* softer. It needs the k = 0 slice of the same sparse algebraic sum. What it does gain: (i) only
finitely many (2^{O(s²)}) local functionals are needed, all supported in a fixed window, instead of all frequencies k ∈ ℤ_P; (ii) the
statement is a pure **balance** statement for linear recurring sequences over F₂ along a full period. Balance is exact for
m-sequences (irreducible characteristic polynomial, maximal period). Here the characteristic polynomial is the product over
cyclotomic components, so the relevant question is the balance of a *sum of component m-sequences with correlated phases*.
**Status of the odd-ring problem, final.** Every route (direct Fourier, U², bilinear decoupling, external averaging over strings)
reduces to non-trivial cancellation in Σ_{n∈ℤ_P}ψ(Tr Σ_ζ a_ζ μ_ζⁿ), with ≈ q/d components and algebraic data. The weakest form
needed is the k = 0 balance for local functionals, plus o(P). This is a genuine open problem in exponential sums over finite fields.

### Literature anchor for the odd-ring core: Martin–Odlyzko–Wolfram (1984) and what is (not) known (2026-12-15)
* Our orbit-length law P | 2^{2d} − 1 (22044f0) is the Clifford/symplectic analogue of the Martin–Odlyzko–Wolfram period law for
  additive CA on odd rings. For rule 90 the period divides 2^{sord_n(2)} − 1, with sord the multiplicative suborder (order of 2
  modulo n up to ±1). Wolfram's notes describe this law, and Thomas–Stevens–Lettieri (Rocky Mountain J. Math 36 (2006)) give closed
  forms for the minimal polynomials.
* That literature determines **periods, transients and cycle structure**. I found no results on the **statistics along a cycle**
  (balance of a fixed linear functional, Fourier/discrepancy), which is our core. So the odd-ring core is open in the linear-CA
  literature as well, not just in our formulation.
* **Toy model, Pascal/Lucas folding.** For the non-symplectic toy M = 1 + y (rule 60) on q = 2^d − 1, Lucas' theorem gives
  c_q(n) = g(n_r + n_{r+d} : r ∈ ℤ_d): the constant term depends on n only through its **folded digit histogram** (casting out 2^d − 1).
  The parity reduction (binom(2,1) even) turns it into a subset-sum-parity problem on powers of two mod 2^d − 1. Here the Fourier
  transform is a product of elementary symmetric functions of roots of unity over the folded classes, so it is **exactly
  computable**. A model where the core is solvable might show which structure a proof for genuine symplectic M must find. For
  symplectic M the analogous folding needs the 2-D automatic array b_j(n) (Salon), and the casting-out condition j ≡ 0 (mod 2^d − 1)
  costs a carry state of size ≈ q, i.e. the full ring dimension. So the folding is not free. **Status: open.**

### m = 3 sanity run: odd chain step 7 appears, as the affine-group picture predicted (2026-12-15)
code/clifford_eth/m3/m3.py: random TI Clifford with 3 qubits per cell (local Sp₆(F₂) layers from 12 random transvections,
alternating with palindromic shear layers Z += F(y)X with symmetric F, F_ij ∈ {0, y ± y^{−1}}), rings q = 32, 64, 128, three
local strings, 6 circuits.
* Orbit periods are linear in q: P = 4.5q, 6q, 3q, 3.5q (or q when c ≡ 0).
* ϑ/P is **constant in q** for every nonzero class: 1/2, 1/3, 1/4, 1/6, **1/7**, plus 0.301 in one case. These are chain classes.
  Exact chain steps include **7** (seed 5: steps 7, 14, 21, …, for two different strings, densities .857 and .571), 6 and 12.
* **Odd step 7 confirmed at m = 3.** Entry fce2cd0 predicted that odd step o needs the digit action to realise ℤ_o ⋊ ⟨2⟩; for
  o = 7 this is ℤ₇ ⋊ ℤ₃ ⊂ GL₃(F₂), which needs a 3-dimensional module. m = 2 circuits (18 tested) only showed step 3; the first
  m = 3 batch shows step 7.
* Caveat: this generator produces mostly structured (short-period, chain-type) circuits. A thermal-class test at m = 3 needs a
  richer generator (longer shears, more layers). The theory is m-independent (94526f5), and these runs are consistent with it.

### m = 3, richer generators: reflection symmetry ⇒ chains; broken reflection ⇒ theta decays (2026-12-15)
* **m3b.py** (4 × [Sp₆ layer + palindromic shear with exponents up to ±3], 12 circuits × 3 strings, q = 16, 32, 64). **Every** class
  has ϑ/P constant in q (.2, .229, .25, .293, .301, .316, .333, .447, .474, .5) and P = c·q. Explanation: these circuits are
  **reflection-symmetric** (palindromic shears, no translations). So, by the m-independent version of the reflection theorem
  (6a54a35), c_q(n) = c_∞(n) = ω(v(1), M(1)ⁿv(1)) is periodic with period ord M(1) ∈ Sp₆(F₂) (orders 5, 7, 9, 12, 15, …): exact chain
  classes on all rings. The constant values are ϑ(ℤ_s)/s for the periodic pattern.
* **m3c.py** (3 × [Sp₆ + shear + a one-qubit sublattice translation y], breaking reflection symmetry; 10 circuits × 3 strings).
  **ϑ/P decreases in almost all 30 classes**, e.g. 207: .067 → .045 → .036; 203: .167 → .070 → .048; 201: .092 → .062 → .043.
  Slow or non-monotone cases (200: .141/.075/.086; 204: .167/.128/.156; 208: .11/.128/.059) need larger q before reading anything into
  them.
**Conclusion for m = 3.** The same dichotomy as m = 2: reflection-symmetric ⇒ chain classes (non-thermal, with the odd steps the
affine-group picture predicts, including 7); generic moving ⇒ thermal-looking theta decay. This is consistent with the
m-independent theory.
**Slow m = 3 cases extended (slow.py, q = 128, 256):** 200: .052 → .028; 204 (string 2): .078 → .061; 204 (string 3): .080 → .064;
208: .039 → .027. **All decay.** No m = 3 plateau without a chain. The m = 3 runs (66 classes in total) are fully consistent with
the chain/thermal dichotomy.

### Partial progress on the odd-ring core: the single-coset static case via Weil (twisted Kloosterman), and the moving obstruction made explicit (2026-12-15)
**Setting.** q prime with 2 a primitive root mod q (ord_q 2 = q − 1). Then F₂[y]/(y^q − 1) = F₂ × K with K = F_{2^{q−1}}, so there is
**one** nontrivial cyclotomic coset. Let L ⊇ K be the field containing the eigenvalues of M(ζ) (L = K or its quadratic extension),
Q = |L|.
**Static circuits (m = 0) — THEOREM (proved modulo routine bookkeeping).** Here M(ζ) ∈ SL₂(K) has eigenvalues λ^{±1} and
c(n) = c₁(n) + Tr_{L/F₂}(αλⁿ + βλ^{−n}), where c₁ is the ζ = 1 contribution, of bounded period r₀. Put x = λⁿ ∈ H = ⟨λ⟩, of index e in
L^×. For a character χ of H (the frequency k), extend χ to L^× and complete:
 Σ_{x∈H}χ(x)ψ(Tr(αx + β/x)) = e^{−1}Σ_{χ′|_H=1} Σ_{x∈L^×} χ̃χ′(x)ψ(Tr(αx + β/x)), so |·| ≤ 2√Q
(Weil's bound for twisted Kloosterman sums, αβ ≠ 0). Splitting by n mod r₀ costs a factor r₀. Hence
**max_{k≠0}|F(k)| ≤ 2r₀√Q, so ϑ/P ≲ r₀√Q/P → 0 whenever P ≥ Q^{1/2+ε}.** The orbit length requirement is ord λ ≥ Q^{1/2+ε} (up to
the bounded r₀). Generic elements have order ≈ Q, but provable lower bounds for orders of such algebraic elements are only
exp(c√log Q) (von zur Gathen–Shparlinski type). So the theorem covers every static single-coset case **with a long orbit**, which is
the generic case. Short orbits P ≤ √Q would leave a window of size ≍ q, a vanishing fraction of P, but Weil gives nothing there.
**Moving circuits (m ≠ 0) — the obstruction, now explicit.** The eigenvalues are ζ^mλ and ζ^mλ^{−1}, with product ζ^{2m}. With
x = μⁿ (μ = ζ^mλ), the second term is β·ζ^{2mn}·x^{−1}, and ζ^{2mn} = x^s for the CRT exponent s ≡ 2 (mod q), s ≡ 0 (mod ord λ).
So c(n) = c₁(n) + Tr(αx + βx^{s−1}): a **binomial sum over a subgroup with a large, essentially CRT-random exponent s − 1**
(size ≍ P). Weil gives (s−1)√Q, which is useless. The right tool is a **Bourgain-type Mordell bound for binomials**,
Σ_{x∈H}χ(x)ψ(Tr(αx + βx^{s−1})), with gcd conditions on s − 1, ideally in characteristic-2 extension fields. Bourgain's
"Mordell revisited" handles r = O(1) terms over prime fields. A char-2, subgroup, multiplicatively twisted version would close the
**single-coset moving case**. This is the cleanest known-literature-adjacent target.
**Many cosets.** (q − 1)/d → ∞ terms: out of reach (unchanged).
**Updated map of the odd-ring frontier.**
| case | status |
| reflection-symmetric | settled (all rings) |
| static, single coset, P ≥ Q^{1/2+ε} | **proved (Weil, twisted Kloosterman)** |
| static, many cosets | open: separable two-torus sums with many terms |
| moving, single coset | reduced to a Bourgain–Mordell binomial over a subgroup (char 2) |
| moving, many cosets | open: the sparse algebraic core |

### Literature map: the odd-ring core IS the quantum-cat-map equidistribution problem, in characteristic 2 (2026-12-15)
* **Dictionary.** A TI Clifford QCA on an odd ring is a translation-symmetric symplectic linear map of F₂^{2q} = (F₂[y]/(y^q − 1))^{2m},
  i.e. a *multidimensional quantum cat map* over F₂ (Hannay–Berry type quantisation with N = 2 per mode). The torus decomposition
  (split / non-split, 22044f0) is exactly the cat-map structure A mod p acting on F_p² ≅ F_{p²} (split or non-split Cartan).
* **Garaev–Rudnick–Shparlinski** (arXiv:2309.11887) study S(a,h;p) = Σ_x e_p(Σ a_i h_iˣ), i.e. sparse-polynomial sums with exponents
  growing with p, *explicitly as models for the sums in the quantum cat map*. They note that Weil fails and that Bourgain gave a
  nontrivial bound, and they prove power savings **after averaging over parameters**. Our core Σ_n ψ(Tr Σ_ζ a_ζ μ_ζⁿ) is the
  characteristic-2, many-term (t ≍ q/d) version of S(a,h;p).
* **Bourgain**, Mordell revisited (JAMS 18 (2005)) and C. R. 339 (2004): power saving for t-sparse sums over F_p under
  essentially optimal exponent conditions, **t fixed**. This applies to our single-coset moving binomial (t = 2), *if* transferred
  to F_{2^n} (sum-product over finite fields with subfield obstructions: Bourgain–Katz–Tao; Bourgain–Chang).
* **Kelmer** (Annals 171 (2010)): for symplectic linear maps of the multidimensional torus, arithmetic QUE holds, and super-scars
  exist *only* when there are invariant rational isotropic subspaces. **Our chain classes play the role of Kelmer's invariant
  isotropic subspaces** (commuting chain ⇔ isotropic, U^s-invariant span), and our thermal classes play the role of his QUE side.
  Kelmer works with Hecke eigenbases (arithmetic symmetry). Our strong-ETH-for-all-eigenbases is the harder, *non-arithmetic*
  version, which for the 2-d cat map is known to fail along short-period sequences (Faure–Nonnenmacher–De Bièvre scars). In our
  setting short periods give chains (non-thermal), consistent with that.
**Consequences for the attack.**
1. The single-coset moving case is the char-2 analogue of 2-d cat-map equidistribution with orbit ≥ Q^ε. Bourgain's
   cat-map/subgroup machinery (sum-product in F_{2^n}, avoiding subfield concentration) is the right tool. **Target:** a
   char-2 Bourgain–Mordell bound for Σ_{x∈H} χ(x)ψ(Tr(αx + βx^{s−1})), |H| ≥ Q^ε.
2. The many-coset case is a multidimensional cat map with the many-term sparse sum. Even in characteristic 0, the known results
   (Kelmer) need arithmetic (Hecke) averaging. A Hecke-type averaging is the natural *external family* we were missing: the
   symmetries of F₂[y]/(y^q − 1) commuting with M (the centraliser of M in the unit group) act on eigenspaces, and averaging over
   them is the char-2 Hecke trick. **Next concrete step:** identify the Clifford "Hecke group" (centraliser of M in GL(F₂^{2q}),
   e.g. polynomials in M and translations, plus the Frobenius y ↦ y²). Then test whether strong ETH for *Hecke-symmetric*
   eigenbases is provable by Kelmer's method, as a proved weaker statement.

### THEOREM: arithmetic (Hecke) strong ETH on ALL odd rings, via Weil (char-2 Kurlberg–Rudnick) (2026-12-15)
**Hecke group.** On an odd ring, V = F₂^{2q} = ⊕_C V_C over cyclotomic cosets C, with V_C ≅ K_C² and M|_{V_C} = ζ_C^m M₀(ζ_C),
M₀(ζ_C) ∈ SL₂(K_C). Let T_C ⊂ SL₂(K_C) be the centraliser of M₀(ζ_C): the full split torus (≅ K_C^×, order 2^{d_C} − 1), the full
non-split torus (order 2^{d_C} + 1), or a unipotent centraliser in degenerate cases. **𝒞 := Π_C T_C**, taken Frobenius-equivariantly
(one element per coset), is an abelian group of translation-invariant symplectic maps commuting with M. It contains the momentum-free
part of ⟨M⟩, and ⟨M⟩ ⊂ (scalars ζ^m)·𝒞. This is the char-2 analogue of the Kurlberg–Rudnick Hecke group.
**Factorisation (proved).** For h = (t_C) ∈ 𝒞, ω(v, h v) = Σ_C Tr_{K_C/F₂}(ω_C(v_C, t_C v_C)), and for t in a torus,
ω_C(v_C, t v_C) = α_C t + β_C t^{−1} (in the torus coordinate). So the commutation function on the Hecke orbit is a **sum of
independent functions of independent variables**, and (−1)^{c(h)} = Π_C φ_C(t_C) is a **tensor product**. Its Fourier transform
factorises: F̂(k) = Π_C φ̂_C(k_C).
**Weil input.** φ̂_C(k_C) = Σ_{t∈T_C} χ(t)ψ(Tr(α_C t + β_C t^{−1})), a twisted Kloosterman sum over a **full** torus (no small
subgroup). Weil gives |φ̂_C| ≤ 2·2^{d_C/2} (+1 for the non-split conic) whenever (α_C, β_C) ≠ (0,0).
**Theorem (arithmetic strong ETH).** Let O be a Pauli string with nondegenerate components on a set 𝒩 of cosets. Then for every
joint eigenbasis of U and 𝒞 (up to the projective-lift caveat below),
  |⟨ψ|O|ψ⟩| ≤ ‖O_𝒞‖ ≤ √(Hoffman-type ratio) ≲ Π_{C∈𝒩}(2^{1−d_C/2})^{1/2} → 0
as d = ord_q(2) → ∞ (d ≥ log₂ q). **Every class is covered: moving or static, chain or not, any number of cosets.** No
small-subgroup problem arises, because the Hecke tori are full.
**Numerical check (oddring_hecke.py, q = 31, trial 5, the moving circuit).** Per coset: max|φ̂_C|/|T_C| = .355, .182, .274, .182, .274, .355
(split |T| = 31, non-split |T| = 33). Every value is below the Weil bound 2√32 = 11.31 (observed maxima 11.0, 5.66, 9.04). The ζ = 1
coset has a non-cyclic unipotent centraliser (|T| = 32) and is balanced-degenerate (factor 1). **Product bound on max|F̂|/|𝒞|:
3.1·10^{−4}.**
**Caveats to write out.** (i) The Weil-representation lift of 𝒞 to unitaries is projective in characteristic 2. Pass to a
finite-index subgroup with a genuine commuting lift; this changes constants only. (ii) The ζ = 1 coset and any coset with
α_C = β_C = 0 contribute factor 1; we need at least one nondegenerate coset, which holds for local strings. (iii) Hecke eigenbases
are special. For arbitrary eigenbases (true strong ETH) the problem stays the core sum. This is exactly the cat-map situation
(Kurlberg–Rudnick arithmetic QUE vs. FNDB scars).
**Status.** The odd-ring problem is now **solved in the arithmetic (Hecke) sense for all circuits and strings**. It remains open
only for eigenbases that break the Hecke symmetry. Non-thermal eigenbases do exist there for chain classes (reflection-symmetric
case), so the arithmetic version is the natural strongest statement one can expect uniformly.

### From Hecke to ALL eigenbases: the completion theorem (few cosets, long orbits), moving included (2026-12-15)
**Translation-extended Hecke group.** 𝒞′ = ℤ_q × Π_C T_C, where ℤ_q acts by translations (the scalar ζ_C^j on component C). Then
⟨U⟩ ⊂ 𝒞′ (U ↦ (m, (λ_C)_C)), and the commutation on the 𝒞′-orbit is c(j, t) = Σ_C Tr(ζ_C^j(α_C t_C + β_C t_C^{−1})). For each fixed j it is
still a tensor product over C. So every full character sum over 𝒞′ is bounded by Σ_j Π_C |Kl_C| ≤ q·Π_C 2^{1+d_C/2} (Weil for each
j). **This handles the momentum coupling**, which a one-variable treatment turned into a large-exponent binomial.
**Completion theorem (proved modulo the projective-lift bookkeeping).** Write the U-orbit as a subgroup H ≤ 𝒞′ of index
e = |𝒞′|/P. Completing a character sum over H to 𝒞′ costs nothing (average over the e characters trivial on H):
 max_{k≠0}|F(k)| ≤ q·Π_{C∈𝒩} 2^{1+d_C/2}.
Hence ϑ/P → 0, i.e. **strong ETH for every eigenbasis**, whenever
 **P ≫ q·Π_{C∈𝒩} 2^{1+d_C/2}**, equivalently e ≪ Π_C(2^{d_C/2}/2)/q, i.e. the orbit fills at least a "square-root share" of the
 Hecke group.
* **Single coset (q prime, 2 primitive):** the condition is P ≫ q·2^{(q+1)/2}, i.e. ord(λ) ≫ q·(field size)^{1/2}. It covers
  **moving and static** classes alike, so the moving single-coset case is no longer blocked.
* **Many cosets:** Π_C 2^{d_C/2} ≈ 2^{q/2} far exceeds P ≤ 2^{2d}·q, so the theorem is vacuous. Arbitrary-eigenbasis ETH there stays
  the open core (consistent with every earlier reduction).
**Data (oddring_singlecoset.py; q = 11, 13, d = q − 1).** Orbits P ∈ {q, 2q, 3q, 819, 1023}. Short orbits (P = O(q)) are periodic or
glider-like, chain-type, and outside the theorem. Long orbits: q = 11, P = 1023 = 2^{10} − 1 (the full split torus), completion
bound/P = 0.69, with the true max|F|/P = 0.098. q = 13, P = 819 = 4095/5 (index 5), bound/P = 2.0 (not yet effective), true .11–.13.
**The condition becomes effective for larger single-coset primes** (it needs e ≪ 2^{d/2}/q), and the true values are far better than
the bound.
**Updated odd-ring status.**
| case | arbitrary eigenbases | Hecke eigenbases |
| reflection-symmetric | settled (chains) | thermal (Hecke theorem) |
| few cosets, orbit ≥ q·√|Hecke| | **proved (completion + Weil)** | proved |
| many cosets / short orbits | open core (cat-map-type sparse sums) | **proved** |

### Cleaning up the Hecke/completion caveats (2026-12-15)
**(1) The projective lift is not needed for the operator statement.** For h ∈ 𝒞′ choose any Clifford unitary V_h implementing the
symplectic map h. Then V_h O V_h† = ±P_{hv}. The theta bound (de Gois–Hansenne–Gühne / Xu–Schwonnek–Winter) is
**sign-independent**: ‖(1/|𝒞′|)Σ_h ε_h P_{hv}‖ ≤ √(ϑ(G_{𝒞′v})/|𝒞′v|) for *any* signs ε_h. So the operator form
‖O_{𝒞′}‖ ≲ Π_C(2^{1−d_C/2})^{1/2} (Hecke theorem) and the completion form ‖Ō‖ ≲ (q·Π_C 2^{1+d_C/2}/P)^{1/2} (all eigenbases, under
the orbit condition) are **rigorous as stated**. The completion theorem is about Ō (the U-orbit average) and needs no lift at all,
because the 𝒞′-sums are only an analytic device to bound the Fourier coefficients of a ℤ_P-sequence. Only the *interpretation* of
the Hecke theorem as "joint eigenstates of U and the V_h" needs a commuting lift. That holds on the subgroup where the Clifford
commutator cocycle 𝒞 × 𝒞 → {Paulis, phases} vanishes, and we leave it as a remark.
**(2) Degenerate cosets.** A coset C with (α_C, β_C) = (0,0) means v_C is ω-orthogonal to its whole torus orbit, i.e. v_C spans an
isotropic T_C-invariant line in V_C. That is the per-component analogue of Kelmer's invariant isotropic subspaces. If **every**
coset is degenerate, the Hecke average does not decay. This is the arithmetic super-scar case, and it matches Kelmer exactly. For
a local O, v_C ≠ 0 for all C. Degeneracy then requires v_C to be an eigenvector of M₀(ζ_C), which is a non-generic algebraic
condition on the string.
**(3) Remaining open problem (final form).** Arbitrary eigenbases, many cosets (∏_C 2^{d_C/2} ≫ P). Equivalently: cancellation in
Σ_{h∈H} Π_C φ_C(h_C) over a cyclic subgroup H ≅ ℤ_P of a product of r ≍ q/d full tori, where each φ_C is a Kloosterman character.
This is a *multilinear* small-subgroup problem in a product of fields (Bourgain-type, product setting), with r → ∞.

### gkc on the multilinear many-coset sum (2026-12-15)
Target: Σ_{n∈ℤ_P} e(kn/P)·Π_C φ_C(h_Cⁿ) = o(P), with h_C = (ζ_C^m, λ_C) and φ_C Kloosterman characters on full tori, r ≍ q/d factors.
1. **Partial completion / Cauchy–Schwarz to isolate a pair of cosets: killed.** H ≅ ℤ_P has |H| ≤ Q ≈ |T_C|², so the projection to
   any pair T_{C₁} × T_{C₂} is at most bijective. Isolating a pair leaves the other r − 2 factors bounded only by 1, which gives a
   trivial bound.
2. **Van der Corput / U² (fourth moment): killed (circular).** Differencing replaces α_C by α_C(1 + λ_C^h) but keeps all r factors on
   the same cyclic H. The averaged cross sums are the same multilinear object.
3. **Average over the momentum m (a "for most momenta" theorem): killed at the last step.** E_m|S_m(k)|² = Σ_{n,n′} e(k(n−n′))·W(n,n′),
   with W(n,n′) = q^{−1}Σ_{x∈μ_q}ψ(Tr Σ_C(A_C(n)x^{cn} + A_C(n′)x^{cn′})). If W = o(1) for most pairs, typical m would give
   |S_m| ≲ P·o(1). But W is again a sparse sum with ≈ 2q/d terms of degree up to q over a group of size ≈ q. Same core, smaller field.
**Constraint learned.** Every averaging available (time, translation, momentum, Hecke completion, shifts) either (a) completes to a
product of full tori, which needs |orbit| ≥ √|product| and works only for few cosets, or (b) reproduces a sparse sum with
≍ q/d terms. The many-coset arbitrary-eigenbasis statement is equivalent to cancellation for **one cyclic orbit in a product of
r → ∞ tori against a product character**. That is an equidistribution question for (λ_Cⁿ)_C, of "multiplicative independence of
the eigenvalue family" type (Kronecker/Weyl in a product of finite fields). No current exponential-sum technology handles r → ∞
with |H| ≈ |one factor|². **I stop pushing this here:** the remaining step is genuine new number theory, and it is precisely
located.

### NEW IDEA: "casting out 2^d − 1" makes Mersenne-type odd rings DIGITAL again (column automaton) (2026-12-15)
**Idea.** b_j(n) := [y^j]B_n(y) is a 2-D automatic array (Salon's theorem: Σ_n B_n xⁿ is rational in (x, y), so its coefficients
form a 2-D 2-automatic array, read synchronously digit by digit). On the Mersenne ring q = 2^d − 1:
 c_q(n) = Σ_{j ≡ 0 (mod 2^d−1)} b_j(n), and j ≡ Σ_k j_k (mod 2^d − 1) for the d-bit blocks j_k of j ("casting out nines" in base 2^d).
Since n < P ≤ 2^{2d} and deg B_n ≤ ρn, j has O(1) blocks, so the condition is "block sum ∈ {0, 2^d−1, 2(2^d−1), …}" (O(1) values),
checkable digit by digit with bounded carries. Read the blocks **in parallel** (column i = digit positions i, i+d, i+2d, …),
guessing the 2-D automaton states at the block boundaries (finitely many). The parity of the number of accepted j is an F₂-linear
transfer. **Conclusion (sketch):** c_{2^d−1}(n) = ℓ(Π_{i<d} A_{(n_i, n_{i+d})} x₀) with F₂-linear column maps A_b on a space of
dimension D **independent of d**: a *column automaton* reading the folded digit pairs (n_i, n_{i+d}). This generalises the Lucas
folding of the rule-60 toy model (10030f2).
**Test (colrank9.py; trial 5, the moving circuit).** Hankel test: the F₂-rank of the matrix [c(prefix w ⊕ suffix u)] with t prefix
columns fixed. Random data gives full rank; a column automaton of dimension D gives rank ≤ D, independent of d.
 d = 7 (q = 127, P = 16383): rank 54/64, 55/64.  d = 9 (q = 511, P = 262143): rank 94/256, 95/256.  d = 11 (q = 2047, P = 4194303):
 **rank 102/1024, 102/1024.**
**Far below full rank, and saturating (55 → 95 → 102)**, consistent with a bounded column automaton of dimension ≈ 10². (Trial 13
at d = 7 had full rank 64/64. Its D is larger than 64; the test at d = 7 is too small to show saturation.) The plain 2-kernel test
(2230d0c) missed this because the structure pairs digit i with digit i + d, which is not the LSB-sequential order.
**Consequence: the many-coset problem becomes a finite transfer-matrix problem for Mersenne-type rings.**
F(k) = Σ_n e(kn/P)(−1)^{c(n)} = ⟨u, Π_{i<d} 𝕄_i(k) w⟩ (with a cyclic boundary trace). Here 𝕄_i(k) = Σ_{b∈{0,1}²} e(k(b₀2^i + b₁2^{i+d})/P)Π_{A_b}
acts on ℂ^{F₂^D} (bounded size, independent of d), because e(kn/P) factorises over columns. So thermality for **every eigenbasis**
on q = 2^d − 1 reduces to a **joint-spectral-radius / non-degeneracy condition** on finitely many bounded matrices (Mauduit–Rivat /
Drmota–Morgenbesser digital-function method): ‖Π𝕄_i(k)‖ ≤ C·γ^d with γ < 4 uniformly in k unless a unimodular invariant structure
exists. Any such structure is a chain, by the same dichotomy as on 2^a rings. **This is exactly the 2^a-ring machinery, transported to
Mersenne rings.**
**Scope.** The same works for q = 2^d + 1 (y^{2^d} = y^{−1}: alternating block sums) and for q = (2^d − 1)/e with e bounded (check
the block sum mod q with O(e) extra states). For general odd q with large e = (2^d − 1)/q, the divisibility check costs ≍ q states,
so the column automaton is no longer bounded and the frontier remains.
**Next.** (i) Write the folding lemma rigorously (Salon + boundary guessing + carries). (ii) Construct the column automaton
explicitly for one circuit (D ≈ 100 is computable from the Hankel matrix by Berlekamp–Massey / Ho–Kalman-type realisation over F₂).
(iii) Check the non-degeneracy condition.

### Mersenne Folding Lemma: proof sketch, and the reduction to a doubling-map transfer operator (2026-12-15)
**Lemma (Mersenne folding).** Fix a TI Clifford QCA and a string v. There are a finite F₂-dimension D, a vector x₀, a functional ℓ and
F₂-linear maps A_b (b ∈ {0,1}²), plus a bounded set of boundary guesses, all independent of d, such that for every d and every
n ∈ [0, 2^{2d}):
 c_{2^d−1}(n) = Σ_{guesses g} ℓ_g(A_{(n_{d−1}, n_{2d−1})} ⋯ A_{(n_0, n_d)} x_{0,g})  (over F₂).
*Proof sketch.* (1) G(x,y) = Σ_n y^{ρn}B_n(y)xⁿ is rational in F₂(x,y), so g_{n,j} = [xⁿy^j]G is a 2-D 2-automatic array read LSB-first
synchronously (Salon). (2) c(n) = Σ_j g_{n,j}·[j ≡ ρn (mod 2^d − 1)], and j < B·2^d, n < 2^{2d} with B = O(1). (3) Casting out:
j ≡ ρn (mod 2^d − 1) ⇔ the folded block sums satisfy S_j − ρS_n ∈ (2^d − 1)ℤ, with |S| < B′2^d. That is a digit-by-digit addition across
blocks with carries ≤ B′, plus a final test "low d bits + high part ∈ {0, 2^d − 1}". The high part is guessed at the start, which
makes the all-ones test column-local. (4) Simulate the B copies of the 2-D automaton (one per block) in parallel column by column,
guessing their states at the block boundaries and checking the guesses at the end. (5) The parity of the number of accepted
j-digit choices is an F₂-linear transfer, summed over the guesses. All state sets are bounded independently of d. ∎
(The Hankel ranks 55 → 95 → 102 in 23c72d6 are consistent with D ≈ 10², up to the guessing overhead.)
**Reduction.** Interleave n's folded digit pairs into ñ = Σ_i (n_i + 2n_{i+d})4^i. Then f(ñ) = (−1)^{c(n)} is a **4-automatic**
sequence in ñ, and e(kn/P) = Π_i e(θ_i(n_i + 2^d n_{i+d})) with θ_i = k2^i/P is a **4-multiplicative** twist whose phases follow the
doubling orbit θ ↦ 2θ on ℝ/ℤ. So
 F(k) = Σ_{ñ<4^d} f(ñ)g_k(ñ) = ⟨u, Π_{i<d} 𝕋(2^iθ) w⟩,  𝕋(θ) = Σ_b e(θ(b₀ + 2^d b₁))Π_{A_b},  θ = k/P.
**This is a Gelfond / Mauduit–Rivat-type sum: an automatic sequence against a q-multiplicative function**, i.e. a transfer operator
over the doubling map. The standard theory gives |F(k)| ≤ C·4^{d(1−η)} uniformly in θ, unless there is a "resonance": a
unimodular eigen-structure of 𝕋 along some doubling orbit. By compactness of ℝ/ℤ and finiteness of the A_b, the resonances are
finitely many rational orbits (periodic points of the doubling map), and these correspond to periodic structure of c, i.e. chains.
**Net effect.** For Mersenne-type rings (q = 2^d ± 1, or (2^d − 1)/e with e bounded) the remaining step is no longer "new number
theory". It is a **transfer-operator non-resonance argument of a known type**, with finite data. The genuinely number-theoretic
frontier shrinks to general odd q with large index (2^{ord_q 2} − 1)/q, where the casting-out condition is divisibility by q and
needs ≍ q states.
**Caveat.** The factor 2^d inside 𝕋 (the coupling of digit i with digit i + d) means 𝕋 depends on d through e(θ2^d b₁). Along the
orbit, θ2^d = 2^{d}k/P, so the d-dependence enters only as a fixed rotation of the second coordinate. This needs care in the
compactness argument (treat (θ, θ2^d) ∈ 𝕋² jointly). This is the main technical point to check next.

### Caveat resolved (sketch), and the final two-parameter map of the odd-ring frontier (2026-12-15)
**The (θ, 2^dθ) coupling.** The digit-i step uses phases (2^iθ, 2^iθ′) with θ′ = 2^dθ. So F(k) = ⟨u, Π_{i<d} 𝕋(2^i(θ,θ′)) w⟩ is a
matrix cocycle over the **product doubling map** x ↦ 2x on 𝕋² (continuous, finite-dimensional fibre ℂ^{F₂^D}). Uniform growth:
γ* := lim_d sup_{x∈𝕋²}‖Π_{i<d}𝕋(2^ix)‖^{1/d}. Then γ* = max over ×2-invariant probability measures of the top Lyapunov exponent
(sub-additivity + compactness; the maximising measure exists). γ* = 4 forces, on the support of a maximising measure, exact phase
alignment of all four terms, i.e. a closed ×2-invariant **resonant set** R ⊂ 𝕋² carrying a unimodular section. **If R = ∅, then
|F(k)| ≤ C·γ^d ≤ P^{1−η} uniformly in k.** If R ≠ ∅, its points are where c has Bohr structure: rational points ↔ residue/chain
structure, and θ = 0 ↔ the mean (handled by the positive Fejér part of the theta certificate, as on 2^a rings). That is the same
chain/window dichotomy. Data: on the Mersenne rings the measured max|F| ≈ √(2P ln P) corresponds to γ ≈ 2, i.e. far from resonance.
**Why general odd q stays hard.** For q | 2^d − 1 with index e = (2^d − 1)/q: c_q(n) = Σ_{m<e} C(n, mq), with C column-automatic in
(n, r). Summing over e offsets puts a sum of e automatic terms into the exponent, which is automatic only with D^e states. So
bounded e is fine, and large e brings back the "≍ q states" barrier (recognising multiples of q in binary).
**Two-parameter map** (r = (q−1)/d cosets, e = (2^d − 1)/q index):
| regime | tool | status |
| r small (few cosets), long orbits | completion + Weil (1cf3702) | proved |
| e small (Mersenne-type) | folding lemma + doubling-map transfer (5ce0218, this entry) | reduced to non-resonance, same as 2^a |
| r and e both large | — | **open**: needs either a Weil-type bound with ≍ r factors or a digital model with ≍ q states |
| any q, Hecke eigenbases | Weil on full tori (8342110) | proved |
The open region is genuinely number-theoretic. Example: q prime with ord_q(2) = (q − 1)/k and 1 ≪ k ≪ q/log q.

### The open corner, tested numerically and probed structurally (2026-12-15)
**Structural probes (gkc).**
* *Dilation trick:* Σ_{ζ∈μ_q}B_n(ζ) = e^{−1}Σ_{x∈F_{2^d}^×}B_n(x^e). This is the Mersenne-ring commutation of the *dilated* circuit
  M(y^e). But the coefficients of B_n(y^e) are automatic only after testing e | j, so the e-state barrier reappears. **Killed.**
* *Indicator of μ_q:* 1_{μ_q}(x) = 1 + (x^q + 1)^{2^d−1} has ≍ e·q-size support in exponents. Multiplying by it restores sparsity
  ≍ q/d. **Killed.**
* **Conclusion:** in the corner (r and e both large), recognising "j ≡ 0 (mod q)" inside the 2-adic digit structure costs ≍ q
  states under every reformulation. This is the intrinsic barrier.
**Numerics (oddring_corner.py, corner primes).** q = 73 (ord₂ = 9, r = 8 cosets, e = 7): P = 2^{18} − 1. q = 89 (ord₂ = 11, r = 8,
e = 23): P = 2^{22} − 1.
 trial 5: max|F|/√P = 5.06 (q = 73; random prediction √(2 ln P) = 5.00), 5.15 (q = 89; prediction 5.52); means .0016, .0000.
**Random-like again:** square-root cancellation with Gaussian-maximum constants, P/q = 3.6·10³ and 4.7·10⁴.
**Status.** The corner is thermal by every numerical measure, and no structural reduction found so far removes the q-state
barrier. This is the honest end-point of the current attack.

### Attack on the corner: reduction to static circuits, and the Diffie–Hellman nature of the core (2026-12-15)
**Momentum removal (proved).** On a ring of size q, T^q = I, so U^q = U₀^q (static). The sublattice qℤ_P is a subgroup, so by
Lemma S, ϑ(ℤ_P)/P ≤ ϑ(qℤ_P)/|qℤ_P|. **It suffices to treat the static circuit U₀^q.** For static circuits the commutation is
separable over the split × non-split tori (22044f0), so the theta/Fourier problem factorises: F̂(k₁,k₂) = φ̂(k₁)γ̂(k₂). Thermality
then needs only that **one** of the two single-torus sequences, φ on F_{2^d}^× or γ on the norm-1 torus U, has o(N) Fourier
coefficients (the product of a small factor and a factor ≤ 1 is small). So the corner reduces to a **single-torus, static,
sparse** problem on a group of size ≈ 2^d.
**What that single-torus problem is.** φ(n) = ψ(Σ_{P∈X_split(μ_q)} a(P)λ(P)ⁿ) with λ(P) = g^{s_P}: the Fourier coefficients are
Σ_{x∈F^×}χ(x)ψ(Σ_P a_P x^{s_P}), where the exponents s_P = ind_g λ(P) are **discrete logarithms of the algebraic points of the curve**
X: λ² + τ(ζ)λ + 1 = 0 over μ_q. Equivalently, the phases are Diffie–Hellman values g^{s_P·n}.
* Discrete logs of *single* algebraic values are Weil-tractable (multiplicative characters: Σχ(f(x))).
* Bilinear Diffie–Hellman sums Σ_{x,y}e(a g^{xy}) have nontrivial bounds (Bourgain's estimates on exponential sums related to the
  Diffie–Hellman distributions; Canetti–Friedlander–Shparlinski) when both ranges are ≥ p^δ.
* **Ours is multilinear:** Σ_n χ(n)·Π_{P} ψ(a_P g^{s_P n}), with r ≍ q/d factors and one shared variable n. This is a product over
  ≍ q/d Diffie–Hellman phases with algebraically related exponents.
**Assessment.** The corner is equivalent (via Lemma S and separability) to a *multilinear Diffie–Hellman equidistribution*
statement for the discrete logarithms of the points of a fixed curve over a finite field of characteristic 2. Statements of this
type are believed (and match the random-like numerics exactly) but are not provable with current methods. Proving them would be
a result in additive combinatorics/number theory in its own right, at the level of the cryptographic pseudo-randomness of DH
values. **This is the natural place to stop the Clifford program's attack:** the remaining gap is identified as a specific
multilinear DH estimate.

### Final attack round on the corner, and the conditional theorem (2026-12-15)
**gkc.**
* *Selective killing by sublattices* (restrict n to mℤ so that λ_P^m = 1 for most P, leaving O(1) terms for Bourgain–Mordell):
  **killed**. The orders ord λ(P) are typically all ≈ 2^d − 1 (full), so no m separates the components. (Data: the q = 31, 73, 89
  orbits are full tori.)
* *Hecke averaging:* not allowed for arbitrary eigenbases (that is the point of the corner).
* *Averaging over strings:* reduces to the k = 0 core (c6c5c1c). *Averaging over q:* different fields, no large sieve.
  No new mechanism.
**Conjecture DH-C (multilinear Diffie–Hellman equidistribution for curve points).** Let X/F₂ be the curve λ² + τ(ζ)λ + 1 = 0
(τ ∈ F₂[ζ^{±}] fixed, not constant) and a ∈ F₂(X) fixed. For q odd, d = ord_q 2, and G = F_{2^d}^× (resp. the norm-1 torus):
 max_{χ∈Ĝ} |Σ_{x∈G} χ(x)·ψ(Tr Σ_{P∈X(μ_q), λ(P)∈G} a(P)·x^{ind λ(P)})| ≤ |G|^{1−η}
for some η > 0 depending only on (τ, a), unless every P is degenerate (α_P = β_P = 0).
**Conditional theorem (proved modulo the write-ups listed earlier).** Assume DH-C. Then for every TI Clifford QCA and every local
Pauli string O on odd rings, exactly one holds: (i) O has a chain (Bohr) commuting structure and is non-thermal for some
eigenbasis (but thermal for Hecke eigenbases); or (ii) ‖Ō‖ ≤ P^{−η/2+o(1)} → 0, i.e. strong ETH for every eigenbasis.
*Proof outline.* Momentum removal (U^q = U₀^q + Lemma S) → separable static tori → one-torus Fourier bound from DH-C → Hoffman /
spectral certificate. The chain case comes from the reflection/Bohr analysis. ∎
**Together with the unconditional results** (2^a rings; Hecke eigenbases on all odd rings; few-coset rings; Mersenne-type rings
modulo non-resonance), the complete classification of strong ETH for TI Clifford QCAs on all rings is reduced to **one** explicit
number-theoretic conjecture, DH-C. The data (q = 31…255, 73, 89) match the square-root form of DH-C.

### DH-C against the best available literature: why it is out of reach, quantified (2026-12-15)
**Closest result found:** arXiv:2007.15482 (exponential sums with *reducible* linear recurrence sequences, improving Shparlinski's
bound). Setting: s_n over F_p (p → ∞), characteristic polynomial ω = Π_{i≤ν} ω_i, distinct irreducibles of equal degree r;
conclusion max_ξ|Σ_{n≤τ}e_p(ξs_n)| ≤ τp^{−δ}. **Method:** for ν = 2, CRT splits n ↦ (n₁, n₂) when gcd(τ₁, τ₂) is small. The sum then
*factorises into two one-root sums*, and the Bourgain–Chang Gauss-sum bound over subgroups of F_q handles one factor. For ν ≥ 3 the
proof inducts on ν via 2t-th moments (Garaev's method), and **δ depends on ν** (degrading as ν grows; the printed exponent even
appears to have a sign issue).
**Comparison with our structure.**
* Their ν = 2 CRT factorisation is **exactly** our split × non-split separability of static circuits (22044f0, 66c5d47).
  Our "momentum removal + separability" step is therefore the char-2 analogue of their base case.
* Within one torus all our components have the **same** (full) order, so gcd(τ_i, τ_j) is maximal and their pair condition (5b)
  fails. No further CRT splitting is possible.
* Our number of components is ν ≍ q/d ≈ |torus|/log|torus|, while their δ(ν) → 0 as ν grows. Bourgain–Chang single-root
  bounds give nothing for ν ≫ 1. **DH-C sits in the regime ν ≍ field size/log, far beyond any uniform-in-ν estimate known.**
* Also, our base field is F₂ (p fixed) with extension degree d → ∞. To use their framework one must rebase to F_{2^d}
  (components of degree 1 or 2 over F_{2^d}). That is legitimate for the additive characters ψ∘Tr, but then "p" = 2^d is a prime
  power, and the Bourgain–Chang subfield conditions must be checked.
**Verdict.** DH-C is a genuinely open problem of the "many equal-order roots" type. A proof would need a new idea that exploits the
*algebraic* relation between the roots (all are λ(ζ) on one curve, ζ running over μ_q) rather than gcd separations. No such tool
is available. The attack on the Clifford corner stops here with the gap precisely characterised.

## Literature check for DH-C (item 3), 2026-12-15

Question: is a "roots on a curve" mechanism known that would bound the DH-C sums (many equal-order roots on λ²+τ(ζ)λ+1=0 over μ_q, with ν ≈ q/d)?

Findings:
- **Kapustin–Radamovich, arXiv:2601.00511.** Infinite systems on Z^d only; finite systems are explicitly excluded as quasiperiodic. Results:
  - ergodic ⇔ mixing ⇔ r-mixing;
  - mixing ⇔ det(L^n−1) ≠ 0 for all n;
  - weak diffusivity ⇔ no solitons (L^n q = u^k q);
  - corrects Gütschow et al. Prop III.2 (counterexample x_{n−1}+x_{n+1}, where L^{2^m} is short).

  Relevance: their solitons correspond to our chains/gliders, and their 2^m-shortness corresponds to our Thue–Morse / 2-adic pumping. There is no ETH and no finite-ring content, so our odd-ring and 2^a-ring results do not overlap them. Gopalakrishnan–Zakirov (1802.07729) explicitly flag Clifford-QCA ETH as unaddressed.
- **Cat-map QUE line.** Kurlberg–Rudnick 2001 → Bourgain (Mordell revisited, JAMS 2005) → Ostafe–Shparlinski–Voloch (IMRN 2022, matrix-power equations, Kloosterman over small subgroups) → Kurlberg–Ostafe–Rudnick–Shparlinski (CMP 2025, Sp(2g), tensor products) → Bhakta–Shparlinski (prime powers, explicit N).
  - Every result there is for **almost all N** (or explicit prime-power N), not for all N.
  - All of them are in characteristic 0 residue rings.
  - The tensor-product/CRT structure in KORS is exactly our coset separability.
  - Nothing there controls ν ≍ field size / log roots simultaneously.
- **Diffie–Hellman triples.** Canetti–Friedlander–Shparlinski (JLMS 1999) and Banks–Friedlander–Konyagin–Shparlinski (2006) bound sums over (g^x, g^y, g^{xy}), the bilinear case. DH-C is the multilinear analogue on a curve, and is not covered.

Verdict: no known mechanism proves DH-C. The literature's own escape route is "almost all moduli". That matches our completion theorem (few cosets ⇒ done) and suggests the natural unconditional statement: **strong ETH for all odd q outside a density-zero set.** This is reachable with Bourgain/KORS-type averaging over q, and should be the next target if DH-C itself stays out of reach. People to ask: Shparlinski, Ostafe, Kurlberg (cat-map/exponential sums); Kapustin (Clifford QCA side).

## Attack on the residue: bounded-index Mordell route + GRH density-one theorem (2026-12-15)

**Reformulation.** Take q prime, d = ord_q(2), and index e = (q−1)/d. Inside one torus, every component root λ_C has the same order P_T, which divides 2^d−1 (split) or 2^d+1 (non-split). Fix a generator g with λ_C = g^{t_C}. The momentum-free correlation sum is then

  F(k) = Σ_{x∈⟨g⟩} ψ( Σ_{C=1}^{ν} Tr(α_C(k) x^{t_C}) ),  with ν = e.

This is a **sparse (Mordell-type) sum over a full torus with ν terms**. In this form, DH-C is exactly "Mordell with ν ≍ q/d terms and arbitrary exponents". The discrete logs t_C play the role of the DH exponents.

**Why the existing route failed, and the fix.** arXiv:2007.15482 needs pairwise-coprime orders, and those are equal here. Bourgain's Mordell theorem (JAMS 2005; CRAS 2004) does not need coprime orders. It only needs gcd(t_C, ·) and gcd(t_C − t_{C'}, ·) ≤ (size)^{1−ε}, with r = ν fixed. Its arbitrary-field version is Bourgain, "On exponential sums in finite fields" (2010; Bourgain–Chang for one term). For fixed characteristic it gives a saving δ' ≥ (cδ/r)^{Cr}, after excluding concentration on subfields via Bourgain–Chang-type gcd conditions relative to every subfield F_{2^{d'}}, d' | d.

**Resonances = chains.** The gcd conditions can fail in two ways:
- t_C ≡ t_{C'} modulo a large divisor;
- x^{t_C} is trapped in a subfield coset.

Either failure means two components (or one component and the subfield Frobenius) are locked together on a large subgroup of times. That is a static isotropic invariant, which is the odd-ring chain / Kelmer isotropic subspace, so the class is non-thermal. The open part is then only the dichotomy statement itself, now with an explicit test.

**Hoffman step.** Write S = c⁻¹(1), with |S| ≍ P/2. The eigenvalues of G_P are F(k). So ϑ/P ≤ (−λ_min)/(|S|−λ_min) ≲ max_{k≠0}|F(k)|/P. Any power saving gives ϑ/P → 0, and hence strong ETH for every eigenbasis.

**Theorem B (bounded/slow index; proof status below).** For prime q with d = ord_q(2) → ∞ and
  e = (q−1)/d ≤ c·log d / log log d,
the following holds for every TI Clifford QCA on the q-ring. Either some pair of components resonates in the sense above (a chain, non-thermal), or max_{k≠0}|F(k)| ≤ P·2^{−δ'd} with δ' = (c/e)^{Ce}, and ‖Ō‖² ≲ 2^{−δ'd} → 0. That is, strong ETH holds for every eigenbasis.
(The bound e ≤ c log d/log log d is exactly where (c/e)^{Ce}·d → ∞.)

**Corollary C (GRH).** Under GRH, the primes with ind_p(2) = k have an explicit density D_k with Σ_k D_k = 1 (Hooley; Wagstaff/Murata index distribution). Hence the density of primes with index > K is o(1) as K → ∞. Take K = c log d/log log d → ∞. Then for a **density-one set of prime ring sizes q**, every TI Clifford QCA is either non-thermal via a chain or satisfies strong ETH in every eigenbasis. GRH is the input the user has said to assume (Alpöge).

**What is now genuinely left:**
1. **Verify the char-2 sparse-Mordell statement.** Bourgain 2010 states multilinear sums Σ ψ(x_1⋯x_r) over A_i ⊂ F_q for arbitrary q. The Mordell corollary has to be run through for F_{2^d}, d composite, with the subfield gcd conditions made explicit. This is routine but has to be written out, including the uniform r-dependence (c/r)^{Cr}.
2. **The DH-C range proper:** primes with index ≫ log d/log log d. Under GRH these form a density-zero set. Here ν is too large for any known Mordell-type bound. This is now a clean, standalone number-theory problem (Mordell with growing number of terms in char 2).
3. **Composite q.** The divisor levels δ | q give tori whose orders 2^{2 ord_δ(2)}−1 share factors. The CRT separation across levels is the 2007.15482 base case when the gcds are small. Equal-order collisions across levels need the same Mordell treatment. An almost-all statement for composites also needs a Kurlberg–Pomerance-type input on ord_q(2) and the index; the right input is still to be identified.

## Step 1 audit (char-2 Mordell) + unconditional single-coset upgrade (2026-12-15)

**Correction to Theorem B's "routine" label.** Bourgain, "On exponential sums in finite fields" (2010), proves only multilinear sums Σψ(x_1⋯x_r) over product sets. It has no sparse-polynomial/Mordell statement and no subgroup statement. A Mordell sum with ν ≥ 2 exponents is **not** a multilinear sum of that type. So Theorem B for e ≥ 2 rests on an input the literature does not state:

**Lemma M_ν (needed).** Let Q = 2^{2d} and R = F_Q^ν, with λ = (λ_C) ∈ R^* of order P ≥ Q^δ. Suppose the orbit H = ⟨λ⟩ meets every proper subring coset of R (Frobenius-twisted diagonals × subfields) in at most |H|^{1−β} points. Then max_{α≠0} |Σ_{x∈H} ψ(Tr⟨α,x⟩)| ≤ Q^{−ε(ν,δ,β)}·P.

Nearest known results:
- Bourgain, "Exponential sum estimates in finite commutative rings and applications", J. Anal. Math. 101 (2007). This covers additive characters over multiplicative subgroups of finite commutative rings, and R is one. Its exact hypothesis could not be retrieved here and must be checked against the subring-coset condition above.
- arXiv:1606.03495, Thm 1.1. This is the prime-field orbit version: |O ∩ P| ≤ |O|^{1−β} for every hyperplane P gives a saving p^{−ε(d,δ,β)}. It is the exact template, but only for F_p.

If Bourgain 2007 covers R = F_Q^ν with these hypotheses, Theorem B and Corollary C hold as stated.
- **Resonance = chain** is unchanged: the subring-coset hypothesis fails exactly at the twisted-diagonal / subfield locks.

**Unconditional now: the single-coset case e = 1** (q prime, 2 primitive mod q). This uses only Bourgain–Chang (CRAS 2006, Gauss sums in arbitrary finite fields).
- Here ν = 1 and F(k) = Σ_{x∈⟨λ⟩} ψ(Tr(αx)).
- Bourgain–Chang gives a saving Q^{−ε} as soon as P ≥ Q^δ, provided ⟨λ⟩ is not concentrated on a proper subfield.
- Subfield trapping, λ ∈ F_{2^{2d'}}, d' | d proper, means λ(ζ) = λ(ζ^{2^{2d'}}). This is a static Galois symmetry of the curve root. The reflection-symmetric case (λ a function of ζ+ζ⁻¹) is the model instance, and it was settled separately (c_q = c_∞).

**Theorem B₁ (unconditional).** For q prime with 2 primitive mod q, every TI Clifford QCA with orbit order P ≥ 2^{δq} satisfies one of the following:
- it is subfield-trapped (a static Galois symmetry, handled by the reflection-type analysis);
- it has strong ETH in every eigenbasis, with ‖Ō‖² ≲ 2^{−ε(δ)q}.

This replaces the completion theorem's requirement P ≫ q·2^{(q+1)/2}, i.e. P ≳ (field)^{1/4}, with any power P ≥ (field)^δ.

**Still open for e = 1: short orbits.** P = 2^{o(q)} but P → ∞. Below the Bourgain–Glibichuk–Konyagin range there is no exponential-sum bound for subgroups of size Q^{o(1)} in any field. This is a known hard regime (sub-polynomial subgroups). For our problem it needs either a structural argument (short λ-orders force low-degree relations on the curve, hence chains) or a direct ϑ certificate.

## Short-orbit rigidity theorem (e = 1), via a square-root-bound argument (2026-12-15)

**Setting.** q is prime, 2 is primitive mod q, and D is the range of the trace polynomial τ(Z) ∈ F_2[Z^±] (support in [−D, D]). Fix ζ ∈ μ_q primitive. Let λ = λ(ζ) be a root of λ² + τ(ζ)λ + 1 = 0, of order P. Split λ = ζ^a·μ, where μ has order P' prime to q. Then μ ∈ F_2(λ) ⊆ F_{2^{2(q−1)}}. Put f = ord_{P'}(2), so that f | 2(q−1), and G = gcd(f, q−1) ∈ {f, f/2}.

**Theorem S.** Assume
- (2D+3)^G < q, and
- the odd-like condition τ(1) ≠ μ + μ^{−1}.

Then τ(Z) ≡ μZ^a + μ^{−1}Z^{−a} identically. Because τ has F_2 coefficients, exactly one of the following holds:
- a ≢ 0. Then μ = 1 and τ = Z^{a'} + Z^{−a'} with |a'| ≤ D, so λ = Z^{a'}: a **glider** (chain, non-thermal).
- a ≡ 0. Then τ is constant, τ ∈ {0, 1}: a **periodic** class (unipotent, or of order 3).

**Proof.**
1. Let g(Z) = τ(Z) + μZ^a + μ^{−1}Z^{−a} ∈ F_{2^f}[Z]/(Z^q − 1). Its weight is w ≤ 2D + 3, and g(ζ) = 0 because τ = λ + λ^{−1}.
2. Frobenius^f fixes the coefficients, so g vanishes on ζ^K with K = ⟨2^f⟩ ≤ (Z/q)^×. This K has index G.
3. Pick coset representatives v_1, …, v_G of (Z/q)^×/K and set Π(Z) = ∏_i g(Z^{v_i}). Then Π vanishes at every ζ^k with k ≠ 0, and weight(Π) ≤ w^G.
4. In F_{2^f}[Z]/(Z^q − 1), an element that vanishes on μ_q \ {1} equals Π(1)·(1 + Z + … + Z^{q−1}), because q is odd. Since Π(1) = g(1)^G ≠ 0 (odd-like), weight(Π) = q. This contradicts w^G < q.
5. So g ≡ 0 mod Z^q − 1. For q > 2D + 1 there is no wraparound, so comparing coefficients gives the stated identity. ∎

This is the classical square-root-bound argument for quadratic-residue codes (G = 2), generalised to index G. The G = 1 case is the F_2 uncertainty principle F_2[Z]/(Z^q − 1) ≅ F_2 × F_{2^{q−1}}.

**Consequence.** Since P' ≤ 2^f − 1 ≤ 2^{2G} − 1, every orbit of length P ≤ q·q^{c/log(2D+3)} (polynomially short) is a glider, periodic, or even-like. Combined with Theorem B₁ (P ≥ 2^{δq}, via Bourgain–Chang), the **e = 1 classification** now has three remaining holes:
1. **The even-like locus τ(1) = μ + μ^{−1}.** This is a codimension-one coincidence: at zero momentum, λ(1) equals the twist μ. The standard even-like QR trick (pair with g(Z^{−1}) when −1 ∉ K) should extend the argument; still to be done.
2. **The middle range** q^{1+c/log D} < P < 2^{δq}. Here G grows like log P, so the bound w^G < q fails. This range needs either a sharper minimum-distance bound for index-G cyclotomic codes of length q over F_{2^f}, or sum-product bounds for sub-polynomial subgroups.
3. Subfield-trapped classes. These are static Galois symmetries, handled in the reflection-type analysis.

## Even-like locus closed; middle range pushed to G ≲ q^{1/4} (2026-12-15)

**Even-like locus is trivial.** Suppose τ(1) = μ + μ^{−1}. Since τ(1) ∈ F_2, the root λ(1) of λ² + τ(1)λ + 1 lies in F_4. Even-like then means μ = λ(1)^{±1} ∈ F_4, so f ≤ 2 and G ≤ 2.
- **G = 1 (μ = 1).** g vanishes on all of μ_q, including 1, so g ≡ 0 mod Z^q − 1 directly.
- **G = 2 (μ a primitive cube root).** Here K = ⟨4⟩ is the group of squares. g lies in the even-like quadratic-residue code Q̄ of length q over F_4; 4 is always a QR, so this code is defined. Gleason–Prange gives PSL₂(q) acting on the extended QR code, and this action is transitive on coordinates. So a minimum-weight even-like word can be moved to an odd-like word of weight w − 1. Hence w ≥ d_odd + 1 > √q. For q > (2D+3)², g ≡ 0. Because τ has F_2 coefficients and μ ∉ F_2, this forces a ≡ 0 and τ ≡ 1, a periodic order-3 class.

So **Theorem S holds without the odd-like hypothesis.**

**Middle range: Gauss-period rigidity (Theorem S').** Keep the e = 1 setting, with g(ζ) = 0, i.e. τ(ζ) = μζ^a + μ^{−1}ζ^{−a} in F_2(ζ, μ).
1. **Descent of μ.** Apply σ^{q−1}. It fixes F_2(ζ) = F_{2^{q−1}} and sends μ to ν = μ^{2^{q−1}}. Then (ν + μ)ζ^a = (ν + μ)(νμ)^{−1}ζ^{−a}, which leaves two cases:
   - ν = μ. Then μ ∈ F_{2^f} ∩ F_{2^{q−1}} = F_{2^G}.
   - νμ = ζ^{−2a}. Orders are coprime, so a ≡ 0 and τ(ζ) = θ := μ + μ^{−1} ∈ F_{2^G}.
2. **Lift to F_2.** Elements of F_{2^G} ⊂ F_2[Z]/Φ_q are traces Tr_{F_{2^{q−1}}/F_{2^G}}(Y(ζ)) = (Σ_{k∈K} Y(Z^k))(ζ), with K = ⟨2^G⟩. So μ = E(ζ) and μ^{−1} = E'(ζ), where E and E' are F_2-combinations of 1 and the Gauss periods η_C = Σ_{k∈C} Z^k over the cosets C of K. Then
   H(Z) := τ(Z) + Z^a E(Z) + Z^{−a} E'(Z) ∈ F_2[Z]/(Z^q − 1)
   vanishes at every σ^j(ζ), that is, on all of μ_q \ {1}. So H ≡ c·J, where J is the all-ones vector, and
   **τ ≡ Z^a E + Z^{−a} E' + cJ (mod Z^q − 1), with weight(τ) ≤ 2D + 1.**
3. **Additive vs. multiplicative structure.** Let S and S' be the coset-unions supporting E and E' (each up to one constant term).
   - **Case a ≢ 0.** The weight of the right-hand side is |(S + 2a) Δ S'| ± O(1), or q minus that. Expand the indicator of a coset-union in the G multiplicative characters trivial on K. The coefficients satisfy Σ|ĉ_χ|² ≤ 1, so Σ|ĉ_χ| ≤ √G. Jacobi sums are bounded by √q, which gives
     |(S + t) ∩ S'| = |S||S'|/q + O(G√q), for t ≠ 0.
     So if S is a proper nonempty union of cosets (|K| ≤ |S| ≤ q − 1 − |K|), the weight is at least |K| − O(G√q). This exceeds 2D + 3 once (q−1)/G ≫ G√q, i.e. **G ≤ c·q^{1/4}**. Otherwise S is empty or everything, so μ ∈ F_2 and μ = 1, giving a glider τ = Z^{a'} + Z^{−a'}.
   - **Case a ≡ 0.** The weight is |S Δ S'|, a multiple of |K|, or its complement. So S = S' (μ = μ^{−1}, μ = 1) or τ is constant. The class is periodic.

**Theorem S'.** Let q be prime with 2 primitive mod q, and let q be large in terms of D. Let G be as above. If G ≤ c·q^{1/4}, the class is a glider or periodic. Since μ ∈ F_{2^G}, the twist order satisfies P' < 2^G, so **every orbit of length P ≤ q·2^{c q^{1/4}} is a glider or periodic.** This improves the earlier polynomial range (q^{1+c/log D}).

**Remaining e = 1 gap:** q·2^{c q^{1/4}} < P < 2^{δq} (Bourgain–Chang takes over above). The loss comes from the Jacobi-sum error G√q. To close it we need additive-shift correlations of unions of cosets of a subgroup of size (q−1)/G ≤ q^{3/4}. That is the BGK / Heath-Brown–Konyagin small-subgroup regime in F_q (q prime!), where power-saving bounds for |(S+t) ∩ S'| are known for subgroups of any size q^ε. This is the next step.

## Theorem S'': almost-period bootstrap pushes rigidity to G ≤ q^{1−ε} (2026-12-15)

From Theorem S' step 2 we have τ ≡ Z^a E + Z^{−a} E' + cJ. Let T := (S + 2a) Δ S'' be the error set, where S'' ∈ {S', complement of S'}; S'' is K-invariant, with 0 ∉ K-action issues absorbed. Then |T| ≤ m := 2D + 5, the constant terms of E and E' included.

1. **K-averaging.** S and S'' are K-invariant. Multiplying the relation S + 2a ≈ S'' by k ∈ K gives S + 2ak ≈ S''. Hence |S Δ (S + u)| ≤ 2m for every u ∈ U := 2a(K − 1).
2. **Triangle inequality.** |S Δ (S + u_1 + … + u_r)| ≤ 2rm. So every element of the r-fold sumset rU = 2a(rK − r) is a 2rm-almost period of S.
3. **Covering.** Bourgain–Glibichuk–Konyagin: for |K| ≥ q^ε (K ≤ F_q^×, q prime) there is r = r(ε) with rK = F_q. Here a ≢ 0. If a ≡ 0 the class is periodic by S'. So rU = Z_q.
4. **Averaging identity.** Σ_{u∈Z_q} |S Δ (S + u)| = 2|S|(q − |S|). Hence min(|S|, q − |S|) ≤ 4r(ε)m.
5. **Contradiction.** If S is a proper nonempty union of K-cosets, min(|S|, q − |S|) ≥ |K| ≥ q^ε > 4r(ε)(2D + 5) for q ≥ q_0(ε, D). So S is empty or everything, μ = 1, and the class is a **glider**.

**Theorem S''.** For each ε > 0 and q ≥ q_0(ε, D) prime with 2 primitive: if G = ord_{P'}(2) ≤ q^{1−ε}, the class is a glider or periodic. Recall f = G after descent, so μ ∈ F_{2^G}. The quantitative input is the BGK covering number r(ε) ≤ exp(C/ε^C). So this holds uniformly for ε ≥ C'(log log q / log q)^{c}, i.e. **|K| ≥ exp(C(log q)^{1−c})**.

**e = 1 status.** The remaining classes satisfy all of:
- **(i)** |K| = (q−1)/ord_{P'}(2) = q^{o(1)}, i.e. the twist μ generates essentially all of F_{2^{q−1}};
- **(ii)** P = 2^{o(q)}, below the Bourgain–Chang range;
- not a glider, not periodic, not subfield-trapped.

In this range the coset structure carries no information: for K trivial, μ = λζ^{−a} is unconstrained. What remains is a question about an element λ(ζ), algebraic of degree 2 over F_2(ζ), having multiplicative order 2^{o(q)} while generating a field of degree about q.

Lower bounds on the orders of such elements exist in the literature on "elements of high order" (Gao; Voloch, points on curves; Popovych, F_2[x]/Φ_q) and **rule out the bottom of this window** for non-coset curves. The exact exponent still has to be pinned against Voloch's theorem.

What is left after that is the window exp(c·(lower bound)) < P < 2^{δq}. This window needs exponential sums over subgroups of size Q^{o(1)} in F_Q, which is a genuine frontier (sub-BGK range).

## Bottom of the e = 1 window: Voloch's order bound (2026-12-15)

**Source.** Voloch, "On the order of points on curves over finite fields", Integers 7 (2007) A49.

**Statement.** Let F ∈ F_q[x, y] be absolutely irreducible with F(x, 0) not a monomial, and let F(a, b) = 0 with d = [F_q(a) : F_q] and ord(a) = r < d^{2−ε}. Then ord(b) ≥ exp(δ(log d)²). The statement allows any characteristic, including p = 2.
For the rational-function case y = R(x), with R not a monomial, the bound improves to ord(b) ≥ exp(d^δ).

**Application.** Take a = ζ, so r = q and d = q − 1, which satisfies r < d^{2−ε}. Take b = λ and F = y² + τ(x)y + 1.
- **The hypothesis that fails.** F(x, 0) = 1 is a monomial, so the theorem does not apply as stated.
- **What the hypothesis is for.** In Voloch's proof it is used only for Lemma 3: the pulled-back functions y_n (b on K(x^{1/n})) must be multiplicatively independent.
- **Replacement argument for our curve.**
  - Put u = λ/τ. Then u² + u = 1/τ², and 1/τ² ≡ 1/τ mod ℘. So y_n generates the Artin–Schreier extension with class [1/τ(t^{N/n})].
  - Suppose these classes, for n ∈ J, are F_2-independent modulo ℘(F̄_2(t)). Then the y_n generate a (Z/2)^J extension.
  - Take a multiplicative relation Π y_n^{e_n} ∈ F̄(t)^×. Apply the automorphism that sends y_{n_0} to 1/y_{n_0} and fixes the others. Comparing the two sides gives y_{n_0}^{2e_{n_0}} ∈ F̄^×, so λ is constant and τ is constant, which is the periodic case.
  - If F is reducible, λ ∈ F̄(x) is a unit supported at 0 and ∞, i.e. λ = cx^a. That is a glider.
- **What remains to verify.** The AS classes are distinguished by their reduced pole parts at the zeros of τ(t^{N/n}). The n ∈ J need private poles. Voloch's coset construction picks n with distinct valuations at the relevant places, so this is a bookkeeping check and not a new idea. Note that in characteristic 2 one cannot use "β not a root of unity"; one has to use pole-order/ramification bookkeeping instead.

**Corollary (modulo the AS-independence check).** For q prime with 2 primitive, every class that is not a glider and not periodic has λ-order P ≥ exp(δ(log q)²). Superpolynomial short orbits are therefore impossible. This complements Theorem S'', which handles any P with ord_{P'}(2) ≤ q^{1−ε}.

**The e = 1 open window is now:**
- exp(δ(log q)²) < P < 2^{δq};
- ord_{P'}(2) ≥ q^{1−ε} (twist generates almost the whole field);
- not subfield-trapped.

The gap between Voloch's exp((log d)²) and Poonen's conjectured |F|^c is a well-known open problem ("elements of high order"; Poonen's conjecture). If Poonen's conjecture held for our curve, the window would close entirely: P ≥ 2^{cq}, and Bourgain–Chang then applies.

So **e = 1 strong ETH reduces exactly to Poonen's conjecture for the curves y² + τ(x)y + 1 = 0 at q-torsion points**. That is a known, named open problem, and the reduction is a clean place to stop for the single-coset case.

## Theorem V (self-contained Voloch-type bound for our curve) — AS bookkeeping done (2026-12-15)

**Setting.** q is prime and 2 is primitive mod q, so d = q − 1. The trace polynomial τ ∈ F_2[x^±] is nonconstant, and F = y² + τ(x)y + 1 is absolutely irreducible (equivalently, the class is not a glider). Let λ be a root at x = ζ, and let P = ord(λ).

**Theorem V.** P ≥ exp(δ(log q)²) for some δ = δ(D) > 0.

**Proof.**
1. **Frobenius reindexing.** For n coprime to q, 2 primitive gives ζ^n = ζ^{2^{j(n)}}. So λ^{2^{j(n)}} is a root of the equation at x = ζ^n. Take J to be the set of odd primes n ≤ N with n ≠ q, so |J| ≍ N/log N.
2. **Compositum.** For I ⊂ J, let X_I be the compositum over F̄_2(s) of the curves y_n + y_n^{−1} = τ(s^n), n ∈ I. Then x_0 := (s = ζ, y_n = λ^{2^{j(n)}}) is a point of X_I. Everything is defined over F_2, so the Frobenius orbit of x_0 has at least d points.
3. **Artin–Schreier independence.** u = y/τ gives u² + u = w := 1/τ, and w(s^n) ≡ the class of w(s^n). Poles of w occur only at the zeros β ∈ F̄* of τ. The extension is nontrivial (F irreducible), so some zero β_0 has a nonzero reduced odd polar part. For odd n, s ↦ s^n is étale at s^n = β_0, so the polar part transports unchanged. Suppose Σ_{n∈I}[w(s^n)] = 0 and let n* = max I. Choose s_0 with s_0^{n*} = β_0 and s_0^{n} ∉ Z(τ) for all other n ∈ I. The bad choices number ≤ 2D·Σ gcd(n, n*) = 2D(|I| − 1), which is < n* for n* > 2D|I|, because the n are distinct primes. At s_0 only the n* term has a pole, a contradiction. So the classes are F_2-independent, and Gal(X_I/F̄(s)) ⊇ (Z/2)^I acts by independent flips y_n ↦ y_n^{−1}.
4. **Multiplicative independence.** If Π y_n^{e_n} = c is constant, apply the flip at n_0: y_{n_0}^{2e_{n_0}} = 1. Then y_{n_0} is constant, so τ is constant, which is excluded.
5. **Distinct powers.** For I ≠ I', both of size T, put Φ = Π_I y_n / Π_{I'} y_n. Step 4 makes Φ nonconstant, and deg Φ ≤ 2^{2T}·Σ_n 2nD ≤ 2^{2T}·4TND. If Λ_I(x_0) = Λ_{I'}(x_0), then Φ − 1 vanishes on the Frobenius orbit of x_0, so d ≤ 2^{2T}·4TND. Take N = d^{1/2} and T = η log d with 2^{2T} ≤ d^{1/3}. This is a contradiction for large d. Hence the elements λ^{Σ_{n∈I} 2^{j(n)}}, |I| = T, are pairwise distinct, and P ≥ C(|J|, T) ≥ (d^{1/2}/log² d)^{η log d} = exp(δ(log q)²). ∎

**Remarks.**
- The bound holds for general index e too, with n restricted to ⟨2⟩ mod q. This is Voloch's coset lemma, now trivial when 2 is primitive.
- **Why not exp(d^δ).** Voloch's rational case avoids the 2^{2T} compositum degree. For a genuinely quadratic λ the factor 2^{2T} is intrinsic to this method and caps T at O(log d). Going beyond (log d)² for this curve is exactly the step toward Poonen's conjecture. This is open in general, so we do not claim it.

**e = 1 final status.** In the single-coset case, every class is one of:
- a glider;
- periodic;
- subfield-trapped (a static Galois symmetry);
- **strongly thermal in every eigenbasis** (P ≥ 2^{δq}, Theorem B₁);
- in the window **exp(δ(log q)²) ≤ P < 2^{δq}**, with ord_{P'}(2) ≥ q^{1−ε} (Theorems S'' and V).

Poonen's conjecture for y² + τy + 1 at q-torsion closes the window.

## Note on the GRH input to Corollary C (2026-12-15)

Alpöge's Lean-verified result (20 Nov 2026) covers RH and GRH for **Dirichlet L-functions**.

Corollary C uses Hooley's conditional Artin theorem: index distribution of 2 mod p, Σ_k D_k = 1. That argument needs the Riemann hypothesis for the **Dedekind zeta functions of the Kummer fields Q(ζ_k, 2^{1/k})**. These fields are non-abelian for k ≥ 3, so the Dirichlet case does not cover them.

Corollary C therefore still rests on ERH for these Kummer fields, not on the proved Dirichlet GRH.

**To check:**
- whether a Dirichlet-only route to "index of 2 is ≤ K for density 1 − o_K(1) of primes" exists. Candidates: Bombieri–Vinogradov-type averaged Artin results, or Heath-Brown's unconditional Artin work, which gives results for one of three bases and does not fix the base 2.
- whether the Qcm/CM-field ERH preprints apply. They are unverified, and Kummer fields are not CM.
**Update (same day).** OpenAI's Lean formalization of ERH for the Dedekind zeta function of **every** number field passed a verification run on 12 Dec 2026. It has not been refereed. That result covers the Kummer fields Q(ζ_k, 2^{1/k}), so Hooley's theorem applies. Corollary C is therefore conditional only on Lemma M_ν (via Theorem B), with ERH taken as an input as the user directs.

## Lemma M_ν: reduction to pairwise affine non-resonance (2026-12-15)

**Inputs.**
- **(BC) Bourgain–Chang, GAFA 16 (2006), Thm 3.2.** Let R be a finite commutative ring, |R| = q, and A ⊂ R* with |A| = q^δ. Assume:
  - (i) max_x |A ∩ (x + (R∖R*))| < q^{−κ₀}|A|;
  - (ii) max_x |A ∩ (x + S)| < q^{−κ₀}|A| for every S ⊂ R* with |S| < q^{1−κ₁} and |S+S| + |S·S| < q^{κ₀}|S|.

  Then the k-fold multilinear sums satisfy |S_k(ξ, A)| < |A|^k q^{−ε}, with k and ε depending only on κ₀.
  - The theorem is stated for R = Π Z_{q_j}. Remark 2.2 says the driving Prop 2.1 holds for any commutative ring with Fourier axioms (2a)–(2e). R = F_Q^ν with ψ(Tr⟨ξ, x⟩) satisfies them, since R is a Frobenius ring.
  - **To verify:** that the proof of Thm 3.2 uses nothing beyond Prop 2.1.
- **(T) Tao, arXiv:0806.2497, Thm 5.4.** Let R = D₁ × … × D_k with each D_j a division ring, and let |A+A|, |A·A| ≤ K|A|. Then either
  - some |π_j(A)| ≪ kK^{O(1)}, or
  - A ⊂ a·S₀ + O(K^{O(1)}) for a finite subring S₀ with |S₀| ≪ K^{O(1)}|A|.

**Application.** Take A = H = ⟨λ⟩ ⊂ (F_Q^×)^ν, a group, so S_k(ξ, H) = |H|^{k−1}·Σ_{x∈H} ψ(ξx). Note q = Q^ν. Every λ_C has the same order P (one torus).
- **(i)** x + nonunits = ∪_i {y_i = x_i}. The count is ≤ ν|H|/P·|π|. This holds as soon as P ≥ νQ^{νκ₀}.
- **(ii) via (T).**
  - Case "small projection": |H ∩ (x+S)| ≤ |π_j S|·|H|/P ≤ νK^{O(1)}|H|/P, which is fine for P ≥ Q^{Cνκ₀}.
  - Case "near a dilated subring": S₀ ⊂ F_Q^ν is a product, over a partition of the coordinates, of Frobenius-twisted diagonals over subfields (plus zero blocks). If S₀ is proper and |S₀| < q^{1−κ₁+O(κ₀)}, then either a block has |B| ≥ 2, or a coordinate is restricted to a proper subfield.

  Concentration therefore reduces to two conditions:
  - **(SF) subfield, one coordinate:** #{n : λ_i^n ∈ y + aF_{2^e}}, e | 2d proper, is ≤ P·Q^{−c}. This is Bourgain–Chang single-subgroup territory and is excluded by the "not subfield-trapped" hypothesis already in use.
  - **(AN) pairwise affine non-resonance:** for all i ≠ j, s, c ≠ 0, y,
    N_{ij}(s, c, y) := #{n mod P : λ_j^n = c·λ_i^{2^s n} + y} ≤ P·Q^{−c'}.
    - **y = 0:** N ≤ P/ord(λ_j λ_i^{−2^s}). So (AN₀) is equivalent to: the twisted ratio has order ≥ Q^{c'}. Failure is a chain up to a small-order twist (exact resonance = chain).
    - **y ≠ 0:** these are points of the rank-one orbit ⟨(λ_j, λ_i^{2^s})⟩ on an affine line in F_Q². Over F_p this is Heath-Brown–Konyagin / Garcia–Voloch (≤ P^{2/3}). **In characteristic 2 (Q = 2^{2d}, fixed p) no such bound is available**, because Stepanov's method needs p large. This is the one genuinely missing input. Frobenius only permutes solutions within orbits of size ≤ 2d when c, y ∈ F_2, so it does not obviously create large solution sets. But a proof is needed.

**Theorem M (conditional on AN_{y≠0} and the BC-ring extension).** For bounded ν, an orbit H with P ≥ Q^{δ} that is not subfield-trapped, not resonant (AN₀), and affinely non-resonant satisfies Lemma M_ν. That gives Theorem B for bounded index and, with ERH, Corollary C.

**Gains.**
- The ν-term problem now reduces to **pairwise (two-coordinate) conditions**, independent of ν.
- The only unproved analytic input is a characteristic-2 "subgroup points on a line in F_Q²" bound.
- Uniformity in ν is still limited by ε(κ₀) with κ₀ < δ/(20ν), so it gives bounded ν, not DH-C.

**Next.** Prove AN_{y≠0} in characteristic 2. Write u = λ_j^n and v = λ_i^{2^s n}. The orbit ⟨(λ_j, μ)⟩ meets the line u + cv = y. The plan:
- Pull the line back by the orbit's own Frobenius-twisted structure.
- Apply Bourgain–Chang to the single subgroup ⟨λ_j λ_i^{−2^s}⟩, which has large order by AN₀, through an additive-energy / Fourier count:
  N ≤ P/Q + (1/Q)Σ_{ξ≠0}|Ŝ₂(ξ)|.
- The danger is circularity: the Fourier count needs the ν = 2 sum. The second-moment trick Σ_y N(c, y)² = #{(n, m) : ...} reduces this to a single-subgroup sum for the ratio, which looks promising.

### AN_{y≠0} follows from AN₀ (second-moment trick) — no Stepanov needed

Set μ = λ_i^{2^s} and ρ = λ_j/μ, with R = ord(ρ). Then

  Σ_y N(c, y)² = #{(n, m) : λ_j^n − λ_j^m = c(μ^n − μ^m)}.

Write m = n + t.
- **t = 0** contributes P.
- **t ≠ 0.** Then λ_j^t ≠ 1 (λ_j has order exactly P), and the equation becomes ρ^n = c(μ^t − 1)/(λ_j^t − 1). Each value of ρ^n occurs for exactly P/R values of n mod P.

So Σ_y N² ≤ P + P²/R, and hence

  **max_y N(c, y) ≤ √P + P/√R.**

With P ≥ Q^δ and R ≥ Q^{c'} (AN₀), this gives N ≤ P·Q^{−min(δ/2, c'/2)}. ∎

**Lemma M_ν (bounded ν) now holds** under three conditions:
- **(a)** P ≥ Q^δ;
- **(b)** no coordinate is subfield-trapped;
- **(c) multiplicative non-resonance:** ord(λ_j·λ_i^{−2^s}) ≥ Q^{c'} for all i ≠ j and all s.

The proof uses the BC ring theorem (only the Remark 2.2 extension remains to be checked) together with Tao's Thm 5.4.

Failure of (c):
- With ratio order 1, this is exact resonance, i.e. a **chain**.
- With small order R > 1, it is a chain of the power map U^R, a "near-chain". These are non-generic, but they still have to be classified. Rigidity arguments in the spirit of S''/V should apply, because the relation λ(ζ^{a_j})^R = λ(ζ^{a_i})^{2^s R} is an equation between curve values at Galois-related points.

**Consequence.** Theorem B (bounded index) and Corollary C (density-one prime rings, via ERH/Hooley) now rest only on:
1. a routine check that BC Thm 3.2 runs for F_Q^ν;
2. classifying near-chains.

## Near-chains classified: merging lemma and sharp 1/R law (2026-12-15)

**Merging lemma.** Suppose ρ = λ_j·λ_i^{−2^s} has order R ≤ Q^{c'}. Split n by its residue r mod R.
- On a class n ≡ r we have λ_j^n = ρ^r·(λ_i^n)^{2^s}.
- So Tr(β λ_j^n) = Tr(γ_r λ_i^n), where γ_r := (βρ^r)^{2^{−s}}.
- Coordinate j merges into coordinate i with coefficient α + γ_r, and the sum runs over the coset λ_i^r·⟨λ_i^R⟩ of size P/R.

For fixed ξ the γ_r are pairwise distinct, because the ρ^r are. So **at most one class r has α + γ_r = 0**.
- That one class contributes at most P/R, with no cancellation.
- Every other class is a single-coordinate (or, recursively, (ν−1)-coordinate) sum over a subgroup of size P/R ≥ Q^{δ−c'}. Bourgain–Chang / M_{ν−1} saves Q^{−ε} on each of these.

Merge all resonant pairs at once, using L = lcm of the ratio orders. Choose c' ≤ δ/(2ν) so that L ≤ Q^{δ/2} and the classes still have size ≥ Q^{δ/2}. This gives

  **max_{ξ≠0} |F(ξ)|/P ≤ max_{resonant ρ} 1/ord(ρ) + Q^{−ε}.**

The bound is sharp. Choose ξ so that the coefficients of one class cancel. That class then contributes coherently ≍ P/R, so ‖Ō‖² ≳ 1/R_min.

**Theorem B' (bounded index e, dichotomy).** Setting:
- q prime, index e ≤ E fixed;
- orbit P ≥ Q^δ, no subfield trap;
- the BC ring extension holds.

Define R_min = min over i ≠ j and s of ord(λ(ζ^{a_j})·λ(ζ^{a_i})^{−2^s}). Then

  ‖Ō‖² ≍ 1/R_min + O(Q^{−ε}).

So **strong ETH holds iff R_min → ∞**. Equivalently, strong ETH fails iff some bounded power U^R has a chain: an exact twisted resonance λ(ζ^{a_j})^R = λ(ζ^{a_i})^{2^s R}.

**Identically-true resonances.** If λ(Z) = c·λ(Z^u) holds as functions, with u = a_i 2^s / a_j ∉ ⟨2⟩, then τ(Z) = τ(Z^u) on μ_q. The support of τ lies in [−D, D], and q ≫ D. So the support must be closed under k ↦ uk mod q. This forces u ≡ −1, i.e. the **reflection-symmetric class** (settled earlier: c_q = c_∞), or τ constant (**periodic**). Every other bounded-R resonance is a coincidence at the specific prime q. These are rare by the Voloch-type argument of Theorem V, applied to Λ = λ(Z)/λ(Z^u) on the fibre product. That argument excludes R ≤ exp(δ(log q)²) for non-identical relations once the AS-independence for the degree-4 cover is checked; it is the same bookkeeping as before.

**Status of Theorem B / Corollary C.** For bounded index, the classification reads: thermal ⇔ no bounded-power chain. Strong ETH holds whenever the prime is generic in the sense of Theorem V. The inputs are:
- the routine BC Thm 3.2 extension to F_Q^ν;
- the orbit-size hypothesis P ≥ Q^δ. For e ≥ 2 this is the same Poonen-gap issue as for e = 1: Theorem V gives P ≥ exp(δ(log q)²) unconditionally.

## Remaining pieces: two closed, two isolated (2026-12-15)

**(1) BC Thm 3.2 for F_Q^ν — closed.**
- Thm 3.2 is the unnormalised restatement of Thm 3.1 (|A|^{−k}S_k = μ̂_k).
- The proof of Thm 3.1 uses three ingredients:
  - Fact 3.1.1 (Hölder);
  - Prop 2.1, whose proof goes through BSG′ in the appendix;
  - the ring identity y(R∖R*) = R∖R*.
- It does not use CRT or the divisor structure; those enter only in their §4.
- The authors state that §§2–3 generalise verbatim to finite commutative rings with unit carrying a **canonical** additive character, i.e. one where y ↦ e(·y) is an isomorphism R → R̂.
- On R = F_Q^ν the character e(x) = ψ(Tr Σx_i) is canonical, because the trace form is nondegenerate.
- Lemma M_ν therefore holds under hypotheses (a)–(c), and **Theorem B' is unconditional apart from the orbit-size hypothesis P ≥ Q^δ.**

**(2) AS independence for the fibre product (near-chain coincidences) — closed.**
- Let Λ = λ(Z)/λ(Z^u), with u ≡ a_i 2^s/a_j ∉ ⟨2⟩. Take the least positive representative of the coset u⟨2⟩. For bounded index e, Burgess (characters of order | e) gives u ≪ q^{1/4+ε}.
- Run the Theorem V argument with y1_n, y2_n roots at s^n and s^{un}. Take n prime in (u, N], with N = q^{1/2}.
- **Private poles.** Bad choices of s₀ number ≤ 2D·2T < n₀, because gcd(um, n₀) = 1 for primes m ≠ n₀ that do not divide u.
- **Flip.** If [w(s^{n₀})] and [w(s^{un₀})] are independent modulo the others, flipping y1 alone forces τ to be constant. If they are dependent, the joint flip y1, y2 ↦ inverses sends Λ ↦ Λ^{−1}. Then Λ_{n₀}² is constant, which is the identically-true resonance λ(Z) = cλ(Z^u). That case was classified earlier: reflection or periodic.
- **Degree count.** 2^{2T}·4T·N·u·D ≤ q^{3/4+ε}·2^{2T} < d for T = η log q.
- **Conclusion.** Every non-identical twisted resonance has R ≥ exp(δ(log q)²).

**Theorem B'' (bounded index e, q prime).** Assume the class is not reflection-symmetric, not periodic, not subfield-trapped, and has orbit P ≥ Q^δ. Then
  ‖Ō‖² ≲ exp(−δ(log q)²) + Q^{−ε},
i.e. **strong ETH in every eigenbasis**. The hypothesis P ≥ Q^δ is the only conditional input, and it is the Poonen gap (unconditionally P ≥ exp(δ(log q)²) by Theorem V).

**(3) Poonen gap — isolated.** For e = 1 and bounded e alike, strong ETH for every non-exceptional class follows from Poonen's conjecture for y² + τ(x)y + 1 = 0 at q-torsion points. This is a named open problem, and we do not attack it further here.

**(4) Composite q — structure.**
- F_2[Z]/(Z^q − 1) = Π_{δ|q} Π_{cosets} F_{2^{ord_δ(2)}}.
- The total number of components is ν(q) = Σ_{δ|q} φ(δ)/ord_δ(2).
- Within a torus-order class, the merging lemma and Lemma M_ν apply verbatim.
- Across different orders, CRT separation (the arXiv:2007.15482 base case) applies when gcd(P_δ, P_δ') is small.
- So **composite q with bounded ν(q) is covered by Theorem B''**, with the same exceptional list plus cross-level resonances, which the merging lemma also handles.
- But ν(q) ≥ τ(q) − 1 grows with the number of divisors. So for typical composite q we are in the large-ν regime, which is the DH-C regime proper.

**(5) DH-C (ν → ∞) — the true frontier.** It needs Lemma M_ν uniformly in ν ≍ q/d. Both BC's ε(κ₀), with κ₀ < δ/(20ν), and Bourgain's (δ/r)^{Cr} collapse there. No known sum-product technology controls ν ≍ field size/log terms. The pairwise reduction (AN ⇐ AN₀ by second moment) is ν-independent, so the loss is entirely in the BC multilinear step. **A ν-uniform version of BC Thm 3.1 for orbits whose coordinates are pairwise non-resonant is the precise statement to prove.**

## Attack on DH-C: three reformulations, one genuine weakening (2026-12-15)

**R1. DH-C is a small-subgroup problem in a product ring.** Write
  R = (F_2[Z]/Φ_q)[Λ]/(Λ² + τΛ + 1) ≅ F_Q^e (Q = 2^{2d}),
so that c(n) = Tr_{R/F_2}(βΛ^n). The orbit H = ⟨Λ⟩ has |H| = P ≤ Q·O(1) = |R|^{1/e+o(1)}. Every coordinate projection of H is large. DH-C asks for cancellation in Σ_{x∈H} ψ(Tr βx)χ(x) for a subgroup of relative size |R|^{1/e}, with e → ∞.
- Bourgain ("Z_q^*, q arbitrary", J. Anal. 2005) and BC need |H| ≥ |R|^δ with δ fixed. Our δ = 1/e → 0. This is the exact point of failure.
- After reduction, the obstruction is **not** pairwise: AN ⇐ AN₀ holds uniformly in ν. The failure is purely the δ = 1/e scaling inside the multilinear BSG step.

**R2. DH-C is far stronger than ETH needs: the clique criterion.** The clique lemma (ϑ/P ≤ 1/ω for a vertex-transitive G_P) gives
  **‖Ō‖² ≤ 1/ω(G_P),**
where ω is the largest set of *mutually anticommuting* Paulis in the orbit {U^n v U^{−n}}.
- An anticommuting family on N qubits has size ≤ 2N + 1. So ω ≤ 2qm + 1, and the best this route gives is ‖Ō‖² ≳ 1/q. That is plenty.
- **Weak DH-C:** ω(G_P) → ∞ along odd q. This alone implies strong ETH in every eigenbasis, at rate 1/ω.
- Random-model prediction: ω ≈ 2 log₂ P ≈ 2q. This matches the anticommuting-family ceiling, which is consistent with the numerics max|F| ≈ √(2P ln P).

**R3. What weak DH-C needs analytically.** Count k-cliques by Π_{i<j}(1 + (−1)^{c(n_j−n_i)})/2 over (n_i) ∈ Z_P^k. Expanding over edge sets E ⊆ K_k gives the sums
  Σ_{x∈H^k} ψ(Tr β Σ_{(i,j)∈E} φ(x_j/x_i)), with φ(x) = x + x^{−1}.
- **Forests E:** the sum factorises into one-point sums Σ_{y∈H} ψ(Tr βφ(y)) = (density bias of S)·P. These are harmless as long as c is not almost constant, which holds by Bounded Exceptions.
- **E containing a cycle:** the triangle gives **Σ_{x,y∈H} ψ(Tr β(φ(x) + φ(y) + φ(xy)))**. This is a Diffie–Hellman-triple sum (x, y, xy) over H × H — the structure studied by Canetti–Friedlander–Shparlinski and by Bourgain (GAFA 2005, "Diffie–Hellman distributions"). Longer cycles give multilinear DH sums.
- So **weak DH-C ⇐ a saving o(1)·P^{k−r} for cyclic DH sums of every fixed cycle rank r**, for each fixed k. This is weaker than DH-C in two ways:
  1. only o(1), not a power, is needed;
  2. k is fixed while q → ∞, so only finitely many sum shapes are needed for each target clique size.
- But these sums still range over H^k with |H| = |R|^{1/e}. The small-subgroup obstruction R1 persists. The gain is in the form of the sums and the strength of saving needed, not in the size regime.

**Honest status.** DH-C is not proved. The precise open statement is now one of the following:
- **(DH-C)** a power saving for one-point sums over H ⊂ F_Q^e, |H| = |R|^{1/e}, with pairwise non-resonant coordinates (enough for everything, including rates); or
- **(Weak DH-C)** o(1) savings for cyclic DH sums over H^k, k fixed. This suffices for strong ETH, at rate 1/ω.

**Next concrete step.** Weak DH-C for k = 3 gives ω ≥ 3 and hence only ‖Ō‖² ≤ 1/3, which proves nothing toward ETH. A **growing** k is needed, i.e. uniformity of the cyclic-sum saving in k up to k → ∞ slowly. A cheaper route to growing ω is explicit algebraic construction: anticommuting families built from Galois/Frobenius structure. For example, look for n_i with λ^{n_i} in a coset of a small subfield, where Tr β(x/y + y/x) is constant on pairs. That would bypass the analysis entirely, and it is the thing to try next.

## Weak DH-C: numerics and a Ramsey reduction (2026-12-15)

**Numerics** (code/clifford_eth/windows/oddring_clique.c, C). Setup: one qubit per site, generic three-shear QCA, local v, corner primes q = 31, 73, 89, 127 (index e = 6, 8, 8, 18).

| q   | P         | density of S | greedy ω | 2 log₂ P | largest subgroup clique |
|-----|-----------|--------------|----------|----------|-------------------------|
| 31  | 1023      | .504         | 12       | 18       | 1                       |
| 73  | 262143    | .500         | 20       | 34       | 7                       |
| 89  | 4194303   | .500         | 24       | 42       | 1                       |
| 127 | 16383     | .500         | 16       | 26       | 3                       |

- Seeds giving P = 2 or P = q are periodic classes or gliders, as expected.
- Greedy clique ≈ 0.6·(2 log₂ P), the random-graph value. So **weak DH-C (ω → ∞) holds empirically, with ω ≍ log P ≍ d.** That gives ‖Ō‖² ≲ 1/d.
- Subgroup-coset cliques are rare and small. The explicit normal-basis construction is not the mechanism.

**Ramsey reduction.** Let α(G_P) be the largest *commuting* subfamily of the orbit. Since R(k, A) ≤ A^k,
  **ω(G_P) ≥ log P / log α(G_P).**
So strong ETH (rate 1/ω) follows from **α(G_P) ≤ P^{o(1)}**: no commuting subfamily of the orbit of polynomial size.
- A chain is exactly an invariant isotropic subspace. The orbit then lies inside it, so α = P.
- The needed statement is therefore an **approximate-chain rigidity conjecture**: if the orbit {M^n v} meets some isotropic subspace in P^δ points, then M has a chain (or near-chain of bounded order).

This is a Skolem–Mahler–Lech-type statement for a cyclic orbit meeting a subspace, in characteristic 2. Derksen's char-p SML (zero sets of linear recurrences are p-automatic) governs the infinite-line version, which is consistent with the 2-adic theory. On rings the question becomes how large a "positive-density" intersection with an isotropic subspace can be without coming from invariant structure.

**Why this is a better target than DH-C.**
- It is purely algebraic: subspace incidences, not exponential sums. So the |R|^{1/e} small-subgroup barrier of R1 does not apply directly.
- It only needs a P^{o(1)} bound, not a power saving.
- Its failure mode is exactly the known non-thermal mechanism (chains).

Next: count n with M^n v ∈ U for U isotropic, using the Frobenius/Cartier structure. If M^n v ∈ U then M^{2n} v ∈ F(U), the Frobenius twist on Laurent coefficients. Combine with the Theorem S''-style K-invariance bootstrap to show that a large incidence set forces U to contain a nonzero M^s-invariant subspace for some bounded s.

## Approximate-chain rigidity: algebraic model, and why it meets the same wall (2026-12-15)

**Model.**
- Identify the Krylov space W with the ring R (|R| = 2^w, w ≈ 2(q−1)). Under this identification M acts as ×Λ and v ↦ 1.
- The symplectic form is ω(x, y) = Tr(β(x̄y + xȳ)), where bar is the involution with Λ ↦ Λ^{−1}. This is consistent with c(b−a) = ω(Λ^a, Λ^b).
- A commuting subfamily {Λ^a : a ∈ A} spans an isotropic U, so dim U ≤ w/2.
- The orbit is H = ⟨Λ⟩ with |H| = P = |R|^{1/e+o(1)}.

**Structured isotropics are harmless.** Let R₀ = {r̄ = r}. Then u·R₀ is isotropic, since x̄y + xȳ = |u|²(kk' + kk') = 0. But Λ^n ∈ uR₀ ⇔ Λ^{2n} = u/ū, which for P odd has at most one solution. More generally, isotropic subrings of the bar-fixed part meet H only in {1}.

**Incidence identity.** Let D = U^⊥ (functionals), |D| = 2^{w−dim U} ≥ 2^{w/2}, and S_c = Σ_n (−1)^{c(Λ^n)}. Counting zeros coordinatewise gives
  **|H ∩ U| = (P + Σ_{c∈D∖0} S_c)/|D| ≤ P·2^{−w/2} + max_{c≠0}|S_c|.**
Here P·2^{−w/2} < 1 for e ≥ 3. So rigidity (|H ∩ U| ≤ P^{o(1)}) follows from exponential-sum bounds over H.

The averaged version is circular: Σ_{c∈D}|S_c|² = |D|·Σ_y |H ∩ (y+U)|². So **approximate-chain rigidity and DH-C are equivalent up to averaging**. Changing from sums to incidences does not move the |R|^{1/e} small-subgroup barrier.

The only extra structure rigidity has over a general subspace incidence is **isotropy relative to a translation-invariant form**: A − A ⊂ Z(c). Any argument that ignores it reduces to DH-C.

**Conclusion of the DH-C attack (this session).**
1. Settled:
   - bounded index (Theorem B'', modulo Poonen-gap orbit sizes);
   - e = 1 short orbits (S, S', S'', V);
   - near-chains (1/R law);
   - pairwise conditions uniform in ν (AN ⇐ AN₀).
2. Empirical: weak DH-C holds with ω ≈ 0.6·2log₂P, i.e. ‖Ō‖² ≲ 1/d.
3. The open core, in its sharpest form:
   > For H = ⟨Λ⟩ ⊂ F_Q^e with pairwise non-resonant coordinates and no subfield trap, max_{ξ≠0}|Σ_{x∈H} ψ(Tr ξx)| = o(|H|), uniformly as e → ∞.

   Equivalently: H meets every half-dimensional isotropic subspace in |H|^{o(1)} points. All three routes (multilinear BSG, clique counting, subspace incidences) reduce to this.

   Known technology (Bourgain, BGK, BC) needs |H| ≥ |R|^δ with δ fixed. **This is the new number theory the full odd-ring classification requires.** The natural extra input is the translation-invariant (Cayley) structure of the isotropy condition. That is the place a new idea would enter.

## Moment route: ETH from additive energy, i.e. low-weight codewords (2026-12-15)

**Direct sign-respecting bound (no ϑ).** Let Ō = P^{−1}Σ_n P_n with P_n = U^n v U^{−n}. Then 2^{−N}tr(P_{n_1}⋯P_{n_{2k}}) = ±1 when Σ_i Λ^{n_i} = 0 in R, and 0 otherwise. So
  ‖Ō‖^{2k} ≤ tr(Ō^{2k}) ≤ 2^N·E_{2k}(H)/P^{2k},
where E_{2k}(H) = #{(n_1, …, n_{2k}) : Σ Λ^{n_i} = 0}.

Split E_{2k} into its two parts:
- pairings: ≤ (2k−1)!!·P^k;
- "random" solutions: ≈ P^{2k}/|R|, with |R| = 2^w and w ≈ 2N.

This gives
  ‖Ō‖^{2k} ≲ 2^{N−w} + (Ck)^k·2^N/P^k.

Choose k ≈ (1+η)N/log₂P ≈ (1+η)e/2 (using N = q and log₂P ≈ 2d). Then **‖Ō‖ → 0**, provided
  **(E) E_{2k}(H) ≤ (Ck)^k P^k + C^k P^{2k}/|R|, for k ≈ e/2.**

**Coding form.** A non-pairing solution is a codeword of weight ≤ 2k in the cyclic code C_Λ = ⟨m_Λ⟩ ⊂ F_2[X]/(X^P−1). The zeros of C_Λ are {λ_C^{2^j}}, and its redundancy is w. So (E) says: **the weight-2k part of the weight enumerator of C_Λ is at most Gilbert–Varshamov size**. The threshold k ≈ w/(2log P) is exactly the GV radius.

**Why this is genuinely weaker than DH-C.**
1. It needs only **moments** (averages over ξ ∈ R), not max_ξ: E_{2k} = |R|^{−1}Σ_ξ |S_ξ|^{2k}.
2. It is **coordinatewise Diophantine**. R = Π_C F_Q, so (E) counts exponent tuples solving the e equations Σ λ_C^{n_i} = 0 (one in each F_Q) **simultaneously**. For a single coordinate, H_C = ⟨λ_C⟩ has size Q^{1−o(1)}, i.e. it is almost the full group, and Weil gives E_{2k}(H_C) ≈ P^{2k}/Q + pairings. So every one-coordinate input is classical.
3. The only missing ingredient is **approximate independence of the e coordinate equations**: |∩_C E_C| ≈ P^{2k}Q^{−e}, where E_C ⊂ Z_P^{2k} is the solution set in coordinate C, of density ≈ 1/Q.

**Open core, Diophantine form (DH-C_mom).**
> For k ≈ e/2, the e equations Σ_{i≤2k} λ(ζ^{a_C})^{n_i} = 0 (C ranging over the cosets of ⟨2⟩ in (Z/q)^×) have ≲ (Ck)^k P^k + C^k P^{2k}Q^{−e} common solutions in Z_P^{2k}.

Equivalently: the sparse polynomial f = Σ X^{n_i} vanishes at λ(ζ') for **all** ζ' ∈ μ_q^×, i.e. at one point above every q-torsion point of the curve λ² + τλ + 1 = 0. The required statement is that this happens only GV-often.

This is a cleaner formulation than DH-C. It is a count of sparse polynomials vanishing on a full Galois-orbit set of a curve. In char 0 the analogue is controlled by unlikely-intersection / sparse-polynomial results (Bombieri–Masser–Zannier, Lenstra-type gap theorems). **The char-2 analogue of "sparse polynomials vanishing at many torsion-related points" is the precise new input.** Note that the exponents n_i can be up to P ≫ q, so naive degree counts fail. The needed tool is a sparsity (number-of-terms) count, not a degree count.

**Feasible next step.** Prove DH-C_mom for k = 1, 2, i.e. E_4. This gives ETH whenever e ≤ 4·(log P)/N-ish, which partly overlaps Theorem B''. The E_4 count is
  #{λ_C^a + λ_C^b = λ_C^c + λ_C^d for all C},
and it can be attacked by the Theorem S-style weight/code arguments. The coordinate relation "a 4-term vanishing sum at every q-torsion point" is a weight-4 codeword condition, so square-root-bound-type arguments may apply.

## E_4 and the limits of the moment route (2026-12-15)

**Correction.** Each coordinate subgroup H_C = ⟨λ_C⟩ lies in a torus T ⊂ F_Q^× of order 2^d ± 1 ≈ Q^{1/2}. It is not almost the full multiplicative group. So P ≈ |T| ≈ 2^d, log₂ P ≈ d, and the GV radius is k ≈ N/log₂ P ≈ e (not e/2).

**E_4 (k = 2).** Normalising gives E_4 = P·#{(x, y) ∈ H² : 1 + x + y ∈ H}.
- Project to a single coordinate. The conditions x, y, 1+x+y ∈ T cut out a curve over F_{2^d}, so Weil gives ≤ C·2^d = C·P points.
- Hence **E_4 ≤ C·P², the pairing size. This is proved.**
- Plugged into the moment bound, it gives ‖Ō‖⁴ ≤ C·2^N/P², which is nontrivial only for P² > 2^N, i.e. e = 1. That case was already settled by Theorem B₁.

**General k, using r coordinates jointly.** Detect H^{(r)} ⊂ T^r by characters of T^r/H^{(r)}, of which there are P^{r−1}, and apply Deligne on the variety {Σ_{i≤2k} t_i = 0} ⊂ T^{2kr}.
- The main term is P^{2k−2r}, which is fine.
- The error is ≲ C·P^{r(k−1)}.
- We need E_{2k} ≲ P^k and r ≈ e/2 coordinates, so we need r(k−1) ≤ k. That fails for every r ≥ 2.

**Square-root cancellation over the ambient torus is insufficient by a full power.** Completing from H^{(r)} to T^r costs (P^{r−1})^{2k}, and Deligne only returns P^{(r−1)k}. This is the same arithmetic as the failure of the completion theorem with many cosets.

**Verdict.** Every route tried this session either completes to the ambient torus (loss P^{(r−1)k}) or uses sum-product (which needs |H| ≥ |R|^δ):
- multilinear BC;
- clique counting;
- subspace incidences;
- moments / low-weight codewords;
- coordinatewise Deligne.

Closing DH-C needs cancellation for a rank-one subgroup in a high-rank torus **beyond** what its ambient variety provides. The additional structure has to come from the curve: all coordinates are values of one function λ at Galois-conjugate q-torsion points. The arithmetic of λ(ζ^a) as a varies over (Z/q)^×/⟨2⟩ is a Gauss-period / Stickelberger-type object. The natural new input would be a **Stickelberger/Gross–Koblitz-style factorisation of λ(ζ^a)** that makes the coordinates multiplicatively "independent with explicit relations". That is a research program in its own right, not a lemma.

**Recommendation.** Treat DH-C as the stated open conjecture. Weak DH-C is numerically solid: ω ≈ 0.6·2log₂P. The rest of the odd-ring theory is proved or reduced to Poonen:
- bounded index: B'';
- e = 1: S/S'/S''/V/B₁;
- near-chains: 1/R law.

An expert check (Shparlinski, Ostafe, Kurlberg) on the precise statement DH-C_mom is the efficient next move.

## Head-on: the global (characteristic-0) form of DH-C (2026-12-15)

**Lift.**
- Lift M(Z) to an integer symplectic M̃(Z) over Z[Z^±], with trace τ̃.
- Let Λ̃ be a root of X² − τ̃(ζ_q)X + 1. It is an algebraic **unit**, since its norm is 1, in L = Q(ζ_q, Λ̃).
- 2 splits in Q(ζ_q) into e primes of degree d, so R ≅ O_L/2O_L. The coordinate λ_C = λ(ζ^{a_C}) is the reduction of Λ̃ modulo the prime σ_{a_C}^{−1}(𝔭).
- The orbit H is the image of ⟨Λ̃⟩ in (O_L/2)^×, and c(n) is the parity of the integer linear recurrence s_n = Tr_{L/Q}(β̃Λ̃^n), up to the different. Equivalently s_n is the constant term of ω̃(v, M̃(Z)^n v) mod (Z^q − 1) over Z.

**So DH-C says: powers of a global unit are equidistributed modulo the highly composite ideal 2O_L**, where 2O_L has e prime factors of equal norm 2^{2d}, and the unit's order is |O_L/2|^{1/e}.
- Compare Korobov sums Σ_n e(a g^n/m) with fixed g and composite m. Bourgain ("Z_q^*, q arbitrary") handles any m, but only for orders ≥ m^δ. Our order is m^{1/e}.
- The archimedean data (|σΛ̃| ≤ e^{O(D)}) carries no parity information: s_n mod 2 is determined by the local recurrence. Height arguments of the Fibonacci-mod-p type therefore give nothing.

**Symmetrised moment condition.** If f = Σ_{i≤2k} X^{n_i} vanishes at a branch λ(ζ') for every ζ' ∈ μ_q^×, then
  f(λ)f(λ^{−1}) = Σ_{i<j} D_{n_i−n_j}(τ(Z))   (diagonal terms cancel in characteristic 2)
vanishes on all of μ_q^×. Here D_m is the Dickson polynomial.

The condition is therefore: **Σ_{i<j} T(n_i − n_j) ∈ {0, J}** in F_2[Z]/(Z^q−1), where T(m) := D_m(τ(Z)) is the folded trace of M^m. This is a statement about one vector-valued sequence T: Z_P → F_2^q, the "full Krylov trace", evaluated on the difference multiset of a 2k-set. It is the cleanest head-on formulation: no observable, no branch choices.

**What a proof needs.** The sequence T is Galois-equivariant: T(2m) = T(m)(Z²), via Frobenius on Laurent coefficients. One would need to show that difference multisets with Σ T(n_i − n_j) ∈ {0, J} are GV-rare.

In characteristic 0, the analogous statement for traces of powers of a unit is a **unit-equation / subspace-theorem** question: vanishing sums Σ σ(Λ̃)^{m_ij} with many terms, which Evertse–Schlickewei–Schmidt bound by exp(O(k³)) non-degenerate solutions *per field*. Our setting is the reduction mod 2 of such sums. A mod-2 vanishing that does not lift to a characteristic-0 vanishing is a **2-adic coincidence**: 2 | Σ σ(Λ̃)^{m}.

The head-on strategy would be:
1. Count characteristic-0 vanishing sums via the subspace theorem. These are bounded independently of P.
2. Count 2-adic coincidences via the size of the 2-adic valuation of Σ σΛ̃^{m}, using linear forms in 2-adic logarithms (Yu's theorem).

Step 2 requires the multi-term 2-adic sum to be divisible by 2 in *every* one of the 2(q−1) conjugate embeddings, i.e. a norm divisible by 2^{2(q−1)}. Archimedean size gives |Norm| ≤ (2k)^{2(q−1)}·e^{O(D)·max|m|·(q−1)}, which beats 2^{2(q−1)} easily. **So divisibility is not excluded by size.** This is the honest obstruction: exponents m up to P ≈ 2^d make the archimedean bound useless, while exponents m ≲ q/log would make the count trivial.

**Status.** This session found no proof of DH-C. The precise obstruction, in every formulation, is a rank-one subgroup of size |ambient|^{1/e}. That covers:
- character sums;
- incidences;
- moments;
- the global unit modulo a composite ideal;
- 2-adic coincidences of vanishing sums.

No available tool (sum-product, Deligne, subspace theorem with Yu) produces cancellation there. DH-C stands as the conjecture on which the large-index odd-ring theory rests.

## Own attack on DH-C, round 2: falsification scan + van der Corput / random-walk form (2026-12-15)

**Falsification scan** (oddring_clique_scan.c). This looked for a hidden non-thermal mechanism at large index. Setup: 160 random three-shear QCAs at q ∈ {31, 73, 89, 127}, keeping the classes with P > 1000. The statistic is greedy anticommuting clique ω / (2 log₂ P). Its minimum was 0.35 (q = 31, P = 1023); typical values were 0.5–0.6. **No outlier, so no evidence of a new obstruction.** DH-C is consistent with all data.

**van der Corput identity (new, exact).** P_n P_{n+h} = U^n(P_0 P_h)U^{−n}, so Ō_β² = E_h Q̄_h. Here Q_h is the Pauli at x_h = 1 + Λ^h, and its commutation function is
  c_{x_h}(n) = Tr(β·|x_h|²·(Λ^n + Λ^{−n})), with |x_h|² = x_h x̄_h = D_h(τ).
Hence
  **‖Ō_β‖² ≤ E_h ‖Ō_{β·D_h(τ)}‖**,
where the effective observable is multiplied by the Dickson value D_h(τ) ∈ B = F_{2^d}^e. Iterating k times:
  ‖Ō_β‖^{2^k} ≤ E_{h_1…h_k} ‖Ō_{β Π_i D_{h_i}(τ)}‖.

**Two consequences.**
1. **Averaged-observable reduction.** If the products Π_{i≤k} D_{h_i}(τ) equidistribute in B^× for bounded k, DH-C reduces to the **observable-averaged** statement E_{β'∈B} ‖Ō_{β'}‖ → 0. By the moment computation (m = e), that statement is equivalent to the symmetric vanishing-sum count #{Σ_{i≤2e} D_{n_i}(τ) = 0} ≲ (Ce)^e P^e + P^{2e}/2^q. This is (E) again, in B instead of R. **Circular.**
2. **Random-walk form.** Equidistribution of the products is a random walk on B^× with step set S = {D_h(τ)}. It mixes once max_{χ≠1} |E_h χ(D_h(τ))| ≤ 1 − η. That is only a **fixed spectral gap**, which is much weaker than o(1) cancellation. But mixing takes k ≍ q/η steps, and each van der Corput step squares the norm. So the final bound is ‖Ō‖ ≤ (…)^{2^{−Cq}}, which is useless.
   - The two halves do not fit together: a gap needs k ≍ q steps, and van der Corput can only afford k = O(1).
   - A **norm-squaring-free** way to iterate would close DH-C from a spectral gap alone. One candidate is to replace the van der Corput step with a direct operator identity Ō_β Ō_{β'} = …, a "Hecke operator on observables".

**Status.** DH-C is still not proved. The sharpest new lead is **the observable-multiplication operator β ↦ βD_h(τ)**. Strong ETH would follow from:
- (a) a fixed spectral gap for multiplicative characters over the Dickson values {D_h(τ)}, together with
- (b) an iteration of the van der Corput identity that loses only a constant factor per step instead of squaring.

Step (b) is purely operator-theoretic. It is the next thing to try, since it avoids number theory entirely.

## Round 3: lossless iteration (b) and spectral gap (a) (2026-12-15)

**(b) Hecke-algebra form.** Since U^n W(x) U^{−n} = ±W(Λ^n x),
  Ō_x Ō_y = E_h ε_h(x, y) Ō_{x + Λ^h y}.
So span{Ō_x} is the Hecke algebra 𝔄 of H-orbits on the symplectic space V = span(Hx), under twisted convolution. ‖Ō_x‖ is the operator norm of the orbit indicator in 𝔄.
- If (Heis(V) ⋊ H, H) were a Gelfand pair, i.e. 𝔄 were commutative, ‖Ō_x‖ would equal max over spherical functions |φ(x)|, and an iteration would be lossless.
- But 𝔄 acts on U-eigenspaces of dimension 2^N/P. It is generically **noncommutative** (full matrix blocks), so no spherical-function diagonalisation exists.
- The Schatten-2m norms of the orbit indicator reproduce exactly 2^r·E_{2m}/P^{2m} (r = rank of ω on V), i.e. the moment route.
- **Conclusion:** every norm-iteration inside 𝔄 either squares (van der Corput / triangle) or reduces to moments. A lossless iteration would need 𝔄 to be (nearly) commutative, which it is not. Route (b) is closed.

**(a) Spectral gap via the Dickson identity.** In characteristic 2,
  D_h D_{h'} = D_{h+h'} + D_{h−h'}   (D_h := Λ^h + Λ^{−h}),
which ties multiplicative and additive structure on the step set S = {D_h(τ)}. Suppose |E_h χ(D_h)| > 1 − η for some χ ≠ 1 on B^× = Π_C F_{2^d}^×. Then D_h ∈ aK (K = ker χ) for a (1 − O(η))-fraction of h. The identity then gives k₁ + k₂ = a k₃ solvable with k_i ∈ K for most pairs.
- All character orders are odd (≥ 3), so K has index r ≥ 3. But K can have **small index with full coordinate projections**. In that case K + K covers everything and the identity yields no contradiction.
- A contradiction needs index r ≥ |B|^c, i.e. small K, which is again the small-subgroup regime.
- So the gap is easy for "large" characters and open for low-order characters spread over many coordinates. Those are exactly characters χ = Π_C χ_C whose restriction to the orbit is nearly constant. That is a multiplicative version of the same rank-one-in-high-rank problem.

**Overall verdict after three rounds of direct attack.**
- Tried: character sums, incidences, moments/codewords, global units mod 2O_L, 2-adic coincidences, cliques, van der Corput, the Hecke algebra, and random-walk gaps.
- Every route terminates at the same object: **a rank-one subgroup H = ⟨Λ⟩ of size |ambient|^{1/e}, tested against additive or multiplicative characters of the ambient product ring**. No method I can construct produces cancellation there without new input specific to the curve λ² + τλ + 1.
- DH-C remains the single open conjecture of the odd-ring theory. It is strongly supported numerically: there are no outliers in 160 classes, and ω ≍ log P.

## Option 2: test family τ = Z + Z^{−1} + 1, head on (2026-12-15)

**The curve is elliptic.** Set u' = (λ+1)/τ. Then λ² + τλ + 1 = 0 becomes u'² + u' = 1/τ = Z/(Z²+Z+1). Put x = Z and y = (λ+1)x. This gives

  **E : y² + (x² + x + 1) y = x³ + x² + x over F_2,  λ = (x + y)/x.**

Check: the other root comes from the hyperelliptic involution ι: y ↦ y + x² + x + 1, and λ·λ∘ι = (y+x)(y+x²+1)/x² = 1.
- The Artin–Schreier poles are at the two simple roots of x² + x + 1. So the genus is 1.
- E(F_2) = {A = (0,0), C = (0,1), ∞₁, ∞₂}, so #E(F_2) = 4 and a_2 = −1, making E ordinary. E is ordinary in characteristic 2, so E[2](F̄) ≅ Z/2 and E(F_2) ≅ Z/4.
- **div λ = (A) − (C) + (∞₂) − (∞₁)**, with ι swapping A ↔ C and ∞₁ ↔ ∞₂. So λ is a Miller-type function whose divisor is supported on the F_2-rational 4-torsion. Frobenius is the endomorphism π with π² + π + 2 = 0, and π(P_ζ) = P_{ζ²}. This recovers λ(P_ζ)² = λ(P_{ζ²}).

**What this structure gives, and why it stops.**
- Within a coset (Galois conjugates) everything is governed by π ∈ End(E). This is the part we already control.
- DH-C is about **cross-coset** points P_{ζ^a}, a ∉ ⟨2⟩. Their x-coordinates are related by x ↦ x^a. This map is not induced by any endomorphism or correspondence of E of bounded degree. The elliptic group law, Miller-function homomorphism properties and pairings (which are degenerate on the p-part anyway) therefore say nothing about λ(P_{ζ^a}) versus λ(P_ζ).

**Rigidity behind this (general, proved).** Let C ⊂ G_m² be the curve λ² + τ(x)λ + 1 = 0. Suppose the power map (x, λ) ↦ (x^a, λ^b) with a ≢ ±2^s (mod q) preserves C, or a component of it. Then C is a coset of a 1-dimensional subtorus. Reason: the subgroup of End(G_m²) preserving an irreducible curve that is not a torus coset is finite. In our setting that forces λ = cx^{a'}, which is a glider.
- So for **every** non-glider class, the cross-coset values λ(ζ^a) are related by no algebraic symmetry of the curve.
- **DH-C is therefore exactly a characteristic-2 unlikely-intersection statement.** The torsion points (ζ^a, λ(ζ^a)) of C ⊂ G_m², taken over coset representatives a, have to behave multiplicatively independently. That is the Zilber–Pink / Bombieri–Masser–Zannier philosophy for curves in G_m² (and G_m^{2e} after taking all cosets), but in positive characteristic and with an orbit-size bound instead of finiteness.

**Status of option 2.** The test family has a clean elliptic model, and its structure is fully computed. But that structure is all *within-coset* structure. It cannot touch DH-C, because the curve has no cross-coset symmetry. The rigidity statement above shows this holds for every non-glider class, not just this family. So no special non-glider family makes DH-C easier by algebraic structure alone.

The missing input is a positive-characteristic, quantitative **Bombieri–Masser–Zannier-type theorem for torsion points of a curve in G_m^{2} along a (Z/q)^×-orbit**. Its char-0 counterpart is known (Maurin; Bombieri–Masser–Zannier). Its char-p analogue is open (cf. Ghioca–Moosa, and Voloch's char-p unlikely intersections).

**Correction to the BMZ framing (same day).** Literal multiplicative independence of the coordinates is **false** once e² ≳ q. Write λ_C = g^{t_C} with ord g = P ≈ 2^d. The relation lattice {m ∈ Z^e : Σ m_C t_C ≡ 0 (mod P)} has determinant P. By Minkowski it contains m ≠ 0 with ‖m‖_∞ ≤ P^{1/e} ≈ 2^{q/e²}. So small-height relations Π λ_C^{m_C} = 1 always exist.

These relations do not obstruct ETH. The numerics at q = 127, e = 18 (e² > q) are random-like.

Consequences:
- DH-C is **not** a BMZ/independence statement. It is a pure equidistribution statement: the relations exist, but they must be "spread out".
- No unlikely-intersection theorem, in any characteristic, gives it directly.
- This closes the option-2 line.

## Theorem C: composite q with bounded ν(q) (2026-12-15)

**Setup.**
- F_2[Z]/(Z^q−1) ≅ ⊕_{δ|q} F_{2^{d_δ}}^{e_δ}, with d_δ = ord_δ(2) and e_δ = φ(δ)/d_δ.
- Components are indexed by (δ, C), and λ_{δ,C} = λ(ζ_δ^{a_C}) ∈ F_{Q_δ}, Q_δ = 2^{2d_δ}, has order P_{δ,C} | 2^{d_δ} ± 1.
- R = Π_{δ,C} F_{Q_δ} is a product of finite fields of **different** sizes. ν = Σ_δ e_δ.

**Inputs carry over unchanged.**
- BC Thm 3.1/3.2: any finite commutative ring with canonical character. Π F_{Q_δ} with ψ(Σ Tr ξ_i x_i) qualifies.
- Tao Thm 5.4: arbitrary products of division rings.

**Step 1: slow coordinates.** Fix c' > 0. Call (δ, C) *slow* if P_{δ,C} ≤ P^{c'}, and let L = lcm of the slow orders. With ν ≤ ν₀ we have L ≤ P^{ν₀c'} ≤ P^{1/2}.
- Split n by residue mod L. On each class the slow coordinates are constant and contribute a fixed phase.
- The fast coordinates run over the subgroup H^L, of size ≥ P^{1/2}.
- So |F| ≤ max over classes of the fast sum.

**Step 2: subring cosets in Π F_{Q_δ}.** Proper subrings are products, over blocks of coordinates, of Frobenius-twisted diagonals over **common** subfields F_{2^{2g}} with g | gcd(d_δ, d_δ'), plus zero blocks. There are two cases.
- **(a) Different field sizes, or a proper common subfield.** A diagonal lock between i = (δ, C) and j = (δ', C') forces λ_j^n into a subfield of F_{Q_j}. Without a subfield trap, this holds for a proportion ≤ |⟨λ_j⟩ ∩ F_{2^{2g}}^×|/P_j ≤ Q_j^{−c} of n.
- **(b) Equal fields** (d_δ = d_δ', e.g. δ' | δ with ord_δ'(2) = ord_δ(2)). The twisted ratio ρ = λ_j λ_i^{−2^s} is defined, and AN₀ / AN apply. The second moment now has extra t ≢ 0 with λ_j^t = 1. These contribute P·P/lcm(P_i, P_j) pairs, so
  **N(c, y) ≤ √(P²/lcm(P_i, P_j)) + P/√ord(ρ) + √P**,
  which is still a power saving.

**Step 3: merging lemma.** This applies verbatim to resonant pairs, within or across levels, with ratio order R ≤ Q^{c'}.

**Step 4: identical resonances across levels.** Suppose λ(Z) = cλ(Z^u)^{2^s} holds identically on μ_δ, with u = (δ/δ')a' and u **not a unit** mod δ. Then τ(Z) ≡ τ(Z^u) on μ_δ, and the support of τ lies in [−D, D]. Take k ∈ supp τ with k ≠ 0. Then uk mod δ lies in a proper subgroup, and iterating k ↦ uk eventually lands on the δ/gcd-structure, which does not intersect [−D, D]∖{0} once δ ≫ D. So τ is constant, i.e. **periodic**.

**Theorem C.** Let q be odd with ν(q) ≤ ν₀, and let the class not be a glider, periodic, reflection-symmetric, or subfield-trapped. Suppose every coordinate at a level with d_δ ≥ D₀ has order ≥ Q_δ^{δ₀}. This is the per-level Poonen-gap hypothesis; smaller levels are absorbed in Step 1. Then
  **‖Ō‖² ≲ 1/R_min + Q_max^{−ε}**,
with R_min the least order of a twisted ratio over within-level and cross-level pairs of fast coordinates. So **strong ETH holds iff R_min → ∞**.
- Accidental (non-identical) resonances at prime levels are bounded below by exp(δ(log δ)²) by the fibre-product Theorem V.
- At composite levels, the Voloch construction needs Burgess-type least coset representatives mod a composite δ. These are available, since Burgess holds for any modulus with a cube-free or bounded-power condition; the cube-full case needs Chang/Heath-Brown. That is the one remaining bookkeeping item.

**Scope.** Bounded ν(q) forces q to have boundedly many prime factors and bounded index at every level. Generic composites have ν(q) → ∞, which is the DH-C regime.

**Fix to Theorem C, Step 4 (the earlier argument was incomplete).** Suppose τ(ζ) = τ(ζ^u) on μ_δ with m := gcd(u, δ) > 1.
- For η^u = 1 we get τ(ζη) = τ((ζη)^u) = τ(ζ^u) = τ(ζ). So τ is invariant under multiplication by μ_m.
- Invariance multiplies the monomial Z^k by η^k. So supp(τ) mod δ ⊆ mZ.
- With supp ⊆ [−D, D] there are two cases:
  - **m > D:** τ is constant, so the class is **periodic**;
  - **m ≤ D:** τ(Z) = g(Z^m), a **dilated class**. Its trace sees only the sublattice mZ, and on rings with m | q it decouples into m interleaved copies.
- Dilated classes go on the exceptional list. They reduce to the base class g on the ring q/m, which is handled by induction on q.

The exceptional list for Theorem C is now: glider, periodic, reflection-symmetric, subfield-trapped, and dilated (reduces to the smaller ring).

## Composite-level Theorem V: closing the Theorem C bookkeeping, unconditionally (2026-12-15)

Fix a level δ | q with bounded index e_δ, so d := d_δ = φ(δ)/e_δ ≥ δ^{1−ε}. Let K = ⟨2⟩ ≤ (Z/δ)^×, and let K^⊥ be the e_δ characters mod δ that are trivial on K.

**(i) Small coset representatives, any modulus.** n lies in the coset uK iff χ(n) = χ(u) for all χ ∈ K^⊥. Then
  #{n ≤ x : n ∈ uK} = (1/e)Σ_{χ∈K^⊥} χ̄(u) Σ_{n≤x} χ(n).
Each nonprincipal χ is induced from a primitive character of conductor r | δ. Burgess with r = 2, valid for **every** modulus, gives Σ_{n≤x} χ(n) ≪ x^{1/2} r^{3/16+ε}. Removing the condition gcd(n, δ/r) = 1 costs δ^ε. So every coset of K contains some u ≪ δ^{3/8+ε}. No cube-free hypothesis is needed. The exponent is 3/8 instead of 1/4, and that is still < 1/2.

**(ii) Exponent set without primes, and without GRH.**
- Theorem V needs exponents n ∈ K, so that ζ^n is a Frobenius conjugate. It also needs n ≤ N = d^{1/2} with small pairwise gcds, so that each AS class has private poles.
- Primes in K below δ^{1/2} would need GRH. **Note: the prime-q, bounded-e case of Theorem B'' tacitly used this too.** The following replaces it in both places.
- Let J be the N^ε-rough integers in K ∩ [N/2, N]. The fundamental lemma of the sieve, with level N^{ε²}, combined with (i) on intervals of length N = δ^{1/2+o(1)} > δ^{3/8+ε}, gives |J| ≍_ε N/(e log N).
- Each n ∈ J has ≤ 1/ε prime factors. Choose J' ⊂ J greedily and pairwise coprime. Each choice excludes ≤ (1/ε)N^{1−ε} elements, so |J'| ≥ c_ε N^ε/(e log N).
- **Private poles.** For I ⊂ J' pairwise coprime, the bad count is ≤ 2D|I| < n*. The AS independence and the flip argument then go through as before.
- **Counting.** Distinct powers number ≥ C(|J'|, T) with T = η log d. This is ≥ (N^ε/(eT log N))^T = exp(δ_ε (log d)²).

**(iii) Fibre product (accidental resonances at level δ).** Take u ≪ δ^{3/8+ε} from (i). The degree bound is 2^{2T}·4T·N·u·D ≤ d^{1/2+3/8+2ε+2η} < d for η, ε small. The rest is as in the prime case.

**Result.** Theorem V and its fibre-product version hold **unconditionally** at every level δ with bounded index. Theorem C is therefore complete, modulo the stated Poonen-gap orbit hypothesis. Theorem B'' (prime q, bounded e) no longer needs GRH for the exponent set.

# Beyond Clifford, step 1 (2026-12-15)

## Theorem G (anticommuting-family criterion, any dynamics)

Let U be **any** unitary (Floquet operator) and O a Hermitian unitary, e.g. a Pauli. Write O(k) = U^{−k}OU^k. Suppose there are times k_1 < … < k_m with
  ‖{O(k_i), O(k_j)}‖ ≤ η  for all i ≠ j.
Then **every** eigenvector |E⟩ of U, with degeneracies allowed, satisfies
  |⟨E|O|E⟩|² ≤ 1/m + η/2.

*Proof.*
1. ⟨E|O|E⟩ = ⟨E|O(t)|E⟩ for all t, so ⟨E|O|E⟩ = ⟨E|E_{i≤m} O(t + k_i)|E⟩ for every t.
2. Average over t < T. Then |⟨E|O|E⟩| ≤ sup_t ‖E_i O(t + k_i)‖ = ‖E_i O(k_i)‖, since conjugation by U^t is isometric.
3. (Σ_i O(k_i))² = m·1 + Σ_{i<j}{O(k_i), O(k_j)}, so ‖Σ_i O(k_i)‖² ≤ m + m(m−1)η/2. ∎

- The Clifford clique lemma is the case η = 0.
- The general form, which needs no anticommutation, is
  |⟨E|O|E⟩|² ≤ ‖E_{i,j} O(k_i)O(k_j)‖.
  For asymptotically **free** families {O(k_i)} this is ≍ 1/m, by the norm of sums of free unitaries. So **strong ETH (Floquet, infinite temperature) holds for any U for which each local O has, at some finite set of times, Heisenberg images that are asymptotically free in operator norm.** That is the non-Clifford target statement.

## Theorem P (perturbative stability, uniform in N)

Let U be a Clifford QCA with range r, V = Σ_x v_x with ‖v_x‖ ≤ h, and U_ε = U e^{iεV}.
- **Telescoping.** ‖O_ε(k) − O(k)‖ ≤ Σ_{s≤k} ε‖[V, O(s)]‖ ≤ 2εh(k + rk²). This uses only that the unperturbed O(s) is a Pauli with support ≤ 1 + 2rs. It is exact and needs no Lieb–Robinson tails.
- So an anticommuting clique of the Clifford orbit at times ≤ K yields η ≤ 8εh(K + rK²).

**Theorem P.** Suppose the Clifford orbit of O, on the ring or on the line, has m mutually anticommuting elements at times ≤ K. Then every eigenvector of U e^{iεV}, on every ring where these times do not wrap, satisfies
  **|⟨E|O|E⟩|² ≤ 1/m + 4εh(K + rK²).**
This is a rigorous all-eigenstate bound for a **non-Clifford, non-integrable** Floquet operator, uniform in system size.

## Line parity lemma (numerical, 8/8 seeds): c_∞(2n) = 0 on the infinite line

The infinite-line orbit is code line_parity.c. In every run, c_∞(even) ≡ 0: **O commutes with O(2n) for all n**. Hence
- line cliques have size ≤ 2;
- the even-time Heisenberg images form an **infinite commuting family**.

Partial derivation. Cayley–Hamilton gives A + A^{−1} = tr(A)·I for A = M^n, hence
  c(2n) = ω(v, tr(M^n)·M^n v) = CT[t_n·S_n],
with S_n = v̄^T J M^n v and S_n + S̄_n = t_n·S_0. A full proof of CT[t_n S_n] = 0 is pending.

**Consequences.**
1. On the line, and therefore on all rings with q ≫ times used, Theorem P gets no cliques: m ≤ 2. **Every anticommuting clique on an odd ring uses wrap-around times K ≳ q/(2D).** Strong ETH for Clifford QCAs on odd rings is therefore a **finite-size / Heisenberg-time effect**. This explains, from first principles, why the program had to restrict to odd rings: even-time commutation is the generic obstruction on the line and on even rings.
2. Theorem P on odd rings then gives |⟨E|O|E⟩|² ≤ 1/m + O(εq²) with m ≍ log P ≍ d. So Clifford ETH is stable only for **ε ≲ q^{−2}**, not uniformly.
3. For generic (non-Clifford) dynamics the parity obstruction is gone: O(2n) need not commute with O. The right non-Clifford target is Theorem G's freeness condition at times O(1)–O(N), not at Heisenberg times.

**Next.** Prove the line parity lemma (likely a Frobenius/Cayley–Hamilton identity in char 2). Then attack Theorem G's freeness condition for the simplest non-Clifford family, U_ε with ε fixed: O_ε(2n) and O no longer commute at order ε. Quantify the first-order anticommutator, and see whether order-ε cliques of size → ∞ appear at times K(ε). That would give strong ETH for perturbed Cliffords on the line at fixed ε.
