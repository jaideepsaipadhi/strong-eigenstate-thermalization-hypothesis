# Strong ETH project — compiled results (2026-12-18)

Tags: **[P]** proved (written argument, checked numerically) · **[P*]** proved modulo exact finite computations or a write-up ·
**[C]** conditional · **[N]** numerical only · **[X]** refuted / retracted. Branch and file pointers in brackets.

---

## A. Self-dual kicked Ising chain (J = b = π/4, field h)  [main, lightcone-strong-eth, rank1-bounds-gns-gliders]

1. **[P] Literal strong ETH is false at every h (exact dimer scar).** Ψ_h = ⊗_m D†(|−⟩ ⊗ F†|−⟩) satisfies U_h²Ψ_h = cΨ_h on every even
   ring and on the infinite chain, with ⟨X_{2m}X_{2m+1}⟩ = cos 2h, |⟨X_{2m}Y_{2m+1}⟩| = |sin 2h|. On every even ring some joint
   (U_h, T)-eigenvector has |⟨X₀X₁⟩| ≥ ½|cos 2h|. [notes/dimer_scar_disproof.tex, code/verify_dimer_scar_disproof.py]
   Refined conjecture (RC): for h ∉ (π/4)ℤ the invariant states are exactly (1−p)·tr + p·ω_h.
2. **[P] Exact strong ETH at rate L^{−1/2}, every h, for X₀, Z₀Z₁, Y₀Y₁** (anticommuting light-cone rays). [lightcone_strong_eth.tex]
3. **[P] Universal bounds.** Every eigenvector: |⟨Z⟩| ≤ √((1+κ)/(3+κ)), κ = |cos 2h|. Weak ETH: fraction with |⟨Z⟩| > δ ≤ 1/(Tδ²).
   Invariant states: |ω(Z₀)| ≤ ½ (sharp at h = 0). Exact scars at h = 0 (⟨Z⟩ = ½) and h = π/2 (⟨Z⟩ = ¼). h = π/4: ω(Z₀) = 0.
4. **[P] Structural results.** Glider orthogonality, centrality, chiral reduction; nearest-neighbour sector reduced to two numbers
   with |a|, |b| ≤ (2/π)|sin h|; universal free comparison model uniquely ergodic (Chatterji–Ruane + Abadie–Dykema).
5. **[N] Certified bounds at h = 1.1:** all eigenvectors |⟨Z⟩| ≤ .518; momentum eigenstates |⟨Z⟩| ≤ .2747.
6. **Open (the wall):** single-site strong ETH for Z₀ at generic h ⟺ no nonzero fixed point of the twisted-rotation operator in
   the invariant GNS closure.

## B. Translation-invariant Clifford QCAs — general theory  [clifford-eth-results]

7. **[P] Eigenvector identities.** sup over eigenvectors of |⟨O⟩| = ‖Ō‖ (full-period pinching); clique bound 1/√K; theta bound
   ‖Ō‖ ≤ √(ϑ(G_P)/P) (Delsarte LP with dual certificates); transplant lemma (line certificates give bounds on every ring).
8. **[P] No-go C6 (power-of-two rings).** Every TI Clifford QCA on qubits, on rings of 2^a cells, has a local Pauli O′_d and an
   eigenvector with ⟨O′_d⟩ ≥ 1/p, p = 2^J. Inputs: Cartier criterion, log-derivative lemma, Chevalley–Warning, doubling lemma.
9. **[P] Corollary (new, §140.0).** No TI Clifford QCA on qubits is uniquely ergodic on the infinite chain, and none has
   anticommuting cliques of unbounded size for every Pauli (the C6 string has c(pk) = 0 ∀k, so cliques ≤ p).
10. **[P*] 2^a rings: exact thermal/non-thermal classification**, decidable per (circuit, string) (2-automatic commutation
    sequence); ϑ/P ↛ 0 ⇔ c has density 0 on a Bohr neighbourhood.
11. **[P*] Odd rings, canonical (Hecke) eigenbasis:** ‖O_𝒞‖ ≲ Π_C 2^{(1−d_C)/2} via Weil on twisted Kloosterman sums; Theorem N
    (a thermal eigenbasis exists on odd rings with large cyclotomic degrees). Every eigenbasis: only on few-coset rings with
    P ≫ q·Π_C 2^{1+d_C/2}.
12. **[P] Beyond Clifford:** Theorem G (anticommuting / free Heisenberg families ⇒ all-eigenstate bound, any U); Theorem P
    (perturbative stability, N-uniform). Composite-level Theorem V unconditional (Burgess r = 2).

## C. TI Clifford — this session's C8 programme  [ti-clifford-analysis, notes/ti_clifford_analysis_2026-12-16.md]

Family a = A(y²), b = y + y^{−2}, τ = a + b, P = y²τ; operators K, L = Λ on W = span{y^{−2}, …, y^{2d}}.

13. **[P] Structural facts for every member:** T0+T1 invertible, E = W²; K is Cartier on log forms h dy/(yτ); unobservable space
    N = Z = span{(y,0),(0,y)}; Φ(Z) ⊆ F2; repetition-progression criterion; certificate logic for W < (2 deg A)/3.
14. **[P] Sharpness of certified windows on dyadic rings** (12- and 16-site windows sharp; Φ5(M^{L/2}) = 0 obstruction).
15. **[P] Fitting series (§139.120):** Γ = Σ_{j≥1} K^{−j}L^j(1−π) — finite, independent of periodicity data.
16. **[P] Γ is universal off one column (§139.128):** Γ y^k = Σ_{j=1}^{v₂(k)} y^{k+1−2^j} (k ≥ 1), Γy^{−1} = Γy^0 = 0, independent of A.
    Consequences: Γ² = 0 on {x_{−2} = 0} (parity theorem §139.127); all A-dependence of Γ lies in the column Γy^{−2}.
17. **[P] Task (1): a₀∘Γ = e_{−2} for every member (§139.124)**, via K(g²t) = gK(t) and K(y^{−1}) = 1. Hence λE₁Y(τ+y) = 1.
18. **[P] Dual form (§139.121):** Lᵀφ = Tr(φ(z²)), Kᵀφ = Tr(τ(1/z)·φ(z²)) — K is the τ-twisted Frobenius on functionals.
19. **[P] Readout models (§139.126–127):** for N ≥ m0, λ(T1T0^N)^ω is the Fitting readout of
    Φ_N(c,x) = (c + x₀, cΓ_Nκ₁ + KΓ_N x + x₀·1) on (0, K^N h). N ≡ 0 mod period readouts are blind to all dlog vectors h_F.
20. **[P] Collapse lemma and ε = 1 (§139.130–131):** for N ≡ −1 mod 2R, λe_N Y(h) = a₀(h) for K-fixed h with h_{−2} = 0;
    in particular λe_N Y(h_F) = F₁ for every factor F.
21. **[P] 2-power members (§139.132):** K unipotent of order R = 2^m (residue/Frobenius model); Fix(T0) = Y(Fix K) (no c = 1 branch,
    via Tr(1/r) = Q₁ = 1); T0|_F unipotent.
22. **[X→open] C8 conditional on (α) is NOT yet closed (§139.133):** the socle of F/(Z∩F) is 3-dimensional; the extra class Y(g),
    (K+I)g = y, has residue form c_g(r_i) = ω^{2^i} (ω ∈ F₄∖F₂). Readouts with K^{N+1} = I see only ψ and a₀ (rank ≤ 2). Numerically
    rank 3 is reached (deg-8 member, N = 4, 6, 10, …). Missing: one readout family provably detecting Y(g).
23. **[X] Retractions this session:** §139.119's "needs Frobenius-orbit data" (superseded by #15); §139.134's "N+1 even sees only a₀"
    (§139.135); §139.132's "C8 conditional on (α) proved" (§139.133).

## D. Odd-ring core (all-eigenbasis strong ETH)  [§140.1–140.5]

24. **Literature:** the core is a sparse / small-subgroup exponential sum of quantum-cat-map type (Garaev–Rudnick–Shparlinski 2023
    have only averaged bounds even for 2–3 terms; Bourgain 2005 fixed number of terms, prime fields).
25. **[C] Tower rings L = 3^m, 1-qubit moving circuits (§140.3–4):** λ = ζ^b μ with μ in the real torus T′ (order 2^{3^{m−1}} ± 1);
    norm-fibering + Weil gives |F(k)| ≲ L·|T′|^{5/6}; Bourgain–Chang weakens the need to
    **(H″) ord(μ_top) ≥ |T′|^{1/2+δ}** (+ subfield condition). Under (H″): strong ETH in EVERY eigenbasis for the covered strings.
    Data: index [T′ : ⟨μ⟩] ≤ L in all cases computed (m = 2, 3).
26. **[X] Killed routes:** (H) against the full torus (§140.2); unconditional order bounds (known bounds are exp(c√log|T′|));
    explicit-μ circuits; averaging over m (Erdős–Murty fails: one orbit per field); norm-compatible towers (misses by δ);
    averaging over all odd L (back to many cosets). Averaging over circuits survives only for L-dependent circuits.

## E. Collaborator's claims (referee reviews this session)  [notes/review_collab_*.md]

27. **40c90b2 (uniquely ergodic QCA):** clique criterion, gate-placement construction and finite-ring strong ETH — **correct**; but
    the QCA is **not translation-invariant**, has **no rate**, and the "universal Sp(2) parity wall" is proved only for det M = 1
    (the det ≠ 1 argument is false; refuted by his own ce518de).
28. **e0cb355 (exponential all-d non-Clifford):** math correct; content is **Tsuji's 1D theorem transported by Clifford conjugation**;
    L-dependent circuits; "non-Clifford" part uses an exponentially small perturbation δ ≲ D^{−3/2}.
29. **067cc7a (Margolus, off-diagonal):** single-super-site results **correct and checked** (c(2n) = 1 for all n, d = 1, 2); open-ball
    (O, ε)-strong ETH with L-independent radius is genuine; **fails for two-site observables**: X_jX_{j+1}, Y_jY_{j+1}, Z_jZ_{j+1}
    have fully commuting orbits (code/collab_review/iso.py).
30. **ce518de:** Sp(2) even-determinant theorem and trig-sum identity correct; perturbation result first-order only; the L ≥ 242
    threshold is wrong (measured light-cone width 359 ⇒ L ≳ 360).

## F. Where strong ETH is fully proved (all observables, all eigenstates, unconditional)

* Only for engineered circuits: Tsuji's L-dependent Singer cycles (and the d-dim conjugate), and the collaborator's
  non-translation-invariant diagonal construction.
* For natural fixed TI models: restricted observable sets only (KIM: X₀, Z₀Z₁, Y₀Y₁; Margolus: single sites).
* TI Clifford on qubits cannot do all observables (C6 + #9); the 3^m result is conditional on (H″).

## G. Open targets, ranked by closeness

1. C8: one readout family detecting Y(g) on 2-power members (then C8 conditional on (α)).
2. (H″) or an averaged substitute for the 3^m theorem.
3. KIM: classify thermal local observables at generic h (Z₀ is the wall).
