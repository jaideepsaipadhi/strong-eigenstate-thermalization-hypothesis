# Strong Eigenstate Thermalization Hypothesis — working repository

Research log and code for an attack on **strong ETH** (every eigenstate thermal), using the
**self-dual kicked Ising chain** (J = b = π/4, uniform longitudinal field h) as the model case.
Status: exploratory. Nothing here is a proof of strong ETH.

Model: `U_h = K · exp(-i(π/4 Σ Z_j Z_{j+1} + h Σ Z_j))`, `K = exp(-i π/4 Σ X_j)`.
Since the field commutes with the Ising layer, the Heisenberg step factors as `τ_h = D_h ∘ α_0`
(Clifford map α_0 at h = 0, followed by on-site Z-rotations D_h).

## Architecture (mirrors quantum unique ergodicity)

```
Strong ETH
  ⇐ R1:  ETH ⇔ every eigenstate limit has full mean entropy
  ⇐ (I)  entropy positivity of eigenstate limits          (Anantharaman-type step)
     + (II) rigidity: positive-entropy states invariant under shift + U_h are ω_∞   (Rudolph/Lindenstrauss-type step)
```

## Results — status ledger

### Proved (in session; needs careful write-up)
- **R1 (outline).** In 1D, strong ETH ⇔ all eigenstate limits have mean entropy s(e); uses the Gibbs variational
  principle, Araki uniqueness, and affinity of mean entropy (mixtures of temperatures excluded automatically).
- **Moment reduction (Floquet).** With x_n = d_B Tr ρ_{B,n}^2 − 1 ≥ 0: max_n x_n ≤ (Σ_n x_n^k)^{1/k}; the moments
  are long-time averages of 2k-replica partial spectral form factors. Obstruction: needs Heisenberg-time control.
- **Theorem M.** An eigenstate limit with entropy deficit D > 0 yields an ℓ-block projection of Gibbs weight
  ≤ e^{-ℓ(D-δ)} whose repeated-measurement survival decays at most at the light-cone rate 2vτ·D_max per step.
  (Inputs to double-check: quantum Stein lemma with 1D Gibbs reference; Sen's non-commutative union bound.)
- **X-content lemma.** For any Pauli string σ, every site of its support carries X content in σ or in α_0(σ).
- **Mover structure at h = 0.** α_0 acts on Paulis (over F2[u^±]) as M = [[1,1],[s,s+1]], s = u+u^{-1},
  char. poly (λ+u)(λ+u^{-1}). Right-movers R_j = Y_j Z_{j+1}, left-movers L_j = Z_{j-1} Y_j; [R_j, L_k] = 0;
  α_0: R_j → R_{j+1}, L_j → L_{j-1}. Local conserved charges at h = 0 are chiral mover polynomials; a monomial
  with |A| movers has X content |A| ≥ 1.
- **Rigidity fails at h = 0.** Products of arbitrary TI states on the chiral algebras A_R ⊗ A_L are shift- and
  α_0-invariant with any entropy (extension to the full algebra across the finite-index glue sector: to check).
- **Second-order relaxation theorem.** For any α_0-invariant full-rank ρ_0 (Q_0 = −log ρ_0):
  D(ρ_N ‖ ρ_0) = (h²/2) Σ_ab |(K_N)_ab|² |ρ_a−ρ_b| |q_a−q_b| + O(h³) ≥ 0, K_N = Σ_{k≤N} α_0^{-k}(Z_tot);
  equality ∀N iff log ρ_0 lies in the commutant of {U_0, Z_tot, T}. (Excursion terms cancel exactly because
  ω_0([A, Q_0]) = 0.)

### Verified numerically
- Perfect-dephaser reduction: survival on the infinite chain = iterating the block channel
  Φ_h(ρ) = K · D_∂(V_h ρ V_h†) · K† (complete Z-dephasing of the two boundary spins); exact to 1e-16
  (`code/dephaser.py`).
- Two-time block correlations vanish exactly for t ≳ ℓ/2; multi-time survival factorizes exactly (p^k) for generic
  projections at spacing τ = 2, at h = 0 and h = 0.6 (`mt_norm.py`, `surv.py`).
- Right-mover stabilizer trap at h = 0 (survival 2× independent at ℓ = 4); field destroys it with excess factor
  exactly cos²(2h) (`trap.py`).
- Chiral Gibbs states Gibbs(β Σ R-monomials): first-order secular terms bounded; second-order drift
  d⟨q⟩/dN = −2h²|A|⟨q⟩ for |A| = 1, 2 (`secular.py`).
- Commutant of {U_0, Z_tot, T} = momentum projectors + reflections on k = 0, π sectors + projectors onto a few exact
  h-independent eigenstates, for L ≤ 8 (`commutant.py`, `commutant_k.py`, `extra.py`).
- Exact h-independent eigenstates (genuine invariant subspaces of U_0 inside Z_tot = 0; residual ~1e-15): one per
  even L with all local marginals exactly maximally mixed; a second for L ≡ 2 mod 4 whose marginals approach
  maximally mixed (3-site distance 0.50 at L=6, 0.10 at L=10) (`invsub.py`).
- Commutant of the TI-sum algebra B = alg{ΣX, ΣZ, ΣZZ, T}: dihedral only for L = 4–7 and L = 10; at L = 8 one
  extra pair of total-spin-1 towers (non-thermal, but absent at L = 10) (`schurweyl.py`, `bexc.py`, `bexc2.py`).
  A ⊆ B always (U_0 is a function of ΣX, ΣZZ); A = B except in sectors holding exact h-independent eigenstates.


### Lemma A reduction (session 2)
- **Schur–Weyl (proved):** B' = { y ∈ π(C[S_L]) : [y, ΣZZ] = [y, T] = 0 }.
- **Faithful case (proved):** with qudits d ≥ L and generic diagonal D, solutions are exactly C[D_L].
- y commutes with every rotated Ising sum ⇒ with magnon hopping Σ(XX+YY), the domain-wall diagonal, and pair
  creation Π = Σ σ⁺_jσ⁺_{j+1}; also with the global spin flip (layers k and L−k mirror).
- **Two-magnon rigidity:** pair layer (with hopping) gives exactly the dihedral count for odd L = 7, 9, 11
  (`pairlayer.py`); even L has extras at this layer (13/9, 15/11, 29/13 for L = 8, 10, 12).
- **Induction step:** generation from below (`generation.py`, `gen_top.py`) misses a few highest-weight vectors;
  adding in-layer commutation leaves ≤ 2 free dims (L = 7, 8; `induct.py`). Remaining: constraints from above via
  spin-flip folding.
- Adding single-magnon mixed terms (Σ X Z + Z X) and mirror-layer (spin-flip) constraints, the one remaining
  free direction at L = 7 (k = 3) is **Σ_m T^m − Σ_m R_m**, the dihedral sign-character idempotent, which vanishes on
  the lower Specht modules (`induct2-4.py`, `leftover.py`). Hence Lemma A′ holds at L = 7 by layer-wise
  induction.
- **Joint layer solve** (`joint.py`; lower isotypic copies transported by the S_L-equivariant raising map, mirror layers
  via spin flip): free dims vs dihedral leftovers = 1/1 (L=7), 2/1 (L=8: the extra is the known L=8 spin-1 tower),
  1/1 (L=9). So Lemma A′ holds at L = 7 and 9 given the two-magnon base case; reproduces the L = 8 exception.

### Dead ends (do not revisit)
- Dual-unitarity alone: exact scars embed in DU circuits (Logarić–Dooley–Pappalardi–Goold 2023).
- SFF / time-averaged methods: fixed-time only; eigenstates need Heisenberg-time control.
- **No-Trap property is false in every model**: spectral projectors of the block Floquet operator lose ≤ 3/4 of weight
  per step independent of ℓ (`spectrap.py`). Theorem M is therefore true but vacuous as a route.
- Rigidity at h = 0 (chiral product states).

### Retracted
- The "Catalan-many h-independent eigenstates" (`hindep.py`, `scarblock.py`): bug — only one-step no-leakage was
  imposed; the eigen-equation residuals at h = 0.6 were 2.9–9.7. Kept for the record; use `invsub.py` instead.

## Open, in order
1. **Commutant lemma** = Lemma A (cyclic Schur–Weyl: B' = dihedral for large L) + Lemma B (A = B away from exact
   h-independent eigenstates). Planned route: super-Hamiltonian formulation (Moudgalya–Motrunich, PRX 14, 041069).
   Pending check: `python3 code/bexc2.py 12` (expect "B' dim 2" in k = 0 and k = 6).
2. All-orders perturbative rigidity (Stage 3).
3. Non-perturbative quantum Rudolph rigidity at fixed generic h (Stage 4) — needs a new idea.
4. Entropy positivity (I) for eigenstate limits (Stage 5) — must use purity + eigen-equation.

## Code map
| file | purpose |
|---|---|
| `eth_probe.py` | ED probe: per-eigenstate entropy deficit vs Gibbs, local-certificate test (MFIM, PXP) |
| `mt_norm.py` | KIM Floquet operator; block correlation-map norms |
| `surv.py`, `trap.py` | multi-time survival; right-mover trap and its breaking |
| `dephaser.py` | exact perfect-dephaser block-channel reduction |
| `spectrap.py` | block-Floquet spectral-window traps (No-Trap counterexample) |
| `secular.py` | chiral conserved charges; first/second-order survival conditions |
| `commutant.py`, `commutant_k.py`, `extra.py` | commutant of {U_0, Z_tot, T}, per momentum sector |
| `invsub.py` | genuine U_0-invariant subspaces in fixed magnetization; local thermality |
| `schurweyl.py`, `bexc.py`, `bexc2.py` | TI-sum algebra B, double-commutant tests, exceptional blocks |
| `hindep.py`, `scarblock.py` | **retracted** (see above) |

Run scripts from `code/` (they import each other), e.g. `cd code && python3 commutant_k.py 4 5 6 7 8`.

## Statement on the use of AI
This repository records exploratory work carried out with substantial assistance from Claude (Anthropic), which
wrote the code, ran the computations, and drafted the arguments summarized here. All claims are provisional until
independently checked and written up by the author.

### Dead end: Anantharaman–Nonnenmacher half-entropy via Z-histories (2026-11-08)
Dispersion is EXACT for every h and L: ||Π_{a_n} U ⋯ U Π_{a_0}|| = 2^{-n/2} (site-0 factor <a|e^{-iπ/4 X}|b> has modulus 1/√2; D_h is diagonal). Verified numerically (code/dispersion.py).
But the resulting entropy bound is vacuous: after each kick, the Z outcome is exactly uniform for ANY state, since D_h is diagonal. So Z-history entropies are maximal for every state and say nothing about eigenstates. The AN partition has to carry state information that survives a step (spatial blocks of the state itself, not measurement histories).

### Invariant-state bootstrap (2026-11-08), code/inv_sdp.py
For a Floquet chain with no conservation laws, every limit of momentum-eigenstate marginals is a translation-invariant, tau_h-invariant state. So "the tracial state is the unique TI invariant state" implies strong ETH (to infinite temperature). Stage 5 (purity) is not needed for this route.
The SDP outer relaxation: an (n+2)-site marginal with TI consistency plus one-step invariance of the middle n-site marginal. It gives a rigorous upper bound on |<O>| in EVERY momentum eigenstate for all L >= n+2 (modulo solver accuracy; dual certificates are still to be extracted).
max<Z1Z2>: h=0: 0.5 (n=2,3; likely a genuine invariant state at the integrable point). h=0.3: 0.495 (n=3) -> 0.358 (n=4).

### Perturbative rigidity, order h^2 (2026-11-08); proof assembled from existing pieces
Setting: at h=0 the self-dual KIM is a free-fermion Floquet circuit. Under Jordan–Wigner with X on-site, both X_j and Z_jZ_{j+1} are quadratic, while the field Z_j carries a string. Its TI invariant states therefore include every GGE (quasi-free state whose covariance commutes with the one-particle Floquet operator). This explains the bootstrap plateau max<Z1Z2> = 0.5 at h=0.
Claim P2. Let omega_h be TI, tau_h-invariant, analytic in h near 0, and let omega_0 be faithful with log omega_0 a finite-range local Hamiltonian (finite-range GGE truncation). Then omega_0 is tracial.
Proof. Invariance for all small h makes the order-h^2 relative-entropy production of the second-order relaxation theorem vanish. That forces log omega_0 into commutant{U_0, Z_tot, T}. By Lemma B (reduction to global SU(2), (-1)^c and T), the only finite-range local element of that commutant is the identity, so omega_0 is tracial.
Gaps: (i) Lemma B general k (K!=0 cyclicity; K=0) is still open, so this is proved only where Lemma B is; (ii) general GGEs have quasi-local rather than finite-range logs, which needs a tail estimate; (iii) analyticity in h is an assumption. Non-perturbative uniqueness (Stage 4) is what remains.

### Lemma B, K != 0: structure of the middle-layer block (2026-11-08), code/krylov_depth.py
- Reduction (rigorous): V_1^K is 1-dimensional for K!=0, so the commutant is scalar iff the seed e_K = sum_S (sum_{x in S} w^{Kx}) |S> is cyclic for alg(E_0..E_k, Q). (Any X in the commutant acts as a scalar c on e_K, hence as c on alg·e_K.)
- Dyck-path model: for L = 2k+1 the block has dimension C(2k+1,k)/(2k+1) = Catalan(k), because no k-subset is fixed by a nontrivial rotation. By the cycle lemma each rotation orbit contains a unique Dyck path of semilength k (append one D). Clusters of 1s become peaks, so Q = (-1)^{#peaks}, and the Q-eigenspace dimensions are parity sums of Narayana numbers N(k,p). A1 becomes the move-one-U-step operator projected back to Dyck form.
- Depth data: cumulative rank of span{E_j Q ... E_j Q e_K} by Q-depth: L=7: [4,5]; L=9: [5,14]; L=11: [6,31,42] (block dims 5, 14, 42). Depth 1 shows E_j Q e_K != 0 for every isotypic j (connectivity). The required depth grows with L, so a bounded-word explicit proof will not work.
- Remaining: prove cyclicity on the Dyck/Narayana model. Candidate: an induction on k that removes a peak (Narayana recursion), or identifying alg(E_j, Q) with a known algebra acting on Dyck paths (Temperley–Lieb-type).

### Lemma B: rank-one projector and the Lemma A route (2026-11-08)
- On the K!=0 block, E_1 = |e_K><e_K| is a rank-one projector inside the algebra. So alg acts as all of End(alg·e_K), and its orthogonal complement is an invariant subspace on which E_1 = 0. Lemma B (K!=0) <=> no nonzero invariant subspace avoids V_1.
- Identity: Q X_j Q^dag = -Z_{j-1} X_j Z_{j+1}, and Q^2 is a scalar on the ring. So alg{SU(2), Q, T} contains the global SU(2) generators and their conjugates by the cluster entangler (sum ZXZ, sum ZYZ).
- Route tried: if sum ZZ were in alg{SU(2), Q, T}, then Lemma B would follow from Lemma A (which is proved for prime L). Lie closure of {sum X, sum Y, sum Z, sum ZXZ} on the infinite chain (code/lieclosure.py): dims 7 -> 17 -> 99 after 3 rounds, and sum ZZ, the Heisenberg sum and sum ZIZ are not yet in the span. This is inconclusive: deeper rounds or associative products could still produce them.
- Finite-ring full Lie closure (code/lie_finite.py) of {Sx, Sy, Sz, sum ZXZ, sum ZYZ}: dims 21 (L=4), 78 (L=5), 187 (L=6). sum ZZ and the Heisenberg sum are NOT in it at any of these L. Dead end at the Lie level: the "Lemma B from Lemma A" route would need sum ZZ to come from associative products, not commutators. (Note 21 = dim so(7) and 78 = dim so(13), which hints at a hidden free-fermion-type structure in the dynamical Lie algebra.)
- But sum ZZ IS in the associative algebra alg{Sx,Sy,Sz,Q,T}: the double-commutant test (code/dcomm.py) passes for L=4,5 (commutant dim 5 for both). So the Lemma A route survives only via genuinely non-Lie (product) expressions; what's needed is a uniform-in-L algebraic formula for sum ZZ. Obstacle: products of TI sums create bilocal "far" tails that commutators cannot separate from the near commuting terms (e.g. the next-nearest Z_{j-1}Z_{j+1} piece of {sum ZXZ, Sx}).
- Single-layer induction no-go (code/ne_check.py). Inducting up the layers would need (NE_k): no momentum-K vector in the top component V_k (ker of the lowering map) is supported on one cluster parity. This FAILS widely, e.g. L=11 already at k=2 (dimension-3 violations for every K). So top components contain Q-eigenvectors at their first layer; the constraint that pins them down comes only from higher layers, where M_k reappears. This is why the faithful middle layer (all M_j at once) is required, and it confirms the earlier "layer chains fail" finding at the level of the cleanest possible criterion.

### Bootstrap tightness (2026-11-08), code/ring_vs_sdp.py
Every momentum eigenstate on a ring L >= n+2 is feasible for the window-n SDP. So SDP(n) >= max_{eigenstates, L=n+2} |<Z1Z2>|.
h=0.3: rings give 0.349 (L=5), 0.337 (L=6), 0.242 (L=8), 0.213 (L=10). SDP gives 0.495 (n=3) and 0.358 (n=4).
So by n=4 the relaxation is within ~6% of the true finite-size eigenstate value. The bootstrap is nearly tight. Consequence: proving SDP(n) -> 0 is essentially equivalent to proving strong ETH with a finite-size rate. It is a sharp reformulation, not a shortcut.

### h = π/4 Clifford point: uncertainty bound, closed form, and a non-tracial invariant state (2026-12-08), code/pi4/
- **Uncertainty mechanism.** For any TI τ-invariant state ω and Pauli v, |ω(g·v)| = c on the free Z²-orbit (no gliders at π/4). Lovász-θ uncertainty relation: c² ≤ θ(G_F)/|F|, where G_F = anticommutation graph on a window F. Numerically θ/|F| → 0.140 (Z₀, side 14) and 0.126 (X₀, side 10), still decreasing (`theta.py`).
- **Closed form (proved, checked).** The commutation polynomial of v with T^dτ^k v is b_k = a_k q₁ + a_{k−1} q₀, with q₀ = B(v,v), q₁ = B(v,Mv), a_k Fibonacci polynomials in t = 1+u+u⁻¹ (M^k = a_k M + a_{k−1} I). Char-2 doubling: a_{2k} = t a_k², a_{2k−1} = a_k² + a_{k−1}² (`chk.py`).
- **vdC reduction.** θ forces ω(v) = 0 for all invariant ω iff the anticommutation set S(v) ⊂ Z² is a van der Corput set (Ruzsa). Necessary: S(v) meets every finite-index sublattice (`lat.py`).
- **Counterexample (proved).** v = Z₁X₂: q₀ = u+u⁻¹, t q₁ = u⁻¹+u+u³ are odd ⇒ even part of b_{2k} vanishes ⇒ the (2Z)²-orbit of v commutes. It generates a stabilizer group, free of rank 2 over F₂[u^{±2}] (M has no eigenvector over F₂(u)), so −I ∉ G. Its stabilizer state is (T², τ²)-invariant; averaging over the 4 cosets gives a TI τ_{π/4}-invariant state with ω̄(Z₁X₂) = 1/4 ≠ 0. **Uniqueness fails at π/4**, a char-2 algebraic-action pathology (cf. Einsiedler on Ledrappier's shift). Any uniqueness proof must use something false at Clifford points: a non-Clifford field or eigenstate purity/entropy.
- **Does it survive h = π/4 + ε? Bootstrap SDP inconclusive** (`pi4/sdp_eps.py`, `pi4/sdp4.py`). n=4 upper bounds on 2-site Paulis: h=π/4: XX .500 ZZ .401 ZY .374 ZX .374; h=0.85: .495/.401/.335/.381; h=0.6: .455/.421/.478/.327. The relaxation's floor (~0.35–0.5) sits above the π/4 counterexample value 1/4 at every h, so n ≤ 4 cannot separate Clifford from generic fields. Next: perturbative solvability of ω̄ at order ε (cokernel condition along τ_{π/4}-orbits), which is exact and cheap.
- **Order-ε deformation of ω̄: no obstruction found** (`pi4/pert.py`, `pi4/pert2.py`). With τ_{π/4+ε} = D_ε ∘ τ_{π/4}, the first-order equation ω₁∘τ − ω₁ = −ω̄(i[Z_tot, τ(·)]) is solvable along a τ-orbit iff the signed partial sums of g(n) = ω̄(i[Z_tot, τⁿσ]) stay bounded. On rings L = 48, 96 (ring stabilizer state is pure, rank L; times n < L/3 as an infinite-chain proxy), for all 2- and 3-site strings: 13 orbits have g ≠ 0, all with finitely many nonzero terms; partial sums settle at constants in {0, ±0.5, ±1}. Caveats: first order only, positivity of ω̄ + εω₁ not checked, ring proxy. **Evidence that zero-entropy non-tracial invariant states persist off the Clifford point** ⇒ the "uniqueness of TI invariant states" route is likely false near π/4; entropy positivity of eigenstate limits (Stage 5) looks unavoidable.
- **Eigenstates do not follow ω̄** (`pi4/eig.py`). Max over all momentum eigenstates of |⟨P₀Q₁⟩| (all 9 two-site Paulis), U = K exp(−i(π/4 ΣZZ + hΣZ)):
  h = π/4+0.1: 0.275 (L=8), 0.203 (L=10), 0.122 (L=12); h = π/4+0.2: 0.312, 0.147, 0.122. Already below ω̄'s value 1/4 at L = 10 and still falling. So ω̄-like invariant states (likely present near π/4) are not reached by eigenstates; what excludes them must be eigenstate-specific (purity + exact eigen-equation), i.e. Stage I.
- **Longer strings in eigenstates** (`pi4/eigl.py`). Max over eigenstates and over Pauli strings of support length l of |⟨P⟩|:
  ε=0.02: L=8: .24/.33/.33/.56/.64 (l=1..5); L=10: .17/.23/.27/.33/.37; L=12: .17/.19/.18/.24/.29.
  ε=0.10: L=8: .26/.28/.28/.39/.51; L=10: .20/.20/.25/.28/.30; L=12: .15/.12/.16/.18/.22.
  Every l decreases with L at both ε; larger l is a finite-size (l/L) effect. Even at ε=0.02 no eigenstate locks onto long stabilizers. No mechanism signature here: eigenstates simply look thermal-trending.
- **Constraint (gkc).** At h = π/4 the components of ω̄ are exact zero-entropy eigenstates on even rings, so strong ETH is false at the Clifford point. Any Stage I argument must therefore use non-Clifford-ness quantitatively (an ε-dependent input). Purity + τ-invariance + TI is not enough. Candidate input: the Bertini–Kos–Prosen exact RMT spectral form factor for the self-dual KIM, which holds at generic h and fails at π/4.

### Stage II at generic h: gkc round (2026-12-08)
Goal: TI, τ_h-invariant ω with mean entropy s(ω) > 0 ⇒ ω = ω_∞.
- **Idea 1: operator-norm uncertainty.** For Hermitian A_i: Σ ω(A_i)² ≤ λ_max(K), K_ij = ‖½{A_i, A_j}‖, applied to A_p = T^aτ^n A. c = 0 if K has zero Cesàro density. **Killed:** at generic h, τⁿA is a superposition of many Paulis and the part commuting with A has O(1) operator norm, so K(p) does not decay. The Clifford mechanism needs *exact* anticommutation.
- **Idea 2: averaging + Hilbert–Schmidt.** ω(A) = Σ_P β_P ω(P) with β = average of T^aτⁿA over a window F; ‖β‖₂² ≈ (1/|F|)Σ C(p) is small (dual-unitary: infinite-temperature correlations live on the light cone). But Cauchy–Schwarz costs (Σ_{P ⊂ block ℓ} ω(P)²)^{1/2} = (2^ℓ tr ρ_ℓ²)^{1/2} = e^{ℓ(log 2 − s₂)/2}, with ℓ ≳ window width. **Killed** unless s₂ = log 2 already: it loses exponentially in the entropy *deficit*.
- **Constraint logged.** Any Stage II mechanism must beat the e^{ℓ(log 2 − s)} loss, i.e. use entropy *rate along a direction* (Einsiedler–Katok–Lindenstrauss high-entropy method), not entropy density. Classically that method runs on leafwise (conditional) measures along unstable foliations. **The missing object is a quantum analogue of leafwise measures for a QCA.** This is the precise new idea Stage II needs.
- **Proposed substitute for leafwise measures:** `notes/lightcone_filtration.md`. β = τ^{-1}T satisfies β(A_{[0,∞)}) ⊆ A_{[0,∞)} with a one-qubit relative commutant per step (GNVW index 2). The C_n = β^n(C_0) form a new qubit chain on which ω restricts to a shift-invariant state; its mean entropy h_β is the directional entropy. Tail = gliders (nontrivial at h = 0, as it should be). Stage II reduces to P1 (trivial tail), P3 (s ≤ (h_β + h_{β'})/2) and P4 (h_β > 0 ⇒ h_β = log 2). P2 (max directional entropy ⇒ ω_∞) is proved given P1.
- **P3 partially proved** (`notes/lightcone_filtration.md`): window splitting A_{[0,R+2N)} = 𝒞_N ⊗ 𝒟_N gives 2s ≤ h_β + δ_β for all invariant states, hence h_β ≥ 2s − log 2 (unconditional). The full P3 needs δ_β ≤ h_{β^{-1}}, i.e. a localization lemma for the light-cone chain factors C_n.
- **P3 PROVED** (`notes/lightcone_filtration.md`, Lemma 4): with mirror γ = τ^{-1}T^{-1}, the two past light-cone chains commute exactly (the legs of the causal triangle), so s(ω) ≤ ½(h_β + h_γ) for every TI τ_h-invariant state, at every h. Stage II now = P1 (trivial tails) + P4 (rigidity of positive directional entropy).
- **P1 reduced** to mixing of the edge channels E_W(h) = Φ_W∘β. These have a unimodular non-identity eigenvalue only at finitely many h per W (algebraic-curve argument, anchored by nilpotency at π/4), so they are mixing off a countable set. Remaining: the edge-factorization norm estimate. Numerics: second |ev| 0.825/0.917 (h=0.3, W=2/4), 1 at h=0, 0 at π/4.
