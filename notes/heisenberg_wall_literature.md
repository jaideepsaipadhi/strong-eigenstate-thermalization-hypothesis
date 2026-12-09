# The Heisenberg-time wall: literature scope (2026-12-08)

**The wall.** Eigenstate statements (every eigenstate thermal) need dynamics resolved at quasi-energy scale ~1/D, i.e. times t ~ D = 2^L (Heisenberg time). All exact many-body control (light cones, dual-unitarity, SFF at fixed t) lives at t = O(L) or fixed t as L → ∞.

## A. Routes that go *through* long times (and where they stop)
1. **Spectral form factor, exact.** Bertini–Kos–Prosen, PRL 121 (2018), arXiv:1805.00931: SFF of self-dual KIM equals RMT for every fixed t as L → ∞ (proved for odd t, conjectured for even t). Flack–Bertini–Prosen, PRR 2 (2020), arXiv:2009.03199: full SFF distribution via moment lower bounds. *Stops at:* fixed t, L → ∞. No uniformity in t up to 2^L.
2. **Thouless time / random Floquet circuits.** Chan–De Luca–Chalker, PRX 2018, arXiv:1803.03841 (t_Th grows with L in 1D); Friedman–Chan–De Luca–Chalker PRL 2019 (U(1), diffusive t_Th); Chan–De Luca–Chalker arXiv:2012.05295 (spectral Lyapunov exponents, higher-point SFF); Chan–Shivam–Huse–De Luca, Nat. Commun. 2022, arXiv:2109.04475 (TI circuits, scaling forms); Shivam–De Luca–Huse–Chan PRL (Ginibre). Gharibyan–Hanada–Shenker–Tezuka arXiv:1803.08050 (ramp onset). *Stops at:* large-q / diagrammatic / physical rigor; ensemble averages.
3. **Field theory for random Floquet circuits.** Liao–Galitski arXiv:2210.06480: ETH for Floquet random circuits "at a physical level of rigor"; open: rigorous saddle point.
4. **Equilibration bounds (time averaging).** Reimann; Linden–Popescu–Short–Winter PRE 79 (2009); Short arXiv:1012.4622; Short–Farrelly arXiv:1110.5759 (finite time, gap-degeneracy condition); García-Pintos–Linden–Farrelly–Short arXiv:1402.1093. *Stops at:* their time bounds scale with dimension (exponential in L). This is the wall itself, made explicit.
5. **Designs / complexity at exponential times.** Brandão–Harrow–Horodecki (local random circuits → t-designs); Haferkamp et al. (linear growth of complexity); Oszmaniec et al. arXiv:2205.09734 (saturation, recurrence). *Relevance:* ETH-level statements need t-designs with t ~ D, far beyond any proven design bound.

## B. Routes that *bypass* long times (the important family)
6. **Entropic uncertainty for eigenstates (THE template).** Anantharaman, Ann. Math. 2008; Anantharaman–Nonnenmacher, Ann. Inst. Fourier 2007; Anantharaman–Koch–Nonnenmacher arXiv:0704.1564; **Anantharaman–Nonnenmacher, Walsh-quantized baker, Ann. Henri Poincaré 8 (2007), arXiv:math-ph/0512052.** Every semiclassical measure of Anosov eigenfunctions has KS entropy ≥ half the maximum (h_KS ≥ λ/2 for the Walsh baker). The proof uses the eigen-equation only up to ~2× Ehrenfest time plus the Maassen–Uffink entropic uncertainty principle. **No Heisenberg-time input.** Note: the Walsh-quantized baker is literally a qubit chain with a shift, i.e. a QCA. QUE fails there (fractal semiclassical measures), but the entropy floor holds.
   Follow-ups: Rivière (2010), Anantharaman–Silberman (2013), Eswarathasan arXiv:2102.13528 (log-modes).
7. **Fractal uncertainty principle.** Dyatlov–Zahl GAFA 2016; Bourgain–Dyatlov Ann. Math. 2018; **Dyatlov–Jin Acta Math. 220 (2018), arXiv:1705.05019** (semiclassical measures on hyperbolic surfaces have full support); Dyatlov–Jin–Nonnenmacher JAMS 35 (2022) (variable curvature); arXiv:2103.06633 ("The full delocalization of eigenstates for the quantized cat map"; authors to be checked); Kim–Miller arXiv:2503.01528. Proves **full support** (no eigenstate limit vanishes on an open set) *without* Heisenberg time. This is the analogue of our faithfulness target.
8. **Counterexamples showing what must be excluded.** Faure–Nonnenmacher–De Bièvre CMP 239 (2003), arXiv:nlin/0207060 (scarred cat-map eigenstates via short quantum periods); Faure–Nonnenmacher CMP 245 (2004) (maximal scarring ≤ 1/2); Bonechi–De Bièvre arXiv:nlin/0202045; Kurlberg–Rudnick (Hecke QUE); Koirala arXiv:2605.06569. **Our π/4 counterexample is the many-body analogue of Faure–Nonnenmacher–De Bièvre:** Clifford = cat map, finite order of U on rings = short quantum period.
9. **Quantum ergodicity (almost all).** Shnirelman, Zelditch, Colin de Verdière; Bouzouina–De Bièvre (cat maps); Anantharaman–Le Masson (regular graphs); survey arXiv:2103.08093. Many-body analogue = weak ETH.

## C. Proven eigenstate thermalization (no locality, or weak)
10. **Random matrices, strong form.** Cipolloni–Erdős–Schröder CMP 388 (2021), arXiv:2012.13215 (ETH for Wigner, optimal N^{-1/2}, all eigenvectors simultaneously); Erdős–Riabov CMP 2024 (Wigner-type); generalized Wigner arXiv:2302.00157; Bourgade–Yau (DBM eigenvectors). Tool: multi-resolvent local laws, which are exactly a substitute for Heisenberg-time control, using randomness.
11. **Translation-invariant, non-local.** Sugimoto–Henheik–Riabov–Erdős, J. Stat. Phys. 190 (2023), arXiv:2304.04213: ETH for a *typical* TI system with L-body interactions. Huang–Guo arXiv:2312.00410: subsystem ETH for TI systems (algebraic rate).
12. **Weak ETH.** Biroli–Kollath–Läuchli; Mori arXiv:1609.09776 (exponentially small exceptional fraction, large deviations); Iyoda–Kaneko–Sagawa; Huang arXiv:2009.05095 (convergence-rate lower bounds); Sugimoto et al. arXiv:2303.10069 (ETH for m-body operators, m < α*N).
13. **Algebraic circuits.** arXiv:2509.04410 (LFSR Floquet circuits: almost all eigenstates satisfy infinite-temperature ETH).
14. **Thermalization of states, not eigenstates.** Pilatowsky-Cameo–Choi arXiv:2409.07516 (TI, high temperature, no perfect resonances); Bertoni–Wassner–Guarnieri–Eisert, Commun. Phys. 2025 (typical thermalization of low-entanglement states, energy smoothing).

## D. Obstructions inside dual-unitary circuits
15. **Scars in DU circuits.** Logarić–Dooley–Pappalardi–Goold PRL 132 (2024), arXiv:2307.06755: maximally chaotic, ergodic, mixing DU circuits can carry embedded nonthermal eigenstates. ⇒ **Strong ETH is false for the DU class as a whole.** Any theorem must use model-specific structure (self-dual KIM at generic h), or an explicit no-scar hypothesis. Alves–Fritzsch–Claeys, Quantum (2025), arXiv:2504.08517 (full ETH probes, integrable DU).

## Scoping verdict
- Routes A1–A5 **cannot** cross the wall with current tools. Each one is the wall in disguise (fixed t, ensemble averages, dimension-sized time bounds).
- Routes C10–C11 cross it **only with randomness** (local laws / DBM).
- **Route B6–B7 is the only known mechanism that proves every-eigenstate statements for deterministic chaotic systems without Heisenberg time.** It gives entropy floors (≥ half) and full support, not QUE. In ETH terms these are exactly the quasi-RH / PNT-level rungs: an entropy floor for every eigenstate (Stage I, partial) and faithfulness.
- Translation for us: Ehrenfest time ↔ light-cone crossing time ~L. Anosov unstable leaves ↔ our light-cone legs (β, γ chains). KS entropy ↔ h_β, h_γ. Maassen–Uffink ↔ an entropic uncertainty relation between the two legs. Target theorem (Anantharaman-type): **every eigenstate limit of self-dual KIM at generic h has h_β + h_γ ≥ c > 0, hence (P3) positive entropy density — Stage I with a non-sharp constant.** The leg decomposition proved today is precisely the structure this method needs.

## Adapting Anantharaman–Nonnenmacher to the legs: first round (2026-12-08)
**Attempt.** Pure eigenstate ψ on a ring of L sites, ω its marginal (τ- and T-invariant). Take two subalgebras 𝒩 ≅ M_{2^N}, ℳ ≅ M_{2^M} that are *quasi-orthogonal* (tr(ab) = tr a · tr b, i.e. a commuting square with intersection ℂ) and whose ω-entropies are tied together by invariance: legs, blocks A_{[0,M)} and τ^t(A_{[0,M)}), and so on. The relative-entropy uncertainty relation for commuting squares (the Gao–Junge–LaRacuente form of Berta / Frank–Lieb) gives
  D(ψ‖E_𝒩ψ) + D(ψ‖E_ℳψ) ≥ D(ψ‖tr/2^L)  ⇒  S(ω|𝒩) + S(ω|ℳ) ≥ (N + M − L) log 2.
**Killed by counting.** Quasi-orthogonal *factor* pairs satisfy N + M ≤ L (a·b ≤ D). So the bound is never positive. A product state already shows that no purity-only argument can do better. Concretely, for blocks: A_{[0,M)} and τ^t A_{[0,M)} are exactly quasi-orthogonal in a DU circuit iff no light ray connects them, i.e. t ∈ [M, L−M], which forces M ≤ L/2: precisely the counting limit.
**Why AN escape this and we don't (yet).** Their partitions are *maximal abelian* (classical measurements; the semiclassical limit is a classical measure). Maassen–Uffink for MASAs gives H_X + H_Z ≥ −2 log c with c ~ D^{-1/2}, i.e. log D bits from only D-dimensional commutative algebras, not D². The von Neumann entropy of a quantum limit state has no such room: the factor version above is tight.
**Constraints logged.**
1. An entropy floor for every eigenstate cannot come from an uncertainty relation between quasi-orthogonal *factors* plus purity alone. It is vacuous by dimension counting.
2. The AN mechanism transfers to *measured* (Shannon) entropies along MASAs inside the legs. That would give: every eigenstate has measured leg entropy ≥ c·L in suitable bases. By itself that is not ETH-level (product states have large measured entropy in a rotated basis), so it is useful only if paired with a Stage II that works with classical (measured) leg processes.
3. A genuine vN floor needs a dynamical input beyond counting. The candidate is the DU ray structure: for M > L/2 the blocks fail quasi-orthogonality only along light rays, and at generic h ray correlations decay like λ^t (edge gap). Whether that defect can be made smaller than the 4^M dimension loss is the open quantitative question. It is exactly where the Heisenberg-time difficulty reappears.

## Core-step literature: beating dimension counting with dynamics (2026-12-08)
The core step: an *approximate* uncertainty principle whose defect (light-ray correlations, decaying like λ^t at generic h) beats the 4^M dimension loss, giving a von Neumann entropy floor for every eigenstate.

**E. Approximate commuting squares and quasi-factorization (the tool for "uncertainty with a defect").**
- Gao–Junge–LaRacuente, arXiv:1710.10038: commuting squares ⇒ generalized SSA ⇒ Maassen–Uffink with memory.
- LaRacuente, arXiv:1912.00983 (quasi-factorization / multiplicative comparison of subalgebra-relative entropy): replaces the commuting-square equality by D(ρ‖E_S ρ) + D(ρ‖E_T ρ) ≥ c·D(ρ‖E_{S∩T}ρ) for non-commuting conditional expectations, with constants controlled by ‖E_S E_T − E_{S∩T}‖ and by the index (logarithmic scaling). **This is exactly the inequality needed with the ray defect as the non-commutativity.**
- Petz, arXiv:quant-ph/0610189 (complementarity, quasi-orthogonal subalgebras); Ohno–Petz; Coles–Berta–Tomamichel–Wehner, RMP 2017 (entropic uncertainty review); Frank–Lieb (Maassen–Uffink with S(ρ)); arXiv:2001.00799 (time–energy entropic uncertainty via commuting squares).
- Related: approximate tensorization / MLSI literature (Bardet, Capel, Gao, Lucia, Pérez-García, Rouzé).

**F. Fractal uncertainty principle (FUP): the only known way to beat the "1/2" counting barrier.**
- Bourgain–Dyatlov Ann. Math. 2018; Dyatlov–Zahl GAFA 2016; Dyatlov survey (2019); Dyatlov–Jin arXiv:1608.02238 (open quantum baker's maps, spectral gap strictly beyond max(0, ½ − δ)); Dyatlov–Jin arXiv:1702.03619 (Dolgopyat's method + FUP); Cohen arXiv:2206.14131 (APDE 2025; 2D discrete Cantor sets: FUP iff no pair of orthogonal lines); Kangabire arXiv:2406.06815 (exponent bounds); random alphabets arXiv:2107.08276; Nonnenmacher–Zworski (Walsh open bakers).
- **Demeter arXiv:2002.09529: the FUP *fails* for the Walsh–Fourier transform** (δ-regular sets with δ ≥ ½). Walsh = tensor-product / characteristic-2 Fourier analysis, i.e. qubit chains with Clifford-like structure. **This is the harmonic-analysis twin of our π/4 counterexample:** tensor/char-2 structure kills the uncertainty gain. The gain requires genuinely "irrational" mixing between scales, which for us must come from D_h at generic h.
- ⇒ **Precise form of the core step (FUP for the kicked Ising chain):** at generic h, the light-cone leg algebras of a block and its τ^t-image satisfy an operator-norm FUP: ‖P_X · τ^t(P_Y)‖ ≤ 2^{-βL} for projections supported on "porous" sets of leg configurations, with β > 0 beyond the counting exponent. At π/4 it fails (Walsh-type), and at h = 0 it fails (gliders).

**G. Eigenstate-entanglement results (what a floor must be consistent with).**
- Huang arXiv:1708.08607 (average eigenstate entanglement; rigorous upper bound m ln 2 − Θ(1/n) for any local H); Huang arXiv:2202.01173 (mid-spectrum eigenstates deviate from maximal entanglement by a constant).
- Vidmar–Hackl–Bianchi–Rigol arXiv:1703.02979 (free fermions: non-maximal volume law).
- **Chen–Yan–Wu arXiv:2510.27511: a Floquet Rydberg-blockade system with Wigner–Dyson statistics and local thermalization in which *every* eigenstate has entanglement ≤ ln 2 (area law).** ⇒ Spectral chaos does *not* imply an entropy floor. Any floor must use the tensor-product (unconstrained) Hilbert space, not just spectral statistics. A strong constraint: the SFF route alone cannot give Stage I.
- arXiv:2509.04410, Appendix A: volume law for "many-handed clock" eigenstates via S₂ of U_{t:0}|φ⟩. Technique: build eigenstates from time-shifted orbits and inherit Rényi-2 bounds. Possibly adaptable (eigenstate = time-average of a translated product state).

**Verdict on the core step.** The strategy now has two concrete halves, each with direct literature precedent:
1. **Analytic half (FUP):** an operator-norm fractal uncertainty principle for the self-dual KIM leg algebras at generic h. Precedent: Dyatlov–Jin open bakers; obstruction: Demeter (Walsh) ↔ our π/4.
2. **Entropic half (quasi-factorization):** convert the FUP overlap bound into a von Neumann entropy floor with an additive error. Precedent: LaRacuente quasi-factorization; AN's use of Maassen–Uffink.
Neither exists for many-body QCA. Half 1 is the genuinely new mathematics; it is where "non-Clifford ⇒ irrational mixing of scales" must be made quantitative.

## FUP probe, first numerics (2026-12-08, `code/fup.c`, C, power iteration)
Quantity: σ = ‖1_X U^t 1_X‖ with X = {configurations with 0 on every even site}, so |X| = N^{1/2} (δ = ½). At δ = ½ the trivial "flat-matrix" bound gives exponent β := −log₂σ / L ≥ 0, so **any uniform β > 0 is an FUP gain.** A Haar-random unitary gives σ ≈ 2N^{-1/4}, i.e. β ≈ ¼ (shown as "random").
| L | h=0 | h=π/4 | h=0.3 | h=0.7 | h=1.1 | random β |
|---|---|---|---|---|---|---|
| 10 | – | σ=.707 (β .05) | .611 (.07) | .748 (.04) | .500 (.10) | .15 |
| 12 | – | .500 (.08) | – | – | – | .17 |
| 14 | 1.000 | .088 (.25) | .417 (.09) | .270 (.13) | .254 (.14) | .18 |
| 16 | – | .0625 (.25) | – | – | – | .19 |
| 18 | 1.000 | .0625 (.22) | .299 (.10) | .125 (.17) | .116 (.17) | .19 |
| 20 | – | .500 (.05) | .322 (.08) | .236 (.10) | .077 (.18) | .20 |
(t = L throughout; t = 2L at L = 18 gives .129 / .107 for h = .7 / 1.1, essentially unchanged.)
**Readings.**
- h = 0: σ = 1 exactly. No uncertainty gain (gliders), as predicted.
- h = π/4: σ jumps arithmetically with L (½ at L = 12 and 20, 1/√2 at L = 10, but 1/16 at L = 16 and 18). **No uniform FUP at the Clifford point.** This is the Walsh failure (Demeter) and the cat-map "short period" mechanism (Faure–Nonnenmacher–De Bièvre), visible directly.
- Generic h: β > 0 at every size tested. h = 1.1 climbs steadily to the random value (.10 → .14 → .17 → .18). h = 0.7 and 0.3 are non-monotone (h = 0.7: .17 at L = 18, .10 at L = 20), so uniformity in L is not yet established there. Possible near-resonances.
**Status.** First evidence that a fractal-uncertainty gain exists at generic h and is absent at h = 0 and π/4. Next: (i) larger L and many porous families (random sublattices, Cantor-type digit sets) to see whether inf_L β stays > 0; (ii) map the h-dependence of inf_L β (are there resonant fields besides 0 and π/4?).

## FUP probe: h-scan and other porous families (2026-12-08)
Exponent β = −log₂‖1_X U^L 1_X‖ / L, with |X| = √N (δ = ½); the trivial bound is β ≥ 0. Family 0 = even sublattice fixed (`code/fup_scan.txt`).
| h | L=14 | L=16 | L=18 |
|---|---|---|---|
| .05 | .009 | .010 | .011 |
| .15 | .037 | .035 | .035 |
| .25 | .069 | .059 | .072 |
| .35 | .101 | .069 | .114 |
| .45 | .125 | .120 | .155 |
| .55 | .144 | .152 | .176 |
| .65 | .134 | .131 | .171 |
| .75 | .181 | .207 | .186 |
| .85 | .211 | .186 | .179 |
| .95 | .149 | .160 | .177 |
| 1.05 | .132 | .143 | .173 |
| 1.15 | .160 | .161 | .179 |
| 1.25 | .158 | .153 | .175 |
| 1.35 | .127 | .083 | .141 |
| 1.45 | .094 | .037 | .080 |
| 1.55 | .201 | .002 | .138 |
Random sublattices (3 seeds) at L = 16 / 18: h = .45: .13–.16 / .18; h = .85: .20–.22 / .19–.20; h = 1.15: .19 / .19–.20. These sit near the Haar value; the gain is robust across porous families.
**Picture.** β(h) > 0 on the interior and roughly stable or increasing in L. It vanishes as h → 0 (β roughly ∝ h^{1.2}) and as h → π/2. Both are glider fields (the set E ⊇ (π/2)ℤ). Near π/2 there are arithmetic dips at L = 16 (β = .002 at h = 1.55). Exact π/4 is arithmetic (previous table), but nearby fields (.75, .85) show large β at these L. Some L = 16 dips (h = .35, 1.35–1.55) suggest resonances whose width shrinks with L.
**Conjecture (FUP for self-dual KIM).** For every compact K ⊂ (0, π/2) \ {π/4} there is β_K > 0 such that ‖1_X U^t 1_Y‖ ≤ C·2^{-β_K L} for t ≥ L and all porous X, Y of dimension ½, uniformly in L, with β_K → 0 at the glider fields and failing at π/4 along arithmetic L.

## FUP at fixed time t (toward a proof by transfer matrices) (2026-12-08)
σ_L(t) = ‖1_X U^t 1_X‖, X = even sublattice fixed to 0, |X| = √N.
| h | t=1 (L=12/16/20) | t=2 | t=3 | t=4 |
|---|---|---|---|---|
| 0 | .125/.0625/.031 | **1/1/1** | .25/.0625/.031 | **1/1/1** |
| 0.5 | .125/.0625/.031 | .457/.352/.271 | .232/.122/.062 | .349/.271/.195 |
| π/4 | .125/.0625/.031 | .125/.0625/.031 | .25/.125/.0625 | .25/.0625/.031 |
| 1.1 | .125/.0625/.031 | .501/.398/.316 | .232/.121/.062 | .296/.192/.125 |
**Readings.**
- Odd t gives σ = 2^{-L/4} for every h, including h = 0. That is a trivial product effect: the kick K rotates each fixed site, ⟨0|k|0⟩ = 1/√2. Odd times carry no chaos information.
- **Even t is the real test.** At h = 0, σ = 1 exactly (gliders return at even times). At generic h, σ decays exponentially: β₂ ≈ 0.07 (h = 0.5) and ≈ 0.083 (h = 1.1); β₄ ≈ 0.09–0.10. At π/4, β₂ = 1/4 (the Clifford point is *good* at fixed small t; its failure is arithmetic at t ~ L).
- **So the nontrivial gain is already present in a depth-2 circuit at fixed t.** It is a finite-depth, translation-invariant statement and should be provable by transfer-matrix methods. Caveat: the naive trace bound σ^{2k} ≤ Tr((A†A)^k) = Tr E_k^{L/2} needs k ≳ 1/(4β) ≈ 3 just to break even, and E_k has bond dimension 16^k. Feasible at k = 3 (4096), but tight. A sharper route is a variational (MPS) upper bound on the top singular value of the TI MPO A = 1_X U² 1_X.
**Caution for the eigenstate application.** A fixed-t FUP alone does not bound eigenstate entropy. Anantharaman–Nonnenmacher and Dyatlov–Jin need the uncertainty principle for *refined* sets (multi-time cylinders up to Ehrenfest time ~ L) to get entropy floors or full support. The next structural question is whether the depth-2 gain *iterates* along refined cylinder sets X ∩ U^{-2}X ∩ … ∩ U^{-2n}X without degrading, i.e. a submultiplicativity across time scales (the Dyatlov–Jin self-similarity, transplanted).
**Key constraint (from the π/4 check).** Iterating the depth-2 gain along refined cylinders is automatic: ‖(1_X U²)^n 1_X‖ ≤ σ₂^n. Fed into Maassen–Uffink à la Anantharaman–Nonnenmacher, it gives a positive *dynamical* (Alicki–Fannes-type) entropy for every eigenstate limit with respect to the even-sublattice partition. **But that conclusion also holds at π/4** (β₂ = 1/4 there), where stabilizer eigenstates with zero von Neumann entropy exist. So fixed-time FUP can only yield statements that are true at the Clifford point, and hence too weak for Stage I. The information that separates π/4 from generic h appears only at t ~ L (the arithmetic failure in the t = L table). ⇒ **Stage I genuinely requires the FUP at the light-crossing scale t ≥ L, uniformly in L.** That is the Ehrenfest-scale statement, and it is the true core of the wall in this model.

## FUP at t = L: odd vs even L, and the search for self-similarity (2026-12-08)
β = −log₂σ/L with σ = ‖1_X U^L 1_X‖ (X = even sites fixed; for odd L the fixed set has ⌈L/2⌉ sites).
| L | 9 | 11 | 12 | 13 | 15 | 16 | 17 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| h=0.7 | .173 | .181 | .107 | .194 | .197 | .141 | .208 | .209 | .104 |
| h=1.1 | .161 | .166 | .141 | .190 | .191 | .157 | .205 | .208 | .185 |
- **Odd L: β increases cleanly and monotonically toward the Haar value (≈ .21 by L = 19) at both fields.**
- **The dips sit at L ≡ 0 (mod 4)** (L = 12, 16, 20), even at generic h. Since X is T²-invariant and the self-dual KIM has an extra L-parity-dependent antiunitary symmetry (Flack–Bertini–Prosen), the dips are most likely symmetry-sector degeneracies (large overlaps inside one symmetry block), not a failure of uncertainty. β stays > 0 throughout. Test: resolve σ by T-momentum and reflection sectors.
- **Self-similarity, no structural mechanism found.** Numerically σ(2L) ≤ σ(L)² holds (h = 1.1: σ(20) = .077 vs σ(10)² = .25; h = .7: .236 vs .56; h = .3: .32 vs .37), but there is no proof mechanism. Reason: at t ≥ L the light cones from any cut cover the ring, so U^t on 2L sites has no approximate factorization into two L-rings (unlike Dyatlov–Jin, where F_{M^k} factorizes into F_M blocks with twiddles and X is self-similar). Space–time duality rewrites ⟨s'|U^t|s⟩ as a product of L dual (column) transfer operators on t spins, but at t = L both sides scale together and no recursion in L emerges.
**Honest verdict.** The core step is now a single clean conjecture (uniform FUP at the light-crossing time, generic h), with numerical support (odd L monotone to the Haar value; even-L dips plausibly symmetry). No proof mechanism is in sight. The missing ingredient is a multiscale structure for U^L analogous to the Fourier factorization behind Dyatlov–Jin. That is genuinely new mathematics.
