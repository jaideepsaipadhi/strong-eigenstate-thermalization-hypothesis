# Referee review of e0cb355 (exponential_nonclifford_all_d_strong_eth.tex) — 2026-12-18

## Verdict
The mathematics I checked is correct, but almost all of the content is Tsuji's 1D Singer-cycle theorem
(arXiv:2611.22391) transported by trivial conjugations. The headline ("unconditional resolution of exponential Strong ETH
for strictly local constant-depth circuits in every d", "genuinely non-Clifford") overstates what is new.

## Checked and correct
- Lemma poly-exists: an element of order 2^N+1 in F_{4^N} has an irreducible, self-reciprocal minimal polynomial of degree
  2N with middle coefficient 1. Correct (the m = N + r case uses 2^m − 1 ≡ −(2^r+1) mod 2^N+1).
- Prop exact-spectrum: U^{D+1} is a scalar, |Tr U^t| = 1 for 1 ≤ t ≤ D, and the Parseval count forces D simple eigenvalues
  (one (D+1)-th root missing). Correct and neat.
- Pillar 1: U^{(d)} = W_d U_snake W_d† with W_d a product of CZ's (Clifford). Conjugating by a Clifford maps Paulis to Paulis,
  so Tsuji's Pauli–Weil bound 2√D/(D+1) transfers verbatim; the 4^{|X|} Cauchy–Schwarz step is fine. Correct.
  The Singer-tuple parametrisation (2^{N−1} tuples ↔ self-reciprocal polynomials with c_N = 1) matches, provided Tsuji's map
  a ↦ char. poly is as quoted.
- Pillar 2: trace-norm bound 2·2^{ℓ−N/2} follows from the Pauli bound via ||·||_1 ≤ 2^{ℓ/2}||·||_2. Correct.

## What is actually new, and how much
- "Genuinely d-dimensional": the circuit is unitarily equivalent (by a depth-O(d) Clifford layer) to Tsuji's 1D circuit
  run along a snake path. Its eigenstates are W_d times Tsuji's. The d-dimensional statement is a relabelling; nothing
  about d-dimensional dynamics is used. Fine to state, but not a new mechanism.
- The circuit depends on L (the Singer tuple a changes with N = L^d) and is not translation-invariant. The note says so
  in the scope section, but the abstract's "strictly local constant-depth circuits" should say "an L-dependent family".
- Pillar 3 ("genuinely non-Clifford, broken periodicity"): (i) W_nc U W_nc† is again unitarily equivalent to U, with
  eigenvectors W_nc|ψ_k⟩; the bound transfers because W_nc is a local layer. (ii) The extra perturbation e^{−iδH_loc}
  has δ ≤ c0/(||H|| D^{3/2}) = O(2^{−1.5 N}): an exponentially small kick, smaller than the level spacing 1/D, so
  Davis–Kahan applies trivially. This is not a non-Clifford Strong ETH result in any physical sense; the later "√D
  sharpening" in ce518de still needs δ = O(L^{−d} D^{−1}), also exponentially small, and is first-order only.
- Pillar 4 (temporal equilibration) is Tsuji's Kloosterman bound plus a triangle inequality.
- Pillar 5 (TI no-go) is consistent with our own findings (Frobenius / translation obstructions); not re-checked in full.

## Requested changes
1. Abstract: "We extend Tsuji's 1D Singer-cycle Strong ETH to d dimensions by Clifford conjugation along a snake path";
   drop "resolution"; say "L-dependent, non-translation-invariant".
2. Pillar 3: state the δ scale in the abstract as exponentially small in the volume, and drop "genuinely non-Clifford
   dynamics" (the non-Clifford layer is a conjugation, so the dynamics is unitarily equivalent to Clifford).
3. Make clear that the 7-part numerical suite checks L = 3 in d = 2 (D = 512) and finite fields F_64, F_256 only.
