# Translation-invariant Clifford route to Strong ETH — status log (Dec 16 2026)

## 0. Review of commit 40c90b2 (`full_all_observable_strong_eth_uniquely_ergodic_qca.tex`)

The argument is essentially sound, but the theorem is narrower than the title.

- Clique criterion (Thm 3.2), echo lemma, the finite-volume transfer (Thm 5.1) and the open-ball bound all check out.
- The circuit Φ^(d) is **not translation invariant**: it is a diagonal construction over an enumeration of all Paulis, with gate density → 0 and superexponentially growing radii R_n. It escapes the paper's own Sp(2) wall (Thm 2.1) only because of that.
- ETH is proved **for each fixed observable location** (fix O, then L → ∞). It gives no uniformity over the position of O, which is the standard requirement for non-TI systems.
- There is no rate: T(O, ε) comes from compactness.
- It is Clifford Floquet, infinite temperature only.
- The verification at L = 3 sites does not test the theorem, which needs L > 4T + 2r + 2.
- The Sp(2) wall proof only sketches the b ≠ 0 (net shift) case.

Accurate headline: strictly local **non-translation-invariant** Clifford QCAs in every d with all-eigenstate,
all-frequency ETH for every fixed local observable, plus a non-Clifford ε-open ball.

## 1. Numerical landscape (code in `code/ti_clifford/`)

- **q = 2** qubits per cell, M = layers of on-site symplectic gates plus per-qubit shifts. In about 9,000 random circuits, **every one had a commuting-orbit wall** (c_{dk}(v) = 0 for all k ≥ 1), already for single-cell Paulis. This is a sample, not a theorem.
- **q = 3**: some circuits pass. Candidate `cand.txt` (layers A, B, D; shifts (0, 1, −1) then (1, 1, −1); M(1) has order 6). Results:
  - no wall at d ≤ 64 among ~28,000 Paulis up to T = 1024; the 4 hits at d ≈ 60 are what chance predicts;
  - for 1–2 cell Paulis the greedy independent set stays about 17 for T = 256…2048;
  - greedy cliques grow 7 → 11.

## 2. Rigorous results

**Thm A (Fourier / Lovász-θ eigenstate bound; any Clifford U on a finite system).** Let P be a Pauli with orbit
period N, and S ⊂ Z_N the set of times at which the evolved copy anticommutes with P. For any eigenbasis
(degenerate included):

    |<ψ_m|P|ψ_n>| ≤ sqrt(2 θ(G)/N) ≤ sqrt(2 |λ_min| / (|S| + |λ_min|)),

where G = Cay(Z_N, S) and λ_min = min_j Re Ŝ(j).

Proof: the averaging identity over one period; split real and imaginary parts; the Hastings–O'Donnell /
de Gois–Hansenne–Gühne bound <Σ a_i A_i>² ≤ θ(anticommutation graph) for ||a|| ≤ 1; then Lovász's
Hoffman-type bound for regular graphs. So **Strong ETH ⇐ Fourier uniformity** of S. This strictly
strengthens the clique criterion and holds at finite L. It also works with any finite set of times and
weights, not only a full period.

**Thm B (period on rings of length 2^k).** For any 1D TI Clifford QCA, M^(r·2^k) ≡ I mod (x^(2^k) + 1),
where r is the order of M(1). Proof: in F2[y]/(y^L) with y = 1 + x, M^r = I + yK and (I + yK)^(2^k) = I.
The candidate has period exactly 6L for L = 8…512.

**Thm C (Lucas / ANF identity).** On rings of length L = 2^k, with G = M^r = I + yK:

    c_{ru+s}(v) = Σ_{j ⊆ u} β_j,    β_j = ω(M^(−s) v, y^j K^j v).

Read as a Boolean function of the binary digits of u, the anticommutation sequence has ANF
coefficients β_j.

**Thm D (self-similar powers are split shifts).** Suppose G = M^r satisfies G^(2^s) = C σ^s(G) C^(−1),
with σ the entrywise Frobenius (so σ^s(G) = G(x^(2^s))) and C a constant invertible matrix over a finite
field. Then G = Σ c_k x^(e_k) E_k with constant orthogonal idempotents E_k. Hence:
- M is not uniquely ergodic: glider parts give walls, and the stabilizer lower bound (paper Thm 2.2) gives a non-tracial invariant state;
- if any e_k = 0, Strong ETH fails on every ring, via a Pauli Q·x^b Q, which returns to +itself.

Proof:
1. G is diagonalizable: Frobenius powers split Jordan blocks of size ≥ 2, while σ^s and conjugation by C preserve block sizes.
2. The spectral idempotents are τ-fixed for τ(X) = C σ^s(X) C^(−1). Since τ^(ord C) = σ^(s·ord C), they are constant.
3. The eigenvalues are units of a Laurent ring over a finite field, so they are monomials.

Exhaustive check: q = 2, range 1, M² = M(x²) has exactly 62 solutions, all split shifts, all walled
(`frob.c`, `fscan.c`).

**Thm E (no bounded-degree shortcut).** If every ANF in Thm C has degree ≤ D, uniformly in L and in the pair of Paulis,
then K^(2^(D+1)−1) = 0, so G is periodic and M is walled.

## 3. Conclusion

To get a structured proof on rings of length 2^k you would need either bounded ANF degree (Thm E: forces
periodicity) or self-similarity up to constant conjugation (Thm D: forces a split shift). Both are excluded.

Generic TI Clifford circuits, such as the candidate, have dense random-looking ANF. About half the
coefficients are nonzero at every degree, and the 2-kernel has more than 255 elements. On rings, the
Fourier bias decays roughly like N^(−0.4) and the Thm A bound falls 0.77 → 0.33 for L = 8 → 512.
Consistent with ETH, but a proof would require pseudo-randomness of an explicit Boolean function,
which is beyond current methods.

Non-Clifford TI: the norm-level clique and θ machinery needs exact Pauli anticommutation, so it does
not transfer. Dual-unitarity alone is not enough, since scars exist in maximally chaotic DU circuits
(Logarić–Dooley–Pappalardi–Goold, arXiv:2307.06755). The best rigorous DU result is "almost all
states, finite times" (Vikram, arXiv:2503.07729).

**Status:** the TI Strong ETH route via Clifford dynamics is closed except by proving pseudo-randomness;
the non-Clifford TI route has no handle.

## 4. CORRECTION (same day, after reading `clifford-eth-results` and Tsuji arXiv:2611.22391)

- Thm A is already in the repo: `clifford_theory_summary.md` (Dec 15), "theta-based theory". Today's version is a re-derivation.
- The conclusion of section 3 is **wrong as stated**. Pseudo-randomness of the 2^a-ring sequences does not need a new method.
  The infinite-chain sequence is 2-automatic, and the Byszewski–Konieczny–Müllner structure theorem splits it into
  a structured part (periodic + forward/backward synchronising) and a highly Gowers-uniform part. The Dec 15 summary already
  uses this to get "theta/P -> 0 unless Bohr-degenerate", at rate 2^{-c sqrt(log P)}, on 2^a rings, complete modulo write-up.
- Thms D and E stay valid. What they rule out is the *sparse-ANF / Gelfond* route specifically, not every structured proof.
- Tsuji (arXiv:2611.22391) proves strong ETH for every eigenstate and every observable on ell sites, with bound
  2 sqrt(D)/(D+1) * sqrt(4^ell - 1) * ||O||, i.e. O(2^{-L/2}).
  It uses Singer-cycle brickwork circuits whose gate coefficients depend on L. It is not translation invariant, and the paper
  names the TI case as open. It is uniform over all bounded-support observables (the Pauli bound holds for every string).
  A snake embedding makes it d-dimensional as well, since the bound depends only on support size.
  This supersedes 40c90b2 (fixed observable, no rate).

## 5. Hostile referee pass on the 2^a-ring thermal theorem (program.md, Dec 15 entries beb4198 → transplant lemma)

**Checked and correct.**
- Theorem 1 (pinching). sup over eigenvectors of |<O>| = ||Ō||.
- The theta bound, including off-diagonal elements. Use the twisted average with phases; the complex split costs a factor √2.
- The Delsarte dual for Cayley graphs. If p = 1 + ŵ ≥ 0 and supp w ⊂ A, then ϑ ≤ P/(1+Σw).
  Proof: Parseval against a p.d. f with f(0) = 1 and f|_A = 0.
- The transplant lemma. It uses the light-cone agreement c_q = c_∞ on |d| < q/(2ρ), and the sampled transform stays ≥ −1.
- The Lemma W_fs borrow algebra.

**Gap 1 (sign/residue mismatch; affects the "±Λ ⊂ A′" step and the sumset lemma).**
- Take a clique difference g·2^{iL}(2^{dL} − 1) > 0. It has top prefix w, but its odd part is ≡ **−u** (mod 2^m), not u.
- On the line, negative elements of A are reflections of positive ones. So "−Λ ⊂ A" does not put this positive element in A.
- Membership needs the label cell (w, −u) to lie in A′, and nothing forces that.
- *Fix for cliques:* pick g with bottom residue −u₀, where (w, u₀) ⊂ A′. Then every positive difference lands in (w, u₀).
- *Riesz products* with mixed signs δ_{j−} ≠ δ_{j+} still produce bottom residue −u. That needs both (w, u) and (w, −u) in A′,
  or a sign-coherent certificate. **Open as written.**

**Gap 2 (the guard bit handles borrows only).**
- In the sumset lemma, adding a lower-scale positive term can carry through the middle digits into the guard bit, and then into w.
- Carry-through happens when the digits between the lower term's length and the guard are all 1. With gaps of only K+1, its probability is ≈ 1/2.
- *Fix:* use guard word 01, which absorbs one carry and one borrow, and make the scale gaps G ≫ K. The bad mass is then O(2^{−G}).
  With J·G ≲ log P this only changes constants in the 2^{−c√log P} rate.

**Gap 3 (BKM per-block form).** The per-block form of BKM's U^d bounds on aligned blocks [k^l, k^{l+1}),
uniformly over the finitely many (s_in, F), is still unverified against their §4. It was flagged in the notes and is not yet done.

**Scope correction (most important).** program.md item B / line ~364 marks a NO-GO as [P]:
- every TI Clifford QCA on 2^a rings has a local O′ and an eigenvector with <O′> ≥ 1/p.
- So the 2^a thermal theorem is a **classification** (thermal ⇔ no Bohr/chain structure), not Strong ETH.
- No TI Clifford circuit satisfies full Strong ETH on 2^a rings, if that no-go holds. Its write-up is owed and I have not re-verified it.
- Full TI Clifford Strong ETH can only live on odd rings, where it is conditional on DH-C, and only for circuits with no chain strings.
