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

## 6. Gaps closed; no-go verified (later, Dec 16)

**No-go (program.md C6′ + doubling lemma): checked, sound.**
- H := {t : M^t v′ ∈ Γ} is a subgroup, because Γ is an F2[y^{±p}, M^p]-module.
- The random-stabiliser pinching gives E<S|Ō′|S> = |H|/T ≥ 1/p.
- Doubling: the reordering sign Σ<a_j, y^s a_i> vanishes since y^s Γ ⊂ Γ and Γ is isotropic. A relation (1+y^s)a = 0 forces y^s a = a, so its product is +I.
- Isotropy transfers from the line to 2^a rings: the ring pairing is a sum of line pairings over translates by multiples of L = 2^a, which are multiples of p.
- Inputs taken on trust from the notes: the Cartier criterion (726/726 checks plus proof) and the Chevalley–Warning count (2q(dim C + 1) variables > 2 dim C).
- **Conclusion: no TI Clifford QCA satisfies full Strong ETH on 2^a rings.**

**Gaps 1 and 2 (sign mismatch, guard carries): fixed with a sign-coherent certificate.**
Replace the cell Riesz product by a *random partial-sum clique*:
- K = {x_0 = 0, x_i = z_0 + … + z_{i−1}}, with z_j independent and uniform on label cells Λ_j (valuation v_j, odd part ≡ u mod 2^m, top word w followed by guard **0**, length ℓ_j).
- Every difference x_b − x_a = z_a + … + z_{b−1} is a sum with all signs +. Hence:
  - bottom: valuation v_a and residue u, exactly (v_{j+1} ≥ v_j + m + 1);
  - top: w, exactly. The guard 0 absorbs any carry from the lower terms (needs ℓ_{j+1} ≥ ℓ_j + K + 2); there is no borrow;
  - length and the period classes are as required, with all steps multiples of the lcm of the periods;
  - middle digits: uniform, as sums of independent uniform aligned blocks. So the cell density is exact.
- The certificate is E_K[(1_K ∗ 1_{−K} − |K|δ_0)/|K|]: p.d., mass J, supported on ±A′ cells, with no long dilations.
- Transfer to A: error ≤ J·η, where η = (BKM cell bound) + (non-synchronised fraction 2^{−cK}). Take K, m ≍ log J.
- Scales: v_j = j(m+1) and ℓ_j = ℓ_0 + jG, with ℓ_0 ≈ ½ log P and G ≍ log J. This gives J ≍ log P / log log P.
- **Corrected rate:** ϑ/P ≲ log log P / log P, so ||Ō|| ≲ (log log P / log P)^{1/2}.
  The Riesz rate 2^{−c√log P} is withdrawn: it relied on the mixed-sign terms.

**Gap 3 (BKM on cells): closed.**
- BKM Theorem C gives a power-saving U^d bound on [2^ℓ] for a_uni. Remark 1.1: a_str is weakly structured only in some base 2^r, so labels use base-2^r digits.
- BKM Prop. 2.5 gives ||a·1_P||_{U^d[N]} ≪ ||a||^{α_d} for any AP P ⊂ [N].
- A label cell is an AP of difference 2^{v+m} inside [2^ℓ] of length 2^{ℓ−v−m−K}.
- So the cell Fourier sums are ≪ |cell|·2^{(v+m+K) − cα_2 ℓ} = o(|cell|), provided ℓ_j − v_j − m − K ≥ (1 − cα_2/2)ℓ_j. The scale choice above satisfies this.

**Resulting theorem (sketch complete; write-up owed).** Let U be a TI Clifford QCA and O a local Pauli. Then:
- (a) If the infinite-line anticommutation set A_∞ has no a.e.-chain, then O is thermal in every eigenbasis on **every** large ring of either parity (transplant lemma), with rate (log log P / log P)^{1/2}.
- (b) Every TI Clifford QCA has some local O′ that is non-thermal on 2^a rings (no-go).
- So Tsuji's TI question has a negative answer for Clifford circuits on 2^a rings. Item (iv), Bohr ⇒ non-thermal for each individual O, is needed only to make (a) an iff.

## 7. Self-contained proof of the no-go's isotropy step (replaces the Cartier criterion + log-derivative lemma)

**Setup.** Let M ∈ Sp_{2q}(F2[y^±]) be the symplectic matrix of a TI Clifford QCA, and R its per-step spread.
Write χ(t) = Σ_{i≤2q} c_i(y) t^i for its characteristic polynomial. Here c_{2q} = 1, and c_0 = det M is a monomial, so it is a unit.
For a local v, put B_n(y) := v^* J M^n v; the line pairing is ω(v, y^k M^n v) = [y^{−k}] B_n.

**Lemma 1 (Frobenius recurrence).** Let p = 2^J. Then Σ_i c_i(y^p) B_{p(n+i)} = 0 for all n.
*Proof.* Cayley–Hamilton holds in the commutative ring F2[y^±][M], and Frobenius is a ring map there.
So 0 = (Σ c_i M^i)^p = Σ c_i^p M^{pi}, and c_i^p = c_i(y^p). ∎

**Lemma 2 (descent).** Let Λ be the Cartier operator (keep even exponents, then halve).
Then R_n := Λ^J B_{pn} satisfies the *original* recurrence Σ_i c_i(y) R_{n+i} = 0.
*Proof.* Use Λ^J(c(y^p) F) = c(y) Λ^J F. ∎
Since c_{2q} and c_0 are units, R_n = 0 for n = 0, …, 2q−1 implies R_n = 0 for all n ∈ Z.

**Lemma 3 (Chevalley–Warning).** Take v supported on w cells, with p ≥ 2w.
- *Equation count.* Each coefficient of Λ^J B_{pn} is a quadratic form in the 2qw bits of v.
  Λ^J B_{pn} has at most 2w/p + nR + 1 ≤ nR + 2 coefficients.
  So the conditions R_0 = … = R_{2q−1} = 0 number at most C := 4q + 2Rq², independent of w.
- *Applying CW.* Choose w > C/q, so that 2qw > 2C. Chevalley–Warning then gives a nonzero common zero v.
- *Consequence.* R_n = 0 for all n means [y^{pk}] B_{pn} = 0 for all k, n.
  That is, ω(v, y^{pk} M^{pn} v) = 0, so Γ = F2[y^{±p}, M^p]·v is isotropic on the line.

**Transfer to rings.** On any ring with p | L, the ring pairing is a sum of line pairings over translates by
multiples of L, and those are multiples of p. So Γ is isotropic on the ring as well.

**Conclusion.** With Lemma P′ and the doubling lemma (program.md C6′, both re-checked in §6), we get the following.

> **Theorem (no-go).** Let U be a 1D TI Clifford QCA on qubits with q qubits per cell and spread R.
> Fix p = 2^J ≥ 2w, where w = 5 + 2Rq cells (so that w > C/q = 4 + 2Rq).
> Then on every ring with p | L (L > w + p) there is a local Pauli O′ of width ≤ w + p and an eigenvector φ with <φ|O′|φ> ≥ 1/p.
> Hence no TI Clifford QCA satisfies Strong ETH along any sequence of ring sizes divisible by a fixed power of 2.

This is stronger than the notes' "2^a rings": it covers all L ≡ 0 (mod 2^J), a positive-density set of sizes.
It needs no numerics, no Cartier core and no log-derivative lemma.
Odd rings escape only because translates by multiples of an odd L are not multiples of p.

## 8. The no-go in every dimension d

**Setup.** A TI Clifford QCA on Z^d with q qubits per cell has symplectic matrix M over F2[y_1^±, …, y_d^±].
Its characteristic polynomial is χ(t) = Σ c_i t^i, with c_{2q} = 1. Since M is Laurent-symplectic,
det M · det M(y^{−1}) = 1, so c_0 = det M is a unit, i.e. a monomial.
Write R for the per-step spread (in the sup norm).

The three lemmas go through unchanged:
- **Lemma 1:** Frobenius in the commutative ring F2[y^±][M] gives Σ c_i(y^p) B_{p(n+i)} = 0, where y^p means (y_1^p, …, y_d^p).
- **Lemma 2:** Λ^J is now the Cartier operator in all d variables (keep exponents divisible by p, divide by p).
  It still pulls out c_i(y^p) as c_i(y), so R_n = Λ^J B_{pn} satisfies the original recurrence, in both directions.
- **Lemma 3:** take v on a box of side w with p ≥ 2w.
  - Λ^J B_{pn} has ≤ (nR + 2)^d coefficients, so there are at most C_d = Σ_{n<2q} (nR+2)^d ≤ 2q(2qR+2)^d quadratic conditions.
  - There are 2q·w^d variables, and w = 4qR + 5 gives w^d > 2(2qR+2)^d. So Chevalley–Warning yields a nonzero v.

**Transfer to tori.** On a torus Π_i Z/L_i with p | L_i for all i, each ring pairing is a sum of line pairings over
lattice translates by vectors in (L_1Z × … × L_dZ) ⊂ pZ^d. So isotropy transfers.

**Dimension-free inputs.** Lemma P′ (subgroup H, random stabiliser state, pinching) and the doubling lemma
(v′_d = (1 + y_1^s)v′ with p | s) never use d.

> **Theorem (no-go, all d).** Let U be a TI Clifford QCA on Z^d with q qubits per cell and spread R.
> Put w = 4qR + 5 and fix p = 2^J ≥ 2w.
> On every torus with p | L_i for all i (and L_i > w + p), there is a local Pauli of width ≤ w + p and an eigenvector with <O′> ≥ 1/p.
> So no TI Clifford QCA in any dimension satisfies Strong ETH along torus sizes divisible by a fixed power of 2.

This contains Theorem 5 of e0cb355 ("no TI Singer cycle"), which only rules out Singer-cycle irreducibility, not Strong ETH itself.

## 9. Finite chain test: "no commuting progression" is decidable

**Setup.**
- Let a = c_∞ (indicator of A_∞ ⊂ N) be the line commutation sequence of a local Pauli. It is 2-automatic.
- Let 𝒜 = (S, s_0, δ, out) be an LSB-first DFA for it, invariant under leading zeros.
- A step s ≥ 1 is a **chain step** if limsup_N N^{−1} #{k < N : a(sk) = 1} = 0.

**Lemma 9.1 (monotonicity).** If s is a chain step, so is every multiple ts.
*Proof.* #{k < N : a(tsk) = 1} ≤ #{k' < tN : a(sk') = 1} = o(tN) = o(N), because t is fixed. ∎

**Lemma 9.2 (class invariance).** Write s = 2^e·o with o odd. Let σ_e := δ(s_0, 0^e) be the state after reading e zeros.
Let m be the (odd) period of the periodic component a_per in the BKM decomposition of a_{σ}, taken over all σ;
it is coprime to 2 by BKM Theorem C.
Then whether s is a chain step depends only on the pair (σ_e, gcd(o, m)).

*Proof.*
1. a(sk) = a_{σ_e}(ok), where a_σ is the sequence computed from state σ. Reading e zeros first is the only effect of the factor 2^e.
2. Decompose a_σ = a_str + a_uni (BKM Theorem C).
   - **The uniform part.** Σ_{k<N} a_uni(ok) = o^{−1} Σ_{j<o} Σ_{n<oN} a_uni(n) e(jn/o) = o(N). This uses the Fourier bound implied by the Gowers bound, for fixed o.
   - **The structured part.** a_str(n) = F(a_per(n), a_fs(n), a_bs(n)). Outside a density-zero non-synchronised set, it is a function of four pieces of data:
     (i) n mod m; (ii) the low D digits of n; (iii) the top D digits of n; (iv) the length class of n mod a fixed period.
3. Now let n = ok with k uniform in [0, N). Each piece of data has a distribution that depends only on gcd(o, m), and the four are asymptotically independent:
   - n mod m is uniform on gcd(o, m)·Z_m;
   - the low D digits are uniform on Z_{2^D}, since o is invertible mod 2^D;
   - the top digits and length class are distributed like those of a uniform integer in [0, oN). The limsup over N of a function of log₂(oN) does not depend on the shift log₂ o.
   - asymptotic independence follows from CRT plus equidistribution of the top digits on long intervals.
4. So the limsup average along sZ is the same for any two steps in the same class. ∎

**Theorem 9.3 (finite test).**
- The zero-orbit σ_e is eventually periodic: preperiod e_0 and period π, with e_0 + π ≤ |S|.
- Let M be any odd multiple of m.

Then a has a chain step **iff** one of the ≤ |S| steps s_e := 2^e·M (for 0 ≤ e < e_0 + π) is a chain step.

*Proof.* (⇐) is trivial. For (⇒), take a chain step s = 2^e o.
- By Lemma 9.1, s′ = 2^e·o·M is a chain step.
- Reduce e: let e* = e if e < e_0, and otherwise the representative of e mod π in [e_0, e_0 + π).
- Then s_{e*} is in the same class as s′: σ_{e*} = σ_e, and gcd(oM, m) = m = gcd(M, m).
- So by Lemma 9.2, s_{e*} is a chain step. ∎

**Deciding each s_e.**
- k ↦ a(s_e k) is automatic and effectively constructible: multiplication by a constant is computable by a transducer, so composing it with 𝒜 gives a DFA for k ↦ a(s_e k).
- Density zero of an automatic set is decidable. Run the uniform-digit Markov chain on the DFA's states: the density is 0 iff every stationary measure reachable from the start puts no mass on states with output 1.
- **Conclusion.** "O has no line chain" is a finite exact computation over F2, given M.

**The constant M (pinned).**
- In BKM §5, the periodic part comes from a cyclic group of labels G with **|G| divides k′ − 1**, where k′ = 2^r is the basis in which a_str is weakly structured (Remark 1.1).
- So m | 2^r − 1, and M := 2^R − 1 works for any R that is a multiple of r.
- r comes from BKM's effective construction: the power of 2 needed to make the group extension synchronising.
- **Status:** the test is fully effective given r. It is one-sided for any trial R: a chain found certifies non-thermality on 2^J rings, and no chain among s_e = 2^e(2^R − 1) certifies thermality once r | R.

## 10. PARTIAL STRONG ETH THEOREM (translation-invariant, all ring sizes, bounded width)

**Circuit.** The 4-layer TI Clifford circuit `code/clifford_eth/circuits/four_layer_window5_circuit.pkl` (clifford-eth-results).
Nearest-neighbour brickwork with 2 qubits per cell; characteristic polynomial
t^4 + (y^2+y+1+y^{-2})t^3 + (y^3+y^{-3})t^2 + (y^2+1+y^{-1}+y^{-2})t + 1.

> **Theorem.** For every ring of L = 2n sites (n cells, n of either parity, n ≥ n_0), every eigenbasis of U_L,
> every pair of eigenvectors ψ, ψ′ (degenerate included), and every observable O supported on ≤ 5 consecutive sites:
>     |<ψ|O|ψ′> − δ_{ψψ′} tr(O)/2^5| ≤ C ||O|| (log L)^{−1/2}.
> The width 5 is sharp: XIYYZY at offset 1 (6 sites) has, on every ring of 2^a cells, an eigenvector with <O> ≥ 1/4.

**Proof.**
1. **Descent structure** (program.md "NEW IDEA 2", Dec 12).
   - The Cartier descent map D_0 on the radius-12 box has Fitting part V_inv of dimension 9, on which D_0 has period 4.
   - Exhaustive enumeration of the 2^9 states of V_inv (pump3p.py; **re-run today: 254 proved pumping, 1 chain state, 256 unphysical, 0 unresolved**).
   - So every physical V_inv state outside the chain set Q has a **pumping clique** on the infinite line:
     times 4·2^{i0}·k·2^{jL′} (j < J), L′ ∈ {4, 8}, pairwise anticommuting for all J.
   - This uses D_0^{L′} = id on V_inv, since 4 | L′.
2. **Every Pauli of width ≤ 5 lands outside Q** (win5.py, exact automaton computation).
   - All 1,536 strings (widths 1–5, both site offsets) reach a period-4 D_0-cycle.
   - Every cycle state lies in the box: max |exponent| = 6 ≤ 12.
   - At every level i up to the cycle there is a witness with c(4·2^i k) = 1. None is a chain string.
   - *Control* (win6.py): width 6 returns exactly XIYYZY@1, XXZXIX@1, YXIYYZ@1, matching program.md T5.
3. **Transplant to all rings** (§4 / program.md transplant lemma).
   - The clique times lie in [0, W] with W ≍ L/(2ρ), and the clique has size J ≍ log L / L′.
   - Inside the light cone, the ring commutation equals the line commutation, for any parity of n.
   - The averaging identity <ψ|P|ψ′> = Σ_t w_t e^{−iθt}<ψ|U^{−t}PU^t|ψ′> holds for *any* finite time set with Σ w_t = 1 (no period needed).
   - With uniform weights on the clique and the anticommuting-family bound ||Σ c_j Q_j|| ≤ √2 ||c||_2 (complex coefficients):
     |<ψ|P|ψ′>| ≤ √(2/J) for every non-identity Pauli P on ≤ 5 sites.
4. **From Paulis to observables.** Expand O = Σ_P c_P P with Σ_P |c_P| ≤ 2^5 ||O|| (Cauchy–Schwarz on 4^5 coefficients). ∎
5. **Sharpness.** XIYYZY@1 satisfies c(4k) = 0 on the line (closed automaton, 13,350 states, iso4.py).
   - On 2^a rings, the isotropic-group bound with p = 4 gives <O> ≥ 1/4 (program.md T5, ring checks L = 32–256).
   - More generally, the no-go (§7–8) guarantees failure at some finite width for *every* TI Clifford circuit.

**What this is.**
- A translation-invariant, strictly local Floquet circuit with Strong ETH, in Tsuji's every-eigenvector-of-every-eigenbasis sense, for all observables on ≤ 5 sites.
- It holds on every large ring size, is unconditional, and has an explicit rate.
- It cannot be extended to all widths (no-go), and the width is sharp for this circuit.

**Trust points.**
- The contraction lemma (descended states enter the box) is checked here for the cycle states only.
- The pumping-clique proof is a finite enumeration in the repo's own code.
- The non-thermal side at width 6 relies on program.md's sign/Bounded-Exceptions analysis. It is not needed for the positive theorem.

## 11. Second circuit: certified window of 3 cells; heuristic for window growth

**Tooling.** `code/ti_clifford/window/`:
- `wincert.py`: generic descent automaton for any r = 2q, with a Berkowitz-free charpoly.
- `dcert.c`: exact C port, 512-bit Laurent bitsets. It finds the D0-cycle, then searches for a pumping clique with L′ a multiple of the cycle period (up to 240), then falls back to a chain BFS.
- Cross-check: on the 4-layer circuit it reproduces §10 (all strings on ≤ 3 cells → pump).

**Circuit #2.** Depth-8 random zero-drift TI Clifford QCA, q = 2. M is in `Mraw.txt`: (x0, x1, z0, z1) ordering; entry `a:c:` lists the exponents of M[a][c]. Symplectic: checked. det M = 1. Charpoly coefficients are in `t8.py`'s output. Exact results:

| width (cells) | strings | pumping-clique certificates | chain | unresolved |
|---|---|---|---|---|
| 1 | 15 | 15 | 0 | 0 |
| 2 | 225 | 225 | 0 | 0 |
| 3 | 3600 | 3600 | 0 | 0 |

(Certificates: `depth8_w3_certificates.txt`. D0-cycle periods are 21 and 105, so the pumping blocks are long.)

**Theorem (circuit #2).** Same statement as §10, for every observable supported on ≤ 3 consecutive cells (6 sites).

*Caveat.* The constant in (log L)^{−1/2} scales like √L′ with L′ ≤ 105. The bound is asymptotic with a poor constant.

**Window growth (heuristic, not proved).**
- A string on w cells is a chain at step p = 2^J (p ≥ 2w) iff it solves ≤ Σ_{n<2q}(nR+2) = 4q + Rq(2q−1) quadratic equations in 2qw unknowns (§7, Lemma 3).
- A generic system with fewer unknowns than equations has no nonzero solution. So the expected minimum chain width is ≈ 2 + R(2q−1)/2 cells, linear in range × cell size.
- Random zero-drift screens (`chainw3.c`, q = 2) agree: the minimum chain width is mostly 1–2 cells at depth ≤ 4, and ≥ 3 cells for a fraction at depth 8.
- **Conjecture.** Some explicit family U_R (range R → ∞) has window W(U_R) ≥ cR. Proving it needs a *non-degeneracy* theorem for the Cartier quadratic system: it must have no nonzero solutions below width cR. This holds for each fixed circuit by finite computation; for a family it is open.

## 12. Window growth via random circuits: exact reduction + data

**Lemma R (chains are a linear condition on bounded-time data).** Let U be a TI Clifford QCA with characteristic polynomial Σ c_i(y)t^i, r = 2q.
- *Bounded-time data.* For local v put σ(v) := (B_0, …, B_{r−1}), where B_n = v^*JM^n v. This is quadratic in v and uses times < r only.
- *Linearity of descent.* The descent maps D_0, D_1 (extend the sequence by the recurrence, then apply Λ to the d-shifted section) are F2-**linear** and depend only on the c_i.
- *The subspace K.* Let K := {s : CT(D_w s) = 0 for every digit word w}. This is the largest ⟨D_0, D_1⟩-invariant subspace inside ker CT. It is linear and determined by the c_i.
- *Level J.* c(2^J k) = 0 for all k ⇔ D_0^J σ(v) ∈ K.
- *Monotonicity.* Since D_0K ⊂ K, the subspaces D_0^{−J}K increase in J; let K_∞ := ∪_J D_0^{−J}K (in the box space, by the contraction lemma, this union is finite-dimensional).

> **v has a power-of-2 chain ⇔ σ(v) ∈ K_∞(U).**

So "U has window ≥ w" is the statement that the quadratic map v ↦ σ(v) misses the linear subspace K_∞ on all nonzero strings of width < w.

**Probabilistic route (reduction).** Take the ensemble 𝓔_R: depth-R zero-drift circuits, with each layer an independent uniform on-site Sp(4, F2) gate plus random per-qubit shifts in {−1, 0, 1}, conditioned on total shift 0.
- Suppose that for every nonzero v of width ≤ w, Pr_{𝓔_R}[σ(v) ∈ K_∞] ≤ 2^{−cR}.
- Then E[#chain strings of width ≤ w] ≤ 16^w·2^{−cR} < 1 for w < cR/4.
- So **some** depth-R circuit has window ≥ cR/4 cells. Combined with "no chain ⇒ thermal on all rings" (§6), this gives Strong ETH at every fixed width from a family of TI circuits.
- Odd-factor chains (Thm 9.3) need the same bound with M in place of 2^e; they are included in the screen below.

**Data (prob.c; exact orbit simulation, T = 512, chain steps 2^e and small odd multiples).** Fraction of (circuit, string) pairs that chain:

| depth R | 2 | 4 | 6 | 8 | 10 | 12 | 16 |
|---|---|---|---|---|---|---|---|
| width 1 (150 circuits) | .894 | .632 | .423 | .281 | .193 | .076 | – |
| width 2 (12 circuits) | – | .537 | – | .272 | – | .120 | .0059 |

The width-1 rows decay roughly like 2^{−0.35R} (0.89 → 0.076 over 10 layers), and width 2 decays as fast or faster. This is consistent with the anti-concentration hypothesis.

**Remaining lemma (the actual new problem).**
> **Anti-concentration.** There is c > 0 such that for every q, R and every nonzero v of width ≤ w, Pr_{𝓔_R}[σ(v) ∈ K_∞(U)] ≤ 2^{−cR}.

- *Difficulty.* σ(v) and K_∞ depend on the **same** O(R) gate choices. K_∞ depends only on the charpoly, i.e. the conjugacy data of M.
- *What does not help.* Conjugation by a constant on-site G fixes the charpoly (so K_∞) and sends σ(v) to σ(Gv). That is a bijection on strings, so it does not by itself reduce the probability.
- *Natural attack.* Peel the last layer. Conditioned on layers 1…R−1, M = S_R A_R M′. Show that each fresh uniform A_R reduces the probability that σ(v) lies in K_∞ by a constant factor, uniformly over the conditioning: an induction on R with a spectral gap for the random-layer Markov chain on pairs (σ-data, charpoly-data).

## 13. One-layer test: chains are circuit-level; the needed lemma weakens to a qualitative one

**One-layer contraction (layer.c, layer2.c).** Fix a random depth-5 prefix, then let the 6th gate run over all 720 elements of Sp(4, F2).
- Conditional chain fractions for single-cell strings range over 0.11–0.71 across prefixes, and are **almost identical for different strings v** under the same prefix.
- Histogram of #chained single-cell strings (0..15) per gate, three prefixes. It is bimodal: a spike at 15 (all strings chain: 110, 240, 64 gates) and mass near 0 (114+130, 16+44, 158+138).
- So chains are a **property of the circuit** (global degeneracy). There is no uniform per-layer contraction factor per string, and the induction of §12 in its per-string form is **killed**.

**Fix: only qualitative decay per string is needed.** The number of strings of width ≤ W is ≤ 16^W, independent of R. Hence
  Pr_{𝓔_R}[U has a chain string of width ≤ W] ≤ 16^W · max_{width(v) ≤ W} Pr_{𝓔_R}[v chain].
So for **window → ∞ (every W is achieved by some TI circuit)** it suffices that

> **Lemma Q (qualitative).** For each fixed nonzero local v: Pr_{𝓔_R}[σ(v) ∈ K_∞(U)] → 0 as R → ∞.

No rate is needed. A rate 2^{−cR} would additionally give window ≥ cR/4.

**Data at T = 1024 (chainw3.c).** The T = 256 screens are unreliable: large chain steps see too few samples, giving false positives.

| depth | circuits with no chain at width ≤ 2 |
|---|---|
| 8 | 6/10 |
| 16 | 9/10 |

Per-string chain probability: the §12 table (roughly 2^{−0.35R}). Both support Lemma Q.

**Status.** Proving Lemma Q would give, unconditionally:
> For every W there is a TI Clifford circuit for which every observable on W consecutive cells satisfies Strong ETH in every eigenbasis on all large rings.

That is the strongest form compatible with the all-width no-go. Lemma Q is a statement about random products of symplectic Laurent matrices, using only the finite data (σ(v), charpoly) by Lemma R.

## 14. What makes a circuit degenerate? (partial classification)

**Setup.** Fix a depth-5 prefix, run the 6th gate over Sp(4, F2) (layer3.c, T = 1024), and classify each circuit by #chained single-cell strings: "all15" / "mid" / "0-2". Features of the characteristic polynomial χ (degen*.py):
- **R** = reflection symmetry χ(y^{−1}) = χ(y). Equivalently, χ is self-reciprocal in t, i.e. the spectrum is closed under λ → λ^{−1}.
- **G** = a monomial-root factor t^m + y^s (m ≤ 12), i.e. a glider or periodic sector.

| prefix | class | R only | R & G | G only | neither |
|---|---|---|---|---|---|
| 1 | all15 (106) | R: 104 total | | | non-R: 2 |
| 1 | 0-2 (466) | R: 6 total | | | non-R: 460 |
| 2 | all15 (276) | 104 | 60 | 22 | **90** |
| 2 | mid (320) | 22 | 22 | 96 | 180 |
| 2 | 0-2 (124) | 0 | 0 | 14 | 110 |

**Findings.**
- **Reflection symmetry is a major degeneracy mechanism.** For prefix 1 it separates the classes almost perfectly. This is consistent with program.md's lemma: reflection symmetry plus a palindromic v gives a periodic c, hence a chain.
- **Not reflection-symmetric ⇒ (almost) never fully degenerate.** No non-R, non-G circuit in the "0-2" class is degenerate, but 90 non-R, non-G circuits in prefix 2 are "all15". So **at least one more mechanism** exists, still unidentified.
- It is not detected by the order of M(1) or by χ mod (y − 1) (degen3.py: no separation).

**Consequence for Lemma Q.** The natural decomposition is Pr[v chains] ≤ Pr[χ ∈ 𝒟] + Pr[v chains | χ ∉ 𝒟], where 𝒟 is a finite list of algebraic degeneracy loci: R, G, and the unknown one(s).
- **Pr[χ ∈ R] → 0 should be provable.** Palindromicity of every coefficient c_i(y) is a codimension-growing condition as the degree grows with R.
- **Open.** (a) Identify the third mechanism (next: inspect the chain step p and c-sequence of a non-R, non-G all15 circuit). (b) Prove that for χ ∉ 𝒟 a fixed v cannot chain once R is large.

## 15. The third degeneracy mechanism: collapsed range of χ

**Inspection of a non-R, non-G "all15" circuit (insp.py, insp2.py).**
- χ = t^4 + (y^{−1}+1)t^3 + (y^{−2}+y^{−1}+1+y+y^2)t^2 + (1+y)t + 1. All coefficients lie within y^{±2}.
- The single-cell string x1 has c ≡ 0, but its B_n are **nonzero**: a pure constant-term vanishing (as for XIYYZY@1), not an isotropic module.
- Other strings have exactly periodic c (period 3, i.e. chain step 3, an odd step) or chain step 6.
- No constant matrix A reproduces CT(B_n) = v^T J A^n v. χ has no monic quadratic factor with deg ≤ 3 coefficients (red.py). So there is no reducibility explanation.

**Degree spread of χ vs. class (span.py, prefix 2, depth 6).** "R"/"n" = reflection-symmetric or not; the number is max_i (deg c_i − ord c_i).

| class | R0 | R2 | R4 | n0 | n1 | n2 | n3 | n4 |
|---|---|---|---|---|---|---|---|---|
| all15 (276) | 28 | 98 | 38 | 26 | 24 | 26 | 14 | 22 |
| mid (320) | – | 34 | 10 | – | 6 | 62 | 58 | 150 |
| 0-2 (124) | – | – | – | – | – | – | 56 | 68 |

**Reading.**
- Every chain-free circuit has spread ≥ 3 and is non-reflection-symmetric.
- Degenerate circuits are reflection-symmetric, or have a **collapsed spread** (≤ 2: the gates cancel spatially, so the effective range is tiny), or (22/276) neither: a residual class.
- **Working classification: degeneracy ≈ R ∪ {small effective range} ∪ residual.**
- For a random depth-R circuit, the spread of χ grows with depth, and both R and collapse should have probability → 0. That is the first half of Lemma Q.
- The core (non-degenerate χ, deep circuit ⇒ a fixed v does not chain) is untouched.

## 16. Exact linear structure of chains; Lemma Q reduced to anti-concentration in a growing space

**Setup.** On the box space V (radius 4ρ+2), D_0 and D_1 are F2-linear (lin.py). Define:
- V_inv := the Fitting image of D_0 (stable part), V_nil the nilpotent part, and P the projection V → V_inv along V_nil;
- K := the largest ⟨D_0, D_1⟩-invariant subspace of ker CT.

**Proposition S (exact).** v has a power-of-2 chain ⇔ Pσ(v) ∈ K ∩ V_inv.
*Proof.*
- (⇐) If Pσ(v) ∈ K ∩ V_inv, then for J large D_0^J σ(v) = D_0^J Pσ(v), since the V_nil-part dies. This lies in K because D_0 K ⊂ K. So c(2^J k) = 0 for all k.
- (⇒) If there is a chain at level J, then D_0^{J′}σ ∈ K for all J′ ≥ J. Its V_inv-component D_0^{J′}Pσ lies in K for all large J′. D_0 is invertible on V_inv, so pulling back along the period gives Pσ ∈ K ∩ V_inv. ∎

**Data (lin_rand.py; depth-R random zero-drift circuits, q = 2). Pairs (dim V_inv, dim K∩V_inv):**

| depth 4 | depth 8 | depth 12 | depth 16 |
|---|---|---|---|
| (1,0) (1,0) (4,1) (4,1) (5,1) (6,1) (8,2) (9,3) (10,3) (12,6) (17,1) (17,1) | (7,2) (8,1) (9,1) (11,2) (12,2) (12,10) (13,5) (16,1) (16,3) (22,15) (28,15) (36,1) | (3,1) (9,1) (13,1) (20,1) (23,1) (24,1) (24,1) (24,2) (25,1) (25,1) (44,1) (47,1) | (23,1) (29,1) (29,1) (35,1) (41,1) (43,1) (45,1) (46,1) (48,1) (48,1) (49,1) |

The 4-layer circuit gives (17, 1). Restricted to Hermitian-symmetric states this is program.md's (9, 1).

**Findings.**
1. **K ∩ V_inv is generically exactly 1-dimensional**: 22/23 circuits at depths 12–16. This matches program.md's log-derivative lemma (D_odd ∈ K), which supplies a universal vector z.
   - Degenerate circuits are exactly those with dim K∩V_inv ≥ 2: these occur at depths 4–8 (values 2–15), and their frequency falls with depth.
2. **dim V_inv grows roughly linearly with depth**, ≈ 3 per layer (median ≈ 24 at depth 12, ≈ 43 at depth 16).
3. Hence, for a generic deep circuit:
   > **v is a chain ⇔ Pσ(v) ∈ {0, z}**: a quadratic image must hit a 2-point set in a space of dimension ≈ 3R.

**Lemma Q, now precise.** It suffices to show, as R → ∞:
- **(Q1)** Pr[dim K∩V_inv ≥ 2] → 0: no structural degeneracy.
- **(Q2)** For each fixed nonzero local v, Pr[Pσ_U(v) ∈ {0, z_U}] → 0: anti-concentration of one explicit quadratic vector in a space of growing dimension.

**Heuristics.**
- If Pσ(v) were uniform on V_inv, (Q2) would hold with Pr ≈ 2^{1−dim V_inv} ≈ 2^{1−3R}.
- Window ≈ dim V_inv / 4 cells for q = 2.
- Chevalley–Warning gives the matching upper bound: a chain is forced once 4w > 2(dim V_inv − 1).
- So the window should be ≍ dim V_inv ≍ R.

## 17. Attack on (Q2): routes tried, what survives

1. **Character sums / Weil counting — KILLED for nonexistence.**
   - For a quadratic map Q: F2^N → F2^d one has #{Q(v) = t} = 2^{N−d} + O(2^{N − ρ/2}), where ρ is the minimal rank of λ·Q.
   - Since ρ ≤ N, the error is ≥ 2^{N/2}. Counting can prove that solutions *exist*, never that the only solution is v = 0 on narrow strings (N = 2qw < d).
   - It does work for *wide random* strings: there it gives Pr ≈ 2^{1−d}.
2. **On-site gauge averaging — reduces back, no gain.**
   - Conjugating U by a constant G ∈ Sp(2q, F2) fixes χ, hence D_0, D_1, P, K and z, and maps σ_U(v) to σ_U(Gv).
   - The ensemble is invariant under this. So Pr[v chains] = E_U[fraction of the Sp-orbit of v that chains]. For single cells, Sp(4, F2) is transitive on nonzero vectors, so this equals E_U[#chained single cells / 15].
   - (Q2) is therefore *equivalent* to the circuit-level statement. It is a true reformulation, but not a reduction.
3. **Conjugacy decoupling — surviving idea, not closed.**
   - If U = X^{−1}U_0X with X a Clifford QCA, then χ_U = χ_{U_0} and σ_U(v) = σ_{U_0}(Xv). So chain(U, v) ⇔ chain(U_0, Xv).
   - If one could write the random U as X^{−1}U_0X with X *independent* of χ (i.e. of U_0) and of depth ≍ R, then Xv would be a random wide string. Route 1's counting would then apply to the *fixed* quadratic map Pσ_{U_0}, giving Pr ≈ 2^{1−dim V_inv}.
   - The obstruction: cyclic rotation of iid layers gives exactly such conjugacies (X = the first k layers), but X is *not* independent of U_0.
   - What is needed is a mixing statement: conditional on χ (equivalently on the conjugacy class of M), the law of the conjugator acting on a fixed v is close to uniform on wide strings.
4. **Amplification (window(U′) ≥ 2·window(U) by a composition) — no construction found.**
   - Dilation y → y^2 is not an automorphism. Coarse-graining only relabels widths.

**Status.** (Q2) ⇔ "random deep TI Clifford circuits have no short chain strings". The only surviving route needs conditional mixing of conjugators within a fixed characteristic polynomial. That is a new random-matrix-over-F2[y^±] question; no existing tool settles it.

## 18. NEW IDEA: the descent map is the Cartier–Manin operator of the spectral curve

**Identification.** Let Q(y, t) := det(I − tM(y)) (the reciprocal characteristic polynomial) and X: Q = 0 the **spectral curve** of the circuit.
- For a local Pauli v, its whole commutation data is one rational function:
    Σ_n B_n(y) t^n = v^*J(I − tM)^{−1}v = P_v(y, t)/Q(y, t),  with P_v = v^*J adj(I − tM) v.
- Attach the differential η_v := (P_v/Q)·dy/y (up to the standard normalisation dt/∂_yQ). Then:
  - **the descent map is the Cartier operator.** Our D acts on numerators by P ↦ Λ(P·Q), with denominator Q kept. This is exactly the Stöhr–Voloch / Hasse–Witt formula C(P/Q) = Λ(P·Q^{p−1})/Q for p = 2. Here Λ keeps the exponents ≡ 0 mod p and divides them by p, in the variables (y, t).
  - **the constant term in y is a residue at y = 0:** CT_y ↔ Res_{y=0}.
  - **the numerator space is the space of differentials.** For a Newton-polygon-nondegenerate Q, Baker's theorem identifies the numerators supported on interior lattice points with H^0(X̃, Ω^1). With the log poles of dy/y at y ∈ {0, ∞}, one gets H^0(X̃, Ω^1(log D)), D = the places over y = 0, ∞.

**Consequences (classical Cartier theory, p = 2).**
- V_inv = the Cartier-semisimple part of these differentials. Over F̄2 it is spanned by **logarithmic differentials** d log f with div f ∈ 2·Div, i.e. it is ≅ **J_D[2](F̄2) ⊗ F̄2**, the 2-torsion of the generalized Jacobian (modulus D).
- So dim V_inv = the 2-rank of J_D, which is ≤ g + #D − 1 and = that for an ordinary curve.
- The universal vector z (program.md log-derivative lemma: D_odd ∈ K) is d log of the curve equation itself.
- **Chains become a Jacobian statement:**
  > v chains ⇔ the 2-torsion class of η_v (its Cartier-semisimple part) lies in the residue-free invariant part K ∩ V_inv (generically = ⟨d log Q⟩).

**Numerical check (genus.py; genus bound g = #interior lattice points of the Newton polygon of Q).** Depth-16 pairs (g, dim V_inv):
(19, 21), (21, 21), (25, 25), (25, 28), (27, 32), (29, 34), (39, 44), (51, 49), (59, 62).
- dim V_inv tracks g to within the boundary term (+0…5), as predicted for ordinary curves plus log poles.
- Shallow, degenerate circuits deviate. Those are the non-ordinary or Newton-degenerate cases, matching §14–15 (collapsed range = degenerate Newton polygon).

**What (Q1)/(Q2) become.**
- **(Q1)** = random spectral curves are **ordinary** (2-rank = g) and have no extra residue-free Cartier-invariant log forms. This is arithmetic statistics of curves over F2: ordinarity of random curves is a standard object.
- **(Q2)** = the quadratic map v ↦ [η_v] ∈ J_D[2] ⊗ F̄2 does not send short nonzero strings into ⟨d log Q⟩.
  - Structural remark: v ↦ P_v is a **quadratic form valued in differentials**. Over F2, quadratic refinements of the Weil pairing on J[2] are **theta characteristics**.
  - Working hypothesis (to test): the class of η_v is a theta-characteristic-type invariant of the pair (curve, Lagrangian data of v). Chain strings are those whose associated theta characteristic is the canonical one.

**Next.**
1. Make the identification a theorem: the Stöhr–Voloch formula with the dy/y log poles, and the Baker basis for nondegenerate Newton polygons.
2. Test the theta-characteristic hypothesis: compute [η_v] in an explicit basis of Cartier-fixed log forms for short strings.
3. If (2) holds, (Q2) reduces to a statement about theta characteristics of random plane curves over F2, where equidistribution tools exist.

## 19. Testing the spectral-curve picture: the class map is genuinely quadratic

**Additivity test (polar.py, 4-layer circuit).** Take 40 random pairs of strings u, w (widths 1–3, random offsets). The cross term β(u, w) = σ(u+w) + σ(u) + σ(w) **never** descends to 0: 0/40, with surviving states of size 10–20 after 40 descents.
- So v ↦ [η_v] ∈ V_inv is **not** F2-linear (not a Frobenius square of a linear map).
- Chain strings are **not** a submodule. The "window = minimum span of a code" shortcut is **killed**.

**What the quadratic structure is.**
- **Translation invariance:** σ(y^a v) = σ(v), since B_n(y) = v^*JM^n v is unchanged by v → y^a v.
- So for each linear functional λ on V_inv / (K ∩ V_inv), q_λ(v) := λ·Pσ(v) is a translation-invariant quadratic form on local strings.
- **Unwinding P.** P = D_0^m for m a large multiple of the D_0-period on V_inv. The components of D_0^m σ(v) are the coefficients [y^{2^m k}] B_{2^m n}, i.e. the commutators ω(v, y^{2^m k} M^{2^m n} v) for |k|, n bounded.
- Hence **v chains ⇔ v commutes with finitely many specific space-time translates of itself, at points (2^m k, 2^m n) with |k|, n = O(1)**. There are dim V_inv − 1 such independent quadratic conditions (generically ≈ g).

**Status of the idea.**
- *Solid:* descent = Cartier–Manin. dim V_inv ≈ genus (+ log-pole boundary) of the spectral curve, so the **number** of chain conditions equals the 2-rank of its generalized Jacobian. This explains *why* windows grow with depth: the genus grows with the circuit's range.
- *Killed:* linear (code-theoretic) shortcut; naive theta-characteristic identification. Our map goes strings → J[2] ⊗ F̄2 (vector-valued), not J[2] → F2.
- *Still open:* (Q2). What would be needed is: the polarisation β(u, w) factors through a pairing of linear images of u and w in J[2] (a Weil-pairing-type structure), together with non-degeneracy of that pairing on short strings.

  Next test: is β(u, w) (projected to V_inv) determined by a bilinear map of rank ≈ dim V_inv applied to linear images of u and w? Equivalently, compute the rank of the bilinear map (u, w) ↦ Pβ(u, w) on the space of strings of width ≤ w.

## 20. The physical image is exactly half: a Prym-type structure

**4-layer circuit (bilin.py).** B(u, w) := Pβ(u, w) on strings supported in W cells (N = 4W bits):

| W | N | span of cross-term values | rank of u ↦ B(u, ·) | span of diagonal values Pσ(e_i) |
|---|---|---|---|---|
| 1 | 4 | 5 | 4 | 4 |
| 2 | 8 | 8 | 8 | 4 |
| 3 | 12 | 8 | 12 | 4 |

- **Non-degenerate polarisation.** B has full rank N; it does not factor through a small linear image.
- **The values saturate** in a fixed 8–9-dim subspace (program.md: V_inv ∩ V_sym has dim 9), not the full 17-dim V_inv.

**Random deep circuits (prym.py).** dim span{Pσ(v)} over 300 random strings of width ≤ 3, against dim V_inv:

| depth | V_inv | span | ratio |
|---|---|---|---|
| 12 | 17 | 8 | .47 |
| 12 | 25 | 12 | .48 |
| 12 | 22 | 11 | .50 |
| 12 | 20 | 10 | .50 |
| 16 | 52 | 26 | .50 |
| 16 | 42 | 21 | .50 |

**The image is always ⌊dim V_inv / 2⌋.**

**Explanation (structural).**
- Symplecticity gives χ(y^{−1}, t^{−1}) ∝ χ(y, t), so the spectral curve X carries the involution ι: (y, t) ↦ (1/y, 1/t).
- String data obey B_n(y^{−1}) = B_{−n}(y), i.e. η_v is ι-(anti)invariant.
- So Pσ(v) lives in the ι-eigenpart of the Cartier-semisimple differentials: the 2-torsion of the **Prym-type part** of J_D(X) for the double cover X → X/ι.
- That part has half the dimension. (In char 2, "eigenpart" means the kernel or image of 1 + ι; dim ≈ ½ · 2-rank.)

**Consequences.**
1. The number of independent chain conditions on a string is ≈ ½ dim V_inv ≈ g/2 − O(1). The window heuristic becomes W ≈ dim V_inv / (4q) cells.
2. (Q2) is now: the quadratic map v ↦ [η_v] ∈ Prym_ι[2] ⊗ F̄2 (dimension ≈ g/2) avoids {0, z} on short nonzero strings, with a non-degenerate polarisation (as above).
3. Prym varieties of double covers carry canonical quadratic forms (Mumford, "Prym varieties I", 1974: the parity of theta characteristics on Pryms). This is the natural candidate for the structure behind v ↦ [η_v]. Next: test whether the composite strings → Prym[2] → F2 (Mumford's quadratic form) is the commutation-at-a-distinguished-time functional. If so, (Q2) becomes a parity/equidistribution statement for Prym theta characteristics.

## 21. Mumford-form test: the route has no content as stated

For each circuit I computed Pσ(v) for all 255 nonzero strings of width ≤ 2 cells (`code/ti_clifford/window/quad.py`):

| circuit | dim V_inv | span | distinct images | zero images | rank of quadratic monomials |
|---|---|---|---|---|---|
| D12 a | 31 | 15 | 240/255 | 0 | 121/121 |
| D12 b | 32 | 14 | 239/255 | 0 | 106/106 |
| D16   | 37 | 18 | 240/255 | 0 | 147/172 (the bound from degree ≤ 4 in 8 variables is 163) |

Findings:
1. On the D12 circuits, no quadric on the Prym part contains the string image, so no Mumford-type parity form is constant on it.
2. The proposed test is tautological. For any λ, λ·Pσ is a quadratic form on string space whose polar is λ·B. So "σ composed with a quadratic form refines B" holds for every λ, and identifying it with a theta-characteristic parity adds nothing unless an independent geometric definition of [η_v] is computed. That definition is not available.
3. Positive data point for (Q2): no nonzero width-≤2 string has Pσ(v) = 0 on any of the three circuits.
4. Collisions σ(u) = σ(w) occur (about 15 of 255). Because σ is quadratic, they do not give zeros.

Verdict: the Prym identification (§20) stands as structure, but Mumford's form gives no route to (Q2).

## 22. Direct attack on (Q2): the matching upper bound, and what remains

Setup. A cell carries 2q bits. Let k be the dimension of the string image inside the Prym part (§20, k ≈ dim V_inv / 2). By Prop. S with dim K∩V_inv = 1 = span{z}, a string v is a chain exactly when Pσ(v) ∈ {0, z}. Write π for the projection to (Prym part)/⟨z⟩ ≅ F2^{k-1}. Then chain ⇔ π∘Pσ(v) = 0, which is a system of k−1 quadratic equations in the 2qw string bits.

**Theorem 22.1 (window ceiling).** If 2qw > 2(k−1), some nonzero string of width ≤ w is a chain. So the certified window satisfies W ≤ ⌊(k−1)/q⌋ + 1 cells.
*Proof.* σ(0) = 0, so 0 is a common zero of the system. Chevalley–Warning: the number of common zeros is divisible by 2 when the number of variables exceeds the sum of the degrees. So a second, nonzero zero exists. ∎

Check against the 4-layer circuit: k − 1 = 8 and q = 2 give W ≤ 5 cells, and the observed window is 4. Consistent.

**The meaning of (Q2) at this point.** (Q2) is now exactly the converse: π∘Pσ has no nonzero zero for widths below c·(k−1)/q. That is a minimum-distance statement for a quadratic code with k−1 checks.
- In a uniform-random quadratic model there are ≈ 2^{2qw−(k−1)} expected zeros, so the threshold is w* ≈ (k−1)/(2q). That is a factor 2 below the Chevalley–Warning ceiling, and both bounds grow linearly in k, and hence in the genus.
- So window growth along any family with genus → ∞ follows from a lower bound of the form "no zero for w < ε(k−1)/q", for any fixed ε > 0. That much weaker statement is the real target. It does not need sharp equidistribution.
- Data so far (§21: zero chains at w ≤ 2, with k = 14–18 and q = 2) sits well inside the predicted range w* ≈ 3.5–4.5.

**Still open.** A proof of the ε-lower bound. Linear-algebra tools cannot see it: the linear part of σ alone can vanish while the quadratic part does not. It needs control of the rank of the quadratic part restricted to short strings.

## 23. Character-sum route to (Q2): reduction and its failure

**Lemma 23.1.** Let n = 2qw, let m be the dimension of the string image, and let r = min over λ ≠ 0 of rank(λ·B) on width-w strings. Then the number N of strings with Pσ(v) = 0 satisfies N ≤ 2^{n−m} + 2^{n−r/2}.
*Proof.* Write N = 2^{−m} Σ_λ Σ_v (−1)^{λ·Pσ(v)}. The λ = 0 term contributes 2^{n−m}. Each inner sum is a quadratic Gauss sum with absolute value ≤ 2^{n − rank(λB)/2}. ∎

So "most short strings are not chains" would follow from rank-robustness (r close to n), which is a linear-algebra condition. Character sums can never give N = 1 (that would need r > 2n − 2), so the lemma is a density statement only.

**Test** (`rk.py`, width w = 3, n = 12, two depth-12 circuits):

| circuit | m | min rank r | bound on N |
|---|---|---|---|
| D12 a | 7 | 4 | 2^5 + 2^10 |
| D12 b | 7 | 6 | 2^5 + 2^9 |

Rank-robustness fails badly. For each circuit there is a functional λ for which λ·Pσ depends on only 4–6 linear combinations of the 12 string bits. Such a degenerate direction is the quadratic shadow of the degeneracy mechanisms of §14–15 (reflection symmetry and glider factors). Any proof of (Q2) has to quotient out these low-rank directions first. The Gauss-sum route, applied to the raw map, is dead.

## 24. Fix: average over λ, not min

Lemma 23.1 used the worst λ. Summing honestly over all λ gives N ≤ 2^{−m} Σ_λ 2^{n − rank(λB)/2}. Data from `rk2.py` (w = 3, n = 12, m = 7, all 127 nonzero λ):

| circuit | rank histogram {rank: count} | averaged bound | true count of nonzero strings with Pσ = 0 | random model 2^{n−m} |
|---|---|---|---|---|
| D12 a | {4:1, 6:2, 8:6, 10:70, 12:48} | 154 | 50 | 32 |
| D12 b | {6:2, 8:8, 10:65, 12:52} | 147 | 55 | 32 |

Findings:
- The low-rank functionals are rare: 1–3 of 127. The averaged Gauss-sum bound is within a factor of 3 of the truth, and the truth is within a factor of 2 of the random model.
- So the density form of (Q2) reduces to a rank-distribution statement: most λ have rank(λB) ≥ n − O(1) on width-w strings. That is linear algebra on the explicit tensor B.
- These two circuits have m = 7 only, so chains already exist at w = 3, as the §22 ceiling predicts. The window here is < 3. This is no contradiction: window growth needs m to grow with the genus.

**Density theorem target.** For a family with m → ∞, if a 1 − o(1) fraction of the λ have rank(λB|_w) ≥ n − C, then the chain fraction among width-w strings is ≤ 2^{−m} + 2^{C/2 − m}·(1 + o(1)) + o(1)·2^{−?}. The exact o(1) bookkeeping is still needed. The remaining task is proving the rank distribution for B. B is the polarisation of the commutation data, so the natural tool is the non-degeneracy of the Prym pairing from §20.

## 25. Second-moment reduction: density (Q2) ⇔ bounded collision energy

Notation: S_λ = Σ_v (−1)^{λ·Pσ(v)} over width-w strings (n = 2qw bits), m = image dimension, and C = #{(u, v) : Pσ(u) = Pσ(v)} is the collision energy.

**Identity.** Σ_λ |S_λ|² = 2^m · C. Expand the square and sum over λ.

**Theorem 25.1.** Suppose C ≤ K·(2^n + 2^{2n−m}). Then the fraction of width-w strings with Pσ(v) = 0 is at most

  2^{−m} + ( K·2^{−n} + (K−1)·2^{−m} )^{1/2}.

*Proof.* The λ = 0 term of the counting formula gives 2^{n−m}. The remaining terms satisfy Σ_{λ≠0} |S_λ|² = 2^m·C − 2^{2n}. Apply Cauchy–Schwarz over the 2^m − 1 nonzero λ, then divide by 2^n. ∎

So for any family of circuits and widths with m, n → ∞ and bounded collision ratio K, the chain fraction goes to 0. That is the density form of (Q2), and window growth in density follows. The rank histogram of §24 is not needed: the identity already encodes it, since |S_λ|² = 2^{2n − rank(λB)} or 0.

**Data** (`coll.py`, w = 3, n = 12, m = 7):

| circuit | C | random value 2^n + 2^{2n−m} | K |
|---|---|---|---|
| D12 a | 149376 | 135168 | 1.11 |
| D12 b | 142848 | 135168 | 1.06 |

**What is left.** Bound K uniformly. Polarisation gives Pσ(u) = Pσ(v) ⇔ Pσ(u+v) = B(u, v), using Pσ(u+v) = Pσ(u) + Pσ(v) + B(u, v). So C counts the solutions of a single quadratic system in 2n variables. Bounding K is therefore a statement about one fixed system, which is a better position than (Q2) itself. Still open.

## 26. Collision energy is controlled by the differential (linear hypothesis)

For a string x, let dσ_x : u ↦ B(x, u) be the differential of Pσ at x, a linear map from width-w strings to the m-dimensional image. Let ρ(x) be its rank.

**Lemma 26.1.** Σ_{λ} 2^{n − rank(λB)} = Σ_x 2^{m − ρ(x)}.
*Proof.* 2^{n − rank(λB)} = |ker(λB)|. Count the pairs (λ, x) with λ·B(x, ·) = 0 in two ways. For fixed x, the admissible λ form the annihilator of the image of dσ_x, which has size 2^{m − ρ(x)}. ∎

**Theorem 26.2 (density form of (Q2), linear hypothesis).** Let E = 2^{−n} Σ_x 2^{m − ρ(x)}. Then the fraction of width-w strings with Pσ(v) = 0 is at most

  2^{−m} + ( (E − 1)·2^{−m} )^{1/2}.

*Proof.* We have |S_λ|² ∈ {0, 2^{2n − rank(λB)}}, so Σ_{λ≠0} |S_λ|² ≤ 2^n · Σ_{λ≠0} 2^{n − rank(λB)} = 2^{2n}(E − 1), by Lemma 26.1 after removing the λ = 0 term. Cauchy–Schwarz over the nonzero λ then gives the bound. ∎

So the quadratic (Q2), in density form, follows from a purely linear statement: the differential B(x, ·) is onto the image for all but a sparse set of x. Precisely, the condition is avg_x 2^{m − ρ(x)} = 1 + O(1), with the x = 0 term contributing 2^{m−n}. Then the chain fraction is O(2^{−m/2}) → 0 as m → ∞.

**Data** (`diff.py`, w = 3, n = 12, m = 7):

| circuit | histogram of ρ(x) | E | bound | true chain fraction |
|---|---|---|---|---|
| D12 a | {0:1, 5:23, 6:612, 7:3460} | 1.197 | 0.047 | 50/4095 = 0.012 |
| D12 b | {0:1, 5:10, 6:411, 7:3674} | 1.139 | 0.041 | 55/4095 = 0.013 |

The differential is onto for 85–90 % of strings and never drops more than 2 below full rank, apart from x = 0.

**Remaining linear target (L).** Along a family with m → ∞, show E = O(1). Here B(x, u) is the commutation pairing of x against u in the descended Prym class. A natural route: B(x, ·) fails to be onto only when some λ ≠ 0 has λ·B(x, ·) ≡ 0. That makes x an element of the radical of the alternating form λB. Bounding the radicals means bounding Σ_λ 2^{corank(λB)}, which by Lemma 26.1 is the same E again. So (L) needs a genuinely new input. The best candidate is the non-degenerate Prym pairing of §20, transported to finite width.

## 27. (L) is a rank-metric minimum-distance problem; Gabidulin lead (untested)

By Lemma 26.1, E = Σ_{λ ∈ F2^m} 2^{−rank(λB)} exactly. Let L = {λ·B} be the m-dimensional linear space of alternating n × n matrices. Then E = O(1) holds exactly when L contains few low-rank matrices: #{A ∈ L : rank A ≤ n − d} ≲ 2^{d}. That is the weight distribution of L as a rank-metric code. Its hard core is again a minimum-distance statement, so this round produced no proof.

Attempts killed:
- **Block decomposition.** Split width w into blocks and pair strings within blocks. The cross-block terms of λB destroy triangularity, so no linear-in-w rank bound follows.
- **Translation.** Shifting by a cell acts on V_inv as an invertible Y. This gives rank(λB|_w) ≥ max_j rank(Y^{*j}λ·B|_{w0}), which is a constant and does not grow with w.

Lead: the only rank-metric codes with provable distance are Gabidulin-type, built from Frobenius-linearised polynomials, where root counting bounds the kernel. Our B arises through Cartier descent, which is Frobenius-semilinear. The untested hypothesis is that, after the descent identification, λB(x, ·) is a linearised polynomial in a suitable F_{2^N}-structure on string space, of degree controlled by the Prym dimension. If so, every λ ≠ 0 has corank ≤ deg, and E = O(1) follows.

## 28. Structure of the descent D0 on V_inv; Gabidulin lead tested

Script: `minp.py` / `minp2.py`. For 5 random circuits I computed the characteristic polynomial of D0|V_inv over F2 and the kernel dimensions of (D0+1)^k.

| circuit | dim V_inv | char poly (deg^mult) | dim ker (D0+1)^k, k = 1..7 |
|---|---|---|---|
| D16 | 37 | 1^15 · 11^2 | 7, 10, 11, 12, 13, 14, 15 |
| D12 | 13 | 1^7 · 3^2 | 7 (semisimple) |
| D12 | 13 | 1^9 · 2^2 | 8, 9 |
| D16 | 30 | 1^18 · 3^2 · 3^2 | 8, 11, 12, 13, 14, 15, 16 |
| D12 | 24 | 1^8 · 3^2 · 5^2 | 5, 6, 7, 8 |

Structure: V_inv = U ⊕ ⊕_i F_{2^{d_i}}^2.
- The degree-1 factor is always t+1. U is the unipotent part (D0 = 1 + nilpotent), often with long Jordan chains: nilpotency index up to ≥ 8.
- Every non-linear irreducible factor appears squared. This is the ι-pairing of §20: each field F_{2^{d_i}} occurs once in the Prym half and once in the complement.

Verdict on §27:
- A global F_{2^N}-structure does not exist. On U, D0 is not semisimple, so no field acts through D0. The Gabidulin route is dead as a global argument.
- It survives only on the semisimple part ⊕ F_{2^{d_i}}^2. There λB restricted to each isotypic block could be linearised, but this part has dimension only 2Σd_i, typically less than half of V_inv.
- The obstruction to (L) now sits in the unipotent part U, where descent acts like 1 + N with N nilpotent. That is a finite-group-scheme (μ/α-type) structure rather than a field structure.

New concrete subproblem: prove E = O(1) on U by induction along the Jordan filtration ker N ⊂ ker N² ⊂ …, peeling one layer at a time.

## 29. The worst degeneracies live in the unipotent part

Script: `lowU.py`, w = 3, two D12 circuits. The string image is D0-invariant in both cases, so it splits as (image ∩ U) ⊕ (image ∩ fields). For every λ with rank(λB) ≤ n − 4, I recorded whether λ annihilates the field part, i.e. whether λ is a functional of the U-component only.

| circuit | m | field part of image | λ of rank ≤ 6 | of those, U-only | chance level 2^{−dF} |
|---|---|---|---|---|---|
| D12 a | 7 | 2 | 3 (ranks 4, 6, 6) | 3/3 | 1/4 |
| D12 b | 7 | 4 | 2 (ranks 6, 6) | 2/2 | 1/16 |

The rank-8 functionals are mixed. Every functional of rank ≤ n − 6, including the single worst one (rank 4), sees only U. This confirms §28 on the data: the field part behaves generically, and the obstruction to E = O(1) is concentrated in the unipotent part.

Consequence for the proof plan:
- Split E = Σ_λ 2^{−rank(λB)} by the U/field decomposition.
- On the field part, attempt the linearised-polynomial (Gabidulin) bound blockwise.
- On U, the remaining task is to bound the number of low-rank λ ∈ U*. These functionals see only classes on which descent is unipotent, i.e. classes that are self-similar up to a nilpotent correction. This matches the self-similar or split-shift picture of Theorem D and the degeneracy mechanisms of §14–15. The next step is to identify U-only low-rank λ explicitly with reflection or glider data.

## 30. The degenerate functionals are exactly descent-invariant

Script: `lowU2.py`, w = 3, the same two D12 circuits as §29. For every λ with rank(λB) ≤ n − 6:

| circuit | rank | U-only | λ∘D0 = λ | nilpotent depth | radical dim | radical closed under shift |
|---|---|---|---|---|---|---|
| a | 4 | yes | yes | 1 | 8 | 4/4 |
| a | 6 | yes | yes | 1 | 6 | 2/3 |
| a | 6 | yes | yes | 1 | 6 | 2/3 |
| b | 6 | yes | yes | 1 | 6 | 1/3 |
| b | 6 | yes | yes | 1 | 6 | 1/3 |

So every degenerate functional lies in Inv := {λ : λ∘D0 = λ}. Inv is the top layer of the Jordan filtration, i.e. the functionals that factor through coker(D0 − 1). The worst one (rank 4) has a translation-closed radical, which is the glider signature of §14.

**Reduction.** Let c = dim Inv and r_Inv = min_{λ ∈ Inv∖0} rank(λB), and suppose every λ ∉ Inv has rank ≥ n − C. Then

  E − 1 ≤ 2^{m−n+C} + 2^{c − r_Inv}.

The whole density problem is therefore this question: **do descent-invariant functionals have rank(λB) ≥ c + Ω(1)?**

Interpretation: λ ∈ Inv evaluates only classes modulo im(D0 − 1), the coinvariants of descent. For these functionals, λ·Pσ(v) is unchanged when v is replaced by its descendant, so λ·Pσ is a 2-adically self-similar quadratic function of the string. dim ker(D0 − 1) on V_inv was 5–8 in §28, so c grows with depth. The needed bound is not automatic.

## 31. Glider functionals: bounded rank, and why they are harmless

Script: `lowU3.py`, W = 2, 3, 4 (n = 8, 12, 16). The table lists all descent-invariant λ with rank(λB) ≤ n − 3.
- **Circuit a.** One invariant λ has rank 4 at every width W = 2, 3, 4. Its radical has dimension n − 4 and is fully shift-closed (8/8 at W = 4). All other invariant λ grow: their ranks at W = 4 are 8–12.
- **Circuit b.** The minimum invariant rank grows as 4 → 6 → 8.

**Definition.** λ ∈ Inv is a *glider functional* if rank(λB|_W) stays bounded as W → ∞. Then λ·Pσ(v) is a fixed quadratic function of O(1) translation-covariant linear functionals of v. The heuristic mechanism: for invariant λ, descent gives λ·Pσ(v) = λ·Pσ(δv) with δ shrinking width by a factor of 2, so the rank cannot keep growing unless the radical breaks shift-closure. This is not yet proved: the string-level linearity of δ is unchecked. Let G be the span of glider functionals and g_* = dim G (here 1 and 0).

**Corrected density statement.** Gliders do not obstruct density. Split N/2^n = 2^{−m} Σ_λ S_λ / 2^n:
- λ ∈ G contribute at most 2^{g_* − m}.
- If every λ ∉ G has rank ≥ ρ(W) → ∞, the rest is at most (2^{−ρ(W)})^{1/2}·O(1).

So the chain fraction is at most 2^{−m}(1 + 2^{g_*}) + o_W(1). This gives density window growth whenever m − g_* → ∞ along the family. Data: g_* ∈ {0, 1} with m = 7.

**Remaining.** (i) Prove the descent identity λ·Pσ(v) = λ·Pσ(δv) for λ ∈ Inv with δ linear on strings. (ii) Prove that non-glider λ have unbounded rank, which is the dichotomy "bounded rank ⇒ shift-closed radical". (iii) Show that g_* stays small relative to m in families.

## 32. Item (i) of §31 is false as stated; replacement via translation covariance

Test (`delta.py`, W = 4, n = 16): does D0·Pσ(e_i) equal Pσ(u) for some string u of width ≤ 2, as a string-level descent δ would require?
- Circuit a: 16/16 singles hit, with candidate multiplicities [1, 5, 5, 9] repeating per cell.
- Circuit b: 12/16. Every single in component 3 has a descended class that is not the class of any width-≤2 string.

The image has only 128 classes and there are 255 width-2 strings, so hits are cheap evidence. Misses are decisive. **There is no string-level linear descent δ in general.** Descent acts on classes only, so the mechanism sketched in §31 is withdrawn. Glider functionals remain an empirical phenomenon: circuit a, rank 4 at W = 2, 3, 4.

**The correct structural input is translation, not descent.** Translation commutes with the circuit, so for the cell shift T and its induced action Y on classes we have Pσ(Tv) = Y·Pσ(v), and therefore B(Tu, Tv) = Y·B(u, v). For λ with λ∘Y = λ, the form λB is shift-invariant, so its radical is shift-closed. That is exactly the glider signature observed at W = 4 (radical 8/8 shift-closed).

**Revised dichotomy to prove.** For λ in the image dual:
- (G) If λ∘Y^k = λ for some small k, the radical is T^k-closed, and λB factors through a finite translation quotient of bounded dimension. Expect bounded rank: these are the glider functionals.
- (N) Otherwise the translates λ∘Y^j are distinct, and the restrictions of λB to disjoint blocks should be independent. Expect rank ≥ c·W.

Proving (N) is the remaining linear-algebra step for density window growth. It also explains g_*: it is the dimension of the Y-fixed (or Y-periodic) part of the image dual intersected with Inv.

## 33. Rank growth to W = 6 (data for the dichotomy); a killed shortcut

Killed shortcut. If the cross term β_k = B(s, T^k t) were F2[Y]-linear in the shifted argument, it would be a linearly recurrent sequence in k. Then every λB would be a twisted block-Toeplitz matrix of a recurrent symbol, and every rank would be bounded uniformly in W. The data refute this: the maximum rank is always full.

Data (`sat.py`, all 127 nonzero λ, m = 7):

| W | n | circuit a: min / max rank | circuit b: min / max rank |
|---|---|---|---|
| 2 | 8 | 4 / 8 | 4 / 8 |
| 3 | 12 | 4 / 12 | 6 / 12 |
| 4 | 16 | 4 / 16 | 8 / 16 |
| 5 | 20 | 4 / 20 | 8 / 20 |
| 6 | 24 | 4 / 24 | 12 / 24 |

- Circuit a: exactly the glider functional stays at rank 4. Every other λ has rank ≥ 8 by W = 4.
- Circuit b: no glider. The minimum rank grows roughly like 2W.

This is consistent with the dichotomy (G)/(N) of §32: rank bounded for Y-periodic glider functionals, linear growth otherwise. With g_* = 1 on circuit a, the averaged bound of §31 gives chain fraction ≤ 2^{−7}(1 + 2) + O(2^{−4}) at W = 6. Proof of (N) is still open.

## 34. Proof of the qualitative dichotomy (N) via Kronecker's theorem

Notation. S0 is the space of one-cell strings (dimension 2q). T is the cell shift, and Y is its action on the string image, so Pσ(Tv) = Y·Pσ(v) by translation invariance of the circuit. Put β_k(s, t) := B(s, T^k t), a bilinear map S0 × S0 → image. Y is invertible on a finite space, so Y^p = 1 for some p ≥ 1.

**Lemma 34.1 (block structure).** λB(T^a s, T^b t) = (λ∘Y^a)·β_{b−a}(s, t).
*Proof.* Pσ(T^a(s + T^{b−a}t)) = Y^a Pσ(s + T^{b−a}t). Polarise. ∎

**Theorem 34.2.** Fix λ. Suppose that for some residue j, the sequence k ↦ λ·β_{pk+j}, k > 0, taking values in 2q × 2q matrices over F2, is not eventually periodic. Then rank(λB|_W) → ∞ as W → ∞.
*Proof.*
1. Restrict the Gram matrix of λB on width-W strings to rows T^{pa'}s with 0 ≤ pa' < W/2, and to columns T^{pb'+j}t with W/2 ≤ pb'+j < W. By Lemma 34.1 and λ∘Y^{pa'} = λ, the entries are λβ_{p(b'−a')+j}. That is a block Toeplitz array.
2. Reversing the row order turns it into a block Hankel matrix of the sequence h_k = λβ_{pk+j} over a range of k > 0 of length ≍ W/(2p).
3. Kronecker's theorem (block form, valid over any field) says an infinite block Hankel matrix has finite rank exactly when (h_k) satisfies a linear recurrence with matrix coefficients.
4. Over F2 with finitely many values, a recurrence is equivalent to eventual periodicity. If (h_k) is not eventually periodic, the finite Hankel sections have unbounded rank.
5. Submatrix rank ≤ full rank. ∎

**Corollary 34.3 (density limit for a fixed circuit).** Let P = {λ : for every residue j, k ↦ λβ_{pk+j} (k > 0) is eventually periodic}. P is a subspace, since a sum of eventually periodic sequences is eventually periodic. Let p_* = dim P. Then

  limsup_{W→∞} (fraction of width-W strings that are chains) ≤ 2^{1 + p_* − m}.

*Proof.* Chains are the strings with Pσ ∈ {0, z}, hence the factor 2. Write the zero count as 2^{−m} Σ_λ S_λ. Each λ ∉ P has |S_λ|/2^n = 2^{−rank/2} → 0 by Theorem 34.2. There are finitely many λ, and each λ ∈ P contributes at most 1. ∎

Glider functionals lie in P, so g_* ≤ p_*.

Status:
- (N) is proved in qualitative form: unbounded rank off P. The density form of window growth holds for any family with m − p_* → ∞.
- Still open:
  - a rate in W, needed for finite windows;
  - computing p_* (the eventually periodic part of the commutation-class sequence k ↦ β_k);
  - showing m − p_* → ∞ in families.
- Note that k ↦ β_k is generated by the finite descent automaton, so it is 2-automatic. P is then the periodic part of an automatic sequence, which is computable from the automaton.

## 35. Computing p_*

Script: `pstar.py`. I computed β_k(e_i, e_j) for gaps 1 ≤ k ≤ 36. For each of the 127 nonzero λ, I tested eventual periodicity of the sequence k ↦ λβ_k (4×4 blocks), with period ≤ 12 and preperiod ≤ 12.

| circuit | m | periodic λ (nonzero) | p_* | glider (§31–33) | limsup chain fraction ≤ 2^{1+p_*−m} |
|---|---|---|---|---|---|
| a | 7 | 3 (periods 6, 1, 6) | 2 | yes (rank 4) | 2^{−4} |
| b | 7 | 1 (period 4) | 1 | none | 2^{−5} |

- The periodic λ form a subspace in both cases (3 = 2² − 1 and 1 = 2¹ − 1), as Corollary 34.3 requires.
- Circuit a's period-1 functional is the Y-fixed glider.
- Circuit b has a periodic λ that is not a glider. This is consistent: one-sided periodicity is necessary for bounded rank but not sufficient, because the central diagonals of the Toeplitz matrix can still grow the rank. So p_* over-counts slightly, and the bound remains valid.
- Caveat: the test is finite (K = 36, period ≤ 12).

Both circuits therefore have a proved density bound: the eventual chain density is ≤ 1/16 (a) and ≤ 1/32 (b). Families need m − p_* → ∞. Here p_* ≤ 2 while m = 7.

## 36. p_* stays O(1) while m grows with depth

Script: `pstar2.py`. P_L is computed as the exact annihilator of span{β_{k+L} − β_k : 10 ≤ k < 40 − L}, which is a linear condition. I took p_* = max_{L ≤ 12} dim P_L. Since P_{12} ⊇ P_1, P_2, P_3, P_4, P_6, this covers every period found so far.

| depth | dim V_inv | m | p_* | period | m − p_* |
|---|---|---|---|---|---|
| 12 | 9 | 4 | 2 | 6 | 2 |
| 12 | 28 | 14 | 1 | 1 | 13 |
| 16 | 33 | 16 | 2 | 6 | 14 |
| 16 | 21 | 10 | 1 | 1 | 9 |
| 20 | 37 | 18 | 0 | — | 18 |
| 20 | 37 | 17 | 2 | 2 | 15 |

- m ≈ dim V_inv / 2 throughout, which is the Prym half of §20.
- p_* ∈ {0, 1, 2} on every circuit sampled, with periods only 1, 2 or 6.
- So m − p_* grows with depth, and by Corollary 34.3 the eventual chain density is ≤ 2^{1+p_*−m}. That is ≤ 2^{−14} at depth 20.

Conjecture 36.1. p_* ≤ C (an absolute constant) for all TI Clifford QCAs of this type. Heuristic: an eventually periodic λβ_k means that λ sees only commutation data that is periodic in the gap, i.e. a finite glider or reflection sector (§14). The number of such sectors is bounded by the torsion of the y-action on the Prym part, independently of the genus.

If Conjecture 36.1 holds, density window growth follows for every family with genus → ∞. Still missing: a proof of 36.1 and a rate for the width at which the density bound applies.

## 37. gkc on Conjecture 36.1 (p_* = O(1))

Ideas generated and killed:

1. **Module structure: β_{k+L} = Y^L β_k.** If this held, P would be the annihilator of im(Y^L − 1) and p_* ≤ dim ker(Y^L − 1). It is killed by §33: the cross term is not F2[Y]-linear, since the maximal rank is always full. Constraint: periodicity of λβ_k cannot be read off Y alone.
2. **Automaton state count.** k ↦ β_k is produced by a finite descent automaton, so P is the periodic part of an automatic sequence, and dim P ≤ (number of states in a periodic sink). Killed as a bound: the state count grows with depth, roughly like 2^{dim V_inv}. Constraint: any O(1) bound must use structure beyond finiteness.
3. **Spectral-curve components (survives as the sharpened conjecture).** If λβ_k is eventually periodic, the commutation of s with far translates T^k t does not decay or scramble along λ. Physically, a rigid moving operator (a glider) carries it. For Clifford QCAs, a glider of velocity a/L is an eigen-solution M^L w = y^a w. Such solutions exist exactly when the spectral curve det(tI − M) = 0 has a component of the form t^L = y^a (a "rational line" component). Each such component contributes at most its multiplicity, and at most 2q, to p_*.

**Conjecture 37.1.** p_* ≤ Σ over components {t^L = y^a} of the spectral curve of their multiplicity. In particular p_* = 0 when the spectral curve has no such component, and p_* ≤ 2q always.

This matches the observed periods 1, 2 and 6, which would be components t = y^a, t² = y^a and t⁶ = y^a. A random deep circuit has an essentially irreducible spectral curve of growing genus, which explains p_* ∈ {0, 1, 2} independent of depth.

Next: factor det(tI − M) over F2(y)[t] for the six §36 circuits. Check that the rational-line components match p_* and the periods. If they do, prove "λ ∈ P ⇒ λ factors through the restriction to those components", using the Fitting/Prym decomposition, which is compatible with factorisation of the curve.

## 38. Conjecture 37.1 refuted

Script: `spec.py`. I computed det(tI + M) over F2[y^±][t] (degree 4 in t, q = 2) for the six §36 circuits, using the same seed. I tested exact divisibility by every primitive t^L + y^a with L ≤ 12, and recorded multiplicities.

| circuit | rational-line components (L, a, mult) | p_* (§36) | period |
|---|---|---|---|
| D12 #1 | (1, 0, 2): t = 1, a stationary glider of multiplicity 2 | 2 | 6 |
| D12 #2 | none | 1 | 1 |
| D16 #1 | none | 2 | 6 |
| D16 #2 | none | 1 | 1 |
| D20 #1 | none | 0 | — |
| D20 #2 | none | 2 | 2 |

- Four circuits have p_* ≥ 1 with no line component, so Conjecture 37.1 is false.
- The periods 6 and 2 cannot come from components t^L = y^a in any case: the t-degree is 4, so L ≤ 4.
- The match on D12 #1 (one line component of multiplicity 2, p_* = 2) looks coincidental. Its period is 6, not 1.

Constraint: the periodicity measured in §35–36 is periodicity in the spatial gap k, not in time. Moving gliders are the wrong mechanism. The thing to find is the source of gap-periodic commutation classes in curves with no rational line. One candidate is the y-torsion of the Prym 2-torsion: points of Prym[2] fixed by y^P. That suggests replacing the line-component count by dim ker(Y^P − 1) restricted to the dual pairing. This is not yet tested, and §37 idea 1 shows it cannot be the whole story.

Status: p_* = O(1) is supported by the data (p_* ∈ {0, 1, 2} up to depth 20), with no mechanism identified.

## 39. The right object for gap-periodicity: y-coefficients of the resolvent

Exact identity. For one-cell strings s, t, the cross commutation sequence of s against T^k t is c_k(n) = [y^{−k}] P_n(y), where P_n = s^* J M^n t. Its generating function in time is

  F(x, y) = Σ_n P_n(y) x^n = s^* J (I − xM(y))^{−1} t = A(x, y) / det(I − xM(y)),

which is rational in (x, y). The class map Φ (descent to V_inv) is F2-linear on sequences. Hence

  β_k(s, t) = Φ(F_k),  F_k(x) := [y^{−k}] F(x, y).

Consequences:
1. **Recurrence in the gap.** k ↦ F_k satisfies a linear recurrence over F2(x) of order ≤ d_y = deg_y det(I − xM). This is because F is rational in y over F2(x), with denominator the spectral polynomial. So the gap sequence is C-finite over F2(x), and its "eigenvalues" are the y-branches ρ_i(x) of the spectral curve over F2((x)).
2. **Why Y alone failed (§33, §37).** Φ is not F2(x)-linear: descent is Frobenius-semilinear, with Φ(g²f) governed by Cartier. So the recurrence over F2(x) does not descend to a recurrence over F2. This matches the observation that the Toeplitz ranks are unbounded.
3. **Where periodicity comes from.** Write F_k = Σ_i c_i(x) ρ_i(x)^{−k} over the algebraic closure of F2((x)). Then λΦ(F_k) is eventually periodic exactly when, for each branch, multiplication by ρ_i^{−P} acts trivially on the class quotient seen by λ. The conjectural count is

  p_* ≤ #{branches ρ_i of the spectral curve over F2((x)) such that ρ_i^P ≡ 1 modulo the kernel of λΦ, for some P}.

   This is a statement about the x-adic branches, i.e. the light-cone/Puiseux expansion at x = 0. It is not about global rational-line components, which explains the §38 refutation: branches can be locally "periodic" without being global lines. Since the number of branches is d_y ≤ 2q·(light-cone radius), what remains is to show that only O(1) branches can be Φ-periodic.

Next test: compute the Newton polygon / Puiseux branches of det(I − xM(y)) at x = 0 for the six circuits. Check whether the number of branches with leading coefficient a root of unity, of order dividing the observed periods 1, 2 or 6, matches p_*.

## 40. Newton polygons at x = 0: leading order is blind to p_*

Script: `newton.py`. I computed the Newton polygon of det(I + xM(y)) in y over F2[[x]] and factored each edge polynomial.

| circuit | p_* | period | edge slopes (= light-cone velocities) | edge polynomials |
|---|---|---|---|---|
| D12 #1 | 2 | 6 | −1/3, 1/3 | all z + 1 |
| D12 #2 | 1 | 1 | −1/2, −1/4, 1/3 (mult 2) | all z + 1 |
| D16 #1 | 2 | 6 | −1/2, −1/5, 1/5, 1/2 | all z + 1 |
| D16 #2 | 1 | 1 | −1/5, 1/3, 1 (mult 2) | all z + 1 |
| D20 #1 | 0 | — | −1/2, −1/8, 1/5 (mult 2) | all z + 1 |
| D20 #2 | 2 | 2 | −1/4, −1/5, 2/9 | all z + 1 |

Every edge polynomial is z + 1, so every branch has leading coefficient 1. The root-of-unity test of §39 is therefore vacuous at leading order: over F2 it cannot distinguish branches. Slopes do not predict the periods either. For example, D12 #1 has slopes ±1/3 and period 6, but D16 #1 has period 6 with slopes ±1/2 and ±1/5.

Constraint: gap-periodicity of λΦ(F_k) is decided by higher-order Puiseux data together with the Frobenius-semilinearity of Φ, not by the Newton polygon. Three mechanisms for p_* are now dead:
- rational-line components (§38);
- F2[Y]-linearity (§33, §37);
- leading Puiseux coefficients (this section).

Status of Conjecture 36.1 (p_* = O(1)): empirical support only (p_* ≤ 2 up to depth 20), and no viable mechanism remains.

## 41. The periodic functionals, found explicitly

Script: `pstar3.py`. For each basis vector λ of P_L, I list the weight of λβ_k for k = 1..40.

| circuit | p_* | λ | weight of λβ_k for k = 1, 2, … | type |
|---|---|---|---|---|
| D12 #1 | 2 | λ1 | 5, 8, 11, 8, 5, 4, repeating with period 6 from k = 1 | ring |
| D12 #1 | 2 | λ2 | 5, 10, repeating with period 2 from k = 1 | ring |
| D12 #2 | 1 | λ | 0 for every k ≥ 1 | additive |
| D16 #1 | 2 | λ1 | 8, 8, 5, 8, 8, 10, period 6 from k = 1 | ring |
| D16 #1 | 2 | λ2 | 9, 10, 10, 10, 9, 0, period 6 from k = 1 | ring |

There is no preperiod: every periodic λ is purely periodic from k = 1. Two mechanisms appear, and neither was one of the three dead ones.

**(A) Additive functionals** (λβ_k = 0 for all k ≥ 1). λB is block-diagonal across cells, so λ·Pσ(v) = Σ_c λ·Pσ(v_c) and rank(λB|_W) = W · rank(λβ_0). This grows linearly, so these λ are harmless: they sit in P only because Kronecker periodicity is necessary but not sufficient. They should be removed from p_*. With them removed, D12 #2 and D16 #2 have p_*^{eff} = 0.

**(B) Ring functionals** (λβ_{k+P} = λβ_k for all k ≥ 1, with P ∈ {2, 6}). The cross term depends only on k mod P. The conjectural mechanism: λ·Pσ factors through the reduction of the string to the ring Z/P, i.e. λ sees only the commutation of v wrapped onto a ring of circumference P. This is the transplant lemma read in reverse. Then rank(λB) ≤ 2qP, which is bounded, so these are the true gliders. Their number is at most the dimension of the class space of the P-ring QCA, and that depends on P and q, not on the depth. Unverified step: λβ_P = λβ_0, the wrap-around consistency at k = 0.

**Revised conjecture.** p_*^{eff} = Σ_{P ∈ 𝒫} (number of ring-P functionals), where 𝒫 is the set of ring periods P for which the P-ring reduction of the circuit has nontrivial descent-invariant classes. A bound on p_* now reduces to a bound on 𝒫, the set of small rings where the circuit has non-thermal structure. That is a finite-size question about the circuit on the rings Z/P. Observed: 𝒫 ⊆ {2, 6}.

## 42. Wrap-around verified; ring functionals have rank ≤ 2qP (proof)

Script: `wrap.py`. Checks on each periodic λ:

| circuit | period P | λβ_P = λβ_0 (wrap) | λβ_{P−1} = (λβ_1)^T (ring reflection) |
|---|---|---|---|
| D12 #1 | 6 | yes | yes |
| D12 #1 | 2 | yes | yes |
| D12 #2 | 1 (additive) | no (β_0 ≠ 0 = β_1) | no |
| D16 #1 | 6 | yes | yes |
| D16 #1 | 6 | yes | yes |

**Proposition 42.1.** Suppose λβ_k depends only on k mod P for all k ≥ 0, including k = 0. Let π : strings → (F2[y]/(y^P − 1))^{2q} be wrapping onto the ring Z/P. Then λB(u, v) = λB^{(P)}(πu, πv) for a bilinear form B^{(P)} on the ring, and rank(λB|_W) ≤ 2qP for every W.
*Proof.* Since B is symmetric, β_{−k}(s, t) = β_k(t, s)^T, so the condition holds for all k ∈ Z. By Lemma 34.1, with λ∘Y^P = λ after passing to the sublattice where needed (the data show λY-periodicity is already implied), λB is a block Toeplitz matrix whose symbol depends on k mod P. That is, it is a circulant pulled back along π. The rank of a pullback is at most the dimension of the target. ∎

So Kind B in §41 is exactly the bounded-rank (glider) class, with an explicit bound. Kind A (additive) has rank W·rank(λβ_0) → ∞ and is harmless. Corrected density bound:

  limsup_W (chain fraction) ≤ 2^{1 + p_ring − m},  p_ring = dim of the span of ring functionals.

Data: p_ring = 2, 0, 2, 0 for D12 #1, D12 #2, D16 #1, D16 #2, and p_ring ≤ 2 elsewhere.

**What remains for families.** p_ring is controlled by the circuit on the finite rings Z/P with P ∈ 𝒫. A ring functional is a descent-invariant functional of the P-ring's Clifford dynamics. That dynamics lives on a 2qP-dimensional phase space and is periodic in time, since a finite symplectic group has finite order. So p_ring ≤ Σ_{P∈𝒫} 2qP. What is still needed is a bound on the periods P ∈ 𝒫 that can occur. Observed: 𝒫 ⊆ {2, 6}.

## 43. Larger periods occur, but p_* stays ≤ 2

Script: `pstar4.py`. Gaps up to K = 72, periods L ≤ 30, new seed (S = 11).

| depth | dim V_inv | m | p_* | period |
|---|---|---|---|---|
| 16 | 33 | 16 | 1 | 2 |
| 20 | 26 | 13 | 1 | 1 (additive type) |
| 20 | 53 | 26 | 1 | 8 |

- Period 8 appears. So 𝒫 is not contained in {2, 6}, and the hope of bounding the set of ring periods fails as stated.
- Yet p_* ≤ 1 on all three circuits, and p_* ≤ 2 on all 12 circuits sampled so far (§35, §36, §43). This holds even with m = 26 at depth 20.

Constraint: the bound p_ring ≤ Σ_{P∈𝒫} 2qP is far from sharp. A single ring functional typically appears, with no dependence on P. The quantity to bound is the number of independent ring functionals, not the periods.

A candidate explanation, not yet tested: ring functionals of different periods P, P′ intersect in those of period gcd(P, P′). A ring functional for P is a descent-invariant functional of the P-ring dynamics that also extends to the line. There may be only O(1) such extendable classes because of the commutation-parity (K ∩ V_inv = ⟨z⟩) structure of §16. The one-dimensional K ∩ V_inv was the generic count, and p_* ≤ 2 matches "z plus one reflection partner".

## 44. Ring functionals against K ∩ image

Script: `zt.py`. K is computed in the B = 60 box as the largest ⟨D0, D1⟩-invariant subspace of ker CT and intersected with the string image. For each basis periodic λ, I evaluate λ on a basis of K ∩ image.

| circuit | dim K∩image | ring functionals | λ evaluated on K∩image | rank of evaluation |
|---|---|---|---|---|
| D12 #1 (m = 4, degenerate) | 3 | 2 (P = 6, 2) | [1,0,1], [0,0,0] | 1 |
| D12 #2 | 1 | 0 (one additive) | [0] | 0 |
| D16 #1 | 1 | 2 (P = 6, 6) | [1], [0] | 1 |

In both circuits with ring functionals, exactly one direction of the ring-functional space sees the chain class z, and one direction is blind to it. This is consistent with the guess of §43, "z plus one partner", but it is not a proof: the z-blind partner is not identified, and D12 #1 has an abnormally large K ∩ image (m = 4).

Overall status of Conjecture 36.1 after §37–44:
- Proved: the reduction p_* → p_ring (Prop. 42.1).
- Observed: p_ring ≤ 2 on 12 circuits, where one ring direction pairs with z.
- Dead mechanisms: rational lines, Y-linearity, leading Puiseux coefficients, bounded period set.
- No proof route currently in hand.

## 45. Partner test inconclusive; Conjecture 36.1 parked

Script: `partner.py`. I tried to identify the z-blind ring functional as a shift or reflection image of the z-seeing one.

- Naive box-level shift (e ↦ e+1) and reflection (e ↦ −e) do not preserve the string image on D12 #2 or D16 #1. The normalised class representatives Pσ are not translation-covariant at the box level. So Y and ι must be computed through strings, not by acting on representatives, and the test as run is ill-posed.
- On D12 #1, reflection preserves the image, but the span of shifts and reflections of λ1 is all of the image (dim 4 = m). So the positive answer there is vacuous.

Decision: Conjecture 36.1 (p_ring = O(1)) is parked as a stated conjecture with the evidence of §35–44. Further mechanism hunting without a new idea is not productive. Next target: the rate question, i.e. at what width W the density bound of §34 applies, given rank growth like 2W for non-ring functionals (§33).

## 46. Rate: linear rank growth via Mérai–Winterhof

**Lemma 46.1 (gap sequence is automatic).** Fix one-cell strings s, t. The sequence k ↦ β_k(s, t), for k ≥ 0 and with values in the finite image, is 2-automatic.
*Proof.*
1. By §39, c(n, k) = [y^{−k}] P_n(y) are the coefficients of the rational series F(x, y) = A/det(I − xM). A two-variable rational (indeed algebraic) power series over F2 has a 2-automatic coefficient array (Salon 1987, two-dimensional Christol). The negative-k side is handled by symmetry.
2. Each coordinate of the class map Φ in the fixed image basis is an F2-linear combination of finitely many values c(n_i, ·). Indeed, P = D0^N and the CT read-out are finite compositions of Cartier operators and multiplications by fixed polynomials. So each coordinate of β_k is a finite F2-sum of rows of a 2-automatic array.
3. Rows of 2-dimensional automatic arrays are automatic, and finite sums over F2 of automatic sequences are automatic. ∎

**Theorem 46.2 (linear rank growth).** Suppose that for some residue j mod p (where Y^p = 1) and some entry (i, i′), the scalar sequence u_k = (λβ_{pk+j})_{i,i′} is not ultimately periodic. Then there is c_λ > 0 with rank(λB|_W) ≥ c_λ W for all large W.
*Proof.*
1. u is 2-automatic (Lemma 46.1; arithmetic subsequences of automatic sequences are automatic) and not ultimately periodic.
2. By Mérai–Winterhof (arXiv:1711.10764), its N-th linear complexity satisfies L(u, N) ≥ c N.
3. The Berlekamp–Massey jump rule (a jump goes from L to N − L) then also gives N − L(u, N) ≥ c′N.
4. The N × N Hankel matrix of u has rank ≥ min(L(u, 2N−1), 2N−1−L(u, 2N−1)) ≥ c″N.
5. This Hankel matrix is a submatrix of λB|_W with N ≍ W/(2p): take rows T^{pa}e_i and columns T^{pb+j}e_{i′}, as in the proof of Thm 34.2. ∎

**Corollary 46.3 (quantitative density bound, fixed circuit).** Let c = min_{λ∉P} c_λ > 0, a minimum over finitely many λ. Then for all large W:

  fraction of width-W strings that are chains ≤ 2^{1 + p_* − m} + 2^{1 − cW/2}.

So the density statement holds from width W ≈ 2(m − p_*)/c on.

Caveats:
- c_λ comes from Mérai–Winterhof's implicit constant, which depends on the automaton's state count. This is not uniform in the circuit, so the rate is per-circuit.
- Data (§33: min rank ≈ 2W on circuit b) suggest c ≈ 2 in practice.
- The Hankel-rank / linear-complexity inequality in step 4 is the standard one. I should check the exact form against a reference before relying on the constants.

## 47. Steps 3–4 of Thm 46.2 replaced by a self-contained argument with explicit constants

Mérai–Winterhof, Theorem 1 (checked against the paper). Let u be q-automatic over F_q and not ultimately periodic. Let its generating function G satisfy h(G(t), t) = 0, where h = Σ_{i≤d} h_i(t) s^i has no rational zero, and put M = max_i (deg h_i − i). Then

  (N − M)/d ≤ L(u, N) ≤ ((d−1)N + M + 1)/d.

**Lemma 47.1 (Hankel rank from linear complexity).** Let H_N = (u_{i+j})_{0≤i,j<N} and r = rank H_N < N. Then some ρ ≤ r satisfies L(u, ρ + N) ≤ ρ.
*Proof.* Rows 0..r are dependent. Let ρ ≤ r be the first row that is a combination of the earlier rows: row ρ = Σ_{i<ρ} a_i·row i. Entrywise, u_{ρ+j} = Σ_{i<ρ} a_i u_{i+j} for 0 ≤ j < N. That is a linear recurrence of order ρ valid on u_0, …, u_{ρ+N−1}, so L(u, ρ + N) ≤ ρ. ∎

**Corollary 47.2.** rank H_N ≥ min(N, (N − M)/(d − 1)).
*Proof.* With ρ as above, Mérai–Winterhof gives (ρ + N − M)/d ≤ L(u, ρ + N) ≤ ρ, so ρ ≥ (N − M)/(d − 1). Then rank H_N ≥ ρ. Here d ≥ 2 because u is not rational. ∎

**Thm 46.2, corrected constants.** rank(λB|_W) ≥ (N − M)/(d − 1) with N = ⌊W/(2p)⌋, where (d, M) come from an algebraic relation for the generating function of the chosen entry subsequence. So c_λ = 1/(2p(d − 1)), explicit. The upper half of Mérai–Winterhof and the earlier Berlekamp–Massey jump claim are no longer needed.

Remaining non-uniformity: d is at most 2^{(number of automaton states)} by Christol's theorem. A uniform rate along families would need d bounded, which is unlikely in general. The two-dimensional input in Lemma 46.1 is Salon (1987): rational and algebraic power series in several variables over F_q have automatic coefficient arrays.

## 48. Correction to Lemma 46.1, and both uniformity questions

**Error in Lemma 46.1, step 2.** I claimed each coordinate of Φ is a finite F2-combination of values c(n_i, ·). That is false. For fixed n, the row k ↦ c(n, k) is finitely supported (light cone), so such a combination would make β_k eventually zero. §41 shows β_k periodic and nonzero up to k = 72. Φ involves descents of the whole time sequence.

**Repaired argument (sketch).** c(n, k) is a 2-dimensional 2-automatic array (Salon), so the 2-kernel K2 = {(n, k) ↦ c(2^e n + a, 2^e k + b)} is finite. Descent in n is invertible on V_inv (Fitting), and Φ is descent-equivariant: Φ(D_a f) = A_a Φ(f) with A_a invertible on V_inv. Hence

  u_{2^e k + b} = λ·A_{word(a)}^{−1} Φ( n ↦ c(2^e n + a, 2^e k + b) ),

and the inner array ranges over the finite set K2. So the 2-kernel of u is finite, and u is 2-automatic. Still to check: the exact equivariance Φ ∘ D_a = A_a ∘ Φ for the normalised Φ = CT-read-out ∘ D0^N.

**(U1) Uniform rate.** c_λ = 1/(2p(d−1)), and d is bounded by the algebraic degree of the generating function of u. By Christol, d ≤ 2^{|K2|} for this sequence, and |K2| grows with depth. Ideas generated and killed:
- Bound d via the spectral curve degree. Killed: u is not the coefficient sequence of F itself but of its image under the non-F2(x)-linear Φ (§39). Algebraic degree is not inherited from F with control.
- Light-cone counting: gaps k ≤ v·T are seen by finitely many times, so rank ≥ (number of independent light-cone shells). Killed as a uniform bound: the number of independent shells is again governed by the automaton.

Constraint: a uniform rate needs a structural (not automaton-size) lower bound on Hankel rank. The data (rank ≈ 2W on every non-glider tested) suggest one exists, e.g. rank(λB|_W) ≥ 2W − O(1) whenever λ ∉ P. Not proved.

**(U2) p_ring = O(1).** Constraint from §43: periods are unbounded but the count is ≤ 2. Ideas generated and killed:
- Bound via ring dimension (≤ 2qP per period). Killed: P is unbounded.
- Intersection lattice: ring-P and ring-P′ functionals intersect in ring-gcd functionals. This is true but gives no bound on the number of incomparable periods.

Status: both uniformity statements remain open. Item (U1) has the clearer target: prove rank ≥ 2W − O(1) for non-ring λ, independent of the automaton.

## 49. New idea: ring functionals ↔ repeated factors of R(y) = det(I + M(y))

Ring functionals see the string only through its wrap onto Z/P (§42). On a ring, the Fourier mode y = ζ (ζ^P = 1) has a conserved mode exactly when M(ζ) has eigenvalue 1, i.e. R(ζ) = 0, where R(y) := det(I + M(y)) is the spectral curve restricted to t = 1. Descent (2-adic) structure (§28–30) lives in the unipotent part, i.e. in Jordan blocks. A Jordan block at eigenvalue 1 over y = ζ is a repeated root of R. Conjecture: ring functionals come from repeated irreducible factors of R other than y + 1.

Test (`rfac.py`, the six §36 circuits, same seed):

| circuit | ring functionals (§41–43) | factorisation of R(y) (deg^mult, root order) |
|---|---|---|
| D12 #1 | 2 (P = 6, 2) | R ≡ 0 (t = 1 is a global eigenvalue, the §38 component) |
| D12 #2 | 0 (additive only) | 2¹(ord 3), 3¹(7), 3¹(7), 4¹(5): squarefree |
| D16 #1 | 2 (P = 6, 6) | (y+1)², **(y²+y+1)³**, 6¹(ord 9) |
| D16 #2 | 0 (additive only) | (y+1)², 8¹(ord 17) |
| D20 #1 | 0 | (y+1)⁴, 16¹(ord 257) |
| D20 #2 | 2 (P = 2) | (y+1)⁶, **(y²+y+1)⁶** |

The match is 6/6: ring functionals appear exactly when R ≡ 0, or when R has a repeated irreducible factor other than y + 1. The periods fit the root orders: ord(y²+y+1) = 3, and with the 2-power from the Jordan block this gives 6. Repeated (y + 1) alone, the translation-invariant sector, never produces ring functionals in this sample.

**Why this solves (U2) generically.** Write R = S·Q² with S squarefree, and let sq(R) = Σ deg over repeated factors ≠ y+1. The conjectured structural bound is

  p_ring ≤ C(q)·sq(R) (and the case R ≡ 0 handled separately).

For a polynomial behaving like a random one over F2, the expected degree in repeated factors is O(1). The expected number of square factors is Σ_d I_d 2^{−2d} ≈ Σ_d 1/(d·2^d) = ln 2, independent of degree. So p_ring = O(1) for typical circuits, at every depth. This is the first mechanism that predicts both the observed sizes (0 or 2) and the observed periods.

Exceptional circuits do exist (R ≡ 0, or a designed square factor). They are physically special: extra conserved ring-periodic modes with non-semisimple (secular) dynamics.

To prove:
- (a) Structural theorem: a ring functional of period P exists only if some ζ with ζ^P = 1, ζ ≠ 1, is a repeated root of R (or R ≡ 0). The proof route is Fourier on Z/P plus the Fitting/Jordan analysis of §28: semisimple eigenvalue-1 modes give additive or zero classes, and Jordan blocks give descent-invariant 2-adic classes.
- (b) A family version. Either restrict to families with sq(R) bounded (a checkable algebraic condition on the circuit), or prove that random-circuit R is equidistributed enough for square-factor statistics.

## 50. Check on the §43 circuits: (y+1) must be included; refined criterion

Script: `rfac11.py`, the same circuits as §43 (seed 11).

| circuit | §43 data | R(y) factorisation |
|---|---|---|
| D16 | p_* = 1, period 2 | (y+1)⁴, 6¹(ord 63), 6¹(ord 63) |
| D20 | additive (period 1) | 2¹(ord 3), 12¹(ord 65): squarefree |
| D20 | p_* = 1, period 8 | (y+1)¹⁰, (y²+y+1)³, 6¹(ord 9) |

- The "exclude y+1" clause of §49 is wrong. Here the D16 ring functional (period 2) and the D20 one (period 8 = 2³) can only come from (y+1)⁴ and (y+1)¹⁰. The period-8 functional is a 2-power period, which is the signature of a Jordan block over ζ = 1.
- But seed-7 D16 #2 ((y+1)²) and D20 #1 ((y+1)⁴) have none. So algebraic multiplicity in R is not the criterion.
- Refined conjecture: a ring functional over ζ exists iff M(y) is non-semisimple at eigenvalue 1 over ζ, i.e. has a nontrivial Jordan block of I + M(y) localised at the irreducible factor f of R with f(ζ) = 0. The period is ord(ζ)·2^{⌈log2(block size)⌉}.
- The squarefree half is still consistent: all squarefree-R circuits (3 of 3) have no ring functionals.

**Bound that survives.** M(ζ) is 2q × 2q, so each irreducible factor f supports at most q nontrivial Jordan blocks. Hence

  p_ring ≤ q · #{irreducible f | R : I + M is non-semisimple at f}.

The factor y + 1 contributes at most q, uniformly in depth. All other contributing f are repeated factors, and their expected number for random-like R is O(1) (§49). So p_ring = O(1) for typical circuits, with an explicit q-dependence. Data: p_ring ≤ 2 = q in all 9 circuits.

To prove, in order:
- (a) Ring functional at f ⇒ a Jordan block at f (Fourier on Z/P + Fitting, §28).
- (b) The count bound above.
- (c) Statistics of non-semisimple factors along the chosen family.

Items (a) and (b) are finite-dimensional algebra over F2[y]/(f^k) and look provable. Item (c) is a genuine equidistribution question, but a standard type.

## 51. Pointwise Jordan test; an empirical criterion fitting 9/9

Script: `jordan.py`. For each irreducible factor f | R and a root ζ (working in F2[y]/(f)), I computed rk(I + M(ζ)), rk((I + M(ζ))²) and rk((I + M(ζ))⁴).

- Pointwise non-semisimplicity (rk² < rk) is generic and does not predict ring functionals. It appears at simple factors of circuits with none, e.g. seed-7 D12 #2, at its degree-3 factors. The reason: eigenvalue 1 of a symplectic matrix has even algebraic multiplicity, so in characteristic 2 a 2×2 Jordan block is the default. The refined criterion of §50 is therefore false as stated.
- Separating feature, found after the fact: a ring functional is present iff R ≡ 0, or R has a repeated factor f (mult ≥ 2) at which the 1-eigenspace of M(ζ) is one-dimensional (rk(I + M(ζ)) = 3 = 2q − 1).

| circuit | ring? | repeated factors (deg, mult, rk(I+M)) | criterion |
|---|---|---|---|
| s7 D12 #1 | yes | R ≡ 0 | ✓ |
| s7 D12 #2 | no | none | ✓ |
| s7 D16 #1 | yes | (1,2,3), (2,3,3) | ✓ |
| s7 D16 #2 | no | (1,2,**2**) | ✓ |
| s7 D20 #1 | no | (1,4,**1**) | ✓ |
| s7 D20 #2 | yes | (1,6,3), (2,6,3) | ✓ |
| s11 D16 | yes | (1,4,3) | ✓ |
| s11 D20 #1 | no | none | ✓ |
| s11 D20 #2 | yes | (1,10,3), (2,3,3) | ✓ |

Caveat: this criterion was chosen after seeing the 9 cases, so it needs fresh circuits before it can be believed. It also needs an explanation. A heuristic: when the 1-eigenspace is 1-dimensional and f is repeated, the y-deformation of the single conserved mode is a nontrivial f-adic Jordan chain (a secular mode). When the eigenspace is larger, the repetition can be absorbed by eigenvector splitting.

The count bound survives in any case: p_ring ≤ q · #{repeated f with the criterion} + [R ≡ 0 term]. Repeated factors other than y + 1 remain O(1) on average.

## 52. Out-of-sample test of the §51 criterion: 4/4

The test used four fresh circuits (seed 23). Predictions were made from `jordan2.py` before looking at the `pstar3.py` output.

| circuit | repeated factors (deg, mult, rk(I+M)) | prediction | truth (pstar3) |
|---|---|---|---|
| D12 | none | no ring functional | additive only (λβ_k ≡ 0) ✓ |
| D16 #1 | none | no ring functional | additive only ✓ |
| D16 #2 | (1,6,**2**), (2,2,3) | ring functional from y²+y+1 (root order 3), so period 3 or 6 | ring, period 3 ✓ |
| D20 | (1,4,3) | ring functional from y+1, period a power of 2 | ring, period 2 ✓ |

Running total: 13/13 on the criterion of §51, and every period agrees with the predicted root order. Note D16 #2: the repeated (y+1)⁶ with a 2-dimensional eigenspace contributes nothing, exactly as the criterion says.

**Conjecture 52.1 (ring-functional criterion).** A ring functional exists iff R ≡ 0 or R = det(I + M(y)) has a repeated irreducible factor f at which dim ker(I + M(ζ)) = 1. Its period is ord(ζ) times a power of 2. Each such f contributes at most q dimensions.

Consequence (with 52.1): p_ring ≤ q · #{repeated f | R with 1-dim eigenspace}. For random-like R this is O(1) in expectation at every depth. In particular, for any family of circuits where R is squarefree (a checkable algebraic condition), p_ring = 0. The density window then grows as m → ∞, given the fixed-circuit theory of §26 and §34–47.

Next: prove 52.1 (⇒ direction first) via Fourier on Z/P and the f-adic Jordan chain.

## 53. Toward the ⇒ direction of Conjecture 52.1: what is proved, and the gap

**Step 1 (CRT block decomposition; proved).** Write P = 2^s·P′ with P′ odd. Then F2[y]/(y^P − 1) ≅ ⊕_{f | y^{P′}−1} F2[y]/(f^{2^s}) as F2[y]-modules, and M_P acts block-diagonally. The symplectic form pairs block f with block f*, where f* is the reciprocal polynomial, because ω(y^a v, y^b w) depends on b − a. So the ring commutation quadratic form splits as Σ over {f, f*} of block forms.

**Step 2 (secular-term lemma; proved).** In a block where M has a Jordan pair at eigenvalue 1, M w = w + u and M u = u, we get M^n w = w + n·u. Hence ω(w, M^n w) = n·ω(w, u). This is a parity sequence (period 2), and it is nonzero exactly when ω(w, u) ≠ 0. Semisimple eigenvalue-1 vectors give ω(w, w) = 0 (ω is alternating), so they contribute nothing. Eigenvalues ≠ 1 give purely periodic, non-secular sequences.

**Step 3 (the gap).** Pointwise Jordan pairs with ω(w, u) ≠ 0 are generic. Symplectic eigenvalue 1 in characteristic 2 typically forms a 2×2 block, and for a 2×2 symplectic Jordan block ω(w, u) = 1. So Steps 1–2 would predict ring functionals at every root ζ of R, but the data (§51–52) show none at simple roots. Hence the line class must see the f-adic order of the secular term, not just its value at y = ζ.

Conjectured mechanism: on the line, a finitely supported string v(y) has its secular amplitude a_v(y) = ω(w(y), u(y)) defined on the f-adic neighbourhood of ζ. The eigenvalue-1 locus is the curve {R = 0}. At a simple root, this locus meets the mode space transversally, so the secular amplitude is a pure first-order term. Descent (Cartier) kills it, because Λ removes odd f-adic orders. At a repeated root with a 1-dimensional eigenspace, the eigenvalue-1 locus is tangent. The secular amplitude then has an even-order f-adic term that survives Cartier, and that term is the ring functional.

Precisely what must be shown: Φ(a_v) ≠ 0 forces ord_f(R) ≥ 2. The 1-dimensional-eigenspace condition is what prevents the tangency from splitting into two transverse branches, which would again be killed.

Status: Steps 1–2 are proved. Step 3 is a concrete local computation in F2[y]_(f)[[t − 1]] near the point (ζ, t = 1) of the spectral curve. It is not done yet.

## 54. The mechanism behind Conjecture 52.1: ramification plus a nonzero adjugate

§53 Step 3 was framed wrongly: Cartier acts on the time index n, not on the f-adic order in y. Here is the correct local picture, via the resolvent of §39.

Recall F(x, y) = s^* J adj(I − xM(y)) t / D(x, y), where D = det(I − xM(y)). The time-generating function of the gap-k cross term is F_k(x) = [y^{−k}] F. By residues in y (over the algebraic closure of F2((x))), F_k is a sum over the small y-branches y_i(x) of D(x, ·) = 0:

  F_k(x) = Σ_i y_i(x)^{k} · N(x, y_i(x)) / ∂_y D(x, y_i(x)),  with N = y·s^* J adj(I − xM) t.

**Where a singularity at x = 1 comes from.** The class map retains exactly the descent-invariant part of a sequence. Poles of its generating function at x = 1 (and at odd-order roots of unity) are the secular, non-decaying components. A branch through (x, y) = (1, ζ) contributes such a pole iff the summand is singular there:

1. **Ramification.** ∂_y D(1, ζ) = R′(ζ) = 0, i.e. ζ is a repeated root of R(y) = D(1, y). At a simple root, ∂_y D ≠ 0 and the summand is regular at x = 1, so there is no secular term. This is why the pointwise 2×2 Jordan blocks of §53 are invisible on the line.
2. **Nonzero numerator.** adj(I − M(ζ)) ≠ 0. For a 2q × 2q matrix, adj(A) ≠ 0 ⟺ rank A = 2q − 1 ⟺ dim ker(I + M(ζ)) = 1. If the eigenspace has dimension ≥ 2, the adjugate vanishes at the point and cancels the ramification pole.

These are exactly the two conditions of Conjecture 52.1, found empirically in §51–52: a repeated factor, and rk(I + M) = 3 = 2q − 1. The case R ≡ 0 is the degenerate one where D vanishes along all of x = 1. The period comes from the y_i^{k} factor: y_i(1) = ζ gives dependence on k through ζ^k, i.e. period ord(ζ). The extra power of 2 comes from the ramification index (Puiseux exponent) of the branch at (1, ζ).

What still has to be made rigorous:
- (i) The characteristic-2 version of "pole at x = 1 ⟺ nonzero descent-invariant class". The generating functions involved are algebraic, not rational. Christol/Cartier theory should give it: the class is the projection onto the Frobenius-stable part, which is supported on singularities at roots of unity.
- (ii) The residue formula over F2 with ramified branches, i.e. Puiseux expansions in characteristic 2, which may be wildly ramified at ramification index 2.

Both are local, standard-type statements. With them, the ⇒ direction of 52.1 follows: a ring functional needs a ramified point (ζ, 1) with a nonzero adjugate. The bound p_ring ≤ q·#{such ζ-orbits} follows from rank adj ≤ 1 there.

## 55. Item (i) of §54: the rational part is proved; the general statement is false

**Lemma 55.1 (rational case; proved).** Let G = A/B ∈ F2(x) with B(0) ≠ 0. Write G = (polynomial) + A′/B with deg A′ < deg B. Then the Cartier operators Λ_r(Σ c_n x^n) = Σ c_{2n+r} x^n act as follows:
- they are nilpotent on polynomials, since degree halves;
- they map {A′/B : deg A′ < deg B} into itself, because A′/B = A′B/B(x²) and so Λ_r(A′/B) = Λ_r(A′B)/B(x). This is a finite-dimensional space.

On that space the semigroup generated by Λ_0 and Λ_1 acts with trivial nilpotent part when B is squarefree with roots of odd order. When B has repeated factors, such as (1+x)^e, there are Jordan blocks of 2-power size, which give the 2-power periods. Hence for rational G the descent-invariant class is exactly the pole part A′/B, supported at roots of unity, with x = 1 included through the (1+x)-part. ∎

**But the general claim of §54(i) is false.** For algebraic non-rational G, the invariant part need not come from poles. The Thue–Morse series is fixed by the Cartier pair (Λ_0 TM = TM, Λ_1 TM = complement), so its class is nonzero although it has no pole structure. The F_k = [y^{−k}]F are coefficient extractions of a bivariate rational function, which are algebraic and in general not rational. So the residue/pole mechanism of §54 is a heuristic, not a proof.

**What the proof actually needs (sharpened).** This is a statement about ring functionals, not about all of Φ: if λ is a ring functional, then λΦ(F_k) depends only on the rational (pole) part of F_k at roots of unity. Supporting evidence: ring functionals are exactly the λ whose k-dependence is periodic (§41–42). Non-rational, Thue–Morse-type invariant parts should produce non-periodic k-dependence, because they are automatic but not ultimately periodic. That is exactly what Theorem 34.2 and Mérai–Winterhof feed on.

So the dichotomy "rational pole part ↔ ring functionals; non-rational invariant part ↔ unbounded rank" is the right structural statement. It still needs a proof that the two parts cannot mix to produce a periodic λ-component.

Status of Conjecture 52.1:
- empirical criterion 13/13 (§51–52);
- mechanism understood at the level of the rational part (Lemma 55.1 plus ramification/adjugate, §54);
- separation from the non-rational part unproved.

## 56. No-mixing via finite horizon: ring functionals live entirely on the finite ring

The gap of §55 can be bypassed. There is no need to separate the rational from the non-rational invariant parts on the line.

**Lemma 56.1 (finite horizon; from §19).** Write P = D0^m. Each coordinate of Pσ(v) is an F2-combination of commutators ω(v, y^{2^m k} M^{2^m n} v) with |k|, n ≤ C. So the class of v depends only on the commutation data of v at finitely many space-time points, at times ≤ N0 := C·2^m.

**Proposition 56.2 (ring functionals are ring quantities).** Let λ be a ring functional of period P, so λ·Pσ(v) depends only on w = πv ∈ (F2[y]/(y^P−1))^{2q}. Then

  λ·Pσ(v) = Σ_{|k|,n≤C} a_{kn} · ω_P(w, y^{2^m k} M_P^{2^m n} w)

for constants a_{kn}, where M_P is the ring-P dynamics.

*Proof.* Fix w. Among the lifts v of w, choose v = Σ_{j<N} y^{jP} v_0 (N periods of a window representative), with NP ≫ 2v_LC·N0 + C·2^m, where v_LC is the light-cone speed. By the transplant lemma, every commutator in Lemma 56.1 for this v equals the corresponding ring commutator up to O(N) boundary terms. Boundary terms cancel because λPσ is the same for every lift: compare N and N + 1, using translation invariance σ(y^a v) = σ(v) (§19). ∎

**Consequence.** For ring functionals, everything is a finite periodic system. M_P has finite order T_P, so every ring commutation sequence is periodic, with a rational generating function. The Thue–Morse obstruction of §55 cannot occur: the non-rational invariant parts are invisible to ring functionals by construction. This is the "no-mixing" statement needed.

**What remains for the ⇒ direction of 52.1.** The question is now a classification on the finite ring. The quadratic form w ↦ Σ a_{kn} ω_P(w, S_{kn} w) must be one fixed functional λ for every m (any large multiple of the D0-period) and for every multiple P′ of P. Using the CRT blocks (§53 Step 1) and the secular lemma (Step 2), this consistency should force support on blocks f where M_P has an eigenvalue-1 Jordan pair that persists f-adically, i.e. repeated f with a rank-(2q−1) adjugate. This is a finite linear-algebra statement over F2[y]/(f^e).

Caveats:
- The boundary-term cancellation in the proof of 56.2 is sketched, not written out.
- §19's unwinding should be re-derived carefully: it was stated with the normalisation P = D0^m. Note that it also implies Y acts trivially on classes, which conflicts with the Y used in §32–34. That needs reconciling: §19's σ(y^a v) = σ(v) uses B_n(y) for the string itself, while the cross terms β_k involve two strings at relative shift k.

## 57. Reconciliation: Y = identity on classes (verified); earlier theorems simplify

Test (`ytest.py`, D12 and D16):
- Pσ(T^c e_i) = Pσ(e_i) for all cells c ≤ 40.
- β(T^3 e_i, T^{3+k} e_j) = β(e_i, T^k e_j) for k = 1, 2, 5.
Both hold exactly.

So the translation action Y on classes is the identity, as §19's identity σ(y^a v) = σ(v) predicts. The "Y" of §32–34 was a phantom. The §45 box-level test failed for a different reason: normalised representatives are not translation-covariant, even though classes are.

Consequences (all simplifications; nothing breaks):
- Lemma 34.1 becomes λB(T^a s, T^b t) = λβ_{b−a}(s, t): λB is plainly block-Toeplitz, with p = 1.
- Theorem 34.2 and Corollary 34.3 hold with p = 1.
- Theorem 46.2 and §47 hold with p = 1, so c_λ = 1/(2(d − 1)).
- The informal step in Prop. 42.1 (λ∘Y^P = λ) is now trivially true, so Prop. 42.1 is proved: a ring functional (λβ_k depending on k mod P for k ≥ 0) has rank ≤ 2qP.
- §32's dichotomy "λ∘Y periodic vs not" is vacuous. The correct dichotomy is the Kronecker one (§34): either λβ_k is ultimately periodic in k or it is not.

Remaining caveat of §56: the boundary-term cancellation in Prop. 56.2. With Y = id this becomes simpler: the lift with N + 1 copies differs from the lift with N copies by one translate, whose own class is translation-invariant.

## 58. Squarefree R ⇒ no ring functionals: proof skeleton (one step open)

Target (the half of 52.1 that the family theorem needs): if R(y) = det(I + M(y)) is squarefree and not ≡ 0, there are no ring functionals.

**Step A (invariance; proved).** σ(Mv) = σ(v), because ω(Mv, M^n Mv) = ω(v, M^n v). Together with σ(y^a v) = σ(v) (§57), the polar λB is invariant under both M and y. For a ring functional of period P, Prop. 56.2 then makes λB the pullback of an (M_P, y)-invariant alternating form b on (F2[y]/(y^P − 1))^{2q}. Invariance alone does not kill b: the commutant of M_P is large. So the restriction must come from the line.

**Step B (two lifts; proved given 56.2).** λPσ is the same on every lift of w. Compare two lifts:
- the periodic lift v_N, with N copies (N → ∞), which sees the ring dynamics;
- a compact lift v_0, one copy, which sees only line dynamics.

So Q(w) = λPσ(v_0), and the right-hand side is computed from the line resolvent F(x, y) = A/D (§39) alone.

**Step C (open).** The λ-component of the class of a compact string is supported on the pole part at x = 1 of G(x) = CT_y F, the rational part in Lemma 55.1's sense. Why this is plausible: Q(w) is a ring quantity, so it is rational and periodic. Ring functionals are exactly the periodic-in-gap λ (§41). And by Lemma 55.1 the descent-invariant rational part is the pole part. What is missing is that the non-rational (Thue–Morse-type) invariant part of the compact-lift class has zero λ-component. This is the §55 mixing question, now only for compact strings and only for ring functionals λ.

**Step D (proved, standard).** If D(1, y) = R(y) is squarefree, then CT_y F is regular at x = 1. CT_y F = Σ_i Res_{y=y_i(x)} over the small branches. At x = 1 the branches y_i(1) are distinct roots of R, since R is separable. So each residue N/∂_y D is regular at x = 1, because ∂_y D(1, y_i(1)) = R′(y_i(1)) ≠ 0. The small/large branch split is locally constant near x = 1 when no branch passes through 0 or ∞ there; D(1, y) has nonzero constant and leading terms when R ≢ 0. So there is no pole at x = 1.

Given C: by D, the pole part at x = 1 is zero, so Q ≡ 0, so λ vanishes on all cross terms. And λβ_0 = 0 too, by the same argument applied to σ itself. So λ = 0 on the image, and there are no ring functionals. ∎ (modulo C)

The repeated-factor direction (a ring functional exists when the adjugate has rank 2q − 1) is not needed for the family theorem.

**Net status.** Density window growth along families with squarefree R(y) is proved modulo Step C, the descent-equivariance check (§48), the boundary terms in 56.2, and the Salon citation. Step C is the only mathematically substantive gap.

## 59. gkc on Step C

Ideas generated and killed:
1. **Coset invariance.** λPσ is constant on v_0 + (y^P − 1)·Strings. Polarising gives λB(v, (y^P−1)u) = 0 and λPσ((y^P−1)u) = 0. Killed: this re-derives the periodicity λβ_{k+P} = λβ_k, which is already the definition of a ring functional. No new information.
2. **Fourier factorisation.** Periodic-in-k would mean λΦ_x F(x, y) is determined by the evaluations F(x, ζ), ζ^P = 1. These are rational in x, so there is no Thue–Morse issue. Killed for two reasons:
   - Φ_x does not commute with the infinite z-sums needed to pass from coefficients to evaluations. The identity Σ_k z^k λΦ(F_k) = λΦ_x(F(x, 1/z)) holds coefficientwise only, and multiplying by z^P − 1 just returns the periodicity again.
   - Even formally, F(x, ζ) has a pole at x = 1 whenever R(ζ) = 0, including at simple roots. That would predict ring functionals for squarefree R, contradicting the data. So the line class is not computed by pointwise evaluation in y, consistent with §53 Step 3.

Constraint, i.e. the precise form of Step C: let W be the finite-dimensional F2-span of the Cartier kernel of the compact-string sequences, which is Λ0/Λ1-stable, and let W_rat ⊂ W be its rational elements, also Λ-stable. Step C holds if the descent-invariant part splits Λ-stably as W_inv = (W_rat)_inv ⊕ W′ with ring functionals vanishing on W′. A Λ-stable complement exists when the Λ-action on W_inv/(W_rat)_inv shares no Jordan block with (W_rat)_inv. The natural sufficient condition is that the two parts have disjoint "Frobenius eigenvalue" sets. This is a finite-dimensional semilinear-algebra condition, checkable per circuit. Proving it in general needs an argument that rational and Thue–Morse-type invariant parts carry different Frobenius structure.

Status: Step C is reduced to a Λ-stable splitting in a finite-dimensional space. Not proved. Empirical support for the squarefree half: every squarefree-R circuit tested has no ring functionals (s7 D12 #2, s11 D20, s23 D12, s23 D16 #1).

## 60. The Λ-stable splitting of §59 is false (Thue–Morse); the replacement is local at x = 1

**Counterexample to the splitting.** Let T be the Thue–Morse series. Then Λ0 T = T and Λ1 T = T + 1/(1+x). The 2-kernel span is W = ⟨T, 1/(1+x)⟩, with rational part W_rat = ⟨1/(1+x)⟩ (Λ0 and Λ1 fix it). A Λ-stable complement would be ⟨T + c/(1+x)⟩. But Λ1(T + c/(1+x)) = T + (1+c)/(1+x) ≠ T + c/(1+x) for either value of c. So there is no stable complement: the non-rational invariant part mixes with exactly the x = 1 pole sector. The disjoint-Frobenius route is dead: every invertible map on a finite F2-space has finite order, so "eigenvalues" cannot separate the parts.

**What this teaches.** T is algebraic, with (1+x)³T² + (1+x)²T + x = 0 over F2. It is singular (ramified) at x = 1. So the non-rational part that mixes with the x = 1 sector is itself produced by a singularity at x = 1. Rational poles and Thue–Morse-type parts have one common source: non-regular behaviour of the algebraic function at the place x = 1.

**Replacement Step C′ (local criterion; conjecture).** Let G ∈ F2[[x]] be algebraic. Call G regular at x = 1 if every place of F2(x, G) over x = 1 is unramified and G is integral there. If G is regular at x = 1, the x = 1 sector of its Cartier class vanishes, for rational and non-rational parts alike. This sector consists of the descent-invariant classes detected by secular, period-2-power time behaviour, which is where ring functionals live (§53 Step 2).

**Why C′ suffices.** Step D (§58) actually proves more than "no pole". If R is squarefree, every branch y_i(x) of D(x, y) = 0 is unramified at x = 1, because R is separable, and every residue N/∂_y D is regular there. So CT_y F, and hence every F_k, is regular at x = 1 in the sense of C′. C′ then kills the x = 1 sector, so there are no ring functionals. No splitting is needed.

Test for C′ in principle: for G regular at x = 1, the Cartier operators should act nilpotently on the local quotient (regular germs at x = 1)/(polynomials). This is because in the local parameter u = 1 + x, Λ0 lowers the u-adic order of regular germs. Ramified or polar germs have negative or fractional u-order, and Λ preserves or permutes those. This is a local computation in F2[[u]] and looks tractable. Next: prove that Λ_r preserves the subring of germs regular at x = 1 and is topologically nilpotent on its maximal ideal modulo polynomials.

## 61. Step C dissolves: the class map acts on a 2D rational object; ring functionals are local terms at singular points on x = 1

Reading the actual descent (`wincert.py`, `QCA.D`): a state is the full Laurent-polynomial vector (B_n(y))_{n<r}, extended in time by Cayley–Hamilton. D_d keeps time indices d + 2i and even y-exponents, halving both. So descent is a two-dimensional Cartier operator acting on the bivariate generating function

  H(x, y) = Σ_n B_n(y) x^n = N(x, y)/D(x, y),  D = det(I − xM(y)) (up to the reversal convention),

which is **rational**, by Cayley–Hamilton in time. Since D(x, y)² = D(x², y²) over F2,

  Λ_{(a,b)}(N/D) = Λ_{(a,b)}(N·D)/D,

so descent acts on the finite-dimensional space {N/D : N in a bounded Newton box}. The class space V_inv is the invariant part of this action, i.e. the Cartier–Manin operator of the curve {D = 0} (§18).

Consequence: no non-rational (Thue–Morse-type) object ever enters. The §55–60 mixing problem was an artefact of extracting CT_y or [y^{−k}] before descending. Step C is vacuous in the correct formulation. The §60 Thue–Morse counterexample stands as a fact about 1D extractions, but it is irrelevant to Φ.

**Replacement statement (local-term conjecture).** Let C = {D = 0}, possibly singular, with normalisation C̃. The Cartier–Manin module on {N/D} decomposes, compatibly with Cartier, as (normalisation part) ⊕ ⊕_{singular points p} (local part at p). The local parts at p have dimension governed by the δ-invariant: this is the standard decomposition of H¹(O_C) for a singular curve, via Rosenlicht's generalized Jacobian. Ring functionals are exactly the functionals supported on local parts at singular points on the line x = 1 (time eigenvalue t = 1). Non-ring functionals see the normalisation part, whose k-dependence is not periodic.

**Why this matches everything.**
- A point (x, y) = (1, ζ) on C is singular iff D = ∂_x D = ∂_y D = 0 there. Since ∂_y D(1, ζ) = R′(ζ), squarefree R ⇒ C is smooth along x = 1 ⇒ no local parts there ⇒ no ring functionals. This is the squarefree half, now with a clean reason.
- Repeated root with 1-dim eigenspace (adj ≠ 0) versus 2-dim eigenspace (adj = 0) distinguishes the singularity types at (1, ζ): unibranch/cuspidal versus split branches. Only the former gives a unipotent (additive, α₂-type) local 2-torsion contribution. That matches §51–52 and the unipotent part U of §28.
- R ≡ 0 means C contains the whole line x = 1 as a component, the degenerate case of D12 #1.

Remaining to prove: (i) the Cartier-compatible local decomposition of {N/D}'s invariant part, which is standard algebraic geometry and should be citable (Serre, Groupes algébriques et corps de classes, Ch. IV–V, for generalized Jacobians); (ii) the identification "supported at x = 1 points ⟺ ring functional", via Prop. 56.2 and the periodicity of y-dependence ζ^k at those points.

## 62. Correction to §61: ramification of the x-projection, not singular points

The singular-point framing of §61 is wrong.

**Lemma 62.1 (adjugate versus the partial derivatives of D; proved).** Let D(x, y) = det(I − xM(y)) and A = adj(I − M(ζ)). Then at (1, ζ):
- ∂_x D = −tr(A·M(ζ));
- ∂_y D = R′(ζ) = −tr(A·M′(ζ)).

(Jacobi's formula.) Hence:
- If rank(I − M(ζ)) ≤ 2q − 2, then A = 0, so both partials vanish, and (1, ζ) is a **singular** point of C.
- If rank = 2q − 1 and R′(ζ) = 0, then A = v uᵀ with (I − M)v = 0 = uᵀ(I − M). So ∂_x D = −uᵀ M v = −uᵀ v, which can be nonzero. Then (1, ζ) is a **smooth** point of C with vertical tangent, i.e. a ramification point of the projection C → (x-line) over x = 1.

The empirical criterion (§51–52: repeated root with rank 2q − 1) therefore selects ramification points of the x-projection over x = 1. It does **not** select singular points: the rank ≤ 2q − 2 cases, which are singular, are exactly the ones that never give ring functionals. This agrees with §54's residue picture (pole of CT_y F at x = 1 iff R′(ζ) = 0 and adj ≠ 0), and contradicts §61.

So the generalized-Jacobian citation route of §61 is withdrawn. In particular, its claimed match "1-dim eigenspace ↔ cusp" was wrong. The right structural statement is:

**Conjecture 62.2.** Ring functionals ↔ ramification points of C → P¹_x over x = 1 (smooth, vertical tangent). Their number is bounded by the ramification of the x-projection over the single point x = 1, i.e. by the number of repeated roots of R with adj ≠ 0. That count is O(1) for typical circuits, and 0 for squarefree R.

What survives from §61: descent acts on the rational N/D, so there is no Thue–Morse mixing and Step C is vacuous. What remains: show that the Cartier-invariant part of {N/D} has its "x = 1-periodic" part supported exactly on the ramification points over x = 1. This is a residue statement: the trace/pushforward of N/D along C → P¹_x has a pole at x = 1 only from ramified points (§54), combined with Lemma 55.1 for the resulting rational functions of x. The pushforward is now genuinely rational, so Lemma 55.1 applies directly.

## 63. Data refute §62: ring points are singular, corank-1 points of C

I computed ∂_x D(1, ζ) = (cp_1 + cp_3)(ζ) for every factor of R on all 13 circuits (the `jordan.py` variant). Every factor that qualifies for a ring functional (repeated, rank(I + M(ζ)) = 2q − 1) has **∂_x D = 0** at the point:
- s7 D16 #1: (y+1)², (y²+y+1)³;
- s7 D20 #2: (y+1)⁶;
- s11 D16: (y+1)⁴;
- s11 D20 #2: (y+1)¹⁰;
- s23 D16 #2: (y²+y+1)²;
- s23 D20: (y+1)⁴.

So these are **singular** points of C, not smooth ramification points. §62's identification is wrong.

The reason: for self-reciprocal f, M(ζ) preserves the symplectic pairing at the point. So the left kernel vector is u = Jv, and ∂_x D ∝ uᵀv = ω(v, v) = 0 because ω is alternating. A repeated root (∂_y D = 0) then forces a singular point.

**Corrected picture.** At a singular point (1, ζ) of C:
- **corank(I − M(ζ)) = 1** (adj ≠ 0, rank 1): the Schur complement reduces D locally to a single function g(x, y), up to a unit. The singularity is curvilinear (planar, embedding dimension 2), e.g. a cusp or A_k-type point. These points **give ring functionals** (8/8 in the data).
- **corank ≥ 2** (adj = 0): D is locally the determinant of a ≥ 2 × 2 block. The point has multiplicity ≥ 2 with split tangent structure. These **give none** (5/5 in the data: s7 D16 #2, s7 D20 #1, s23 D16 #2's (y+1)⁶, and so on).

This restores §61's "unibranch/curvilinear versus split" distinction, which §62 wrongly withdrew. It also fits the unipotent (additive) part U of §28: curvilinear singularities contribute additive (G_a-type) local factors to the generalized Jacobian, while split, multi-branch ones contribute multiplicative factors.

The squarefree half is unaffected. Squarefree R means ∂_y D ≠ 0 at every point on x = 1, so C is smooth there. There are then no singular points on x = 1, and no ring functionals.

Status: the empirical rule is now stated geometrically as "ring functionals ↔ corank-1 singular points of the spectral curve on t = 1". The proof route of §61 via generalized Jacobians is back on the table, but with an open question: in characteristic 2, do additive local factors give Cartier-invariant (D0 = id) classes? The data (depth-1 invariant functionals, §30) say yes.

## 64. Local Cartier computations in characteristic 2: ring points should be nodes, not cusps

**Lemma 64.1 (cusp; proved).** Let O = F2[[t², t³]] ⊂ Õ = F2[[t]], the cusp y² = x³, with δ = 1. Frobenius sends t ↦ t² ∈ O, so it is zero on Õ/O. Dually, the Rosenlicht differential t^{−2}dt satisfies C(t^{−2}dt) = 0, since C(t^n dt) = 0 for even n. So the Cartier operator is nilpotent on the cusp's local part. A cusp contributes **nothing** to the descent-invariant space.

**Lemma 64.2 (split node; proved).** Let O = {(f, g) ∈ F2[[t]] × F2[[s]] : f(0) = g(0)}, with δ = 1. Then Õ/O ≅ F2, the difference of the constant terms. Frobenius acts there as the identity (c ↦ c² = c), so the local part is **invariant, with D0 = id**. This matches the depth-1, descent-fixed functionals of §30. For a node whose branches are conjugate over F_{2^d}, Frobenius permutes, giving period d. That is consistent with periods ord(ζ) times a power of 2.

**Lemma 64.3 (adjoint condition; sketch).** Every state numerator is built from adj(I − xM(y)) (§39). If adj vanishes at p (corank ≥ 2), every numerator lies in the maximal ideal at p. For a double point this is the conductor, so the forms N/D are regular on the normalisation near p. Their classes then lie in the normalisation part, and p contributes no local term. If adj ≠ 0 at p (corank 1), the numerators span the local δ-part.

Together:

  ring functionals ↔ singular points p of C on t = 1 that are **nodes** (multiplicative local factor), at which corank(I − M) = 1.

Cusps (additive) are killed by Lemma 64.1. Corank-≥2 points are invisible by Lemma 64.3. §63's guess "corank-1 ⇒ curvilinear/cusp-like" should be replaced by "corank-1 ⇒ the δ-part is visible", plus "node ⇒ invariant".

Prediction to test: at every ring point found so far (8 factors), the tangent cone of D at (1, ζ) is two distinct lines (a node). Check the quadratic part of D(1+a, ζ+b) for nondegeneracy over F_{2^d}.

Bound for families: p_ring ≤ #(node orbits on t = 1 with corank 1). Each contributes 1 per Frobenius orbit, which fits p_ring ≤ 2 in the data. Squarefree R means no singular points on t = 1, so p_ring = 0.

## 65. Node prediction fails; ring points have a double-line tangent cone

I computed the ab-coefficient of D(1+a, ζ+b), which in characteristic 2 is the mixed partial ∂_x∂_y D(1, ζ). It is nonzero iff the tangent cone is two distinct lines, an ordinary node. At the 7 ring-producing (repeated, corank-1) factors:

| circuit | factor | ab ≠ 0 (node)? |
|---|---|---|
| s7 D16 #1 | (y+1)², (y²+y+1)³ | no, no |
| s7 D20 #2 | (y+1)⁶ | no |
| s11 D16 | (y+1)⁴ | no |
| s11 D20 #2 | (y+1)¹⁰ | no |
| s23 D16 #2 | (y²+y+1)² | **yes** |
| s23 D20 | (y+1)⁴ | no |

The ordinary-node prediction of §64 holds at 1 of 7. At the other 6 the quadratic part is αa² + γb² = (√α a + √γ b)², a double line. That makes them tacnode-type (two branches tangent, A_{2k+1}) or cusp-type (one branch, A_{2k}).

Combined with Lemma 64.1 (cusps are Cartier-nilpotent, so they contribute nothing invariant) and the data (these points do give invariant functionals), the consistent reading is that ring points are **multi-branch** singularities on t = 1: ordinary nodes or tacnodes, with multiplicative local factors. A plausible reason for the tangency: the involution ι : (y, t) ↦ (1/y, 1/t) fixes points (1, ζ) with ζ self-reciprocal and swaps the two branches there, which forces even contact.

To test: compute the number of Puiseux branches of D at (1, ζ) for these 7 points. The prediction is 2 branches each, exchanged by ι. If so, the classification is: ring functional ↔ ι-symmetric two-branch singular point of the spectral curve on t = 1 with corank(I − M) = 1. Its local multiplicative factor has Frobenius acting by a permutation (Lemma 64.2), which explains D0 = id and depth 1.

## 66. Branch count attempt: inconclusive (tool not reliable)

`branch.py` expands D(1+a, 1+b) to total degree 14 and runs an iterated Newton polygon. Results are **not trustworthy** and are not used. It reports "branches" at points that are not on the curve (local g has a constant term), and most ζ = 1 cases end in an unresolved square edge. In characteristic 2, square edge polynomials need Artin–Schreier-type substitutions, u ↦ u + c v^k, iterated with care, and my implementation does not handle them correctly. The proper tool is a characteristic-2 Puiseux / Hamburger–Noether expansion, e.g. Singular's `hnexpansion`, which is not installed.

**Honest status of the squarefree half.** It is **not** proved. It rests on the unproved claim that every ring functional comes from a local term at a singular point of C on t = 1 (§61–65). That in turn needs the Cartier-compatible decomposition of the invariant part of {N/D} into normalisation and local parts. What is proved:
- Lemmas 64.1 and 64.2 (local Cartier at a cusp and at a split node);
- Lemma 62.1 (Jacobi formulas);
- squarefree R ⟹ C smooth along t = 1.

The local-to-global decomposition is the missing theorem.

## 67. The strong-version gap, measured: squarefree circuits behave like random quadratic maps

The strong version (C8) asks: for every W, an explicit TI circuit with window ≥ W. That needs **deterministic** zero-freeness of the quadratic class map on all strings of width < W. This is (Q2). The density results of §26–66 do not give it.

Data (`zc.py`, exact enumeration). For each circuit and width W, the count of nonzero width-W strings with Pσ(v) = 0, compared with the random-quadratic-map prediction 2^{4W − m}:

| circuit | R(y) | m | W = 2 (255) | W = 3 (4095) | W = 4 (65535) |
|---|---|---|---|---|---|
| s7 D12 #1 | ≡ 0 (degenerate) | 4 | 39 (pred 16) | 479 (pred 256) | 7295 (pred 4096) |
| s7 D12 #2 | squarefree | 14 | 0 | 0 | 3 (pred 4) |
| s23 D12 | squarefree | 9 | 1 (pred 0.5) | 8 (pred 8) | 134 (pred 128) |
| s23 D16 #1 | squarefree | 16 | 0 | 0 | 0 (pred 1) |

- Squarefree-R circuits match the random model at every width tested. The degenerate circuit has about 1.8× the random count; its ring functionals bias the map.
- So the window of a squarefree circuit is ≈ the first-zero threshold of a random quadratic map: W ≈ m/(2q) = m/4. For example, s23 D16 #1 is zero-free up to W = 4.

Two routes to C8:

**Route 1 (probabilistic existence).** Suppose that, over the random-circuit ensemble at depth R, Pr(Pσ(v) ∈ {0, z}) ≤ C·2^{−m(R)} for every fixed nonzero v of width ≤ W. Then E[#chains of width ≤ W] ≤ C·2^{4W − m}, and some circuit of depth R has window ≥ (m − O(1))/4. Certify it exactly afterwards. The obstruction: per-string marginal bounds were killed in §13 (chains are circuit-level). This route needs marginals averaged over the circuit ensemble, not over strings.

**Route 2 (algebraic construction; new).** Build circuits whose class map is a known algebraic code. Choose M so that the spectral curve, and hence V_inv and the Prym part (§20), carries an explicit F_{2^d}-structure. The aim is to make λ·Pσ(v) a trace form Tr(α·v(ζ)·v(ζ^{−1})) or similar. Then zero-freeness up to width W becomes a BCH/Hartmann–Tzeng-type minimum-distance bound for a cyclic code, which is provable. Candidates: circuits whose R(y) or spectral curve is a single irreducible factor of known order (as in the order-257 and order-127 examples in §52), where the field structure is forced. This is the one route that could give "every W" with a proof rather than a heuristic.

Next: for one circuit with irreducible high-order factor structure (e.g. s7 D20 #1, with R = (y+1)⁴·(irreducible deg 16, order 257)), test whether Pσ restricted to strings is a trace-type form over F_{2^16}.

## 68. Route 2, first step: the class map factors through autocorrelation; a linear certificate

The trace-form idea of §67 needs a y-action on classes, but Y = id (§57). So no cyclic-code structure in y survives in the class. What Y = id does give is the following.

**Proposition 68.1 (autocorrelation form; proved).** Write a width-W string as v = Σ_a T^a v_a with one-cell pieces v_a ∈ F2^{2q}. Then

  Pσ(v) = Σ_i (Σ_a v_{a,i}) σ0(e_i) + Σ_{i<j} (Σ_a v_{a,i}v_{a,j}) β_0(e_i, e_j) + Σ_{k≥1} Σ_{i,j} (Σ_a v_{a,i}v_{a+k,j}) β_k(e_i, e_j).

This follows from polarisation and translation invariance, Pσ(T^a s) = σ0(s) and B(T^a s, T^b t) = β_{b−a}(s, t). So the class depends on v only through its (matrix) autocorrelations A_k(v)_{ij} = Σ_a v_{a,i}v_{a+k,j}.

**Theorem 68.2 (linear certificate; proved).** Suppose the 1 + 2q + q(2q−1) + 4q²(W−1) vectors

  {z} ∪ {σ0(e_i)} ∪ {β_0(e_i, e_j)}_{i<j} ∪ {β_k(e_i, e_j)}_{1≤k<W}

are F2-linearly independent in V_inv. Then no nonzero string of width ≤ W is a chain.
*Proof.* If Pσ(v) ∈ {0, z}, independence forces every autocorrelation coefficient to vanish. For v of exact width w ≥ 2, the top coefficient A_{w−1}(v)_{ij} = v_{0,i}v_{w−1,j} is nonzero for some i, j. For w = 1, the linear coefficient Σ_a v_{a,i} = v_{0,i} is nonzero for some i. ∎

Merit: deterministic and linear. It replaces the 2^{4W} enumeration by one rank computation, and reduces C8 to rank growth along a family.

Weakness (measured with `indep.py`, without z): it needs m ≥ 11 + 16(W−1) for q = 2.

| circuit | m | certified W | true window |
|---|---|---|---|
| s7 D12 #2 | 14 | 1 | ≥ 3 |
| s7 D16 #1 | 16 | 1 | — |
| s23 D16 #1 | 16 | 1 | ≥ 4 |
| m < 11 cases | — | 0 | — |

The independence held as far as dimension allows in every case tested, but the constant 1/16 is far below the true slope ≈ 1/4. The loss comes from treating all 4q² gap-k coefficients as independent unknowns, when only the top-gap block needs separating.

Refinement to try next (top-gap separation): v has exact width w, and the only gap-(w−1) term is β_{w−1}(v_0, v_{w−1}). So Pσ(v) ∉ {0, z} if two conditions hold:
- (a) β_{w−1}(s, t) ∉ span(lower-gap vectors, z) for all nonzero one-cell s, t. This is a condition on 15 × 15 pairs, not on full independence.
- (b) Width-1 strings are not chains.

Condition (a) needs only that the bilinear map β_{w−1} avoids a subspace of codimension ≥ 1. That should hold up to w ≈ m/(effective rank of β blocks), and is potentially much closer to m/4.

## 69. Top-gap separation fails at w = 2; linear certificates are capped

Script: `topgap.py`. It checks (b) width-1 strings: Pσ(s) ≠ 0 for all 15 nonzero s. It then checks (a) at w = 2: β_1(s, t) ∉ span(σ0(e_i), β_0(e_i, e_j)) for all 15 × 15 pairs (s, t).

Result: (b) holds on every circuit with m ≥ 9. (a) fails at w = 2 on every circuit (m = 9, 14, 16), even though the true windows are ≥ 3–4.

Reason: the lower span already has dimension ≈ 10 inside an m ≈ 14–16 space, and the 225 values β_1(s, t) are spread like random vectors. About 225·2^{−(m−10)} of them land in the span. A single hit kills separation, and hits are expected for m − 10 ≲ 8.

Conclusion (constraint): any certificate that forbids zeros by forbidding membership in a subspace pays for the number of pairs. It is capped at roughly W ≲ (m − log2(#pairs·W))/(4q²). True zero-freeness up to W ≈ m/4 relies on the quadratic map's zeros being individually rare, not on any linear separation. Route 2 in linear form cannot reach the truth. The y-field form is excluded by Y = id (§68).

Status of the strong version (C8):
- Every certified window comes from the exact enumeration (2^{4W} strings), which is feasible up to W ≈ 5–6.
- The data say squarefree circuits behave as random quadratic maps (§67), so windows ≈ m/4 grow with depth.
- No proof route reaches that: the probabilistic marginal bound is blocked (§13), linear certificates are capped (§68–69), and the trace form is blocked (Y = id).

Remaining untried: a field structure coming from the descent operator's semisimple part (§28: F_{2^d} pairs), which does act on classes.

## 70. New idea: ring functionals are norm forms, so repeated large-degree factors give linear-code windows

**Observation (`normtest.py`, `normtest2.py`; circuit s23 D16 #2, which has R ∋ (y²+y+1)² with corank 1 and a period-3 ring functional λ):**
1. λPσ(v) is unchanged under v ↦ v + (y²+y+1)·y^s·e_i in 40/40 random trials. So λ depends on v only through v mod f, i.e. through the Fourier value v(ζ) ∈ F_4^{2q} at ζ = root of y²+y+1. This is stronger than Prop. 56.2's dependence on v mod (y^P − 1).
2. The zero set {v : λPσ(v) = 0} is closed under addition (60/60 random pairs). Its density is ≈ 0.29, compared with a predicted 1/4.

**Mechanism (derivation).** At a corank-1 eigenvalue-1 Jordan pair over ζ (§53, Step 2), the secular amplitude is ω(w, (M−1)w). The pairing joins the Fourier modes ζ and ζ^{−1}. For self-reciprocal f, ζ^{−1} = ζ̄ is the Galois conjugate over F_{2^{d/2}}. So the amplitude is a Hermitian form, and on the 1-dimensional Jordan coordinate x = ℓ(v(ζ)) it is c·x·x̄ = c·N(x), with N : F_{2^d} → F_{2^{d/2}} the norm. Its F2-components are Tr(c_i N(x)). They all vanish iff N(x) = 0 iff x = 0. So:

> **the common zero set of the ring functionals at f is the F2-linear code C_f = {v : ℓ(v(ζ)) = 0}, with d F2-checks.**

This matches observations 1 and 2.

**Consequence: a deterministic window certificate that is linear and exact.**
- If no nonzero string of width ≤ W lies in C_f, then no string of width ≤ W has Pσ(v) = 0.
- C_f has d checks on 2qW bits, so generically it has no codewords of width ≤ W as long as 2qW ≤ d.
- This gives window ≈ deg(f)/(2q) from a single repeated factor. The proof is a rank computation, and for structured ℓ it is an explicit minimum-distance bound.

**This reverses the role of ring functionals.** They hurt the density statement (§34), but they are exactly what certifies deterministic windows. C8 reduces to a design problem:

> construct TI Clifford circuits whose R(y) = det(I + M(y)) has a repeated self-reciprocal irreducible factor f of degree d → ∞, with corank(I − M(ζ)) = 1, and with C_f free of short codewords.

Candidate construction: couple two copies of a circuit with R ∋ f into a symplectic Jordan block, M_c = [[M, C], [0, M^{−T}-type]] with coupling C, so that f becomes repeated with corank 1. A direct sum M ⊕ M would give corank 2 (adj = 0, no functional, §63), so the coupling is essential.

Open points:
- (i) **The z-coset.** Chains are Pσ ∈ {0, z}, and §44 found a ring functional with λ(z) = 1. The certificate excludes Pσ = 0 only. Excluding Pσ = z needs either ring functionals with λ(z) = 0 spanning enough (true if d/2 − 1 ≥ 1 trace components avoid z, but that leaves the "norm sphere" N(x) = n0), or a second factor.
- (ii) Prove the norm-form identity in general, beyond the d = 2 data.
- (iii) Realise the coupled construction symplectically and locally, with zero drift.

## 71. First construction attempt (CSS-coupled copies): repeated factor achieved, but no f-ring functionals

**Construction (`couple.py`).** Base M1 = s7 D20 #1, with R1 = (y+1)⁴·f16, where f16 is self-reciprocal of order 257. On q = 4 qubits per cell, with x-coordinates = copy A and z-coordinates = copy B, take

  M = [[M1, M1·S], [0, (M1^{−1})^*]],  S = S^* symmetric,

which is symplectic for the standard form. We have (M1^{−1})^* = J M1 J. Then R = R1·R1^* ∋ f16², and corank(I + M(ζ)) = 1 at the roots of f16, for S = E00, E00 + E11, or (y + 1/y)E00. So the §70 hypotheses (repeated self-reciprocal factor, corank 1) are met.

**Test (`fring.py`, S = E00).** I computed all f-differences Pσ(f·e_i), Pσ(T^c e_j + f·e_i) + Pσ(T^c e_j) + Pσ(f·e_i) for c ∈ [−3, 19], i, j < 8. A functional seeing v only through v mod f must kill all of them. Result: dim U = dim V = 18, so **no f-ring functional exists**. The image dimension, m = 18, also equals that of the base circuit. The coupling added no new classes. A separate pstar run (K = 22) finds only one period-8 functional, from the (y+1)-part.

**Why (diagnosis).** The secular lemma (§53, Step 2) needs a Jordan pair with ω(w, u) ≠ 0. In the CSS-coupled form, the Jordan chain at ζ couples copy A (x-sector) to copy B (z-sector) through C, which gives a nonzero chain. But the eigenvector u lies in copy A's x-sector, and the generalised vector w is built from copy B. Their symplectic pairing is the A–B pairing evaluated at (ζ, ζ^{−1}), which pairs the f-block with the f^*-block of the other copy. For self-reciprocal f this vanishes by the block structure (the S-term is symmetric, hence isotropic). So corank 1 plus a repeated factor is **not sufficient**. The secular coefficient ω(w, (M−1)w) must also be nonzero.

Refined design condition: a repeated self-reciprocal f, corank 1, **and** the induced Hermitian form c·N(x) at ζ nonzero (c ≠ 0). In the data circuits (s23 D16 #2 etc.), c ≠ 0 arose naturally. A construction must enforce it. Next idea: couple through the symplectic pairing itself, i.e. a non-CSS coupling C whose S is not isotropic at ζ (for example S with S(ζ) of rank 1 and a nonzero Hermitian value), or deform a single circuit until two of its f-roots collide.

## 72. Secular-coefficient test: §71's diagnosis is wrong; the mechanism is not understood

Script: `secc.py`. At a root ζ of f, take the invariant Hermitian form h(x, x′) = x̄ᵀJx′, where x̄ is Frobenius^{d/2}. This form is M(ζ)-invariant because M^*JM = J. Let u span ker(I + M(ζ)), and solve (M − 1)w = u for the Jordan partner w.

| circuit / factor | ring functional at f? | Jordan chain? | h(w, u) |
|---|---|---|---|
| coupled (§71), f16² | **no** | yes | **≠ 0** |
| base s7 D20 #1, f16 simple | no | no | — |
| s7 D16 #1, (y²+y+1)³ | **yes** | yes | **= 0** |
| s23 D16 #2, (y²+y+1)² | **yes** | yes | **= 0** |
| s7 D20 #2, (y²+y+1)⁶ (its ring functional comes from y+1) | no | no | — |
| s7 D12 #2, y²+y+1 simple | no | no | — |

This is the opposite of §71's diagnosis. The circuits that have ring functionals at f have h(w, u) = 0. The coupled circuit has h(w, u) ≠ 0 and no ring functional.

The naive secular term for v = a·w + b·u is h(v, M^n v) ∋ n·N(a)·h(w, u). So that term is not what produces ring functionals. The §53/§70 derivation via "secular parity at a Jordan pair" is therefore not the correct mechanism. The empirical facts of §70 still stand, on one circuit with d = 2:
- λ depends only on v mod f;
- its zero set is linear.

Caveats on the derivation:
- h(u, u) = 0 automatically on a Jordan chain.
- The F2-valued commutation is a Galois trace of the Hermitian expression, so the relevant coefficient may be h(w, u) + conj(h(w, u)), or a higher Jordan term. I have not pinned this down.

**Risk to the §70 plan.** Every ring functional observed so far sits at f = y + 1 or y² + y + 1, i.e. at roots of order 1 or 3. The observed periods are 1, 2, 3, 6, 8. No ring functional has been seen at a factor of degree ≥ 3. If ring functionals only arise at roots of small order, the norm-form certificate gives windows bounded by deg f/(2q) ≤ 1, and §70 cannot reach "every W".

Next, decisive and cheap: run fring-style tests (§71) on random circuits that have a repeated self-reciprocal factor of degree ≥ 4 with corank 1, and check whether any f-ring functional appears. If none do across many circuits, §70 is dead and C8 needs yet another idea.

## 73. Decisive test: no ring functionals at factors of degree ≥ 4. The §70 route to C8 is dead

**Search (`search.py`).** 400 random circuits (depths 12–24, seed 101) gave 23 candidates with a repeated self-reciprocal factor of degree ≥ 3 and corank 1:
- y⁴+y³+y²+y+1 (order 5), many instances;
- y⁶+y³+1 (order 9), 3 instances;
- y¹⁰+y⁹+y⁵+y+1, 1 instance.

**Detector (`fring2.py`).** A ring functional at f exists iff the f-differences fail to span the class space (§71). Validated on s23 D16 #2 with f = y²+y+1, where it finds exactly 1 functional, as known.

**Result.** 0 f-ring functionals in all 7 candidates tested:

| trial | depth | f | multiplicity |
|---|---|---|---|
| 3 | 16 | y⁶+y³+1 | 2 |
| 17 | 20 | y⁶+y³+1 | 2 |
| 353 | 24 | y⁶+y³+1 | 2 |
| 4 | 16 | order-5 quartic | 2 |
| 52 | 24 | order-5 quartic | 2 |
| 266 | 24 | order-5 quartic | 3 |
| 124 | 24 | degree 10 | 2 |

Together with all earlier data, ring functionals have only ever appeared at ζ of order 1 or 3, i.e. ζ ∈ F_4. A plausible structural reason, untested: the on-site Pauli group of one qubit is F_4-like (F2² with the symplectic form), so Fourier modes in F_4 can resonate with the local structure, while higher-degree fields cannot.

Consequences:
- The norm-form certificate (§70) gives windows ≤ deg f/(2q) ≤ 2/4. It cannot reach "every W". §70 is dead as a route to C8.
- Conjecture 52.1 is also wrong beyond F_4: repeated plus corank 1 is not sufficient for degree ≥ 3. That is good news for the density statement, since ring functionals are even rarer than thought: p_ring is bounded by the (y+1)- and (y²+y+1)-parts alone. This makes p_ring = O(1) much more plausible, because the number of F_4-points is bounded.

**New conjecture 73.1.** Ring functionals occur only at f ∈ {y+1, y²+y+1}, so p_ring ≤ q·(2 + 2·1) = O(q) uniformly. If true, this settles (U2) of §48, i.e. density window growth for every family, via the §34 Kronecker machinery.

Status of C8 (every W, deterministic): open. The routes killed are the probabilistic marginal bound, linear certificates, the y-trace form, and norm-form certificates.

## 74. Toward Conjecture 73.1: a candidate mechanism ("ι acts as a single Frobenius step")

For a self-reciprocal irreducible f of degree d with root ζ, the reciprocity involution ι : ζ ↦ ζ^{−1} acts on the Frobenius orbit {ζ^{2^k}} as a power of Frobenius:
- ζ^{−1} = ζ^{2^{d/2}} for d even;
- ζ^{−1} = ζ for f = y + 1.

The symplectic pairing couples Fourier modes ζ and ζ^{−1} (§20, §70). Descent couples ζ with ζ² (space Cartier with time decimation, (x, y) ↦ (x², y²)). These two couplings coincide exactly when ζ^{−1} ∈ {ζ, ζ²}, i.e. ζ³ = 1, i.e. **f ∈ {y + 1, y² + y + 1}**.

Candidate mechanism: a descent-fixed functional (λ∘D0 = λ, depth 1, as observed for every degenerate functional in §30) supported on one orbit needs the pairing and the descent to act compatibly on a single pair of modes, so that the quadratic form x(ζ)·x(ζ^{−1}) is mapped to itself, not to x(ζ²)·x(ζ^{−2}) on a different pair. That compatibility holds iff ι equals Frobenius on the orbit. For larger orbits, descent carries the pair (ζ, ζ^{−1}) to a different pair. Any invariant combination then spreads over the whole orbit and acquires D0-period d/2 > 1. Such classes would not be depth-1 fixed.

Consistency with the data:

| f | ζ^{−1} | ring functional? |
|---|---|---|
| order 1 or 3 | equals ζ or ζ² | yes, wherever repeated with corank 1 and the eigenspace condition |
| order 5 (d = 4) | ζ⁴ = Frob² | none (4 circuits) |
| order 9 (d = 6) | ζ⁸ = Frob³ | none (3 circuits) |
| degree 10 | Frob⁵ | none (1 circuit) |

What a proof needs: show that, for a ring functional λ on the f-block, λ∘D0 = λ forces ι = Frob on the orbit. It does not seem to suffice that λ∘D0^k = λ for some k, because the D0-periodic classes on larger orbits exist in V_inv (the field part, §28) but are not ring functionals per §73. So the step to make precise is why ring functionals must be exactly D0-fixed rather than D0-periodic. A plausible route: ring functionals have bounded rank, hence factor through the ring Z/P (Prop. 42.1). On the ring, descent acts by y ↦ y² on Z/P, and compatibility with the ring wrap at every multiple of P forces the fixed version.

Status: mechanism proposed and consistent with all 20 circuits examined; not derived.

## 75. Toward a proof of 73.1: what descent does to an f-block form (partial)

**Step 1 (invariant forms on an f-block; proved).** Let ζ be a root of a self-reciprocal f of degree d, and x = v(ζ) ∈ F_{2^d}^{2q}. Translation acts on x as multiplication by ζ. An F2-bilinear form b on F_{2^d} with b(ζx, ζx′) = b(x, x′) has the form Tr(c·x·σ(x′)) for an automorphism σ with ζσ(ζ) = 1. Since ζ generates the field, σ = ι. So every translation-invariant form on the block is Hermitian, Tr(c·xᵀA·ι(x)). Such forms exist for **every** self-reciprocal f, so translation invariance alone does not single out F_4.

**Step 2 (descent needs first-order data; proved).** The state B_n(y) = v^*(y)JM(y)^n v(y) depends on v mod f·f^* = f² (self-reciprocal f). Write B = B0(y²) + yB1(y²). In characteristic 2, B′(y) = B1(y²). So

  (Λ0 B)(ζ²) = B0(ζ²) = B(ζ) + ζ·B′(ζ).

The space-Cartier part of descent sends value-plus-derivative data at ζ to a value at ζ². The derivative B′(ζ) contains x′ = v′(ζ) through the terms ζ^{−2}ι(x′)ᵀJMⁿx and ι(x)ᵀJMⁿx′. That is information about v mod f², not mod f.

**Step 3 (the constraint; to compute).** A ring functional depends only on v mod f (§70, observation 1). If it is D0-fixed (§30), then after one descent the x′-terms must cancel in the trace:

  Tr(c·ζ·[ι(x)ᵀJMⁿx′ + ζ^{−2}ι(x′)ᵀJMⁿx]) ≡ 0  for all x, x′.

Using Tr(a) = Tr(ι(a)) and Mⁿ ∈ U(h) (the M-invariance of the Hermitian form h), the two terms pair up. Their cancellation is an identity of the form c·ζ = ι(c·ζ^{−1})·(unit determined by Mⁿ). Expected outcome: the cancellation forces ζ² = ι(ζ) = ζ^{−1}, i.e. ζ³ = 1, matching 73.1. Doing this carefully, with the time-decimation half of D0 included, is the remaining computation. It is a finite identity in F_{2^d}.

If Step 3 goes through as expected, 73.1 follows, together with p_ring = O(q) and density window growth for every family (via §34).

## 76. The cancellation identity, computed: no F_4 condition appears at first order

**Setup.** A functional factoring through v mod f has the form λ(B) = Σ_n Tr(γ_n B_n(ζ)), with γ_n ∈ F_{2^d}. Here B_n(ζ) = ι(x)ᵀJM(ζ)ⁿx and x = v(ζ). Descent: (D0B)_i = Λ0(B_{2i}). For η = ζ^{1/2}, also a root of f:

  (Λ0 g)(ζ) = g(η) + η·g′(η).

**x′-terms.** Put x = v(η) and x′ = v′(η); these are independent as v ranges over strings mod f². With N_i = M(η)^{2i},

  η·B′_{2i}(η) ∋ η^{−1}·ι(x′)ᵀJN_i x + η·ι(x)ᵀJN_i x′,

using (v^*)′(y) = y^{−2}v′(1/y)^T in characteristic 2.

Now apply Tr(a) = Tr(ι(a)), the pointwise symplectic identity ι(N)ᵀJN = J (from N^*JN = J), and symmetry of J in characteristic 2. The first term becomes Tr(ι(γ_i)·η·ι(x)ᵀJN_i^{−1}x′). Requiring all x′-terms of λ∘D0 to vanish gives, as an F_{2^d}-matrix identity (by nondegeneracy of the trace pairing):

  **Σ_i [γ_i·M(η)^{2i} + ι(γ_i)·M(η)^{−2i}] = 0.**  (★)

**What (★) does and does not give.**
- (★) is solvable for **every** self-reciprocal f. For example, take γ_0 ∈ F_{2^{d/2}} (ι-fixed) and all other γ_i = 0. But then λ = Tr_{F_{2^d}}(γ_0·B_0(ζ)), and B_0(ζ) ∈ F_{2^{d/2}}, so λ = Tr_{d}(…) = 2·Tr_{d/2}(…) = 0. That solution is trivial.
- So the F_4 restriction, if real, must come from combining (★) with **nontriviality** of λ on V_inv and with the time-decimation structure: only even times 2i enter (★), while λ involves all n. It does not come from the derivative cancellation alone. My §75 expectation that "cancellation forces ζ³ = 1" is **not** borne out at this order.

Next, to settle it: parametrise the nontrivial solutions of (★) together with λ∘D0 = λ on the value parts (γ_{2i}^{(after)} = γ_i², via Frobenius, since B(η)² = B(ζ)). Then compute, for f of order 3, 5 and 9, the dimension of the solution space modulo trivial functionals. This is a finite linear-algebra computation over F_{2^d} for each test circuit. A prediction of dimension 0 for orders 5 and 9 and > 0 for order 3 would confirm 73.1 with a mechanism.

## 77. An exact local criterion for f-ring functionals; Conjecture 73.1 refuted

**Local criterion (`local.py`).** A functional λ(B) = Σ_{n<r} Tr(γ_n B_n(ζ)), depending on v only mod f, is descent-fixed iff two conditions hold:
- (★) Σ_i [γ_i M(η)^{2i} + ι(γ_i) M(η)^{−2i}] = 0 (§76);
- the value identity Σ_i Tr(γ_i[ι(x)ᵀJM^{2i}x + η·ι(x)ᵀJ(M^{2i})′x]) = Σ_n Tr(γ_n^{1/2} ι(x)ᵀJMⁿx) holds for all x ∈ F_{2^d}^{2q}, with every matrix evaluated at η = ζ^{1/2}.

Both conditions are F2-linear in γ. "Nontrivial" means the induced quadratic form on x is nonzero. The test is a small linear-algebra computation over F_{2^d}; no class computation is needed.

**Validation against the class-level detector (fring/fring2, §71–73):**

| circuit, f | local nontrivial | fring f-ring functionals |
|---|---|---|
| s23 D16 #2, y²+y+1 | 1 | 1 ✓ |
| s7 D12 #2, y²+y+1 simple | 0 | 0 ✓ |
| s101 trial 3 / 17 / 353, y⁶+y³+1 | 0 / 0 / 0 | 0 / 0 / 0 ✓ |
| s101 trials 4, 52, 266, order-5 quartic | 0 | 0 ✓ |
| s101 trial 124, degree 10 | 0 | 0 ✓ |
| s101 trials 65, 67, 112, 145, 155, order-5 quartic | 0 | not run |
| **s101 trial 79, order-5 quartic** | **1** | **2** (predicted ≥ 1; confirmed) |

One mismatch: s7 D16 #1 gives local 0 at y²+y+1, yet it has period-6 ring functionals. These probably live on the (y+1)-block or need mod-f³ data, since its multiplicity is 3; the local model is mod f only. Trial 79 shows local rank 1 against 2 class-level functionals, so the local count is a lower bound or differs by a Frobenius-orbit factor.

**Consequences.**
- **Conjecture 73.1 is false.** Trial 79 has 2 ring functionals at the order-5 factor y⁴+y³+y²+y+1, a degree-4 field. The F_4 mechanism of §74 is dead.
- **The §70 route to C8 is revived in principle.** Ring functionals at larger fields exist. The question is now whether they occur at degree d → ∞, which would give norm-form windows ≈ d/(2q). The local criterion makes this a cheap search, and potentially a design problem: choose M so that (★) and the value identity have nontrivial solutions at a chosen large f.
- **For density.** p_ring is now computable exactly and cheaply per factor. Whether it is O(1) along families is open again.

Next: use the local criterion to scan many circuits for nontrivial solutions at degree ≥ 6. Then try to reverse-engineer the condition on (M(η), M′(η)) that makes the value identity solvable.

## 78. Local scan: ring functionals only seen at d ≤ 4, consistent with ≈ 2^{−d/2} rarity

Script: `lscan.py`. Seed 202, 94 circuits (depths 12–28; the run was time-limited). I applied the local criterion to every self-reciprocal factor of degree 4–12, of any multiplicity.

| degree d | multiplicity 1: count / with local ring functional | multiplicity ≥ 2 |
|---|---|---|
| 4 | 18 / 1 | 5 / 2 |
| 6 | 7 / 0 | — |
| 8 | 9 / 0 | — |
| 10 | 7 / 0 | — |
| 12 | 7 / 0 | — |

- A hit at a **simple** factor appears (trial 10: d = 4, mult 1). Repetition is apparently not necessary for the local criterion, unlike the y²+y+1 case of §52. This still needs class-level confirmation.
- No hits at d ≥ 6 (0/30). That is consistent with a heuristic rarity Pr ≈ 2^{−d/2}: the expected number of hits at d = 6, 8, 10, 12 in this sample is ≈ 0.9 + 0.6 + 0.2 + 0.1 ≈ 1.8, against 0 observed. It is also consistent with a hard cutoff. The sample cannot tell the two apart.

Implications:
- **For C8 via §70.** Random search will not find large-d ring functionals. If they exist they must be designed: impose (★) and the value identity at a chosen large f. The local criterion makes this a concrete algebraic design problem on (M(η), M′(η)), which is linear in γ but polynomial in the circuit.
- **For density (U2).** If Pr(ring functional at f) ≈ 2^{−d/2}, then E[p_ring] is dominated by d ≤ 4 and is O(1) for typical circuits. A sharp structural statement is not available.

Next: derive the solvability condition symbolically. Treat (★) plus the value identity as a linear system in γ whose coefficients are functions of M(η) and M′(η). Express nontrivial solvability as a determinantal condition on (M(η), M′(η)), and then look for a circuit family satisfying it at f of growing degree.

## 79. The local criterion in operator form: a square semilinear system on F_{2^d}[M]

Let h(x, y) = ι(x)ᵀJy, which is M-invariant (§72). Its adjoint is K^† = J^{−1}ι(K)ᵀJ, and M^† = M^{−1}. Write G(t) = Σ_{n<r} γ_n tⁿ. Then

  λ(B) = Tr h(x, G(M_ζ)x) =: Q_{G(M_ζ)}(x),

and Q_A depends only on A modulo the trivial forms.

**Fact 79.1 (proved).** If A = A^†, then h(x, Ax) lies in the fixed field F_{2^{d/2}}, so Tr_{F_{2^d}/F2} h(x, Ax) = 0. **Hermitian operators give zero forms.**

Rewriting §77 in this language:
- **(★)** reads G(M_η²) + ι(G)(M_η^{−2}) = 0, i.e. **K := G(M_η²) is h-Hermitian.**
- **The value identity** then reads Q_{η·∂_y[G(M(y)²)]_{y=η}} ≡ Q_{σ^{−1}(G(M_ζ))}, where σ is Frobenius. By Fact 79.1 the Q_K term drops out.
- **Nontriviality** reads: G(M_ζ) is not Hermitian (mod trivial).

**Why ring functionals are rare (heuristic count).** Inside the commutative algebra F_{2^d}[M_η] (dimension 2q = r over F_{2^d}), condition (★) is the semilinear map G ↦ G(t²) + ι(G)(t^{−2}) mod χ_{M_η}(t). That is a **square** system: r·d F2-unknowns, r·d F2-equations. Generically its kernel is small. The kernel always contains solutions supported at the eigenvalue μ = 1 of M_η, with G(1) ∈ F_{2^{d/2}}. Those are expected to be trivial or to give zero forms. A nontrivial kernel element that also satisfies the value identity imposes ≈ d further F2-conditions. Hence Pr(ring functional at a degree-d factor) ≈ 2^{−cd}, matching §78's observed rarity at d ≥ 6.

**Design target (for the §70 route to C8).** Choose circuits so that the semilinear map G ↦ G(M_η²) + ι(G)(M_η^{−2}) has a large kernel structurally. One way: the spectrum of M_η is closed under μ ↦ ι(μ)^{−1/2}, i.e. μ² ∈ ι-orbit relations. In particular, M(y) with M(η)² similar to ι(M(η))^{−1}, a "Frobenius-twisted symplectic involution". Then the value identity must be checked at the derivative level. This is a concrete algebraic condition on M(y) that a structured family (for example, circuits built so that M(y²) relates to M(y)^{−1}) might satisfy at every degree.

Status: criterion reformulated; rarity explained heuristically; design condition identified. Not yet solved.

## 80. Design attempt: y-independent spectrum gives a large (★)-kernel but no nontrivial solutions

The design condition of §79 asks that the spectrum of M(η) be closed under μ ↦ μ². Since M(1/y)^{−1} = J M(y)ᵀ J and every matrix is similar to its transpose, the requirement "M(η)² ~ ι(M(η))^{−1}" amounts to M(η)² ~ M(η). The simplest way to get this at every f is a y-independent characteristic polynomial. Take M = U·C·U^{−1}, with U a depth-16 random circuit and C a constant transvection (eigenvalue 1, Jordan). Then R ≡ 0, so every f qualifies.

Local criterion (`local.py`, applied to M):

| f | (★) + value solutions | nontrivial |
|---|---|---|
| order 3 | 6 | 0 |
| order 5 | 12 | 0 |
| order 9 | 18 | 0 |
| degree 8, order 17 | 24 | 0 |

The kernel grows like 3d, as designed, but every solution gives a Hermitian, hence zero, form (Fact 79.1). This is consistent with conjugated on-site circuits having tiny V_inv: their commutation is periodic in time with no genuine y-dependence.

Constraint: nontrivial ring functionals need the derivative term η·∂_y[G(M²)] to carry non-Hermitian content. So M(y) must vary with y at the point η in a way not removable by conjugation. A y-independent spectrum makes (★) easy and nontriviality impossible. A design must balance the two: spectrum near-Frobenius-stable at f, with a nonzero "twist" ∂_y M(η) in a specific non-Hermitian direction.

Status: no construction yet. The design problem is now precise but unsolved: find M(y) local and symplectic such that, at a self-reciprocal f of degree d → ∞, the semilinear system has a solution G with ∂_y-part non-Hermitian.

## 81. One qubit per cell (q = 1): no ring functionals at all

Motivation. The norm-form window is ≈ d/(2q), so q = 1 would be best. For q = 1 every symplectic Laurent matrix has R(y) = det(I + M) = tr M = τ(y), which is self-reciprocal. At any root of τ, M(ζ) is conjugate to [[0,1],[1,0]], so I + M(ζ) has rank 1 (corank 1 automatically). A family like M_τ = [[τ, 1], [1, 0]] lets one prescribe τ = f², a repeated factor with corank 1, for any f.

Local criterion (`local.py` with r = 2):
- **Designed family.** M_τ with τ = f and τ = f² for f of order 3, 5, 9, 17: **0 nontrivial** in every case. The (★)/value solution spaces have dimension exactly d, all Hermitian.
- **Random scan (`q1scan.py`).** 1,370 random products of elementary symplectic transvections [[1,p],[0,1]], [[1,0],[p,1]] (p self-reciprocal). Every self-reciprocal factor of tr M, degrees 2–18, was tested, including 412 repeated y²+y+1 factors and 33 repeated factors of degree ≥ 4: **0 nontrivial** out of ≈ 1,100 factors.

Constraint: q = 1 Clifford QCAs (up to this local test) never have ring functionals. Ring functionals need q ≥ 2: the commutative algebra F_{2^d}[M] must be at least 4-dimensional before (★) and the value identity admit non-Hermitian solutions. So the norm-form route has window ≤ d/4 at best, and needs rare large-d solutions at q ≥ 2.

Status of C8 after §70–81:
- the norm-form certificate works where ring functionals exist (§70);
- they exist at d = 2 and 4 (§77–78), are heuristically rare at larger d (§79), and are absent for q = 1 (§81) and for y-independent designs (§80);
- no construction at growing d.

C8 remains open.

## 82. Ensemble marginal measured: Pr(Pσ(v) = 0) ≈ 1.45 × random model, uniformly

Script: `marg.py`. I fixed 24 strings of width ≤ 3 and sampled 538 random circuits (depths 12, 16). For each circuit I computed whether Pσ(v) = 0 and the rank m′ of the span of these classes; m′ ≤ m, so the random model using m′ is pessimistic. Results split by whether R(y) is squarefree:

| circuits | zero events | random-model expectation Σ 2^{−m′} | ratio |
|---|---|---|---|
| squarefree R: 155 circuits (3720 pairs) | 26 | 17.9 | 1.45 |
| non-squarefree R: 383 circuits (9192 pairs) | 193 | 134.3 | 1.44 |

The ensemble marginal is a constant (≈ 1.45) times the random-quadratic-map prediction, in both classes. There is no catastrophic degenerate-circuit excess at the marginal level. The circuit-level degeneracies of §13 are real, but they are rare or mild enough not to inflate the marginals.

**Reduction of C8 (existence form) to an ensemble marginal bound (proved).** Suppose:

- (M) for every nonzero string v of width ≤ W, Pr_{depth R}(Pσ(v) ∈ {0, z}) ≤ C·E[2^{1−m}];
- (G) Pr(m ≥ 4W + 2 + log2(2C)) ≥ 1/2 for R ≥ R0(W).

Then Pr(window ≥ W) ≥ 1/2 − C·2^{4W}·E[2^{1−m}·1{m large}] > 0, so for every W some depth-R0(W) circuit has window ≥ W. That circuit is then made explicit by exact certification (§10 pipeline).

(G) is supported by the data (m ≈ 0.9·depth, §36) and should follow from the genus growth of the spectral curve. (M) is the real content: a **marginal** equidistribution statement for the class of a fixed string over random circuits. It is weaker than the per-string, per-layer contraction killed in §13, because it only needs the average over the whole ensemble.

Proof idea for (M): the ensemble is invariant under replacing the last layer A_R by a fresh uniform on-site gate. Pσ(v) for M = S_R A_R M′ is a function of A_R given M′. Show that, over uniform A_R ∈ Sp(4, F2), the class is close to uniform on an m-dimensional set, for all but a small fraction of M′. This is an averaging statement over one finite group (|Sp(4, F2)| = 720), so it is checkable exactly for each M′ and possibly provable via the Frobenius-recurrence structure.

## 83. Last-layer averaging: the class is (nearly) injective in the last gate

Script: `lastlayer.py`. I fixed M′ = 11 random layers with zero total drift, and took the last layer A ∈ Sp(4, F2), with |Sp(4, F2)| = 720 verified by enumeration, and no shift. For 120 random A, I computed the classes of two fixed strings of widths 2 and 3, plus m′ (the rank of those classes together with the single-site classes).

| M′ | Pr_A(Pσ(v) = 0), two strings | E_A[2^{−m′}] | distinct classes among 120 gates |
|---|---|---|---|
| #0 | 1/120, 1/120 | 0.035 | 120, 120 |
| #1 | 2/120, 1/120 | 0.045 | 119, 118 |
| #2 | 1/120, 1/120 | 0.024 | 120, 120 |

- A ↦ Pσ(v) is essentially injective on the sampled gates: fibres have size 1 or 2.
- The zero frequency is at or below the random-model value for every M′ sampled. There was no bad conditioning in 3 of 3 samples, unlike the per-string contraction of §13, which concerned a different, per-layer quantity.

**Consequence and the precise remaining statement.** A single layer has only 720 values, so it can give at best Pr(zero) ≈ 1/720. That is not ≤ 2^{−m} for m > 9.5. The averaging must use the last k layers, with k ≈ m/log2(720) ≈ m/9.5:

> **(M_k)** For all but a small fraction of fixed prefixes M′, the map (A_{R−k+1}, …, A_R) ↦ Pσ(v) ∈ V_inv has all fibres of size ≤ C·720^k·2^{−m}, i.e. it is equidistributed up to a constant on its image.

Supporting evidence: near-injectivity for k = 1 (this section) and the global marginal ratio ≈ 1.45 (§82). (M_k) implies (M), and with (G) it implies existence of circuits with window ≥ W for every W (§82).

Proof route for (M_k): induction on k, using near-injectivity per layer together with mixing. Each additional uniform layer composes the class map with a fresh, nearly injective random map. Equidistribution then follows if successive layers act on V_inv "independently enough", a random-walk-on-a-group style argument. The descent structure is linear on V_inv, so this could become a statement about random products of the per-layer linear actions on V_inv, or on its quadratic refinement.

## 84. k = 2 test: classes spread, but a zero floor ≈ 10⁻³ appears

Script: `k2.py`. Fixed 14-layer prefix (m′ ≈ 15–18); random last two gates (A1, A2) ∈ Sp(4, F2)²; one string v = X-type at (0,0) plus (1,2).

- **First run (bug):** both last layers had shift [0,0], so they merged into a single on-site gate. Result: 718 distinct classes in 13,873 samples (≈ |Sp(4, F2)|), and collision rate 1.4·10⁻³ ≈ 1/720. Discarded.
- **Corrected run:** shifts [1,0] then [−1,0], so the drift stays zero and the two layers are genuinely distinct.

| quantity | value |
|---|---|
| samples N | 7,625 |
| distinct classes | 5,909 |
| collision rate | 7.1·10⁻⁵ (20× below one layer's 1/720; 18× above uniform-on-2^18) |
| zero events | **8 / 7,625 ≈ 1.0·10⁻³** |
| 2^{−m′} | ≈ 4·10⁻⁶ (one sample had m′ = 10) |

**The spreading step works:** two layers spread the class far more than one. **But the zero frequency is ≈ 250× the random-model value.** That points to a floor of roughly 10⁻³ in Pr(Pσ(v) = 0 | prefix) that does not shrink with m′. If such a floor persists in the full ensemble at large m, then (M) fails as stated, and the first moment 2^{4W}·10⁻³ blows up for W ≥ 3. The §82 data had m′ ≈ 5–8, where 2^{−m′} ≈ 10⁻²; that is too coarse to see a 10⁻³ floor.

**Possible source.** Special gate pairs. ≈ 1/1000 ≈ 1/720 suggests a codimension-one-gate event: for example, A2 coupled to A1 so that the string's local image commutes trivially, or a gate that maps v's local support into a stabiliser-like configuration. If that is the source, the floor is a *local* phenomenon tied to v's support. A refined (M) would exclude it by conditioning on the last layers being "non-degenerate for v". But the union bound over 2^{4W} strings then needs those exclusions to be rare jointly.

Next: identify the 8 zero-producing gate pairs (A1, A2) and test whether they share a structural feature, e.g. a relation like A2 = A1^{−1} on the support, or a fixed point of v.

## 85. Source of the §84 floor: zeros concentrate on a few values of A2·A1

Script: `k2z.py`, a rerun of the §84 setup: N = 7,300 samples, 7 zeros. The zero-producing pairs (A1, A2) collapse onto **3 values of the on-site product A2·A1**. Two values occur twice each, and one is related to them. The zeros are not spread over pairs.

Interpretation: with the shifts [1,0], [−1,0], only qubit 0 is displaced between the two gates. The two layers are then "almost" a single on-site gate. The class depends mainly on A2·A1, which takes only 720 values, plus a weak correction from the one-qubit displacement. The floor ≈ 1/720 × (number of bad products) is therefore an artefact of a **weakly coupled** two-layer block, not evidence against equidistribution with generic layers.

Constraint for (M_k): each additional layer must couple through a genuine shift pattern. Random ±1 shifts on both qubits make blocks genuinely two-site. The relevant mixing parameter is the number of **effectively independent** layers, i.e. layers separated by nontrivial shifts. The floor should decay like (fraction of degenerate blocks)^{#blocks}. This is the standard behaviour for random circuits. Proving it requires a per-block degeneracy bound: Pr(a block maps v's class into a bad set) ≤ δ < 1, uniformly. That is a finite computation over Sp(4, F2)² × shifts.

Status: the existence route to C8 (§82–85) is alive, but each step is still empirical. The precise missing statement is (M_k) with a per-block contraction δ. Unlike §13's killed per-string contraction, it only needs to hold on average over the block's randomness, not for every prefix.

## 86. k = 2 with random shifts: the floor persists at ≈ 2·10⁻³, but the comparison is not yet fair

Two reruns of §84 with less degenerate last blocks (prefix depth 14, m′ ≈ 15–19 on typical samples):

| last-block shifts | N | distinct classes | collision rate | zeros |
|---|---|---|---|---|
| (s, −s), s ∈ {±1}² | 7,303 | 3,978 | 4.0·10⁻⁴ | 26 (3.6·10⁻³) |
| s1, s2 ∈ {−1,0,1}² independent, plus a compensating pure-shift layer | 7,216 | 5,064 | 2.0·10⁻⁴ | 13 (1.8·10⁻³) |

The (s, −s) design is degenerate half the time. When s has equal components it is a global translation, which acts trivially on classes (Y = id, §57), so the block collapses to A2·A1 again. That explains why it is worse. In the independent-shift design, shift patterns with equal components (probability 1/3 per layer) still give "translation-like", hence weakly coupling, layers.

**Interpretation.** The zero frequency is set by the probability δ that a block is effectively degenerate, so the floor scales like δ^(#blocks), with δ ≈ 1/3 at the shift level times gate-level factors. This need **not** contradict the marginal bound (M) in its E[2^{−m}] form. Circuits whose last blocks are degenerate are effectively shallower: they have smaller m, and their 2^{−m} is larger. The fair test compares the zero frequency with E[2^{−m′}] computed **per sample**, including the degenerate samples. The runs above computed m′ on only 6 typical samples, so the comparison is unfair. §82's ensemble test, which used per-circuit m′, found a ratio ≈ 1.45 with no floor.

Status: inconclusive at k = 2. The decisive version is the §82 marginal test repeated at depth 20–24, where m ≈ 18–22, with per-sample m′ and enough samples to resolve 2^{−m}. That needs ~10⁶ samples per string, which is too many with the current Python pipeline. A C port of the descent/class computation would be required.

## 87. C port; conditional marginal bound (M) holds bin-by-bin up to depth 20, m′ ≤ 35

`code/ti_clifford/cmarg/marg.c` and `marg2.c` are a full C reimplementation of the pipeline: random zero-drift depth-D circuits, the characteristic polynomial, B_n, the Cayley–Hamilton extension, 120 descents, and an F2-rank computation. Polynomials are 1024-bit Laurent sets. Each sample takes about 25–60 ms. For each circuit the code computes whether Pσ(v) = 0 for 3 fixed strings, and m′ = the rank of 44 classes: the 3 strings, all two-site strings with gap 1 and 2, and the single sites. m′ ≤ m.

**Unconditional marginal.**

| depth | N | zeros (3 strings) | Σ 2^{−m′} per string | ratios |
|---|---|---|---|---|
| 16 | 20,000 | 180, 134, 166 | 126.1 | 1.43, 1.06, 1.32 |
| 20 | 15,000 | 41, 35, 40 | 30.1 | 1.36, 1.16, 1.33 |
| 20 | 2 × 9,000 | 27, 22, 24 / 19, 19, 26 | 18.1 / 17.5 | 1.09–1.49 |

**Conditional on m′ (the key table).** Two independent depth-20 runs, 18,000 circuits in total. In every m′ bin, observed zeros ≈ 3 · #circuits · 2^{−m′}.
- m′ ≤ 6: observed 116, expected 93.
- m′ = 7–8: observed 15, expected 8.3.
- m′ ≥ 9: observed 6, expected ≈ 9.4. The six zeros sit at m′ = 9, 10, 11, and three at m′ = 14.
- m′ ≥ 15: 0 zeros among ≈ 10,000 circuits, as predicted (expected < 0.1).

The median m′ is ≈ 21 at depth 20. Pr(m′ ≥ 20) ≈ 0.52.

So the evidence supports the **conditional** form:

> **(M′)** Pr(Pσ(v) ∈ {0, z} | m′ = k) ≤ C·2^{−k}, with C ≈ 1–2, for each fixed nonzero v.

**Consequence (proved, given (M′) uniformly in v of width ≤ W, together with (G′): Pr(m′ ≥ m0(R)) ≥ 1/2 with m0(R) → ∞).**

  Pr(window ≥ W) ≥ Pr(m′ ≥ m0) − 2^{4W}·C·2^{1−m0} > 0  whenever 4W < m0 − log2(4C).

Data: m0(20) ≈ 20 gives W ≈ 4 at depth 20. m′ grows linearly with depth (§36), so W grows linearly too. Hence, under (M′) + (G′), **for every W there is a TI Clifford circuit with window ≥ W**. It is certified explicitly afterwards by the §10 pipeline. That is C8 in existence-plus-certification form.

**Status.** (M′) and (G′) are both empirical, but now tested to depth 20 and m′ ≈ 35 with no deviation. The low-m′ excess (ratio ≈ 1.3 overall) comes from small-m′ bins and does not affect the high-m′ regime that matters. (M′) is tested on 3 strings only. It needs to hold uniformly over all 2^{4W} strings of width ≤ W. A spot check over random strings is the next test, followed by a proof of (M′) through a mixing argument conditional on m.

## 88. Uniformity check over 30 random strings: (M′) with C = O(1) fails, but the decay is still exponential, ≈ 2^{−(2/3)m′}

Script: `cmarg/marg3.c`, depth 16, 8,000 circuits, 30 random strings. Each string is an XOR of 1–6 random (cell ≤ 3, component) pairs, so widths are ≤ 4 cells. m′ is the rank of 74 classes.

**Per-string unconditional ratios** (zeros / Σ2^{−m′}) range from ≈ 0.6 to ≈ 2.9 across the 30 strings.

**Conditional on m′** (two runs, observed / random-model expected, pooled over the 30 strings):

| m′ | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15–16 |
|---|---|---|---|---|---|---|---|---|---|---|
| run 1 | 106/51 | 48/24 | 42/15 | 37/11 | 13/5.3 | 17/2.9 | 12/1.7 | 6/0.9 | 3/0.5 | 11/0.3 |
| run 2 | 99/41 | 53/31 | 47/16.5 | 37/10 | 19/5.8 | 6/3.0 | 7/1.9 | 5/0.8 | 5/0.5 | 2/0.3 |
| ratio | ≈ 2.3 | ≈ 1.8 | ≈ 2.8 | ≈ 3.5 | ≈ 2.9 | ≈ 4 | ≈ 5 | ≈ 6.5 | ≈ 8 | ≈ 20 (small counts) |

So (M′) with a constant C is **false** for general strings. The excess grows with m′, roughly like 2^{(m′−6)/3}. That gives an empirical fit

  Pr(Pσ(v) = 0 | m′) ≈ 2^{−(2/3)m′ − 2}.

The probable cause is circuit-level degeneracies that lower the effective dimension seen by structured strings without lowering m′: ring functionals, the gliders of §14, and correlations among the classes. The three hand-picked strings of §87 happened to sit near the random model.

**Consequence for C8.** The first-moment argument needs only *some* exponential decay. If

  (M″) Pr(v chain | m′ ≥ k) ≤ C·2^{−ck} uniformly in v, with c > 0,

then Pr(window ≥ W) > 0 whenever 4W < c·m0 − O(1). With c ≈ 2/3 this gives W ≈ m0/6, still linear in depth. So **C8 (existence form) survives**, with a worse constant: about W ≈ 3 at depth 20 instead of about 4.

The decay rate c is not well determined from this data. Counts at m′ ≥ 13 are small, and the depth-16 sample stops at m′ = 16. A depth-24 run with many strings would pin down c and test whether the excess saturates (c = 1 − ε) or keeps growing (c < 2/3).

Status: (M″) and (G′) are empirical. (M″) is the new precise target, and it is weaker than (M′).

## 89. Depth 24: the high-m′ excess persists (≈ 7×); zeros look circuit-concentrated

Script: `marg3.c`, depth 24, 2 × 3,500 circuits, the same 30 strings.

- Overall zeros are much rarer than at depth 16: per string Σ2^{−m′} ≈ 1.7 and 3.0 per 3,500 circuits.
- **m′ ≥ 12: 14 zeros observed vs 2.1 expected (≈ 6.7×)**, including zeros at m′ = 12 (7 zeros), 13, 14, 16 (2) and 18 (2).
- Zeros at m′ = 16 and m′ = 18, where 30·#circuits·2^{−m′} ≈ 0.05, come in pairs. That suggests one degenerate circuit makes several strings zero at once.

Fitting c from this is not meaningful: the counts are tiny, and the zeros are correlated within circuits. The pattern matches §13 ("chains are circuit-level"): a small set of degenerate circuits, with high m′ but low effective dimension for many strings at once, carries most of the high-m′ zeros.

**Reframing for existence.** C8 in existence form needs only Pr(no chain of width ≤ W) > 0. A first moment over all circuits is the wrong tool when zeros cluster. The right split is

  Pr(∃ chain ≤ W) ≤ Pr(circuit ∈ Deg) + E[#chains ≤ W ; circuit ∉ Deg],

for a degeneracy class Deg with Pr(Deg) < 1 − ε, on whose complement (M′) holds with C = O(1). The candidate Deg is "R(y) non-squarefree, or a ring functional at small order". It is computable per circuit by the local criterion (§77) and the factorisation of R. §67 found squarefree circuits random-like at widths 2–4.

Next test: rerun marg3 at depth 20–24, tallying zeros separately for circuits with squarefree R. If those circuits meet the random model at high m′, then (M′) holds on the complement of Deg, and C8 existence follows from (M′|¬Deg) + (G′) + Pr(¬Deg) bounded below. The data put the squarefree fraction at about 30–40% (§82: 155/538).

## 90. Splitting by squarefree R (depth 20, 9,000 circuits, 30 strings)

Script: `cmarg/marg4.c`, which tests squarefreeness of R(y) with gcd(R, R′) in C.

| class | circuits | m′ ≥ 12: zeros / expected | m′ = 8–11: zeros / expected |
|---|---|---|---|
| non-squarefree | 6,358 (71%) | **49 / 3.8 (≈ 13×)**, incl. clusters at m′ = 18 and 23 | 83 / 30.4 (≈ 2.7×) |
| squarefree | 2,642 (29%) | **3 / 1.2**, all at m′ = 20 in one run (one cluster) | 26 / 8.1 (≈ 3.2×) |

- The high-m′ excess is almost entirely a **non-squarefree** phenomenon: 13× there, against ≈ 1–2.5× for squarefree circuits. The one squarefree exception is a single cluster, three strings at the same m′, which means one degenerate circuit.
- At mid m′ (8–11) both classes show a ≈ 3× excess. This is a mild, roughly constant factor, so it is compatible with (M′) holding with C ≈ 3 on squarefree circuits.

**Reading.** Restricted to squarefree-R circuits (≈ 29% of the ensemble), the evidence is consistent with

  (M′|SF) Pr(v chain | m′ = k, R squarefree) ≤ C·2^{−k}, C ≈ 3,

apart from rare single-circuit clusters, which a split at the level of whole circuits absorbs. Together with (G′|SF), meaning squarefree circuits also have m′ growing with depth (they do; their m′ bins extend to 20+), this gives

  Pr(window ≥ W) ≥ Pr(SF, m′ ≥ m0) − 2^{4W}·C·2^{1−m0}·Pr(SF) > 0  for 4W < m0 − O(1),

i.e. C8 in existence form with the better constant W ≈ m0/4, provided the rare squarefree clusters have probability < Pr(SF, m′ ≥ m0)/2.

Remaining: the data are thin at high m′ for squarefree circuits (0 zeros in one run; one 3-string cluster in the other). The cluster circuit should be inspected, for example for ring functionals at a d = 4 factor (§77–78), to see whether it belongs to a refined degeneracy class. A proof of (M′|SF) is open.

## 91. Two deep squarefree circuits with no zero class up to 4 cells (8 sites)

Script: `cmarg/win.c`. It draws depth-24 zero-drift circuits (`./win 24 W seed mmin`), keeps the first with R(y) squarefree and m′ ≥ 24, then enumerates **every** string of exact width w ≤ W cells (cell 0 and cell w−1 nonzero) and checks Pσ(v) ≠ 0.

| run | circuit | m′ | widths checked | strings | zero classes |
|---|---|---|---|---|---|
| `./win 24 5 101 24` | 7th draw (6 rejected) | 27 | 1–4 cells (2–8 sites) | 61,440 | **none** |
| `./win 24 5 202 24` | 13th draw | 30 | 1–4 cells | 61,440 | **none** |

The width-5 pass (983,040 strings, ≈ 1 hour per circuit) was stopped. Both circuits are reproducible from the command lines above.

For comparison, the certified window of the §10 theorem is 5 sites (2.5 cells). These circuits have **no Pσ = 0 string on up to 8 consecutive sites**.

To turn this into a certified bounded-width Strong ETH theorem (window ≥ 8 sites), three things remain:
- (i) Exclude Pσ(v) = z. This needs the chain class z: compute K ∩ V_inv in the C pipeline (§16), or rerun the exact Python chain test (§9, win5-style) on these two circuits at widths ≤ 4 cells.
- (ii) Pumping-clique certificates for every non-chain class reached (pump3p-style enumeration over V_inv). That may be expensive at m ≈ 27–30, since 2^m classes is too many to enumerate. A per-string certificate route (the clique for each of the 61,440 strings) is the feasible one.
- (iii) The transplant to all rings (§10, step 3) carries over unchanged.

This is upgrade A of the plan: an explicit circuit with a window larger than 5 sites, likely ≥ 8, pending (i) and (ii).

## 92. Exact chain-freeness up to 4 cells (8 sites) for both circuits

Script: `cmarg/chainc.c`. For each string v it computes the raw state σ(v) = (B_0, …, B_3) and runs a breadth-first search over the closure of σ(v) under both descents D0 and D1. By Lemma R (§12), v is a chain iff σ(v) ∈ K_∞ = {x : CT(w·x) = 0 for every descent word w}, so the search returns "not a chain" at the first state with CT(B_0) ≠ 0. This is the exact chain test. It handles both Pσ ∈ {0, z} cases directly, so z need not be computed, and it closes item (i) of §91.

| circuit | m′ | strings (exact widths 1–4 cells, 2–8 sites) | chains | max states visited before a CT ≠ 0 witness |
|---|---|---|---|---|
| `./chainc 24 4 101 24` | 27 | 61,440 | **0** | 36 |
| `./chainc 24 4 202 24` | 30 | 61,440 | **0** | 34 |

**Both depth-24 circuits have no commuting progression on the infinite line for any Pauli string supported on ≤ 8 consecutive sites.** Each non-chain comes with an explicit witness, a short descent word w with CT(w·σ(v)) ≠ 0, i.e. an explicit time progression on which v fails to commute with its translate.

The thermal conclusion is: no commuting progression ⇒ thermal in every eigenbasis on every large ring. That is the general thermal-direction theorem (§6, §9; item 1 of the partial-target plan). §10 used instead a self-contained pumping-clique enumeration over V_inv, which is infeasible at m′ ≈ 27–30. So the ≥ 8-site theorem for these circuits rests on the general theorem: the theta bound, the transplant lemma, zoom/labels with the Bohr dichotomy, the partial-sum clique certificate and the BKM cell estimate. Its remaining write-up gaps are the label-stabilisation lemma and the uniform error account across scales. Alternatively, a per-string pumping certificate (the cycle structure along the witness word) would make it self-contained.

Width 5 (10 sites, 983,040 strings per circuit) is running.

## 93. Chain-free up to 6 cells (12 sites) for both depth-24 circuits

`chainc` with exact widths 5 and 6 (`./chainc 24 6 {101,202} 24 {5,6}`):

| circuit | m′ | exact width 5 (921,600 strings) | exact width 6 (14,745,600 strings) | max closure states before a witness |
|---|---|---|---|---|
| seed 101 | 27 | 0 chains | 0 chains | 50 |
| seed 202 | 30 | 0 chains | 0 chains | 50 |

Together with §92, **every nonzero Pauli string supported on ≤ 6 consecutive cells (≤ 12 sites) is a non-chain** for both circuits: about 15.7 M strings per circuit, each with an explicit descent-word witness. There were no overflows; every search ended at a witness within 50 states.

**Sanity check that the test detects chains.** On depth-12 squarefree circuits with low m′ (seeds 3 and 5, m′ = 9 and 8), `chainc` reports chains at widths 1 and 2. That is consistent with the §67 statistics, which give chains at small widths when m is small. One case (seed 1, m′ = 22) overflowed the 32,768-state cap at width 3 without a witness, and is reported conservatively as "not certified". Overflow never occurred for the two depth-24 circuits.

**Status of the upgraded partial theorem.** For the explicit translation-invariant Clifford circuits `win/chainc 24 · {101, 202} 24`, combinatorial chain-freeness holds on the line for every observable on ≤ 12 consecutive sites. Via the general thermal-direction theorem (no commuting progression ⇒ thermal in every eigenbasis on every large ring; §6/§9 plus the transplant lemma), this gives bounded-width Strong ETH with window ≥ 12 sites, against the 5 sites of §10. The remaining caveat is the same as in §92: the general thermal theorem's write-up gaps (label stabilisation, uniform error terms), or a per-string pumping certificate in its place.

## 94. ERRATUM to §92–93, and the corrected test

**Error.** `chainc.c` started the closure search from the **raw** state σ(v). The closure of σ(v) under D0 and D1 reads every time n, so "closure ⊂ ker CT" means c(n) = 0 for **all** n, i.e. v commutes with all of its time-translates. That is far stronger than being a chain. A chain is a commuting progression c(pk) = 0, which corresponds (Prop. S) to the **normalised** state Pσ(v) = D0^N σ(v) lying in K, since P picks out the subsequence n ↦ c(2^N n). The §92–93 results therefore only showed that no string commutes with all its translates, which is a much weaker statement. **The "12 sites chain-free" claim of §93 is withdrawn.**

**Fix.** `cmarg/chainp.c` runs the closure search starting from Pσ(v) (P = D0^120, as in every other part of the pipeline).

**Validation.** On depth-12 squarefree circuits the corrected test does find chains:
- seed 3 (m′ = 9): a chain at width 1;
- seed 5 (m′ = 8): a chain at width 2;
- seed 6 (m′ = 12): a chain at width 3. The raw test had missed this one.

**Corrected results so far.** Both depth-24 circuits (m′ = 27, 30) are **chain-free in the Prop. S sense up to 4 cells (8 sites)**: 61,440 strings each, every one with a witness within ≤ 48 states. Widths 5–6 are running.

**Scope caveat (from §9).** Prop. S detects commuting progressions along 2-power steps (the 2^a-ring notion). The thermal theorem (§6(a)) needs the absence of **a.e.-chains** along all steps s = 2^e·o. By Theorem 9.3 that reduces to the steps 2^e·(2^R − 1) with r | R, and to density zero rather than exact vanishing. So the K-test certifies "no 2-adic commuting progression". The full hypothesis of §6(a) additionally needs the odd-step / a.e. check of §9. This is the same scope the §10 theorem handled with its pumping-clique enumeration.

## 95. Corrected test: both circuits chain-free (Prop. S sense) up to 5 cells = 10 sites

Run: `chainp 24 6 {101,202} 24 5`. The test is now the closure search from Pσ(v). Width 5 (921,600 strings of exact width 5 per circuit) finished with **0 chains**. Every search ended at a witness within ≤ 48 states.

Width 6 was stopped. With the P-normalisation, each string costs about 10× more than in the §93 runs, so width 6 would take several hours per circuit.

Combined with §94, **both depth-24 circuits have no 2-adic commuting progression (Pσ(v) ∉ K) for any Pauli string on ≤ 5 consecutive cells (≤ 10 sites)**: about 985,000 strings per circuit.

What remains for a ≥ 10-site bounded-width Strong ETH theorem on these circuits:
- (a) The odd-step / a.e. part of the §9 chain test: the steps 2^e·(2^R − 1) with r | R, and density zero rather than exact vanishing.
- (b) The write-up gaps of the general thermal theorem (§6): label stabilisation and uniform error terms.

Alternatively, a self-contained pumping certificate in the style of §10. That is likely infeasible here, because the descent period on V_inv is large at m′ ≈ 27–30.

## 96–98. The almost-everywhere (odd-step) half of the chain test

**§96 Linear reduction.** The descents and the CT check are F2-linear. For a step 2^e·M (M odd), the states with identically zero future commutation form an exactly computable invariant family U_c, one subspace per carry. The states killed with probability 1 also form a subspace, Mort. On the depth-24 circuits (seeds 101, 202) all U_c = 0.

**Linear certificates fail.** Each of the following is trivial on seeds 101 and 202:
- the joint invertible core is {0};
- the smallest invariant T with D0, D1 injective on W/T is W itself;
- the minimal rank of random products drifts down (59 → 30 over 3·10^6 steps) without settling.

Survival, if true there, lives in a huge nonlinear closed class.
(Correction: a closed class avoiding the kernels need not give an invariant subspace on which D0, D1 are invertible, so no negative result follows.)

**§97 Symmetry obstruction.** Symplecticity gives c_{4−k} = c̄_k. So if every root of χ is a unit at y = 0, then χ ∈ F2[t], and the circuit is time-periodic, hence never thermal. Unit roots can only come from a flat middle segment of the Newton polygon at 0, i.e. v(c1) = v(c3) < 0 and v(c2) ≥ 2v(c1). This happens for about 2% of random depth-24 circuits, some of them with R squarefree.

**§98 Unit-place certificate.** Let 𝔭 | y = 0 be the place of the flat segment, with ψ̄0 = t² + t + 1 (residue field F4). Split off ψ0 by Hensel lifting over F2[[y]] (code: cmarg/cert98.c). Let e0 = projector onto ker ψ0(T), and B_0 = e0(T)B. Let I = {B_0 integral} and E = {B_0 ≡ 0 mod y}.
- **Lemma 98.1.** I and E are invariant under D0 and D1. The quotient I/E is F4, and D_d acts on it bijectively, by r ↦ (θ(0)^d r)^{1/2}. Every state enters I after about log2(pole order) steps.
  Hence a state in I \ E stays nonzero on every path, and the starting state x = Pσ(v) ∈ I \ E survives from every zero-orbit start.
- **Lemma 98.2 (the E case).** Write θ = ω·θ′ with θ′ ≡ 1 mod y. A path w ∈ Z2 survives iff the fixed series G_w = g·θ′^w has nonzero coefficients at indices with unbounded 2-adic valuation. Proof: θ′^{w − w_L} is a 2^L-th power, and Λ^L(z s^{2^L}) = s Λ^L(z).
- **Data (flat circuit: depth 24, seed 1, m′ = 30, exact-chain-free to 6 sites).**
  - x ∈ I \ E for 10/15, 164/225 and 2666/3600 strings at widths 1, 2, 3. The remaining ≈ 26% are in E, with valuations 1–3.
  - Every x is integral.
  - On E strings, walks survive with CT density 0.500.
  - U_c ⊆ E for every carry and M = 2^R − 1, R ≤ 8 (widths ≤ 2 for M ≤ 15, width 1 for M ≥ 31); U_c has dimension ≤ 2. (Re-verified after fixing a build bug: the first run had the projector e0 unset. The M = 511 claim is withdrawn as untested.) So for I \ E strings the surviving class avoids every U_c, and CT = 1 occurs with positive density along those steps. This is not yet a full no-a.e.-chain certificate.
  - **Injectivity.** The projection W → (unit component) has rank dim W for every string. So a global state dies iff its unit component dies, and the E case is purely local, i.e. the dynamics g ↦ Λ(θ^d g) on a finite-dimensional F2-subspace of F4((y)).
  - **Exact tree check.** For every single-cell string, no unit component dies on any of the 2^16 paths of depth 16.
  - **Branching (for E).** Write θ = ω(1 + ηy + …) with η ≠ 0. A node of even valuation v has two live children, both of valuation v/2. A node of odd valuation v has at least one child of valuation exactly (v + 1)/2. So every live node has a live child. Positive survival measure is still open.

**Open.**
1. The E strings: prove the Lemma 98.2 support condition for a positive-measure set of w.
2. U_c ⊆ E for all odd M (structurally, not per M).

## 99. Exact survival criterion and why the density route is the wrong road

- **Lemma 99.1.** Let W be the invariant span of the normalised class x. Mort (the states killed with probability 1) is an invariant subspace. So x ∈ Mort ⟺ W ⊆ Mort ⟺ some product D_w vanishes identically on W.
- **Local model.** Take θ′ = 1 + ηy and g = y. By Lucas, a multiple of 2^L lies in the support of g·θ′^w only if the low L bits of w are all 1, so almost every path dies. Local data at the unit place therefore cannot prove survival.
- **Density-zero heuristic.** As with central columns of linear CA (C(2n, n) is odd only for n a power of 2), the commutation sequence of a TI Clifford string plausibly has density zero when the circuit has no unit root. Random-product ranks decay with no floor in sight. If so, the §6(a) hypothesis fails generically, including for the 4-layer circuit (its Newton polygon has no flat segment).
- **§10 and §11 are unaffected.** Their proofs use pumping cliques plus the averaging identity, never the a.e.-chain hypothesis.

## 100. PARTIAL STRONG ETH AT 12 SITES (pumping cliques via matrix powers)

**Method (code: cmarg/pumpq.c).**
- dcert.c's pumping-clique certificate, made linear.
- **Global space.** All normalised classes, of every width, together with their D0/D1 descendants, span one invariant space: dimension 73 for seed 101 and 87 for seed 202. The class span itself saturates at m′.
- **Period.** Lp = 2^7·∏_{d ≤ dim}(2^d − 1) is a multiple of the D0-order on the Fitting part. Periodicity D0^{Lp}x = x is checked exactly.
- **Matrix powers.** A0^{Lp}, A1^{Lp} and the word matrices are computed once by repeated squaring.
- **The pump condition** "ct(C_fin B^m st0) = 1 for all m ≥ 0", with B = D1^{Lp}, is checked exactly. It is equivalent to: ct(C_fin st0) = 1, and (B + I) st0 lies in the largest B-invariant subspace of ker(ct∘C_fin).
- **Class map.** It is quadratic and translation acts trivially on classes, so x(v) = Σ x(e_a) + Σ β(a, b, offset). This formula was verified against direct computation on 200 random strings at each width.
- **Controls (depth-12 circuits with known chains).** The known chain strings do not pump: seed 6, code 1a5 at width 3; seed 3, code 1. The per-string and global versions agree.

**Results.** These are the depth-24 squarefree circuits `chainp 24 · 101 24` (m′ = 27) and `chainp 24 · 202 24` (m′ = 30).

| cells | strings | seed 101 pumping | seed 202 pumping |
|---|---|---|---|
| 1–5 | 981,440 | all | all |
| 6 | 14,745,600 | all | all |
| 7 | 235,929,600 | all but 3 | all but 1 |

**Exceptions.** The 7-cell failures are 6001d72, 6291562, e8a422b (seed 101) and 1b38ddc (seed 202). They span 13–14 sites, and all four are exact chains (2-adic commuting progressions; chk.c). So every observable on ≤ 12 consecutive sites, at either cell offset, has a pumping clique.

> **Theorem (12 sites).** For each of the two explicit circuits above, and for every ring of 2n sites with n ≥ n_0 (either parity), every eigenbasis of U_L, every pair of eigenvectors ψ, ψ′, and every observable O on ≤ 12 consecutive sites:
>     |<ψ|O|ψ′> − δ tr(O)/2^{12}| ≤ C ||O|| (log L)^{−1/2}.
> The proof is the same as §10 (steps 3–4: transplant to rings, uniform averaging over the clique times, anticommuting-family bound). The window is sharp: there are 13-site chain strings.

**Exact periods (§100.1).** The minimal polynomial of D0 on the Fitting part of the global space factors as:
- seed 101 (Fitting dim 53): (t+1)^7 · f_8^2 · f_11^2, so ord = lcm(8, 170·2, 4094·... ) = **1,391,960 ≈ 2^20.4**;
- seed 202 (Fitting dim 59): (t+1)^2 · f_25^2, so ord = **67,108,862 ≈ 2^26**.

(Code: /tmp/order.py logic. The orders were obtained by factoring the minimal polynomial with sympy and testing divisors of 2^d − 1.) Re-running pumpq with Lp = these exact orders gives identical results: all strings on ≤ 6 cells pump, and the only 7-cell failures are the same 13/14-site chains. Every string also passes the exact check D0^{Lp}x = x.

**Trust points / caveats.**
1. **The constant is still physically vacuous.** The clique has size J ≍ log2 L / Lp, so C ≈ √(2Lp): about 1.7·10^3 (seed 101) and 1.2·10^4 (seed 202). The bound becomes nontrivial only for log2 L ≳ 2Lp, i.e. L ≳ 2^{2.8·10^6}. The theorem is asymptotically correct but has no finite-size content. A clique not tied to the full D0 period would be needed for that.
2. The non-thermal side of sharpness at 13 sites relies on the §10/program.md chain ⇒ non-thermal-on-2^a-rings analysis.
3. The §10 contraction / transplant steps are reused as written there.

## 101. Window growth with depth (fast certifier)

All circuits below are random squarefree zero-drift TI Clifford, q = 2 (`pumpq D W seed 0`; first squarefree draw).

| depth | seed | m′ | global dim | certified window |
|---|---|---|---|---|
| 24 | 101 | 27 | 73 | exactly 12 sites (13-site chains) |
| 24 | 202 | 30 | 87 | exactly 12 sites (13-site chain) |
| 32 | 1 | 30 | 83 | ≥ 14 sites (all 7-cell strings + all odd-offset 8-cell strings pump) |
| 48 | 1 | 33 | 104 | ≥ 14 sites (same) |

- Depths 32 and 48 (seed 2) also pump everything up to 4 cells.
- The limits on the ≥ 14 rows come from enumeration cost: full 8-cell enumeration is 3.8·10^9 strings. They are not failures.
- C8 (window ≥ W for every W) remains a theorem to prove. The certifier gives explicit circuits up to the enumeration horizon (~14–16 sites). The KMAX = 128 dimension cap is reached around depth 48–56.

## 102. Pumping ⟺ not a chain; exact windows by solving the class equation

**Structure of the pump condition (cmarg/pumpu.c).** On the class span of every circuit tested (depth 24 seeds 101/202, depth 32 seed 1, depth 48 seed 1):
- the periodicity condition D0^{Lp}x = x has codimension 0;
- for every k ≤ 64, the Krylov condition has codimension 0. (B = D1^{Lp} is the identity on the part that matters.)

So "x pumps with parameter k" ⟺ a_k(x) = 1, for an explicit linear functional a_k. The non-pumping set is the subspace U = ∩_k ker a_k.

**Full enumeration of the class space.** On depth 24 (2^27 and 2^30 classes), |U| = 2, i.e. U = {0, z}. The known chain strings land in U, so z is the chain class.

**Consequence (per circuit, by exact linear algebra).** A Pauli string has a pumping clique (thermal, rate (log L)^{−1/2}) ⟺ its normalised class ∉ U ⟺ it is not a 2-adic chain. The window is therefore the minimal site-span of a nonzero v with all a_k(Pσ(v)) = 0. This is ≈ m′ − 1 quadratic equations in 4w unknowns; counting heuristic: window ≈ m′/2 sites.

**Window search (cmarg/pumpw.c).** Gray-code enumeration of all 2^{4w} component patterns on w cells. The class is updated incrementally through the quadratic formula, projected onto the a_k functionals as 64-bit words. Validation: on depth-24 seed 101 at 7 cells it reproduces exactly the 3 chains of §100, with minimal span 13.

| circuit | m′ (class span) | chains found | exact window |
|---|---|---|---|
| depth 24, seed 101 | 27 | 3 on 7 cells (min span 13) | 12 sites |
| depth 24, seed 202 | 30 | 1 on 7 cells (span 13) | 12 sites |
| depth 32, seed 1 | 30 | 6 on 8 cells (min span 15) | 14 sites |
| depth 48, seed 1 | 33 (37) | 0 on 8 cells; 1 on 9 cells (span 17) | 16 sites |

> **Theorem (16 sites).** The depth-48 circuit `pumpq 48 · 1 0` satisfies the §100 conclusion for every observable on ≤ 16 consecutive sites, with the same rate. The window is sharp: the 17-site chain is pattern 8cc4226aa.

**C8, restated.** Window growth along a family ⟺ the quadratic class map Pσ: F2^{4w} → F2^{m′}/U has no nonzero zero below width ≈ c·m′, together with m′ → ∞ with depth (G′). The windows above track (m′ − 1)/2 within about one site.

## 103. dim U = 1 everywhere; the end-to-end induction route for C8 is dead

- **dim U = 1** on depth 24 (seeds 101, 202), depth 32 and depth 48. The rank of the a_k functionals is m′ − 1 in each case, so the chain classes are exactly span(z) and "thermal ⟺ not a chain" holds exactly on all four circuits.
- **Rank by offset** (classes mod z). Single components: 4. Offset 0 adds 6. Offset 1 adds 13 (depth 24) or 15 (depth 48). Offset 2 adds 3 or 11 and saturates (26 or 36 = m′ − 1). **Offsets ≥ 3 add nothing.** So every long-range cross form β(·,·,s), s ≥ 3, is a combination of the offset-0, 1, 2 forms. An induction on width through new end-to-end directions is impossible; the window is a purely nonlinear phenomenon.
- **s ↦ β_s.** It is not periodic, not eventually periodic, and satisfies no F2-scalar linear recurrence of order ≤ 8 (tested to s = 120–200). It is not 2-regular via a componentwise linear map either: rank[X|Y] = 2·rank X for both β_{2s} and β_{2s+1}.
- **Status of C8.** Windows track the random-quadratic-system prediction (m′ − 1)/2 sites. A proof needs a non-degeneracy principle for the chain system that is genuinely nonlinear. Nothing linear is available: the forms saturate by offset 2.

## 104. Decoupling C8: conjugation-dressed circuits and the collision lemma

**Why fixed-circuit Fourier fails.** The chain count at width w is 16^w·2^{−(m′−1)}·Σ_λ bias(Q_λ), and |bias| ≥ 2^{−2w} because rank Q_λ ≤ 4w. This cannot certify zero chains: it is the Chevalley–Warning wall again. Ensemble symmetries (cyclic layer shift, on-site conjugation) only trade v for a correlated string of the same circuit.

**Dressing.** Put M = C·M0·C^{−1}, with C an independent random TI Clifford circuit of depth d (layers: random Sp4(F2) on-site gate plus independent shifts in {−1, 0, 1} for each qubit species). M is a TI local Clifford circuit. Its m′ and U are those of M0, and v is a chain for M ⟺ C^{−1}v is a chain for M0.

**Collision data** (base: depth 24, seed 101, m′ − 1 = 26; 2^16 samples; collisions among projected classes of C·v; uniform ≈ 32; cmarg/pumpw.c BIAS):

| d | v = 1 | v = 5 | v = 21 |
|---|---|---|---|
| 1 | 7.75·10^7 | 7.74·10^7 | 8.08·10^6 |
| 4 | 6.27·10^6 | 6.16·10^6 | 5.37·10^5 |
| 8 | 3.29·10^5 | 3.27·10^5 | 3.38·10^4 |

The ratio is ≈ 2.0–2.2 per layer, steady: Σ_x p_{v,d}(x)^2 ≈ 2^{−1.07d}. Neither shifts alone (single-qubit strings just translate, and classes are translation-invariant) nor gates alone (saturates at one-cell orbits) mix. It is the combination, where gates mix the species and shifts separate them, that adds ≈ 1 bit per layer.

**Collision Lemma (conjecture).** For every nonzero string v of width ≤ W:
Σ_x p_{v,d}(x)^2 ≤ K·max(2^{−cd}, 2^{−(m′−1)}),
with c > 0 and K independent of v and of m′.

**Reduction (proved, given the lemma).**
- p_{v,d}(U) ≤ 2·(Σ p^2)^{1/2}.
- So E_C[#chain strings of width ≤ W for C M0 C^{−1}] ≤ 16^W · 2K^{1/2} · 2^{−(m′−1)/2}, once d ≥ (m′ − 1)/c.
- This is < 1 as soon as m′ ≥ 8W + O(1). Hence some dressed circuit has window ≥ W cells, found by a terminating search.

Therefore **C8 ⇐ (G′) [m′ → ∞ along base depth] + Collision Lemma.** The provable window is about m′/8 cells, against the observed ≈ m′/4: the square-root loss in the L2→point step.

## 105. Linearisation of the dressed chain event; the tail of Φ is linear-complexity random

**Linearisation (proved).** Let a(v) = v(y) v(1/y)^T, a Hermitian Laurent 4×4 matrix. Then:
- B_n(v) = tr(J M0^n a(v)), so class(v) = Φ(a(v)) for a fixed linear map Φ (§68, made explicit);
- a(Lv) = L a(v) L^† for each Clifford layer L;
- hence v is a chain for C M0 C^{−1} ⟺ Φ(C a(v) C^†) ∈ U.

**Fourier split.** Pr(chain) ≤ 2^{−(m′−1)} + max_{μ≠0} |E_C (−1)^{⟨f_{μ,d}, a(v)⟩}|, where f_{μ,d} = (μ·λΦ)∘Ad_C restricted to the window of a(v).
- **The windowed backward process is exact.** One layer moves offsets by ≤ 2 (the shift δ = s0 − s1 multiplies the cross-species blocks by y^{±δ}); the gate acts within each offset. So the functional restricted to window w + 2(d − l) depends only on the next window. No leakage.
- **C8 ⇐ (G′) + dual-walk mixing.** Dual-walk mixing: for each nonzero class functional f, f∘Ad_C restricted to the width-w window is 2^{−cd}-close to uniform. This bound is per-string, with no square-root loss (it improves §104).

**The tail of Φ.** Its offset blocks are the cross classes β_s(a, b). Berlekamp–Massey on 6 random scalar projections λ·β_s(a, b), s = 1..400 (depth 24, seed 101), gives linear complexity L(N) = N/2 ± 2 at N = 50, 100, 200, 400 in every case. This is the perfect (random) profile, consistent with Mérai–Winterhof for non-periodic automatic sequences (§46–47).

**Missing.** Maximal linear complexity is necessary for the tail to act as fresh randomness under random gates, but not sufficient. A proof needs a correlation-type bound on the tail: small biases of the tail's linear combinations along the offset patterns generated by random shift sequences.

## 106. The tail of Φ has a strong low-digit structured part

Data: depth 24, seed 101; s = 1..2000; 8 random scalar projections λ·β_s(e); z-scores of the bias over each residue class mod 2, 4, 8, 16, 3, 5, 7 (45 classes).
- Parity classes: |z| = 7.9, 9.2, 23.7, 9.4 on four of the projections.
- All other classes: |z| ≲ 3.1 (consistent with noise plus multiple testing).

So the BKM structured component of the tail sits in the lowest binary digit of the offset, as expected from Cartier's relation between β_{2s} and β_s. The tail is not pseudorandom on cylinders mod 2. The dual-walk mixing lemma therefore cannot follow from a plain pseudorandomness bound. Its proof must treat the parity-structured part explicitly: odd relative shifts δ move mass between parity classes, and that is the only randomness acting on the structured part. A plausible explanation of the observed per-layer rate ≈ 1/2 is that only the odd-δ events (prob 4/9 per layer) refresh the structured part. That rate is consistent with the data but untested.

**Mechanism test (§106 cont.).** Collision decay per layer:
- relative species shift δ = s0 − s1 forced to 0: **none** (flat from d = 1 to 8; gates plus a common shift stay in one-cell orbits);
- δ forced odd (±1): **≈ 2.3–2.6×** per layer, faster than the unrestricted ensemble (≈ 2.0–2.2×, where δ ∈ {−2, …, 2} and only δ = ±1 is odd).

So the whole mixing comes from the relative displacement of the two qubit species, interleaved with on-site gates. The dual-walk mixing lemma should be stated and proved for the ensemble "random on-site Sp4 gate, then relative shift δ = ±1". The relevant structure is how one odd relative shift moves the cross-species blocks of a(v) between offset parities. That interacts with the parity-structured tail of Φ found above.

## 107. NEW IDEA: the class map as a 2-adic Abel–Jacobi map; Castelnuovo–Severi bounds the window

**Dictionary (conjectural).**
- States are elements of the function field K of the spectral curve X: χ(t, y) = 0.
- D0 is the Cartier operator on differentials h dy/y.
- The class space (the D0-Fitting part) is the semisimple part of Cartier, i.e. the étale 2-torsion of the Jacobian. Because the involution y ↔ 1/y comes from symplecticity, it is that of the **Prym**.
- A string's class is the image of an associated degree-O(w) divisor in that étale 2-torsion, and chains are strings whose class lies in U.

**Evidence: m′ ≈ g/2 = dim Prym.** Genus via Newton-polygon interior points (valid if χ is nondegenerate):

| circuit | m′ | g | m′/g |
|---|---|---|---|
| d24 s101 | 27 | 47 | 0.57 |
| d24 s202 | 30 | 59 | 0.51 |
| d32 s1 | 30 | 55 | 0.55 |
| d48 s1 | 33 (span 37) | 69 | 0.48–0.54 |

**Window argument.**
- **Plain gonality fails.** y: X → P^1 has degree 4, so gon ≤ 4.
- **Castelnuovo–Severi.** A pencil of degree d on X not composed with y forces g ≤ 3(d − 1). So for deg(D_i) = k with 2k < g/3 + 1, the relation 2D1 ~ 2D2 is composed with y, and D1 − D2 is **vertical** 2-torsion (generated by half-fibres over branch points of y).
- **Conjecture 107.1.** Vertical étale 2-torsion = U (the chain class z is a half-fibre class).
- **Consequence.** If width-w strings give divisors of degree ≤ c·w, then window ≥ g/(6c) − O(1). The window is linear in the genus, and g grows with depth (Newton polygon), so C8 and (G′) would both follow.

**To check next.**
1. Nondegeneracy of χ, so that g is the true genus. Compute the 2-rank of the Prym (Hasse–Witt / Cartier–Manin on H^0(Ω)) and compare with m′ exactly.
2. Construct the divisor D_v from a string explicitly (from v(y), v(1/y) and the eigenvector line bundle of M), and verify class(v) = AJ_2(D_v) numerically.
3. Identify z as a half-fibre class.

**§107.1 Check 1 (Cartier–Manin; cmarg/hasse_witt.py, chimon.c).**
- **Method.** Toric Hasse–Witt for a Newton-nondegenerate χ: interior points u of Δ index H^0(Ω_X), and A[u][v] = coeff of the monomial 2v − u in χ. The stable space is V = image of A^128. The involution ι: (t, y) ↦ (1/t, 1/y) acts as u ↦ (4, 0) − u; it permutes the interior points and preserves V.

| circuit | g | 2-rank J(X) = dim V | dim V^ι | rank(ι+1) on V | m′ (full class span) |
|---|---|---|---|---|---|
| d24 s101 | 47 | 47 | 24 | 23 | 27 |
| d24 s202 | 59 | 53 | 27 | 26 | 30 |
| d32 s1 | 55 | 53 | 27 | 26 | 30 |
| d48 s1 | 69 | 69 | 35 | 34 | 37 |

- **Reading.** m′ = dim V^ι + (2 or 3) on all four circuits. The class space is (up to a bounded boundary term) the Cartier-stable part of the ι-invariant differentials, i.e. the 2-rank of J(X/ι), not the anti-invariant Prym. The bounded excess is presumably the log-pole contribution at y = 0, ∞ (states are h dy/y, so the right space is H^0(Ω(log D)) with boundary points). Next check: include the boundary lattice points of Δ and test for exact equality.
- **Consequence for the Castelnuovo–Severi plan.** Work on Y = X/ι. Y carries the induced map to P^1/(y ~ 1/y), of degree 4. (G′) ⟸ the 2-rank of J(Y) grows, which holds whenever g(Y) grows and Y stays (nearly) ordinary; here dim V^ι ≈ g/2.

**§107.2 Exact match.** Index Cartier by **all** lattice points of Δ (log differentials, boundary included), with A[u][v] = coeff(2v − u, χ), V = stable image, and ι: u ↦ (4,0) − u (cmarg/hasse_witt_log.py):

| circuit | #Δ∩Z² | dim V | dim V^ι | m′ |
|---|---|---|---|---|
| d24 s101 | 55 | 55 | 28 | 27 |
| d24 s202 | 67 | 61 | 31 | 30 |
| d32 s1 | 63 | 61 | 31 | 30 |
| d48 s1 | 75 | 75 | 38 | 37 |

**m′ = dim(V^ι) − 1 exactly on all four circuits.** The class space of the descent automaton is identified, up to one trivial direction, with the Cartier-stable ι-invariant log-differentials of the spectral curve: the 2-rank of the quotient Y = X/ι, plus its log boundary.

- **(G′) becomes classical.** m′ → ∞ ⟺ the Cartier-stable rank of the ι-invariant log forms grows. Since this is ≈ #(Δ∩Z²)/2 whenever the toric Hasse–Witt matrix is near-invertible (ordinarity), and Δ grows with depth, (G′) reduces to an ordinarity statement for the family of spectral curves.
- **Next.** Check 2, the divisor dictionary: realise class(v) as a 2-adic Abel–Jacobi image of a divisor of degree O(width), then apply Castelnuovo–Severi on Y.

**§107.3 Exact dictionary (verified).**
- **Adjugate formula.** adj(θ − M) is rank one with trace χ′(θ), and Euler's formula Tr(θ^k/χ′) = [k = 3] (k ≤ 3) gives
  B_n(v) = Tr_{K/F}(θ^n q_v(θ)/χ′(θ)), q_v(t) := v(1/y)^T J adj(t − M) v(y)   (deg_t ≤ 3).
- **Toric Cartier** on log forms ω_u = t^{u1} y^{u2} (dt/t ∧ dy/y)/χ acts as C(ω_u) = Σ_v [χ]_{2v−u} ω_v, valid for all u, including poles.
- **Verified (cmarg/toric_class.py, d24 s101).** Over 200 random strings, the classes C^{120}(t·q_v) and the automaton classes D0^{120}σ(v) have ranks 27, 27 and joint rank 27. The two class maps agree up to a fixed linear isomorphism. **The descent automaton is the toric Cartier operator of the spectral curve applied to the adjugate norm form t·q_v.**

**§107.4 Chain death time (corrected).** Number of Cartier steps until C^k(t q_v) = 0:
- d24 s101 chains: k = 3, 2, 3;
- d32 chains: k = 5, 4, 4, 5;
- d48 chain: k = 5;
- class-z chains never die (they land on the stable line spanned by z).

k ≈ log2(width): it is just the number of contractions needed to bring the support into Δ. On Δ, Cartier is (nearly) invertible (full rank on d24 s101 and d48), so a chain is a string whose contracted norm form arrives in Δ exactly at 0 or z. **There is no extra near-exactness rigidity.** The earlier "almost exact" reading was an artifact of contraction timing.

**Next.**
1. Find the minimal k over all chains of each circuit. Is it bounded by a constant?
2. Write t q_v ω ∈ ker C^k as an explicit exactness of the norm form, and look for Castelnuovo–Severi-type rigidity forcing a low-pole-order exact norm form to come from the y-map.

## 108. (G′) reduces to near-ordinarity of the spectral curves

- **Lemma 108.1 (proved).** In characteristic 2 any involution σ of an F2-space V has (σ + 1)^2 = 0. So rank(σ + 1) ≤ dim V/2 and dim V^σ ≥ dim V/2.
- **Corollary.** By §107.2, m′ = dim V^ι − 1 ≥ (|Δ ∩ Z²| − corank)/2 − 1, where corank = |Δ ∩ Z²| − (stable rank of the toric Hasse–Witt matrix). So **(G′) ⇐ |Δ| → ∞ and corank = o(|Δ|)**.
- **Data (cmarg/ordinarity.py, 3 seeds per depth).**

| depth | \|Δ\| | corank |
|---|---|---|
| 8 | 23–29 | 4, 4, 4 |
| 16 | 21–29 | 0, 6, 4 |
| 24 | 37–63 | 12, 2, 2 |
| 32 | 63–81 | 2, 6, 6 |
| 48 | 65–91 | 0, 2, 12 |
| 64 | 125–157 | 2, 4, 2 |

  The corank stays O(1) (≤ 12) while |Δ| grows, so the curves are near-ordinary.
- **Open.** A proof that corank = o(|Δ|) for an explicit family. Deuring–Shafarevich would give it if the y-map had a 2-group Galois closure, but the Galois group of χ over F2(y) is generically not a 2-group (the palindromic relation involves the bar involution, which is not in it). A direct argument on det of the toric Cartier matrix A[u][v] = [χ]_{2v−u} is needed, e.g. a triangular structure for a designed family.

**§108.1 Cartier as a one-variable matrix operator.** Write forms by t-columns, F = (f1, f2, f3) (Laurent polynomials in y; the vertex columns t^0, t^4 are single points). The toric Cartier operator is
  C(F) = Λ_y(N(y)·F),  N = [[c1, 1, 0], [c3, c2, c1], [0, 1, c3]],
with det N = c1 c2 c3 + c1^2 + c3^2. Using Λ(a·Λ(b)) = Λ^2(a^2 b):
  C^k F = Λ^k( N(y^{2^{k−1}}) ⋯ N(y^2) N(y) F ).
So (G′) ⟺ the Frobenius-semilinear operator Λ∘N has stable rank ≥ |Δ| − o(|Δ|) on the Δ-box. That is the unit-root rank of the rank-3 F-crystal (N, Λ).
- **Leading terms give only O(1).** Top-degree matrices survive Λ^k extraction, but they control only O(1) directions. Ordinarity is a global property of the F-crystal, not visible in leading terms.
- **Viable routes.**
  1. A random-matrix-type corank bound for circuit ensembles. Existence suffices for C8: Pr(corank ≥ k) ≤ 2^{−ck}.
  2. A designed family where N is congruent mod a high power of y to a matrix with an explicit unit-root crystal (e.g. N ≡ N0 constant invertible mod y^K).

**§108.2 The corank is a bounded local defect.**
- **Distribution (toric Hasse–Witt corank).**

| depth | circuits | mean \\|Δ\\| | mean corank | max corank | max ratio |
|---|---|---|---|---|---|
| 32 | 60 | ≈ 70 | 3.9 | 16 | ≈ 0.25 |
| 64 | 25 | 138 | 3.9 | 12 | 0.089 |

  The corank is always even. Its distribution does not change with depth while |Δ| doubles, so it is not proportional to the size of the curve. Heuristically this gives (G′): m′ ≥ (|Δ| − O(1))/2.
- **Not explained by:** gcd(c1, c3) (no relation); the repeated part of Res_t(χ, χ_t) (in char 2 it is always a perfect square, so useless); R = det(I+M) (squarefree by selection).
- **Fibre over y = 1.** χ(t,1) is either (t²+t+1)² or the irreducible quartic t⁴+t³+t²+t+1.
  - (t²+t+1)² fibres skew to large coranks: 0×5, 2, 6×6, 8, 12, 14.
  - Quartic fibres skew small: 0×8, 2, 2, 4, 4, 8, 8, 10.

  So y = 1 contributes but does not determine the corank.
- **Conjecture 108.2.** corank = Σ over places P of bounded degree of a local defect δ_P(fibre type of χ at P), each δ_P even and O(1). If true, (G′) is a theorem for every family with |Δ| → ∞, since the defect is bounded by the number of low-degree places with special fibres.
- **Next test.** Compute fibre types over the F4-points and the degree-2 and 3 places, and fit the corank as a sum.

**§108.3 Conjecture 108.2 refuted (cmarg/places.py).** 60 depth-32 circuits. Fibre repetition r_P = deg gcd(χ_P, χ_P′) over the residue field at y = 1, the F4-point, and both F8-points:
- circuits with r_P = 0 at all four places have coranks 0 (×7), 2 (×2), 6, 8, 10;
- circuits with heavy repetition (4, 4, ·, ·) have corank 0 just as often as 12 or 16.

The corank is **not** a sum of low-degree fibre-repetition defects. What remains:
- **Proved:** the corank's even parity (Lemma 108.1 style pairing).
- **Observed:** its distribution is independent of depth (mean 3.9 at depths 32 and 64).

(G′) therefore rests on that depth-independence, which is observed but unexplained. Its controlling invariant is not a low-degree-place quantity. Candidates: global p-adic invariants of the F-crystal (N, Λ), e.g. the slopes of its Newton polygon.

**§108.4 det N does not control the corank either (cmarg/detn.py).** Over 60 depth-32 circuits, the repeated-factor degree of det N = c1c2c3 + c1² + c3² correlates loosely with the corank, but corank 0 occurs with repeated degree 12–15 and corank 10 with repeated degree 0. Every simple algebraic invariant tested is excluded: gcd(c1, c3), the t-discriminant, R = det(I+M), fibre repetition at low-degree places, det N. The corank's controlling invariant is a global property of the F-crystal (N, Λ). (G′) stays heuristic: corank distribution independent of depth, mean 3.9.

## 109. Finite-size bounds from explicit anticommutation cliques

- **Progression cliques fail at finite size.** Sets {a·2^{jL′}} with small step L′ ≤ 4 break after J = 3–4 (cmarg/clique.c). Only steps that are multiples of the D0 period give infinite cliques, hence the astronomical constant of §100.
- **General cliques.** The averaging identity and the transplant lemma (§10) accept any time set inside the light cone. So take a clique in the Cayley graph of the anticommutation set A = {n : c(n) = 1} on [0, W], i.e. a set of times with all pairwise differences in A.
- **Randomized greedy search, depth-24 seed 101, single-cell strings (cmarg/clique2.c).**

| window | worst clique J (15 strings) | bound √(2/J) |
|---|---|---|
| [0, 2^10] | 10 | 0.45 |
| [0, 2^13] | 13 | 0.39 |

  J ≈ log2 W, about half the random-graph clique number 2 log2 W.
- **Finite-size statement (certified by explicit time lists).** On every ring whose light cone contains [0, 2^13] (L ≈ 2ρ·2^13 cells), every single-site Pauli P satisfies |<ψ|P|ψ′>| ≤ 0.39 for all eigenvectors ψ, ψ′ of every eigenbasis.
- **Limit.** Each string needs its own clique, so covering all strings on 16 sites by enumeration is infeasible. A uniform finite-size bound for the whole window needs a structural clique construction, or class-level certificates (c(n) depends on the raw state, not only on the class).
- **§109.1 Coverage extended.** Window [0, 2^12], 40 greedy trials per string. Worst clique: 12 over single-cell strings, 11 over all ≤ 2-cell strings (240). So every Pauli on ≤ 3 consecutive sites (any offset), and on 4 sites at even offset, has |<ψ|P|ψ′>| ≤ √(2/11) ≈ 0.43 in every eigenbasis on every ring whose light cone contains [0, 2^12]. Run time ≈ 4 min. Extending to 3 cells (≈ 3600 strings) is about an hour of compute.

## 110. Classification theorem for TI Clifford circuits with U = K

**Identity.** Choose Lp as a common multiple of the D0- and D1-orders on their Fitting parts, at least the nilpotency index. Then the pump condition with parameter a reads (the digits are those of 2^{Lp} − a, then of a − 1, then zeros):
  c_x(a·(2^{Lp} − 1)) = 1.
So U = {classes whose commutation sequence vanishes along the odd step 2^{Lp} − 1}, while K (Prop S) = {c_x ≡ 0}. K ⊆ U always. Classes in U \ K are odd-step chains.

**Odd-step chains hit the known odd-ring wall.** The no-go's isotropic group needs vanishing of the translate coefficients [y^{pk}]B_{pn}. Cartier descent supplies these for 2-power steps only. For the odd step 2^R − 1, vanishing is known only at y^0, and on rings with M | L the relevant translates are not multiples of 2^J (§7: "odd rings escape…"). Frobenius^R = id on F2[y]/(y^M − 1) gives the recurrence but not the translate vanishing.

**How typical U = K is** (cmarg/pumpu.c, NOENUM CLASSU, k ≤ 64):

| depth | U = K | failures |
|---|---|---|
| 8–16 (9 circuits, §103 set) | 6/9 | d12 s3 (K = 7, U = 8), d12 s5 (5, 7), d16 s2 (7, 8) |
| 24 | 39/40 | s23 (K = 13, U = 14) |
| 32 | 36/36 | — |
| 48 | 10/10 | — |

All failures have unusually large chain spaces (dim K ≥ 5). Raising k to 1024 does not change U on the low-depth failures.

> **Theorem (target).** If U = K (a finite, decidable condition), every local Pauli observable of the circuit is either thermal in every eigenbasis on every large ring (rate (log L)^{−1/2}), or a 2-adic chain and non-thermal on rings with 2^J | L.

**Remaining proof work** (no new ideas expected):
1. write out the periodicity/Krylov lemma;
2. the pump identity above, cleanly;
3. re-verify the §10 transplant/averaging chain in general form;
4. check that chain ⇒ non-thermal covers every class in K, including z-type classes.

## 111. Proof status of the classification; CORRECTION on sharpness claims

**Proved in general (items 1–3).**
1. **Periodicity/Krylov.** Take L a common multiple of the D0- and D1-orders on their Fitting parts, with L ≥ nilpotency indices + digits of a. The normalisation x = D0^{J0}σ (J0 ≥ nilp D0) lies in F0, so c_x(2^{jL}m) = c_x(m). The image of D1^{L−nb} lies in F1, where D1^L = I.
2. **Pump identity.** The times {a·2^{jL}}_{j<J} pairwise anticommute for all J ⟺ c_x(a(2^L − 1)) = 1. The computed U (a ≤ 64) is a superset of the true U, so the conclusion U = K is sound.
3. **Thermal direction.** Within the light cone (t ≤ (L_r − w)/2R), ring commutation equals line commutation. For any eigenvectors ψ, ψ′ of U in any eigenbasis, <ψ|P|ψ′> = J^{−1} Σ_j e^{−iφ t_j} <ψ|Q_{t_j}|ψ′>. For pairwise anticommuting Hermitian unitaries, ||Σ c_j Q_j|| ≤ √2 ||c||_2, hence |<ψ|P|ψ′>| ≤ √(2/J) with J ≈ log2(L_r/a)/L.

**So: for every TI Clifford circuit, a local Pauli whose class is not in U is thermal in every eigenbasis on every large ring.**

**Item 4 fails as stated (correction).**
- K (Prop S, chainp.c) only tests [y^0] of reachable descended states, i.e. [y^0] B′_m = 0 for all m: commutation with time-evolved copies along a 2-power progression, with no spatial translates.
- The no-go (§6–7: Lemma P′, doubling lemma) needs the F2[y^{±p}, M^p]-module Γ to be isotropic, i.e. [y^{pk}] B_{pn} = 0 for all k, n (Lemma 3: Λ^J B_{pn} ≡ 0). Isotropy on the ring needs the translate coefficients, because the ring pairing sums over wrap-arounds by multiples of L.
- K-membership does not give the translate coefficients: no reachable state's CT reads [y^{2^ℓ k}], k ≠ 0.

**Consequences.**
- The "sharp" claims of §100–102 are **unproved**. The 13-, 15- and 17-site strings found there are K-chains, and they have not been shown non-thermal. Correct statements: certified windows of 12, 12, 14 and 16 sites, sharpness open. §10's sharpness at width 6 has the same dependence, apart from the program.md ring checks.
- The classification is one-sided: not in U ⇒ thermal (proved). For the converse, either prove K-chain ⇒ non-thermal on 2^a rings, or replace K by the full-isotropy chain set Kfull ⊆ K (vanishing of the whole descended polynomials), which is what the no-go certifies.
- **Next.** Compute Kfull (the largest D-invariant subspace on which all coefficients of the first descended term vanish, not only y^0). If Kfull = K on the certified circuits, sharpness is restored; if Kfull ⊊ K, the true windows may be larger.

## §112 Stabiliser-tableau sign check of the chain strings (exact, rings L = 64, 128, 256)

Tool: `code/ti_clifford/cmarg/tableau.py` (canonical TI lift, Hermitian phase tracking; G_{p'} = <Q_{p'm}>, witness E = (1/T) sum over Q_t in +-G of the sign).

- At the dyadic p = 2^J from §111, -I lies in G for all four strings (6001d72, 6291562, e8a422b at depth 24 seed 101; 8cc4226aa at depth 48 seed 1). The dyadic witness is dead: sign-obstructed.
- The return period is T = 5*L/2 (depth 24) and 5L (depth 48). Taking p' = 5*2^k with p' | T makes -I leave G. Then E = 1/p' exactly, on every ring tested:
  6291562: p'=20 gives E = 1/20.  6001d72 and e8a422b: p'=40 gives 1/40.  8cc4226aa: p'=160 gives 1/160.
- The value is the trivial (generator-only) contribution and does not depend on L. If Lemma P' applies, each chain P therefore has an eigenstate with <P> >= 1/p'. Since the thermal bound sqrt(2/J) tends to 0, this would make these windows sharp.
- Status: this is numerical on 3 ring sizes. It is not yet a proof. Still needed: (a) a proof that -I is not in G_{p'} for all L in the progression (the factor 5 comes from the order of M(1)); (b) a check that Lemma P' needs only p' | T, not p' a power of 2.

### §112.1 Point (b) proved: the witness lemma needs no power of 2

**Lemma W.** Let U be a Clifford unitary on a ring, P a Pauli with U^T P U^{-T} = +P, and Q_t = U^t P U^{-t}. Let p' | T, G = <Q_{p'm}>, and suppose G is abelian with -I not in G. Put E = (1/T) sum over t with Q_t in ±G of the sign s(t). Then some eigenvector φ of U has <φ|P|φ> >= E.

*Proof.*
1. Ō = (1/T) Σ_{t<T} Q_t commutes with U, since UŌU^{-1} = (1/T)Σ Q_{t+1} and Q_T = Q_0. So U and Ō have a common eigenbasis, and for each φ in it, <φ|P|φ> = <φ|Ō|φ>, because φ is a U-eigenvector. Hence max_φ <φ|P|φ> = λ_max(Ō).
2. G is a stabiliser group, so its code projector Π is nonzero. Let ρ = Π/tr Π. Then tr(ρQ) = s for Q = sg with g in G, and tr(ρQ) = 0 for a Pauli Q not in ±G.
3. So λ_max(Ō) >= tr(ρŌ) = E. ∎

Nothing here uses p' = 2^J; the §6 dyadic structure was only needed to *produce* an isotropic G. With §112's data, every chain string has an eigenvector with <P> >= 1/p', for p' = 20, 40, 40 and 160, on every ring tested.

### §112.2 Point (a): wider ring scan for 6291562

Rings L = 32, 48, 64, 80, 96, 128, 160, 192, 256, 320 (non-dyadic ones included):
- p' = 20 works on all of them, with E = 1/20 exactly.
- On L ≡ 0 mod 3, p' = 12 also works, with E = 1/12.
- The only steps with -I in G are the pure powers of 2.

Conjecture: -I ∈ G_{p'} iff p' is a power of 2. Proof route: a product of generators can equal ±I only through a dependency f(M^{p'})v = 0 on the ring, with f ∈ F2[t]/(t^N − 1) and N = T/p'. The sign of that product is a quadratic form in f. A dyadic N makes t^N − 1 = (t − 1)^N purely inseparable, which plausibly forces the −1.

### §112.3 The sign obstruction, identified exactly (dyadic rings)

**Reduction.** g_m = Q_{p'm} are commuting Hermitian Paulis, so g_S g_{S'} = g_{SΔS'}. Hence the sign is a homomorphism σ: K → {±1} on the dependency ideal K = {f ∈ F2[t]/(t^N − 1) : f(M^{p'})v = 0}, with N = T/p'. Since U^{p'} conjugates g_m to g_{m+1}, σ is shift-invariant (σ(tf) = σ(f)), so σ kills (t − 1)K. Then −I ∈ G_{p'} ⟺ σ ≢ 1 on K.

**Data (kern.py).** Rings L = 32, 64; all four chain strings; every step p' for which G is abelian:
- if 5 | N, the dependency generator is Φ5(t)^{2^b}, with Φ5 = t^4 + t^3 + t^2 + t + 1, and its sign is −1;
- if N is a power of 2, then K = 0: the generators are independent, so −I ∉ G trivially.

The single obstruction is the five-term identity
  Q_0 · Q_{T/5} · Q_{2T/5} · Q_{3T/5} · Q_{4T/5} = −I.

**Universal order-5 structure (five.py).** For the depth-24 circuit on L = 16, 32, 64, 128, take W = U^{L/2} (T = 5L/2) and random Paulis of 1–4 cells:
- W^5 fixes every Pauli, with sign +1;
- every 5-orbit sums to the zero vector, i.e. Φ5(M^{L/2}) = 0 on the whole ring module.

The orbit product sign ε(P) is a quadratic invariant of P. It is ±i when the orbit does not commute, ±1 when it does, and −1 for all four chain strings.
Note that M(1) ∈ Sp4(F2) ≅ S6 has order 5, so it acts on F2^4 as multiplication in F16 and its minimal polynomial is Φ5. The data says M^{L/2} on the 2^a ring collapses to this constant order-5 action.

**Consequence (conditional on the two lemmas below).** On 2^a rings, choose p' = 5·2^c with p' | T. Then N = T/p' is a power of 2, K = 0, −I ∉ G, and Lemma W (§112.1) gives an eigenvector with ⟨P⟩ ≥ 1/p'. This holds for every L.

**Lemmas still to prove.**
- (L1) Φ5(M^{L/2}) = 0 on F2[y]/(y^L − 1)^4 for the depth-24 circuit (respectively M^{L} at depth 48). Plan: write M = M(1) + (y+1)B(y) and use (y+1)^L = 0 plus Frobenius.
- (L2) For N a power of 2, the vectors M^{p'm}v (m < N) are independent. Equivalently, the (t − 1)-part of the annihilator of v is all of (t − 1)^N.

Non-dyadic rings (L = 48) behave differently: there 5 | N with sign +1. They need a separate treatment.

### §112.4 L1 and L2 proved (both certified circuits, every 2^a ring)

Notation: ring of L = 2^a cells, z = y + 1, so F2[y^±]/(y^L − 1) = F2[z]/(z^L), a local ring. Tools: charpoly.py, b0.py.

**Data (exact).**
- Both circuits: χ(t; y=1) = Φ5(t) and M(1)^5 = I. So M(1) is fixed-point-free of order 5.
- Depth 24: c_i'(1) = 0 for every coefficient of χ. Also M^5 = I + z^2 C(z) with C(0) invertible (rank 4).
- Depth 48: M^5 = I + z C(z) with C(0) = I.
Write s = 2 (depth 24) or s = 1 (depth 48).

**L1.** Lemma 1 (Frobenius) gives Σ c_i(y^{L/s}) M^{iL/s} = 0.
- Put y^{L/s} = 1 + u. For s = 1, u = 0 on the ring. For s = 2, u^2 = y^L + 1 = 0 on the ring, and c_i(1+u) = c_i(1) + u·c_i'(1) = c_i(1) because c_i'(1) = 0.
- So Φ5(M^{L/s}) = 0 on the ring. ∎
- (A direct route: M^5 = I + z^s C, so M^{5L/s} = I + z^L C^{L/s} = I.)

**Period.** Let v have z-valuation r (r = 0 for all four chains: v(1) ≠ 0, checked from the hex codes).
- v(1) ≠ 0 and M(1) is fixed-point-free of order 5, so 5 | T.
- (I + z^s C)^{2^k} = I + z^{s2^k} C^{2^k} by Frobenius, since I and C commute. So the vector period is T = 5 · 2^k, where 2^k is minimal with s2^k + r ≥ L.
- This gives T = 5L/2 (depth 24) and T = 5L (depth 48), matching the tableau.

**L2.** Take p' = 5·2^c with p' | T, X = M^{p'}, N = T/p' (a power of 2).
- F2[t]/(t^N − 1) = F2[t]/((t − 1)^N) is local. So the dependency ideal K is nonzero iff it contains (t − 1)^{N−1} = Σ_{m<N} t^m, i.e. iff S = Σ_{m<N} X^m v = (1 + X)^{N−1} v vanishes.
- Now 1 + X = z^{s2^c} C^{2^c}, so S = z^{s2^c(N−1)} C^{2^c(N−1)} v.
- C(0) is invertible, so S has z-valuation exactly s2^c(N−1) + r = L − s2^c + r < L once r < s2^c. So S ≠ 0, K = 0, the generators are independent, and −I ∉ G. ∎

**What remains for the sharpness theorem on 2^a rings.**
- (L3) G_{p'} is abelian: ω(v, X^m v) = 0 on the ring for all m. This is checked numerically for L ≤ 256 but not proved.
- (L4) Return sign Q_T = +P. This is observed. If it failed, the repeated vector would put −I into G.

Given L3 and L4, Lemma W yields an eigenvector with ⟨P⟩ ≥ 1/p' (p' = 20, 40, 40, 160) on every 2^a ring, uniformly in L. Hence the 13/15/17-site chains are non-thermal, and the 12/14/16-site windows are sharp on dyadic rings.

### §112.5 L3, L4 and the exact witness: sharpness on dyadic rings, PROVED

**L3 (G abelian).** p = 2^J divides p' = 5·2^c (with c = J), so G_{p'} ⊂ G_p. Isotropy at the dyadic step p is a line condition.
- §7 Lemmas 1–2 reduce it to R_n = Λ^J B_{pn} = 0 for n = 0..3. That is exactly the D0-descent-to-zero count J computed by layers.c: J = 2, 3, 3, 5, giving p' = 20, 40, 40, 160.
- Transfer to any ring with p | L: the ring pairing is the sum of the line pairings over translates by multiples of L ⊂ pZ.
- So G_p, and hence G_{p'}, is abelian. ∎
- Consistent with kern.py: the smallest abelian dyadic steps found there are 4, 8, 8, 32.

**L4 (return sign).** M^T = (I + z^s C)^{L/s}·(M^5-part) = I on the whole ring module, so U^T has identity symplectic part. Hence U^T = (phase)·R for a Pauli R.
- U^T commutes with translations, so R's vector is r ⊗ (1,…,1).
- U^T commutes with U, so M fixes that vector. On constant vectors M acts as M(1), which is fixed-point-free, so r = 0.
- Thus U^T is a scalar, and Q_T = +P for every Pauli P. ∎

**Exact witness E = 1/p'.** Suppose Q_t ∈ ±G with t = p'q + r, 0 < r < p'. Then M^r v ∈ F2[X]v. Every f(X)v equals f(1)v + O(z^{s2^c}).
- If 5 ∤ r: mod z, M(1)^r v(1) ∈ {0, v(1)} is impossible, since M(1)^r − I is invertible.
- If r = 5r' with r' = 2^b·odd, b < c: M^r v = v + z^{s2^b}C(0)^{2^b}v(1) + O(z^{s2^b+1}). This has a nonzero z^{s2^b} term (C(0) invertible, v(1) ≠ 0), while f(X)v has none below z^{s2^c}. Contradiction.
- So only the t ≡ 0 mod p' contribute, each with sign +1, and E = 1/p'.

> **Theorem (sharpness on dyadic rings).** For the certified circuits (depth 24 seed 101; depth 48 seed 1) and every ring of L = 2^a cells with p' | T, each chain Pauli P (6291562, 6001d72, e8a422b; 8cc4226aa) has an eigenvector φ of U with ⟨φ|P|φ⟩ ≥ 1/p', where p' = 20, 40, 40, 160.
> Widths (from §100–102): the three seed-101 strings span 13–14 sites against the certified 12-site window of depth 24 seed 101; 8cc4226aa spans 17 sites against the 16-site window of depth 48 seed 1. So both windows (12 and 16 sites) are sharp along 2^a rings.

Inputs used: exact finite computations (characteristic polynomial and M^5 expansion via charpoly.py/b0.py; J via layers.c; v(1) ≠ 0 from the hex codes), plus §7 Lemmas 1–2 and Lemma W (§112.1). The ring-sweep numerics are now only a consistency check.
Not covered: rings that are not dyadic (L = 48 has 5 | N with sign +1 and different dependency structure). The theorem is stated along L = 2^a.

## §113 General non-thermality theorem on dyadic rings (abstracting §112)

The §112 argument uses only the following hypotheses, not the specific circuits.

- **(H1)** M(1) ∈ Sp_{2q}(F2) has odd order ℓ, and every nontrivial power M(1)^r is fixed-point-free on F2^{2q}. This is automatic when ℓ is prime and M(1) is fixed-point-free.
- **(H2)** M^ℓ = I + z^s C(z) over F2[y^±], with z = y + 1 and C(0) invertible.
- **(H3)** The local Pauli P (vector v, z-valuation r) generates an isotropic Γ at a dyadic step p = 2^J. That is, Λ^J B_{pn} ≡ 0 for n = 0..2q−1 (§7 Lemma 2).

> **Theorem 113.** Assume (H1)–(H3). Take c ≥ J with s·2^c > r, and put p' = ℓ·2^c. Then on every ring of L = 2^a cells with p' | T and L > s2^c + r, some eigenvector φ of U has ⟨φ|P|φ⟩ ≥ 1/p'. In particular, P is not thermal in every eigenbasis along dyadic rings.

*Proof.* This is §112.4–112.5 with 5 replaced by ℓ.
1. (H2) and Frobenius give vector period T = ℓ·2^k, where 2^k is minimal with s2^k + r ≥ L.
2. L4: U^T is a TI Pauli commuting with U, hence trivial by (H1). So Q_T = +P.
3. L3: G_{p'} ⊂ G_p is abelian by (H3) plus the transfer to rings.
4. L2: N = T/p' is a power of 2, and the orbit sum has z-valuation L − s2^c + r < L. So the generators are independent and −I ∉ G.
5. Exact witness: if ℓ ∤ r', use (H1) mod z; if r' = ℓ·2^b·odd with b < c, use the valuation s2^b. So E = 1/p'.
6. Lemma W (§112.1). ∎

**Combined with §111.** For a circuit satisfying (H1)–(H2) and a local class v:
- if v ∉ U, then v is thermal in every eigenbasis on all large rings (§111);
- if v satisfies (H3), then v is non-thermal on dyadic rings (Thm 113).

So the classification is complete on dyadic rings whenever "∉ U" and "(H3)" exhaust the local classes. The remaining gap is classes in U that are not dyadically isotropic. §110 found U = K in 85/86 deep circuits; whether K-membership is equivalent to (H3) still has to be checked.

The certified circuits satisfy (H1) with ℓ = 5 (M(1) has characteristic polynomial Φ5). They satisfy (H2) with s = 2 (depth 24) and s = 1 (depth 48).

## §114 K vs Kfull: K is strictly bigger, yet the extra chain is still non-thermal

**Test case.** Depth 24 seed 202 (`layers 24 202 24`), with 7-cell K-chain 1b38ddc (§100 exception list).
- χ(t; y=1) = t^4 + t^2 + 1 = (t^2 + t + 1)^2, so M(1) has no fixed vector. T = 3L on 2^a rings (ℓ = 3).
- The D0 descent of Bs(v) never reaches 0 (J > 200). So 1b38ddc ∈ K \ Kfull: **(H3) fails, and K ≠ Kfull on this circuit.**

**But the tableau still certifies non-thermality** (tableau.py, kern.py):

| L | abelian step p' with −I ∉ G | witness E |
|---|---|---|
| 32 | 12, 16, 24, … | 1/16 at p' = 16 |
| 64 | 16, 32, … | 12/192 = 1/16 |
| 128 | 16, 24, 32, … | 24/384 = 1/16 |

At p' = 16 there are dependencies ((t^2+t+1)-type), but σ = +1 on them, so −I ∉ G anyway.

**Consequences.**
- (H3) (line isotropy of all translates) is sufficient but not necessary. What Lemma W needs is *ring* isotropy of G_{p'} on 2^a rings, together with σ ≡ +1.
- The evidence now supports: **every K-chain is non-thermal on dyadic rings**, with a fixed step p' independent of L.
- The proof route for K \ Kfull cannot go through §7 translate-vanishing. It has to compute the ring pairing τ(y^{-1} v̄^T J X^m v) z-adically. The ring pairing ω_ring(a, b) equals the z^{L−1} coefficient of y^{-1} ā^T J b in F2[z]/z^L (since ⟨z^i⟩ = 1 for all i < L, so ⟨f⟩ = τ(f/y)). That coefficient depends on low-order z-data, which is where K's y^0 conditions should enter.

### §114.1 Ring isotropy as a finite automaton check, replacing (H3)

**Identity.** Let L = 2^a, and write n = Lq + r with r < L.
- Put S := D_{r_{a−1}} ⋯ D_{r_0} Bs(v), using the binary digits of r. Since Dd takes S_i to Λ(S_{d+2i}), S_q = Λ^a B_n.
- The ring pairing is ω_L(v, M^n v) = Σ_k [y^{kL}] B_n = Σ_k [y^k] S_q = S_q(1).
- y ↦ 1 is a ring map, so S_q(1) obeys the recurrence with coefficients c_k(1). Hence S_0(1) = … = S_3(1) = 0 forces S_q(1) = 0 for all q.

**Criterion (H3').** Let 𝒞_c be the closure of D0^c Bs(v) under D0 and D1. If every state in 𝒞_c has EV1 = 0, i.e. each component has an even number of terms (all S_i(1) = 0), then G_{2^c} is isotropic on every ring with 2^c | L = 2^a.
*Proof.* For n = 2^c m, the low c digits of r are 0. So S ∈ 𝒞_c, and the identity gives ω_L = 0. ∎
(H3) is the special case 𝒞_c = {0}.

**Computation (evc.c).**

| string | 𝒞_c | EV1 |
|---|---|---|
| 1b38ddc (depth 24, seed 202), c = 4 | 2 states | ≡ 0 |
| 6291562 (seed 101), c = 2 | {0} | ≡ 0 |
| 6001d72, e8a422b (seed 101), c = 3 | {0} | ≡ 0 |
| any of these, c = 0 | overflows (> 32k states) | violations |

## §115 Theorem: all §100 exception chains are non-thermal on dyadic rings

Generalisation of Theorem 113: replace (H1)–(H3) by the following.
- **(A)** M(1) has no eigenvalue 1. Let ℓ = ord M(1), and suppose M^ℓ = I + z^s C with C(0) invertible.
- **(B)** v(1) ≠ 0, and M(1)^r v(1) ≠ v(1) for every r with ℓ ∤ r. When M(1)^r has no eigenvalue 1 this is automatic, so it is a finite check.
- **(C)** (H3') holds at some c.

Then with p' = ℓ·2^c, on every 2^a ring with p' | T, some eigenvector has ⟨P⟩ ≥ 1/p'.

*Proof.* The §112.4–112.5 steps go through unchanged:
1. Period: T = ℓ·2^k.
2. L4: uses only that M(1) has no eigenvalue 1.
3. L3: (C), since G_{p'} ⊂ G_{2^c}.
4. L2: valuation, N a power of 2.
5. Exact witness: residues r with ℓ ∤ r are excluded mod z by (B); r = ℓ·2^b·odd with b < c is excluded by valuation.
6. Lemma W. ∎

**Seed 202 data.**
- M(1) has order 6, with characteristic polynomial (t^2 + t + 1)^2. M(1)^3 is an involution, so it has eigenvalue 1.
- M^6 = I + z^3 C with C(0) invertible (rank 4); s = 3, so T = 3L.
- v(1) for 1b38ddc is (0, 0, 1, 1), and M(1)^3 v(1) = (1, 1, 1, 0) ≠ v(1). So (B) holds. The residues r ≡ 1, 2, 4, 5 mod 6 have no eigenvalue 1.
- c = 4 gives p' = 96, so the witness is ≥ 1/96 (numerically, the step-16 group already gives 1/16).

> **Corollary.** All four 7-cell exception chains of §100 (6001d72, 6291562, e8a422b at seed 101; 1b38ddc at seed 202) are non-thermal on every sufficiently large 2^a ring. So the 12-site windows of both depth-24 circuits are sharp along dyadic rings, as is the 16-site window at depth 48 (§112.5).

**Open:** K ⟹ (H3') in general? K asks [y^0] S_q = 0 on the closure of the normalised class, while (H3') asks S_q(1) = 0. The light-cone argument shows that states reached with q = 0 and r inside the cone are constants, so there the two agree. The general implication is the last step to "K-chain ⟹ non-thermal".

### §115.1 K ⟹ (H3'): exhaustive test, no failures

Tool: kt.c. It enumerates every Pauli string on ≤ 3 cells, keeps those that are K-chains (`ischain`), and searches for c ≤ 12 with an EV1-clean closure 𝒞_c.

| circuits | K-chains | (H3') holds | fails | undecided |
|---|---|---|---|---|
| depth 8: s1, s2, s3, s4 | 6 + 13 + 0 + 1 | all | 0 | 0 |
| depth 10: s1, s2 | 1 + 1028 | all | 0 | 0 |
| depth 12: s1, s2, s3, s5, s7, s9 | 0 + 0 + 1096 + 448 + 1 + 0 | all | 0 | 0 |
| depth 16: s2, s4 | 624 + 0 | all | 0 | 0 |
| §100 exceptions (depth 24) | 4 | all | 0 | 0 |

That is **3,222 / 3,222 K-chains satisfy (H3')**, including several circuits with large K (the §110 failure set d12 s3, d12 s5, d16 s2).

**Precise conjecture (linear algebra on the automaton).** Let 𝒱 be the D0/D1-invariant span of reachable states from K-classes. CT (y^0 of component 0) vanishes on 𝒱. Claim: for c ≥ c0, the functionals EV1_i (sum of the coefficients of component i) vanish on D0^c 𝒱.

**Reduction notes.**
- For any state S: (D_d S)_i(1) is the sum of the even-exponent coefficients of S_{d+2i}. So EV1 on the closure is equivalent to all even- and odd-exponent sums vanishing.
- Because the recurrence spreads support, the closure need not collapse to constants. 1b38ddc's closure is 2 non-constant states.

**If true, combined with §111 and §115:** for TI Clifford circuits with U = K satisfying (A)–(B), every local Pauli is either thermal in every eigenbasis on all large rings, or non-thermal on all large 2^a rings.

## §116 K-chain ⟹ non-thermal on dyadic rings (no isotropy beyond the light cone needed)

**Observation.** Lemma W never uses U^{p'}-invariance of G. For any abelian group G of Paulis with −I ∉ G, take ρ = Π_G / tr Π_G. Then tr(ρQ) is s if Q = s·g with g ∈ G, and 0 for every other Pauli. (tr(Q g) ≠ 0 forces Q ∝ g, and a Hermitian Q commuting with a Hermitian g cannot equal ±i·g.) Hence λ_max(Ō) ≥ (1/T) Σ_{t : Q_t ∈ ±G} s(t).

So G may be generated by a **short window** of the orbit, short enough to lie inside the light cone. There, ring commutation equals line commutation, which K controls.

**Setup.**
- Ring L = 2^a, z = y + 1.
- Hypotheses (A) and (B) of §115: M(1) has no eigenvalue 1; ℓ = ord M(1); M^ℓ = I + z^s C with C(0) invertible; and v's leading z-coefficient is not fixed by any M(1)^r with ℓ ∤ r.
- v ∈ K, so c_v(2^{J0} n) = 0 for all n, where J0 is the normalisation depth of Prop S. Every CT in the closure of D0^{J0}Bs(v) vanishes, and [y^0] Λ^{J0} B_{2^{J0} n} = c_v(2^{J0} n).
- Put p' = ℓ·2^c with c ≥ J0 and s2^c > r (r = z-valuation of v), and X = M^{p'} = I + z^{s2^c} D with D(0) invertible.
- Vector period T = ℓ·2^k, where 2^k is minimal with s2^k + r ≥ L. Put N = T/p' = 2^{k−c}.
- **Window:** W := min(⌊(L − w)/(R p')⌋, N/2), where w is the width of v and R the spread per step. G := ⟨Q_{p'm} : 0 ≤ m < W⟩.

**(i) G is abelian.** For m, m' < W, ω_ring(Q_{p'm}, Q_{p'm'}) = ω_ring(v, M^{p'd}v) with |d| < W. B_{p'd} is supported in |e| ≤ p'|d|R + w < L, so no wrap-around term survives. The ring pairing is therefore the line value c_v(p'd) = 0, since 2^{J0} | p'd.

**(ii) The generators are independent, so −I ∉ G.** Suppose f(X)v = 0 with 0 ≠ f, deg f < W. Write f = Σ_j g_j (t − 1)^j and let j0 be the least j with g_j ≠ 0. Then f(X)v = z^{j0 s2^c}(D(0)^{j0} v_lead + O(z)), whose valuation is j0 s2^c + r ≤ (W − 1)s2^c + r < N s2^c/2 + r ≤ s2^{k−1} + r < L. So it is nonzero. Contradiction.

**(iii) Exactness: the only t with Q_t ∈ ±G are t = p'm, m < W, each with sign +1.**
- *t = p'q + r', 0 < r' < p'.* Excluded exactly as in §112.5, using (B) mod z when ℓ ∤ r', and valuation s2^b < s2^c when r' = ℓ2^b·odd.
- *t = p'q with W ≤ q < N.* Then (X^q + g(X))v = 0 for some deg g < W. By the valuation in (ii), (t − 1)^{j*} | t^q + g, where j* = ⌈(L − r)/(s2^c)⌉ > N/2 (minimality of 2^k). So g ≡ t^q mod (t − 1)^{j*}, i.e. g = Σ_{i<j*} C(q, i)(t − 1)^i. By Lucas, deg g is the largest submask i of q with i < j*.
  - If q < j*, that submask is q itself ≥ W.
  - If q ≥ j* > N/2, then N/2 is a submask of q and N/2 < j*, so deg g ≥ N/2 ≥ W.
  Either way deg g ≥ W, a contradiction.
- So E = W/T exactly.

> **Theorem 116.** Let U be a TI Clifford QCA satisfying (A), and P a local Pauli whose class lies in K and satisfies (B). Then on every ring of L = 2^a cells there is an eigenvector φ of U with
>   ⟨φ|P|φ⟩ ≥ W/T ≥ min( s/(2ℓ R p'), 1/(4ℓ·2^c) ) − O(1/L),
> a positive constant independent of L. In particular P is not thermal in any eigenbasis-uniform sense along dyadic rings.

**Consequences.**
1. (H3), (H3') and the §115.1 conjecture are **no longer needed**. Every K-chain is non-thermal under (A) and (B).
2. **Classification (dyadic rings).** Take a TI Clifford circuit satisfying (A) with U = K, and a local Pauli P satisfying (B). Then P is thermal in every eigenbasis on all large rings ⟺ P ∉ U. (⇐ is §111. ⇒ is Thm 116.)
3. **Correction to §112.4/§115.** The full-orbit independence (L2) needs s·2^c(N − 1) + r < L. This holds for s ≤ 2 but **fails for s = 3** (seed 202, where dependencies indeed appear). Theorem 116's window G avoids this, so the §115 corollary for 1b38ddc stands via Thm 116, with a smaller explicit constant.

### §116.1 How common is (A)? (checkA.py)

Sample: 100 random circuits (layers D seed 0), depths 8, 12, 16, 24, 32, seeds 1–20.
- None has M(1) with eigenvalue 1. (The sqfree filter is in force; ord M(1) ∈ {3, 5, 6}: 16 / 51 / 33.)
- **(A) holds in 90/100.** In the other 10, the first nonzero z-coefficient C(0) of M^ℓ − I is singular.

Extending Thm 116 to singular C(0) needs the valuation step to track v_lead through the z-adic Smith form of M^ℓ − I. Only the independence and exactness steps use invertibility.

### §116.2 Dropping invertibility of C(0): hypothesis (A') suffices

Let A := M^ℓ − I over F2[z]/(z^L). For L = 2^a, the Frobenius identity gives X − I = A^{2^c}.

**Valuation facts.**
- val(Aw) ≥ val(w) + s, since s ≥ 1 is the z-adic order of A. So valuations along A^n v are strictly increasing.
- val(Aw) ≤ val(w) + δ, where δ := val_z det A < ∞. This comes from A·adj A = det A.
- Hence A^n v ≠ 0 for n < (L − r)/δ. Let 2^k be minimal with A^{2^k} v = 0 (vector period T = ℓ2^k). Then (L − r)/δ ≤ 2^k ≤ 2L/s, so T ≍ L.

**§116 steps, redone with j\* := min{j : A^{j2^c} v = 0} in place of explicit valuations.**
- j\* > N/2, because A^{2^{k−1}} v ≠ 0 and the A^n v vanish monotonically once they reach 0.
- (ii) Independence: write f(X)v = Σ_{j ≥ j0} g_j A^{j2^c} v. Valuations strictly increase, so the lowest term survives whenever j0 < j\*. Since deg f < W ≤ N/2 < j\*, f(X)v ≠ 0.
- (iii) Grid times: h(X)v = 0 forces (t − 1)^{j\*} | h. The Lucas argument is unchanged.
- (iii) Off-grid times r' = ℓ2^b·odd with b < c: (I + A)^{2^b·odd} − I = A^{2^b} + (strictly higher valuations). Every f(X)v − f(1)v has valuation ≥ val(A^{2^c} v) > val(A^{2^b} v). Off-grid times with ℓ ∤ r' are handled mod z^{r+1} by (B).

**Revised hypotheses.**
- **(A')** M(1) has no eigenvalue 1, and det(M^ℓ − I) ≠ 0.
- **(B)** For ℓ ∤ r', M(1)^{r'} v_lead ≠ v_lead. This is a finite check.

The constant becomes W/T ≥ c(ℓ, R, δ, s, p') > 0.

**Frequency (checkA2.py).** det(M^ℓ − I) ≠ 0 in **100/100** sampled circuits (depths 8–32), and none of them has eigenvalue 1 at y = 1. So (A') holds throughout the sample.

> **Theorem 116'.** Let U be a TI Clifford QCA satisfying (A'), and P a local Pauli in K satisfying (B). Then P is non-thermal on all large 2^a rings, with an explicit L-independent constant. Together with §111: for every sampled circuit with U = K, a local Pauli satisfying (B) is thermal in every eigenbasis on all large rings iff its class is not in U.

## §117 The odd-step chains (U \ K) are non-thermal too: classification thermal ⟺ ∉ U

**Input from §110–111.** Let x = D0^{J0} σ be the normalised class. Then x ∈ U ⟺ c_x(a(2^{Lp} − 1)) = 0 for every a ≥ 1, and c_x(n) = c_v(2^{J0} n). Put o := 2^{Lp} − 1 (odd). So v ∈ U gives c_v(2^{J0}·o·a) = 0 for all a ≥ 1.

**Window group.** Take p' := ℓ·2^c·o with c ≥ J0, and G := ⟨Q_{p'm} : m < W⟩ with W inside the light cone. Every difference p'd is a multiple of 2^{J0}·o, so G is abelian by the same light-cone step as §116(i).

**Generators.** Let B := A^{2^c} = (I + A)^{2^c} − I, so M^{ℓ2^c} = I + B and X = (I + B)^o. Since o is odd, X − I = B·(I + O(B)), so valuations along (X − I)^j v strictly increase exactly as along B^j v. With j\*(B) as in §116.2, the independence argument (ii) is unchanged.

**Exactness: new residues.** Write t = p'q + r'. The cases ℓ ∤ r' (by (B)) and r' = ℓ2^b·odd with b < c (by valuation) are unchanged. New case: r' = ℓ2^c·u with 0 < u < o (and the grid case, which is u = 0 with q ≥ W). Then Q_t ∈ ±G means
  (1+B)^{u + oq} v = g((1+B)^o) v,   with deg g < W.
In F2[[s]] with s ↔ B (ann v = (s^{j\*})), put T' := (1+s)^o − 1 = s·unit. Then (1+s)^{u+oq} = (1+T')^{x}, where x := q + u/o ∈ Z_2. So g must agree with Σ_i C(x, i) T'^i mod T'^{j\*}. By Lucas over Z_2, C(x, i) is odd iff the binary digits of i are a submask of those of x.
- For 0 < u < o, x is a non-integer 2-adic rational. Its binary expansion is eventually periodic with period π | ord_o(2), and it has infinitely many 1s. So within any 2^{⌈log2 π⌉+1}-aligned block of exponents there is an i ⊆ x. Taking W ≤ N/2^{π+2} gives an i with W ≤ i < N/2 < j\* and C(x, i) odd. So deg g ≥ W: contradiction.
- For u = 0 and W ≤ q < N, this is the §116 Lucas argument.

So again E = W/T, with T ≍ L, and W ≍ L divided by constants (ℓ, R, δ, s, 2^c, o, 2^π).

> **Theorem 117 (classification on dyadic rings).** Let U be a TI Clifford QCA satisfying (A'), and P a local Pauli satisfying (B).
> - If the class of P is not in U, then P is thermal in every eigenbasis on every large ring, with rate (log L)^{−1/2} (§111).
> - If the class of P is in U, then on every large ring of 2^a cells some eigenvector has ⟨P⟩ ≥ c(U, P) > 0 (Thm 116' for K, Thm 117 for U \ K).
> No U = K assumption is needed. (A') held in 100/100 sampled circuits. (B) is a finite per-string check.

**Remaining gaps.**
1. Paulis failing (B): v_lead fixed by some M(1)^{r'} with ℓ ∤ r'.
2. Non-dyadic rings. The window group's abelianity is ring-independent. Independence can be checked in the y = 1 local component (length 2^{v2(L)}). Exactness then picks up aliasing from q mod N_loc, which needs the odd components. Along L = m·2^a with m fixed this looks manageable, but it is not done.
3. "Thermal" in §111 is "in every eigenbasis", while the non-thermal side exhibits one eigenvector. These match the Strong ETH definition used throughout.

### §117.1 Hypothesis (B) is removable

Let ℓ_v := min{r ≥ 1 : M(1)^r v_lead = v_lead}. It divides ℓ, and {r : M(1)^r v_lead = v_lead} = ℓ_v Z.

Work on the cyclic module 𝓜 := F2[[z]][M]·v. It is a submodule of F2[[z]]^4, hence free of rank d = dim V0, where V0 = span{M(1)^i v_lead}.
- 𝓜 reduces mod z onto V0, and M(1)^{ℓ_v} = I on V0. So on 𝓜, M^{ℓ_v} = I + A_v with A_v ≡ 0 mod z.
- A_v is injective on 𝓜: M^ℓ − I = (I + A_v)^{ℓ/ℓ_v} − I = A_v·h(A_v), and M^ℓ − I is injective by (A'). Hence δ_v := val det(A_v|𝓜) < ∞.

Now run §116–117 with ℓ → ℓ_v, A → A_v, δ → δ_v, and every computation inside 𝓜:
- Off-grid residues with ℓ_v ∤ r' are excluded mod z by minimality of ℓ_v. So (B) holds automatically.
- The return-sign step L4 still uses only that M(1) has no eigenvalue 1, which is (A').

> **Theorem 117' (classification on dyadic rings).** Let U be a TI Clifford QCA with M(1) having no eigenvalue 1 and det(M^ℓ − I) ≠ 0. Then for every local Pauli P:
> P is thermal in every eigenbasis on every large ring ⟺ [P] ∉ U. Moreover, if [P] ∈ U, some eigenvector has ⟨P⟩ ≥ c_P > 0 on every large 2^a ring.

Both hypotheses held in 100/100 sampled circuits (§116.1–116.2).

## §118 Twisted witness; a sign gap closed; rings L = m·2^a

**Gap found in §116–117.1.** These sections averaged over the vector period T_vec of v and used Q_{T_vec} = +P. The L4 argument only gives U^{T_full} = scalar, where T_full is the period of the whole ring module. When T_vec < T_full (possible once r > 0, or with ℓ_v < ℓ, or with singular C(0)), the return sign σ := sign(Q_{T_vec}/P) is not controlled. If σ = −1, the untwisted witness is exactly 0.

**Twisted Lemma W.** Let T = T_full (so Q_T = +P by L4) and θ ∈ (2π/T)Z. Put Ō_θ := (1/T) Σ_{t<T} e^{−iθt} Q_t.
- Then U Ō_θ U† = e^{iθ} Ō_θ, so Ō_θ = Σ_λ Π_{λe^{iθ}} P Π_λ, a direct sum of blocks between distinct eigenspace pairs.
- Hence ||Ō_θ|| = max_λ ||Π_{λe^{iθ}} P Π_λ||. This norm is attained as |⟨ψ|P|ψ'⟩| for eigenvectors ψ, ψ' of U, in a suitable eigenbasis of each eigenspace.
- For any abelian G with −I ∉ G: ||Ō_θ|| ≥ |tr(ρ_G Ō_θ)| = |(1/T) Σ_{t : Q_t ∈ ±G} s(t) e^{−iθt}|.
- With θ = 0 this is Lemma W (a diagonal element). With θ ≠ 0 it bounds an off-diagonal element, which is still non-thermal in the §111 sense (§111 bounds all |⟨ψ|P|ψ'⟩|).

**Repaired count.** In §116–117.1, the y = 1 component argument shows that Q_t ∈ ±G forces Q_t = ±Q_{p'q0} with q0 < W, i.e. t ≡ p'q0 (mod T_vec). So
  tr(ρŌ_θ) = (1/T) Σ_{m<W} e^{−iθp'm} Σ_{j < T/T_vec} (σ e^{−iθT_vec})^j.
- If σ = +1, take θ = 0.
- If σ = −1, take θ = π/T_vec (T/T_vec is even, since Q_T = +P).
In both cases |tr(ρŌ_θ)| = (1/T_vec)·|Σ_{m<W} e^{−iθp'm}| ≥ (W/T_vec)·cos(π p'W/T_vec). Shrinking W so that p'W ≤ T_vec/3 gives ≥ W/(2T_vec). This is a constant on dyadic rings. **§116–117.1 hold with this repair.**

**Rings L = m·2^a, m odd and fixed.** F2[y]/(y^L − 1) = Π_{φ | y^m − 1} F2[y]/(φ^{2^a}).
- Window abelianity is ring-independent (light cone).
- Independence and exactness: project to the φ = y + 1 component F2[z]/(z^{2^a}) and run §116–117.1 there, with N_loc ≍ 2^a. The component argument shows that Q_t ∈ ±G forces g = t^{q0}, i.e. M^t v = M^{p'q0} v on the whole ring, i.e. t ≡ p'q0 (mod T_vec). The count above applies verbatim.
- L4 on any ring: a translation-invariant vector is r·Σ_i y^i, on which M acts as M(1). This has no eigenvalue 1, so U^{T_full} is a scalar.
- T_vec ≤ C(m, U)·2^a, since each odd component has period ≤ (order of M mod φ)·2^a. Hence the bound is ≥ c(m, U, P) > 0 for all large a.

> **Theorem 118.** Under (A'), for every local Pauli P with [P] ∈ U and every fixed odd m, there are c > 0 and a0 such that on every ring of L = m·2^a cells, a ≥ a0, some eigenvectors ψ, ψ' of U satisfy |⟨ψ|P|ψ'⟩| ≥ c.
> So thermal ⟺ [P] ∉ U holds along every family L = m·2^a, not just dyadic L.

**Still open:** uniformity in m (c may decay with m), i.e. rings with growing odd part. In particular the classic odd rings (a = 0) are untouched; there the y = 1 component has length 1 and the valuation machinery is empty.

## §119 Odd rings: first data (depth 24 seed 101)

**Periods (per.py).** Odd L: T = 315, 315, 5115, 4095, 69615, 65535 for L = 7, 9, 11, 13, 15, 17, roughly 2^L. That is the order of M over the fields F2[y]/φ. Dyadic L: T ≍ L.

**Best abelian witness** over all steps p' | T (tableau.py; chain 6291562):

| L | best E | form |
|---|---|---|
| 7 | 7/315 | L/T |
| 9 | 9/315 | L/T |
| 11 | 11/5115 | L/T |
| 13 | 13/4095 | L/T |

The optimum has N = L generators (presumably the translate structure). So every stabiliser witness decays like L/2^L on odd rings.

**Exact ||Ō|| = max over eigenspaces of ||Π_λ P Π_λ||** (onorm.c, power iteration on 2^{2L} dimensions):

| L | chain 6291562 | single-site Pauli |
|---|---|---|
| 7 (odd) | 0.107 | 0.105 |
| 8 (dyadic, T = 20) | 0.551 | — |
| 9 (odd) | 0.117 | 0.122 |

On odd rings the chain is indistinguishable from a provably thermal single-site Pauli at these sizes, while on the dyadic ring it is far larger. The sizes are too small to see an asymptotic trend: the chain is 7 cells wide and L = 11 needs about 10^11 operations.

**Conjecture 119.** For circuits satisfying (A'), along odd L every local Pauli (including U-classes) is thermal in every eigenbasis: ||Ō|| → 0.
- If true, this is **Strong ETH for an explicit TI Clifford circuit along odd ring sizes**, with the dyadic failure being purely 2-adic.
- What a proof needs: an upper bound on ||Ō|| for orbits of length ≈ 2^L. That means a thermal mechanism beyond the light cone, using the semisimple decomposition F2[y]/(y^L − 1) = Π fields, where M acts as Sp_4 of each field.

## §120 Odd rings: Strong ETH reduces to exponential sums over orbits

**Heuristic match.** On odd rings, ||Ō|| ≈ 2/√T, the norm of a Pauli compressed to a random subspace of relative dimension 1/T.
- L = 7: 2/√315 = 0.113, measured 0.107.
- L = 9: 0.113, measured 0.117.
- L = 8 (dyadic): 2/√20 = 0.45, measured 0.55.
So the data are consistent with eigenspaces behaving like random subspaces. With T ≈ 2^L, this predicts ||Ō|| ≈ 2^{−L/2}.

**Algebra size (wdim.py).** W = span of the orbit {M^t v}. Its dimension d and the radical of ω|W:

| L | 7 | 9 | 11 | 13 | 15 |
|---|---|---|---|---|---|
| d | 22 | 25 | 44 | 40 | 60 |
| rad (chain 6291562) | 0 | 1 | 0 | 4 | 0 |

The Q_t generate a C*-algebra with a faithful representation of dimension D' = 2^{(d + rad)/2}.

**Moment lemma (proved).** For every k ≥ 1 and every θ,
  ||Ō_θ||^{2k} ≤ D' · τ((Ō_θ^† Ō_θ)^k) ≤ D' · E_k / T^{2k},
where E_k := #{(t_1..t_{2k}) : Σ M^{t_i} v = 0}.
- By Fourier on W: E_k = |W|^{−1} Σ_χ |Ŝ(χ)|^{2k}, with Ŝ(χ) = Σ_{t<T} (−1)^{χ(M^t v)}.
- With θ ≠ 0 the same bound controls the off-diagonal elements (twisted Lemma W, §118). So a bound ||Ō_θ|| → 0 uniform in θ is **full Strong ETH in every eigenbasis**.

**What is needed (exponential sums over linear recurrences).**
- F2[y]/(y^L − 1) = Π_φ K_φ, and the orbit coordinates are linear recurrence sequences with characteristic roots in extensions of the K_φ.
- Required: for characters χ "seeing" a set of components of total size q_χ, |Ŝ(χ)| ≤ T·q_χ^{−ε}. Then Σ_χ |Ŝ|^{2k} is dominated by χ = 0 for k ≍ 1/ε, and
  ||Ō_θ|| ≲ (D'/|W|)^{1/2k} + o(1) = O(|W|^{−1/4k}·2^{rad/4k}).
- This is the regime of Bourgain's (and Bourgain–Glibichuk–Konyagin's) bounds for sums over multiplicative subgroups of size ≥ q^δ, and their multi-term extension (Bourgain 2005, "sums of exponential functions"). Here T ≈ 2^L, which is ≥ q^δ for the large components.
- Characters seeing only small components (the y = 1 component F2^4 on which M(1) has order ℓ, the F4-component when 3 | L, …) do give |Ŝ| ≍ T. For example, at L = 9 the maximum is |Ŝ| = T (energy.py), which is the radical. But there are only 2^{O(small)} of them, and they contribute O(2^{small}/|W|) to E_k / T^{2k}, which is negligible next to 1/D'.

**Numbers at small L (energy.py, chain 6291562).**
- E_2/T^2 = 7.7 and E_3/T^3 ≈ 150 at L = 7, 9.
- The resulting bounds (≈ 0.66 at L = 7, k = 3) are not yet below 1. These sizes are far from asymptotic.

**Status.** Strong ETH (every eigenbasis, diagonal and off-diagonal) on odd rings for TI Clifford QCA with (A') is reduced to one exponential-sum estimate for orbits of M on ⊕_φ K_φ^4. That estimate is a known-type theorem in additive combinatorics, but its hypotheses (multiplicative orders of the eigenvalue ratios in each component being ≥ q^δ) must be verified along odd L, and that is a number-theoretic condition on the orders of M mod φ. This is the next target.

### §120.1 What the exponential-sum input actually needs, and where it stops

The component fields are K_φ = F2[y]/φ for φ | y^L − 1, with [K_φ : F2] = ord_{L_φ}(2).

**Case 1: ord_L(2) small.** Example: L = 2^k − 1, where every K_φ ≅ F_{2^k} with k ≈ log2 L. Then no component is large, so the Bourgain / BGK subgroup bounds say nothing. The orbit is a CRT-type product over about L/k small components. Whether |Ŝ(χ)| is small is then a question of approximate independence across components with non-coprime periods. This is not covered by any theorem I know. L = 7 (components F2, F8, F8) is of this type.

**Case 2: L prime with 2 a primitive root mod L** (L = 11, 13, 19, 29, 37, …; infinitely many under Artin's conjecture). Then y^L − 1 = (y + 1)·Φ_L with K = F_{2^{L−1}}, and the orbit lives in F2^4 ⊕ K^4.
- Ŝ(χ) is a sum Σ_t ψ(Σ_i c_i α_i(ζ)^t) over the eigenvalues α_i(ζ) of M(ζ). This is exactly the multi-term setting of Bourgain (2005).
- Hypothesis needed: ord(α_i(ζ)) ≥ q^δ and ord(α_i/α_j) ≥ q^δ, with q = 2^{L−1}.
- Data: T = 5115 at L = 11 (q = 1024) and T = 4095 at L = 13 (q = 4096), consistent with orders ≈ q^{1+}.
- **Proving** ord(α(ζ)) ≥ q^δ for an explicit algebraic function α of a root of unity is an open-type problem. Known unconditional lower bounds for such orders (Gao; Voloch; Popovych, for elements like ζ + ζ^{−1}) are only exp(c√L)-type. That is far below what Bourgain's theorem needs over non-prime fields.

**Honest status.**
- The odd-ring Strong ETH conjecture is reduced (§120) to an exponential-sum bound. That bound follows from Bourgain's theorem *for each individual L* at which the eigenvalue orders are ≥ q^δ. That can be checked per L, and the data say it holds.
- An infinite family proved unconditionally would need (a) a lower bound on multiplicative orders of M(ζ)-eigenvalues, a hard Gao/Voloch-type problem, and (b) for Case 2, Artin's conjecture, or a substitute family with large ord_L(2).
- This is a genuine number-theoretic wall, not a gap in the Clifford analysis.

### §120.2 Attacking the number theory: what is provable, and the exact open core

**(a) What the norm bound really needs.** Write μ := max over nonzero big-component characters χ of |Ŝ(χ)|/T. Small components (y = 1, etc.) have bounded period and factor off as a tensor factor: split t mod their period and use the orthogonal decomposition of ω across components.
- Optimising k in the §120 moment lemma gives ||Ō|| ≲ μ^{c·d/L} with c·d/L ≍ 1 (d ≈ 4L).
- So **||Ō|| → 0 iff μ → 0**. A constant saving μ ≤ 1 − c gives only ||Ō|| ≤ 1 − c'.
- Thermalisation on odd rings is therefore exactly equidistribution of the orbit {M^t v} in the big components.

**(b) Sufficient condition via Weil, no Bourgain needed.** In Case 2 (K = F_q, q = 2^{L−1}), Ŝ(χ) is a complete sum of an additive character of a fixed-degree polynomial map over a cyclic subgroup H of the torus of M(ζ). Weil/Deligne-type bounds give |Ŝ| ≤ C·q^{1/2}·(small), so μ ≤ C q^{1/2}/T.
- Hence T ≥ q^{1/2+δ}, i.e. T ≥ 2^{(1/2+δ)L}, suffices for Strong ETH at that L, with rate ||Ō|| ≲ q^{−cδ}.
- Data: T = 5115 at L = 11 (q^{1/2} = 32) and T = 4095 at L = 13 (q^{1/2} = 64). The condition holds with a large margin at every L computed.

**(c) What is provable about T.**
- *Trivial bound.* M^T ≡ I mod Φ_L, and M^T − I ≠ 0 has entries of degree ≤ 2TR. So T ≥ (L − 1)/(2R).
- *Almost all L (Erdős–Murty style).* The distinct Φ_L are coprime and divide Π_{T ≤ T0} (M^T − I)-entries, which has degree ≍ R·T0². So #{L ∈ [X, 2X] prime : T(L) ≤ T0} ≤ R T0²/X. Hence T(L) ≥ L^{1−ε} for almost all L.
- *Explicit-order literature (Gao; Voloch; Popovych).* Elements built from roots of unity have order ≥ exp(c√L).
- All of these are subexponential. Both (b) and Bourgain's q^δ theorem need T ≥ 2^{δL}.

**(d) The exact open core.** Show that ord(M(ζ_L)) ≥ 2^{δL} for infinitely many odd L. This is an instance of constructing **explicit elements of exponential multiplicative order in F_{2^n}**, which is a well-known open problem (no deterministic construction beyond exp(c√n) is known). It also includes, as a special case, statements like "ord(1 + ζ_L) is exponential", which are open.
- So the odd-ring Strong ETH for TI Clifford circuits is **at least as hard as an open problem in explicit finite-field constructions**, by this route.
- Any circuit whose M(ζ) eigenvalues were provably of exponential order would yield an unconditional theorem. Rational eigenvalue functions f(ζ) reduce to the same open problem.

**(e) Conditional theorem (recorded).**
> Let U satisfy (A'), and suppose there is δ > 0 such that every eigenvalue α of M(ζ_L) has ord(α) ≥ q^{1/2+δ} along an infinite family of primes L with ord_L(2) = L − 1. Then U satisfies Strong ETH (every eigenbasis, all local Paulis) along that family, with ||Ō_θ|| ≤ q^{−c}.

Both hypotheses are numerically true at L = 11, 13. The first is a "Gauss-period order"-type conjecture; the second is Artin's conjecture for 2, which holds under GRH (Hooley).

**Possible escape routes not yet tried.**
1. Case 1 families (L = 2^k − 1: many tiny fields). Equidistribution would come from approximate CRT independence across about L/k components, not from field size. This needs coprimality structure of the orders of M mod φ across conjugate-orbit classes. It is a different and possibly more tractable problem.
2. Weaken "every eigenbasis" to diagonal-only ETH and average over θ. This does not help: θ = 0 is already the diagonal.

## §121 Lovász-theta certificate: rigorous odd-ring bounds, and a much smaller open core

**Tool.** de Gois–Hansenne–Gühne (arXiv:2207.02197; PRA 2023): for ±1-valued observables A_i with anticommutativity graph G, every state satisfies Σ_i ⟨A_i⟩² ≤ ϑ(G). By Cauchy–Schwarz, ||Σ_i h_i A_i|| ≤ ||h||_2 √ϑ(G) for real h.

**Application.** On a ring, the orbit Q_t (t < T) has anticommutation graph G = Cay(Z_T, S) with S = {d : c(d) = 1}, where c(d) := ω_ring(v, M^d v).
- Diagonal: ||Ō|| ≤ √(ϑ(G)/T).
- Twisted (§118): Ō_θ = A + iB with A, B real combinations, so ||Ō_θ|| ≤ √2·√(ϑ(G)/T). This also covers off-diagonal elements in every eigenbasis.
- G is regular, so Hoffman–Lovász gives ϑ(G) ≤ T·(−λ_min)/(λ_max − λ_min), where λ(θ) = Σ_d a(d)e(θd/T) and a = 1_S.
- With s(d) := (−1)^{c(d)}: λ(θ) = −ŝ(θ)/2 for θ ≠ 0, and λ_max ≈ T/2. So

  **||Ō_θ|| ≲ √(2β),  where β := max_{θ≠0} |Σ_{d<T} (−1)^{c(d)} e(θd/T)| / T.**

**Certified numbers (theta.py).** These are rigorous upper bounds valid in every eigenbasis. Depth 24 seed 101.

| L | T | chain 6291562: λ_min/T | bound on ||Ō|| | single-site "1": bound |
|---|---|---|---|---|
| 7 | 315 | −0.066 | 0.370 | 0.423 |
| 9 | 315 | −0.065 | 0.335 | 0.352 |
| 11 | 5115 | −0.026 | 0.226 | 0.236 |
| 13 | 4095 | −0.026 | 0.219 | 0.229 |
| 15 | 69615 | −0.0088 | 0.131 | 0.139 |
| 17 | 65535 | −0.0095 | 0.137 | 0.128 |

So the K-chain 6291562, non-thermal on every dyadic ring with ⟨P⟩ ≥ 1/20 (§112.5), has ||Ō|| ≤ 0.13 on the 15- and 17-cell rings. **This is an unconditional finite-size Strong ETH certificate on odd rings, for an observable that provably fails on dyadic rings.** The bias decays roughly like λ_min/T ~ T^{−0.4} across the range.

**The open core is now one binary sequence.** Strong ETH along odd L (all local Paulis, every eigenbasis, all matrix elements) follows from β(L) → 0, i.e. vanishing Fourier bias on Z_T of the single sequence s(d) = (−1)^{c(d)}.
- Since L is odd, c(d) = Σ_{x^L=1} B_d(x) (1/L = 1 in F2). So c(d) is a trace of Σ_i γ_i α_i^d over the points (x, α) of the spectral curve χ(t, x) = 0 with x ∈ μ_L.
- This is strictly weaker than full orbit equidistribution (§120): only one character-like functional, twisted by Z_T characters, is needed.
- Generic LFSR bounds (Niederreiter: |Σ| ≲ 2^{n/2}, n ≈ 4L) are useless here because T is far below 2^{2L} for L = 2^k − 1. So the observed decay comes from **many small components** (L = 15: fields F2, F4 and three copies of F16), not from field size. It is a cancellation phenomenon across the conjugacy classes of μ_L.
- Proposed route: an "almost-independence across components" theorem for Σ_d Π_φ s_φ(d) e(θd/T), where each s_φ is periodic with period T_φ | exp(Sp4(K_φ)). This needs control of how the M(ζ^j) for different j are correlated. That is a function-field (Weil-on-curves / Chebotarev-in-towers) question about the spectral curve over F_{2^k}, with k ≈ log L. It sits in the range of Katz-type equidistribution of monodromy groups, which is plausible but not proved here.

### §121.1 Component periods (comp.py): the orders are maximal, and that *is* the open core

Period of M on v in each component F2[y]/φ, φ | y^L − 1 (chain 6291562, depth 24 seed 101):

| L | (deg φ, period) | T = lcm |
|---|---|---|
| 7 | (1, 5), (3, 63), (3, 63) | 315 |
| 9 | (1, 5), (2, 9), (6, 63) | 315 |
| 11 | (1, 5), (10, **1023 = 2^10 − 1**) | 5115 |
| 13 | (1, 5), (12, **4095 = 2^12 − 1**) | 4095 |
| 15 | (1, 5), (2, 9), (4, 4095 = 16^3 − 1), (4, 4095), (4, 51) | 69615 |
| 17 | (1, 5), (8, 255 = 2^8 − 1), (8, 3855 = (2^16 − 1)/17) | 65535 |

**Reading.** In the big components the period is |K^*| (or |K_3^*| for the cubic extension): the eigenvalues of M(ζ) behave like primitive elements. That is exactly the behaviour needed for β → 0, through Weil on each component plus near-independence across components. It is also exactly an Artin-type primitivity statement for the explicit algebraic elements α(ζ) (eigenvalues of M at a root of unity).

**Attempts that reduce back to the same core.**
1. **U2 / autocorrelation.** β^4 ≤ ||s||_{U2}^4 = 1/T + avg_{h≠0}(A(h)/T)^2, with A(h) = Σ_d (−1)^{ω(v, M^d (1 + M^h) v)}. These are again orbit character sums, now averaged over h, and they need the same orbit equidistribution.
2. **Fourier on Π_φ ⟨M_φ⟩.** The cyclic image of d ↦ (M_φ^d)_φ imposes one linear constraint on frequency tuples. The l^1 bound Π_φ ||a_φ||_1 / T is useless because Π_φ |⟨M_φ⟩| ≫ T^2.
3. **CRT independence.** Component periods share large common factors (5 | all, 63 | 4095, …), so no exact factorisation is available.
4. **Order lower bounds.** Only exp(c√L) (Gao/Voloch/Popovych) or L^{1−ε} for almost all L (§120.2c) are available, against the required q^{1/2+δ}.

**Conclusion.** Unconditional Strong ETH along infinitely many odd L, by any route through the orbit's character sums, needs a proof that explicit elements α(ζ_L) ∈ F_{2^{ord_L 2}} have order ≥ q^{1/2+δ}. That is equivalent in strength to the classical open problem of explicit high-order elements in finite fields. Per L, it is a finite check: theta.py gives a rigorous certificate, and comp.py shows the orders are maximal at every L ≤ 17.

### §121.2 Clique mechanism beyond the light cone (elementary certificate)

**Lemma.** Let C ⊂ Z_T be a set of times whose Q_t pairwise anticommute on the ring (a clique of the Cayley graph of S = {d : c(d) = 1}). Then ||Ō_θ|| ≤ 1/√|C|.
*Proof.* Ō_θ = avg_s (1/|C|) Σ_{c∈C} e^{−iθ(s+c)} Q_{s+c}. For each s, the inner sum is a combination of pairwise anticommuting Hermitian unitaries, so its norm is ||coefficients||_2 = 1/√|C|. ∎
This is §111's mechanism with no light-cone restriction, and it is the clique relaxation of the §121 ϑ bound (ϑ(G)·ϑ(Ḡ) = T for vertex-transitive G, and ϑ(Ḡ) ≥ ω(G)).

**Greedy cliques (clq.py; chain 6291562, depth 24 seed 101).**

| L | 7 | 9 | 11 | 13 | 15 |
|---|---|---|---|---|---|
| clique size | 10 | 11 | 15 | 16 | 19 |

That is about 1.3L, close to the random-graph value 2 log2 T. The corresponding certificates are ||Ō|| ≤ 0.32, 0.30, 0.26, 0.25, 0.23.

**Structured cliques (geo.py).** Geometric families {s·r^j} (r = 2, 3, 4, −1), maximised over s, reach only 5–6 at L = 11–15. That is the random baseline. There is no Frobenius-driven structure.

**Verdict.** Any proof of ω(G) → ∞ must certify c(d) = 1 on prescribed difference sets. That is again pseudo-randomness of c, the §121.1 core. Ramsey only gives a clique or a commuting set of size ½ log2 T, and a commuting set does not give a thermal bound. **The odd-ring problem is reduced as far as these methods go. All roads lead to explicit-order / equidistribution statements for α(ζ_L).**

### §121.3 Attacking the wall directly: three new routes, each reduces to a named open problem

1. **Designed circuits (choose M so that α(ζ) is explicit).** If an eigenvalue of M(ζ_L) is, e.g., 1 + ζ_L, or a Gauss period, the requirement becomes ord(α) ≥ q^{1/2+δ} infinitely often.
   - Best known (Gao; Ahmadi–Shparlinski–Voloch, for Gauss periods): ord ≥ exp(c (log q)^{1/2}).
   - Exponential order for any explicit family is open. No circuit choice escapes this: every eigenvalue is an algebraic function of ζ.
2. **Frobenius-stable M** (M(y)^2 = M(y^2)). This gives M^{2^m} = M on rings with ord_L(2) = m, so T | 2^m − 1. It controls the period from above, not below. And c(2d) ≠ c(d)-type identities fail, because v(1/x)Jv(x) is not Frobenius-equivariant. No gain.
3. **Small-field family L = 2^k − 1, where q ≍ L.**
   - Here the per-component order requirement is only polynomial (T_φ ≥ L^{1/2+δ}, plausible by Erdős–Murty-type counting).
   - But the joint sum becomes Σ_{u∈F_q^*} ψ(Σ_φ γ_φ u^{e_φ}), a Mordell-type sparse-polynomial sum with r ≍ q/log q terms (one per component, when the α_φ lie in a common F_q^* = ⟨g⟩, α_φ = g^{e_φ}).
   - Bourgain's Mordell-sum bounds need r = o(log q / log log q). The many-term regime is open, and is essentially equivalent to pseudo-randomness of the sequence.

**Conclusion.** Every route found tops out at one of three open problems: explicit exponential-order elements; Mordell sums with ≍ q/log q terms; or equidistribution of Frobenius-twisted orbits. I am not aware of tools that break any of them. The odd-ring Strong ETH conjecture for TI Clifford circuits sits at that frontier. Finite-L certificates (§121, §121.2) remain the unconditional content.

### §121.4 Further attacks: three structural no-gos for cheap escapes

1. **No circuit avoids U-classes.** The §7 no-go gives every TI Clifford QCA a local O' that is non-thermal on 2^a rings. By §111, such an O' lies in U. So U ≠ 0 always, and "pick a circuit with U = 0" is impossible.
2. **No local mechanism on odd rings.** If a U-class had anticommuting cliques of unbounded size inside the light cone (on the line), the clique lemma (§121.2) would force ||Ō|| → 0 on *every* ring, dyadic ones included. That contradicts Thm 116'. So line cliques of U-classes are bounded, and any odd-ring thermalisation of a U-class is a pure wrap-around (global) effect.
3. **Resultants give only linear order bounds.** Suppose ord(α(ζ_L)) = n. Then Φ_L | R_n(y) := Res_t(χ(t, y), t^n − 1), with deg R_n ≤ C n. This gives n ≥ (L − 1)/C. Counting over L gives at most C N^2/L exceptions below N, so polynomial orders hold for almost all L. Exponential lower bounds are not reachable this way.

**Status.** The odd-ring conjecture is a genuinely global, number-theoretic statement. Its unconditional resolution needs progress on explicit high-order elements or many-term Mordell sums. The unconditional results of this program are the classification on rings of size m·2^a (§116'–118), the sharpness theorems (§112.5, §115), and the finite-L odd-ring certificates (§121, §121.2).

## §122 Bigger odd rings: square-root cancellation, strong certificates (cseq.c + hoff.py)

cseq.c computes the ring commutation sequence c(d) by direct bit-parallel evolution for L ≤ 64; hoff.py gives the Hoffman–Lovász certificate. Chain 6291562, depth 24 seed 101. Both bounds hold in every eigenbasis; the twisted bound also covers off-diagonal elements.

| L | ord_L(2) | T | λ_min/T | bound on ||Ō|| | bound on ||Ō_θ|| (twisted) | √T·|λ_min|/T |
|---|---|---|---|---|---|---|
| 15 | 4 | 69,615 | −0.0088 | 0.131 | 0.186 | 2.3 |
| 17 | 8 | 65,535 | −0.0095 | 0.137 | 0.193 | 2.4 |
| **19** | 18 | 133,956,095 | −0.00023 | **0.022** | **0.031** | 2.7 |
| 21 | 6 | 4,095 | −0.028 | 0.227 | 0.321 | 1.8 |
| **27** | 18 | 11,060,595 | −0.00099 | **0.044** | **0.063** | 3.3 |
| 23, 25 | 11, 20 | > 3·10^8 | not run (memory) | | | |

**Findings.**
1. **Square-root cancellation.** |λ_min| ≈ C√T with C ≈ 2–3.3 over four orders of magnitude of T. That is Weil-type behaviour of the single sequence (−1)^{c(d)}, so ||Ō|| ≲ √(2C)·T^{−1/4}.
2. **T tracks ord_L(2), not L.** T ≈ 2^{(1+o(1))·ord_L(2)·k} for small k (e.g. L = 19, ord 18: T ≈ 2^{27}; L = 21, ord 6: T = 4095 = 2^{12} − 1). Thermalisation strength along odd L is governed by ord_L(2). Families with slowly growing ord_L(2) (L | 2^m − 1, L ≈ 2^m) have T = poly(L), so the bound decays only polynomially, but it still decays.
3. **Certified finite-size Strong ETH.** On the 19-cell ring, every matrix element of P in every eigenbasis of U is ≤ 0.031. On the 27-cell ring it is ≤ 0.063. The same P has ⟨P⟩ ≥ 1/20 in some eigenstate on every large dyadic ring (§112.5).

**Sharpened conjecture.** For L odd, β(L) ≤ C (log T)^{O(1)} / √T, with T ≥ 2^{c·ord_L(2)}. This would give ||Ō_θ|| ≲ 2^{−c' ord_L(2)}, i.e. Strong ETH along every odd sequence with ord_L(2) → ∞ (which holds for all odd L → ∞, since ord_L(2) ≥ log2 L).
The square-root size is exactly what Weil–Deligne bounds give for complete sums when the underlying group (here the period T, i.e. the eigenvalue orders) is as large as observed. The open core (§121.1) is therefore exactly "T is large": T ≥ q^{1/2+δ} per component. Given that, the cancellation follows from Weil.

### §122.1 Eigenvalues of M(ζ_L): unitary structure, orders, and a correction to §120.2(b)

Tool: eig.py (galois, q = 2^{L−1}, L prime with 2 primitive). Chain-independent; depth 24 seed 101.

| L | eigenvalue field | orders | log_Q(order) |
|---|---|---|---|
| 11 | F_q (split) | 341, 341, **33 = √q + 1**, 33 | 0.84, 0.84, 0.50, 0.50 |
| 13 | F_q (split) | 819, 819, **65 = √q + 1**, 5 | 0.81, 0.81, 0.50, 0.19 |
| 19 | F_{q^2} (two quadratics) | 133,956,095 = (q^2 − 1)/513 | 0.75 (relative to Q = q^2) |

**Structure.** Since ζ^{−1} = ζ^{√q} (because 2 is primitive mod L), the Laurent-symplectic identity M(1/y)^T J M(y) = J becomes Hermitian over F_q / F_{√q}. So M(ζ) ∈ U_4(F_q/F_{√q}), and eigenvalues of order dividing √q + 1 (the norm-one torus) are forced in some directions. Orders like q^{1/2} and q^{0.19} therefore occur. The hypothesis "every eigenvalue has order ≥ Q^{1/2+δ}" in §120.2(e) is **false as stated** at L = 11 and 13, yet the bias is still small.

**Corrections.**
1. §120.2(b) claimed Weil suffices. Weil applies to one eigen-pair. With several independent eigenvalues α, β, Ŝ is a sum over a cyclic subgroup of a 2-dimensional torus, which needs Bourgain-type multidimensional subgroup bounds, not Weil.
2. The right conditional hypothesis: **some** eigen-direction on which v and the commutation functional have nonzero components has order ≥ Q^{1/2+δ}. Split d by residues modulo the small-order eigenvalues' periods. Each residue class is then a coset sum over the large-order subgroup, and **for a single large eigen-pair (α, α^{−√q}) the sum is a Kloosterman-type Laurent sum in one variable, so Weil applies.** The data meet this with δ ≈ 0.3 (orders q^{0.84}, q^{0.81}; q^{1.5} in F_{q^2}).
3. Discrete-log search (eig2.py) for eigenvalues as small monomials in ζ, 1 + ζ, 1 + ζ + ζ^2, 1 + ζ^3, ζ + ζ^{−1} found only coincidental matches. No closed form was detected.

**Net.** The open core sharpens to: *for infinitely many L, M(ζ_L) has an eigenvalue of order ≥ |F|^{1/2+δ} in its field, along a direction that the observable sees.* This is still the explicit-order problem. It is now about one unitary-group eigenvalue, and the observed exponents sit well above 1/2.

### §122.2 More primes (eig3.py): a full-order norm-one-torus eigenvalue at every L

Entries are [degree of factor of χ(t, ζ_L) over F_q, root order, index in F_{q^d}^*, log_{q^d}(order)]:
- L = 29: [1, 16385 = √q + 1, …, 0.50], [3, 338,311,270,085, …, 0.456].
- L = 37: [1, 262145 = √q + 1, …, 0.50], [1, 5,286,113,595, index 13, 0.897] (twice), [1, 52429 = (√q + 1)/5, …, 0.436].
- Together with §122.1 (L = 11, 13): at **every** L tested (11, 13, 29, 37), M(ζ_L) has an eigenvalue of order **exactly √q + 1**. That is, it generates the full norm-one torus T_1 = ker(N: F_q^* → F_{√q}^*). At L = 19 the analogous statement holds in F_{q^2}.

**Consequences.**
- If the observable sees that eigen-direction, the d-sum restricted to it is a **complete** sum over the curve T_1 (a conic, genus 0) of ψ(Tr(γu + γ'u^{−1})). Weil gives |sum| ≤ 2·q^{1/4}·(√q + 1)^{0}, a relative saving ≍ q^{−1/4}.
- So the per-L certificate is fully explained by "torus-primitivity" of one eigenvalue plus Weil on a conic.
- The cubic factor at L = 29 has order q^{1.37}. That is small relative to F_{q^3} (exponent 0.456 < 1/2) but large relative to its own norm-one torus (size ≈ q^{3/2}): exponent 0.91.

**Sharpened open core (Artin-type, single element).** For infinitely many primes L with 2 primitive, some eigenvalue of M(ζ_L) has order ≥ (√q + 1)^{1/2+δ} in its norm-one torus. The data show order exactly √q + 1, i.e. torus-primitivity, at every tested L. This is an Artin-type primitivity statement for an explicit algebraic element of a cyclic group of order 2^{(L−1)/2} + 1. It is open, and closely analogous to open questions about orders of Gauss periods and of explicit elements in F_{2^n}.

### §122.3 Maximal order at every prime tested (L = 11 … 61)

| L | eigenvalue orders of M(ζ_L) | natural group |
|---|---|---|
| 11 | 33 = √q + 1; 341 | T_1; F_q^* (index 3) |
| 13 | 65 = √q + 1; 819; 5 | T_1; F_q^* (index 5) |
| 19 | (q^2 − 1)/513 | F_{q^2} |
| 29 | √q + 1; q^{1.37} (cubic factor) | T_1; F_{q^3} |
| 37 | √q + 1; q^{0.90} (index 13) | T_1; F_q^* |
| **53** | **q − 1 for all four eigenvalues** | F_q^*: all primitive |
| **59** | **q − 1 for all four eigenvalues** | F_q^*: all primitive |
| **61** | √q + 1; **q^{3/2} + 1** (cubic factor) | T_1 of F_q; T_1 of F_{q^3}/F_{q^{3/2}}: both full |

At every L, at least one eigenvalue generates its natural torus. For L ≥ 53, every eigenvalue does.

**Comparison with the cyclotomic unit 1 + ζ_L (ordz.py).** Its order is 341, 819, 9709, 475107, 3.2·10^6, 3.6·10^9, 3.2·10^10, 6.5·10^10, i.e. ≈ q^{0.6}–q^{0.8} at large L. That is far from maximal. So the eigenvalues of M(ζ) are *not* small monomials in cyclotomic units. (At L = 11 and 13 the large eigen-orders coincide with ord(1 + ζ).)

**Heuristic.** Each "full-order" event has chance φ(n)/n ≈ 0.3–0.7. With two effectively independent eigenvalue pairs per L, seeing at least one full-order pair at all 8 primes and all of them at L = 53, 59, 61 has probability of order 10^{−2}. This suggests a structural reason, for example the spectral curve's Frobenius/monodromy forcing α(ζ) to be a generator. If one exists, it would prove the open core.

**Next.** Compute the spectral curve χ(t, y) = 0 over F2(y) and its function field. Test whether the eigenvalue function α(y) is a unit whose divisor is supported over y ∈ {0, ∞} plus a small set. If so, α(ζ) would be a norm or ratio of cyclotomic-like units, and its order might be controllable through the class/unit group of the curve.

## §123 The open core is Artin's conjecture for an S-unit on the spectral curve

**S-unit structure.** χ(t, y) = det(t − M(y)) is monic in t with constant term det M = 1. So every eigenvalue α is integral over F2[y^±] and has norm 1. Hence α is a **unit of the ring of S-integers** of the spectral function field K = F2(X), S = places over y ∈ {0, ∞}. Evaluating at y = ζ_L is reduction modulo a place P of K lying over the place (φ) of F2(y), where φ is the minimal polynomial of ζ_L. So ord(α(ζ_L)) = ord(α mod P) in (O_K/P)^*.

The data of §122.1–122.3 ("α generates its natural torus at every L tested") are therefore an instance of **Artin's primitive-root conjecture for the S-unit α in the global function field K**.

**What is proved.** Bilharz (1937), conditional on RH for curves (Weil, 1948), hence unconditional: for a global function field K and a non-constant a ∈ K^* that is not an ℓ-th power for any prime ℓ, the places P with a a primitive root mod P have positive Dirichlet density. (Later refinements: Pappalardi–Shparlinski, Hsu, Clark–Kuwata; Kummer–Chebotarev with full error terms.)

**What we need, and the gap.**
1. **Ring decomposition.** The symplectic ring module splits into self-dual blocks, one per pair {φ, φ*} with φ | y^L − 1. Pauli algebra and U factor over blocks. For a block φ0 with period T0 and the rest with period T', put g = gcd(T0, T'). Generalised CRT gives
   ||Ō_θ|| ≤ max_{r mod g} ||avg_{t ≡ r (g)} e^{−iθt} Q_{φ0, t}||.
   So it suffices that **one** block thermalises on cosets of index g. That holds by Weil on the torus when ord(α mod P) / g ≥ |torus|^{1/2+δ}.
2. **Smallness of g** needs the other blocks' eigenvalue fields to be "coprime": gcd(2^{n0}−1, 2^m−1) = 2^{gcd(n0,m)}−1. Blocks inside Φ_L share the degree n0 = ord_L(2), so g is small only when Φ_L has one self-dual block. That means ⟨2, −1⟩ = (Z/L)^*.
   - Unconditionally infinite families exist: **L = p^j for any fixed p with 2 a primitive root mod p^2** (e.g. p = 3, 5, 11, 13, 19, 29, 37, …). Here y^{p^j} − 1 = Π_{i≤j} Φ_{p^i}, every Φ_{p^i} is irreducible and self-dual, and the degrees 2·3^{i−1} (p = 3) are pairwise distinct. The lower blocks have periods dividing 2^{k·deg}−1 with deg | n0/p.
3. **The gap.** Bilharz gives primitivity on a positive-density set of **all** places P. We need it (or order ≥ |torus|^{1/2+δ}) along the **thin** sequence of places over ζ_{p^j}, j → ∞ (or over ζ_L for Artin primes L). Density results say nothing about such a sequence. The best general lower bound along it is linear in deg P: α^m − 1 has a zero of degree ≥ deg P, so m ≥ deg P / (C·height α).

**Precise statement of the remaining conjecture.**
> (Artin along the cyclotomic tower) For the spectral S-unit α of a TI Clifford QCA satisfying (A'), and a fixed prime p with 2 primitive mod p^2, the order of α(ζ_{p^j}) in its residue torus is ≥ |torus|^{1/2+δ} for infinitely many j.

Given it, steps 1–2 plus Weil yield **unconditional-modulo-this Strong ETH along L = p^j**.

**Data check for the tower p = 3.** §119 already has L = 9 (components (1, 5), (2, 9), (6, 63)): the top block has order 63 = 2^6 − 1 (full) and g = gcd(63, lcm(5, 9)) = 9. Coset size 7 is small at this L. Larger L = 27, 81 should be computed next (L = 27 has T = 11,060,595, §122).

### §123.1 Tower data (eigtower.py): p = 3, 5

Orders of the eigenvalues of M(ζ_{p^j}) on the top block Φ_{p^j}. Q = size of the eigenvalue field; the last number in each entry is log_Q(order).

| L | deg Φ_L | eigenvalue orders |
|---|---|---|
| 9 | 6 | 63 (= Q − 1, full), 63 (full), 9 (= torus, full), **1** |
| 27 | 18 | 1,228,955 in F_{2^36}: 0.562, twice |
| 81 | 54 | **2^54 − 1 (full)**, twice; **2^27 + 1 (full torus)**, twice |
| 25 | 20 | 357,564,757 in F_{2^40}: 0.71, twice |
| 125 | 100 | ≈ 4.8·10^44 in F_{2^200}: 0.742, twice |

- Every top block has an eigenvalue with log_Q(order) > 1/2: 0.56, 1.0, 0.71, 0.74, and full at L = 9. That is enough for the Weil step of §123.1.
- At L = 9 one eigenvalue equals 1. M(ζ_9) has a fixed vector, a local failure of the generic picture. It is harmless if v has no component there; to be checked.
- L = 81 shows full orders again, against roughly 10% heuristic odds for four simultaneous full-order events.

The conjecture of §123 is consistent with all data along both towers. Proving it remains Artin-along-a-thin-sequence, which Bilharz does not cover.

### §123.2 Literature check (Dec 17 2026): the announced Artin proof and what it covers

- **OpenAI manuscript 029 (Oct 4 2026)** claims the infinitude part of classical Artin, unconditionally: for each integer a ≠ −1, non-square, there are ≫ x/(log x)^2 primes in (x, 2x) with primitive root a. MathWorld reports a Lean formalisation (Xu 2026). Wikipedia notes that it has not been reviewed by the community. Its scope is **integer bases over Q only**.
- **Effect on this program.** With a = 2, it gives unconditionally infinitely many primes L with Φ_L irreducible over F2: the single-block family of §123(2), alongside the prime-power towers. It does **not** address the core, which is a *function-field* Artin statement for the spectral S-unit α along the *thin* sequence of places over ζ_L. Neither Bilharz/Kim–Murty (density over all places) nor manuscript 029 (integers) covers it.
- **Best applicable unconditional bounds** on ord α(ζ_L): Voloch (Integers 2007) gives exp(δ(log d)^2) for points on curves, and exp(d^δ) if α is rational in ζ. These are subexponential, against the exponential bound needed.

### §123.3 Does the OpenAI quasi-RH / Artin machinery transfer? No.

- Manuscript 003's input is a zero-free half-plane Re s > 7/8 (formalised; 11/12 alternate) for Dirichlet L-functions. That is the analytic substitute for GRH which 029 uses to get Artin over Q.
- Over global function fields, full RH is already a theorem (Weil), and Bilharz/Kim–Murty already give Artin with positive density. Our missing statement (primitivity, or order ≥ |torus|^{1/2+δ}, of α along the **thin** sequence of places over ζ_L) is open **despite** full RH. So a zero-free region cannot be the missing ingredient. The obstruction is thin-sequence Chebotarev, not zero-free regions.
- Catalogue scan (openai/math CONTENTS.md, partly truncated): no manuscript on multiplicative orders of explicit elements, Gauss periods, primitive elements of F_{2^n}, subgroup exponential sums, or Clifford QCA / ETH. Nearby items: 029 (Artin over Z), 142 (deterministic factorisation over F_p, citing 029), 197 (Kaplansky counterexample via cellular automata over F_2), 014 (function-field Langlands/Ramanujan).

### §123.4 Full repository scan: openai/math and Anthropic releases

- **openai/math** (cloned; 783 preprint folders, 8335 .tex files). Full-text grep for multiplicative order / primitive element / Gauss period / Bilharz / eigenstate thermalisation / quantum cellular automata found 35 files. None concerns orders of explicit elements of finite fields, function-field Artin along thin sequences, or QCA/ETH. The hits are incidental: "primitive element of a field extension"; order-3 and order-13 residues in the Beal paper; order-finding in exact quantum factoring; 029/142 on Artin over Z.
- **anthropics/formal-math** (cloned): zeta23, 3sum-apsp, eth (= Exponential Time Hypothesis, #SAT), vp-vnp, lattices, isp-hilbert-spaces. Nothing relevant.
- **Other Anthropic-affiliated releases**: anthropics/fermats-last-theorem (FLT formalisation); anthropics/zeta-23-lean; Alpöge's claimed Lean proof of RH and GRH for Dirichlet L-functions (Nov 20 2026, alpo.ge; mirrored at tamnd/riemann-lean; unreviewed); Alpöge's abc release (41 statement-only Lean files).
  - GRH over Q would give Artin over Z with density (Hooley). It still does not touch the function-field thin-sequence statement, where RH is already known.
- **Verdict.** The core (§123, order of the spectral S-unit α at places over ζ_L) is not proved in any of these releases.

## §124 Shrinking the conditional hypothesis

**(a) Single-term collapse for torus eigenvalues.** If α ∈ T_1 = ker(N_{F_q/F_{√q}}), then α^{−1} = α^{√q}, and the Hermitian pairing sends α to itself. Its contribution to the commutation sequence is
  c_α(d) = Tr(γ α^d) + Tr(γ' α^{−d}) = Tr((γ + γ'^{1/√q}) α^d),
because Tr(x^{√q}) = Tr(x). So on a torus direction, s(d) = ψ(c·h) with h = α^d ∈ H := ⟨α⟩. That is a **pure additive-character sum over a multiplicative subgroup**: no conic, no Kloosterman term.

**(b) Untwisted part: subexponential threshold suffices.** Bourgain–Glibichuk (J. Anal. Math. 115 (2011) 51–70), valid in any F_q, char 2 included: if |H| > q^{C/log log q} and H is not largely contained in a multiplicative shift of a proper subfield, then Σ_{h∈H} ψ(h) = o(|H|).
- A twist by a character χ of H of order m splits into m coset sums over H_m = ker χ. So |Σ_H ψ(ch)χ(h)| ≤ m·max_coset |Σ| = o(|H|) whenever |H|/m > q^{C/log log q}.
- Hence all Fourier modes θ of order ≤ |H|·q^{−C/log log q} are controlled.

**(c) The remaining gap, now much narrower.**
- *Order threshold:* from q^{1/2+δ} (Weil) down to q^{C/log log q} = 2^{C·n/log n} (n = deg Φ_L), against the unconditional Voloch bound 2^{δ (log n)^2}.
- *High-order twists:* the Hoffman/ϑ certificate needs max over **all** θ. Twists of order > |H| q^{−C/log log q} are bounded only by Gauss sums (≤ √q), which needs |H| > q^{1/2+δ}. Avenues: (i) a mixed-sum (additive × high-order multiplicative) bound over small subgroups in F_{2^n}; or (ii) a certificate needing fewer Fourier modes (cliques, or moments over the time-subgroup).
- *Subfield non-concentration:* for single-block families (L prime with 2 primitive, or L = 3^j), H ⊂ T_1 meets F_{√q} trivially. Other subfields F_{2^m} with m | n and m ∤ n/2 meet T_1 in a subtorus of size ≤ 2^{n/6} + 1 (L = 3^j). This is fine once |H| ≥ q^{1/6+} and is otherwise a checkable condition.

**Weakened conditional theorem (W).** Take a single-block family. Suppose the top block carries a torus eigenvalue α seen by the observable, with ord(α^{T_low}) ≥ q^{1/2+δ}. Then Strong ETH holds (all matrix elements). If only ord ≥ q^{C/log log q}, the same conclusion holds modulo a mixed-sum estimate for high-order twists over subgroups of F_{2^n}.

### §124.1 Twist problem removed: the moment method needs only untwisted sums

**Moment bound, redone (§120 lemma).** For every θ and k,
  ||Ō_θ||^{2k} ≤ D'·E_k/T^{2k},  with E_k = |W|^{−1} Σ_χ |Ŝ(χ)|^{2k},  Ŝ(χ) = Σ_t ψ(χ(M^t v)).
- The phases e(θt) are bounded in absolute value inside the trace, so **no multiplicative twists ever enter**. Only additive-character sums over the orbit appear.
- Parseval gives E_k ≤ T^{2k}/|W| + (μT)^{2k−2}·T, where μ := max_{χ≠0} |Ŝ(χ)|/T.
- Take k ≍ log D' / log(1/μ). Then ||Ō_θ|| ≲ μ^{1/4} + (D'/|W|)^{1/2k}. **So μ → 0 suffices, at any rate, uniformly in θ (all matrix elements).**

**Dealing with characters that see small structure.** Characters supported on the lower blocks (periods T_low) have |Ŝ| ≍ T. Block factorisation plus a coset split gives Ō_θ = avg_r (Q_{low,r} ⊗ Ō^{(r)}_{top}). Apply the moment bound to each coset orbit α^r·⟨α^{T_low}⟩.

**Several eigen-directions inside the top block.**
- Eigen-blocks for distinct Hermitian-symplectic eigenvalue pairs are ω-orthogonal, so the top-block Pauli algebra factors again. The same coset trick isolates one eigen-block, at the cost of the gcd with the others' periods.
- Two collapses keep the sums single-term:
  - (i) roots of χ(t, ζ) in F_{q^d} that are conjugate under the q-Frobenius are linked by x ↦ x^{q^i}, and Tr(c x^{q^i}) = Tr(c^{q^{−i}} x);
  - (ii) torus eigenvalues are self-paired (§124(a)).
- So the orbit sum on one eigen-block is Σ_{h ∈ coset of H} ψ(c·h) with H cyclic.

**Weakest form of the hypothesis so far.**
> **(W')** Along infinitely many L of a single-block family (L prime with 2 primitive, or L = p^j), M(ζ_L) has a torus eigenvalue α on whose eigen-block v has a nonzero component, such that H := ⟨α^{g}⟩ satisfies |H| > q^{C/log log q} and H is not largely contained in a multiplicative shift of a proper subfield. Here g = gcd(ord α, T_rest), and T_rest is the lcm of the periods of all other eigen-blocks and lower blocks.

Given (W'), Bourgain–Glibichuk gives μ → 0 on that block, so ||Ō_θ|| → 0. **Strong ETH (every eigenbasis, all matrix elements) along that family.**

**Gap to unconditional.** Proven: ord α ≥ 2^{δ(log n)^2} (Voloch). Needed: |⟨α^g⟩| ≥ 2^{Cn/log n}. Data: ord α = 2^{n/2} + 1 (full torus) at every L tested, with g small (e.g. gcd(1228955, 63) = 1 at L = 27).

### §124.2 Attacking (W') directly: why the order bound cannot be raised cheaply, and a converse

1. **Structured families.** ord α divides 2^{n/2} + 1. If 2^{n/2} + 1 = 3·W with W prime (Wagstaff-type), then any torus element other than a cube root of unity has order ≥ W ≍ q^{1/2}. The cube-root case occurs for only finitely many L, by a resultant degree count. So (W') would follow along L = 2p' + 1 with (2^{p'} + 1)/3 prime and 2 primitive mod L. Infinitude of such L is a **stronger** open problem (Wagstaff primes), so there is no gain.
   - For L = 3^j, 2^{3^{j−1}} + 1 has the forced small factors 2^{3^i} + 1. These are exactly the sub-tori T_1 ∩ F_{2^{2·3^i}}. Large order is equivalent to α avoiding these sub-tori to high power, which is again an order statement.
2. **Prime-factor bounds.** Every prime factor of 2^k + 1 is ≥ 2k + 1 (Zsigmondy), and the largest is ≥ k·exp(log k/(104 log log k)) (Stewart). That gives ord α ≥ L-ish only, the same as the trivial resultant bound.
3. **Below the order: equidistribution of tiny subgroups.** For r = |H| < n, span_{F2}(H) is a proper subspace, so some c has Ŝ(c) = r and μ = 1. For n ≪ r ≪ q^{C/log log q}, μ → 0 is expected (√(rn) heuristically) but unknown. That is the Bourgain–Glibichuk frontier itself. Voloch's r ≥ 2^{δ(log n)^2} lands in that unknown range.
4. **Converse (necessity).** If along a sequence of odd L the full-ring vector period T_v of the observable stays bounded, then the abelian witness gives ||Ō|| ≥ 1/T_v, so it is non-thermal. More generally, thermalisation along odd L forces T_v → ∞. So the conjecture is genuinely about growth plus equidistribution of these orbits. No argument can avoid controlling ord α.

**Verdict.** (W') is as weak as current tools allow. Closing it unconditionally needs either explicit elements of order ≥ 2^{Cn/log n} on Hermitian-unitary spectral curves, or Bourgain–Glibichuk below q^{C/log log q} in F_{2^n}. Both are open problems in their own right.

### §124.3 More data, and a final assessment of the wall

**eig3.py at L = 67 and 83.**
- L = 67: torus eigenvalues of order 2^33 + 1 (**full T_1**); split eigenvalues of index 9 in F_q^*.
- L = 83: quadratic eigenvalues of order ≈ q^{1.5} in F_{q^2}.

**Tally.** Whenever a torus eigenvalue occurs (L = 11, 13, 29, 37, 61, 67, 81), it generates T_1: 7 out of 7. Under a random model the chance is ≈ Π φ(2^{n/2}+1)/(2^{n/2}+1) ≈ 0.6^7 ≈ 3%. So "torus-primitivity" looks structural, not accidental.

**Routes tried in §124.2–124.3 and why each stops.**
1. Rough torus orders (Wagstaff-type 2^{n/2} + 1 = 3·prime): a stronger open problem.
2. Zsigmondy/Stewart: only ord ≳ L.
3. Designed eigenvalues α = w^{√q−1} with w = R(ζ): best known ord(w) ≥ exp(c√n) (Popovych; Gao; ASV), and the F_{√q}^* part of ord(w) is uncontrolled.
4. Kummer–Chebotarev ("α is not an r-th power mod P"): a single place per degree n is invisible to Chebotarev error terms (O(g·2^{n/2}) against one prime).
5. Joint (U, τ) pinching adds ⟨ζ⟩ (order L) to H. That is too small, and it also weakens the statement to translation-sector ETH.
6. Small-subgroup equidistribution below q^{C/log log q} in F_{2^n}: open (Bourgain–Glibichuk frontier).

**What a proof would need: a structural reason for torus-primitivity.** One would have to show, for every prime r | 2^{n/2} + 1 with r below 2^{n/2}·2^{−Cn/log n}, that α(ζ_L) ∉ T_1^r. The only primes r that can be handled are those where the Kummer cover K(α^{1/r}) is itself cyclotomic in y, so that splitting of Φ_L is decided by L mod (something). A spectral curve whose torus eigenvalue had this "cyclotomic Kummer" property for every r would give an unconditional theorem. No such curve is known, and generic curves do not have it.

## §125 Trading the order hypothesis for an incidence hypothesis (Ramsey route)

**Ramsey + clique lemma.** Let G be the anticommutation Cayley graph on the orbit {Q_t : t < T} on the ring. By §121.2, ||Ō_θ|| ≤ 1/√ω(G) for all θ. By Ramsey, ω(G) ≥ k as soon as T ≥ C(k + m − 2, k − 1), where m = α(G) is the largest *pairwise commuting* subset of the orbit. Hence
  ω(G) ≳ log T / log α(G).
- Unconditionally, T ≥ ord α(ζ_L) ≥ exp(δ (log n)^2) (Voloch, Integers 2007, applied to a point of the spectral curve over ζ_L).
- So **if α(G) ≤ n^C, then ω(G) ≳ (δ/C) log n → ∞ and ||Ō_θ|| ≲ (log n)^{−1/2} → 0, with no order hypothesis beyond the proven bound.**

> **(R) [incidence hypothesis]** Along the family, every pairwise-commuting subset of the orbit has size ≤ (log q)^C.

This is not an order statement. Checks:
- (R) **fails on dyadic rings**, where the commuting groups G_{p'} have size ≍ T. That is consistent with Thm 116'.
- On odd rings the best abelian groups found have size L ≍ log T (§119), which is consistent with (R).

**Structure of commuting sets (torus eigen-direction).** There c(d) = Tr(c·α^d) (§124(a)). A commuting set A ⊂ H ⊂ T_1 (after shifting) satisfies Tr(c·a·b^{−1}) = 0 for all a ≠ b in A, and also for a = b, since Tr(c) = c(0) = 0. On T_1, b^{−1} = b^{√q}, so the condition is B_c(a, b) = 0 for the nondegenerate F2-bilinear form B_c(x, y) = Tr(c x y^{√q}). Hence
  **A ⊂ T_1 ∩ U for a B_c-totally-isotropic F2-subspace U, with dim U ≤ n/2.**
- *Unconditional bound.* Complete character sums over the conic T_1 obey Weil (≤ 2q^{1/4}). So |T_1 ∩ U| ≤ (√q + 1)·2^{dim U − n} + 2q^{1/4} ≤ 1 + 2q^{1/4}. This is too weak for Ramsey: it would need T ≥ q^{k/4}.
- *Obstruction.* If m | n with v_2(m) = v_2(n) and Tr_{F_q/F_{2^m}}(c) = 0, then U = F_{2^m} is isotropic, and T_1 ∩ F_{2^m} is a sub-torus of size 2^{m/2} + 1. So (R) needs c generic with respect to subfields: no relative trace of c to a subfield F_{2^m} with m/2 ≫ log n may vanish. That is a checkable condition on the circuit and observable, and it is vacuous when n has no such divisors (e.g. n = 2p' with p' prime, where the only such m is 2).
- *Heuristic.* For generic isotropic U of dimension ≤ n/2, E|T_1 ∩ U| = O(1). The Weil error 2q^{1/4} is the only obstacle.

**Net status of the conditional part.** Full Strong ETH along odd L now follows from either:
- (W') ord ≥ q^{C/log log q}, via Bourgain–Glibichuk; or
- (R) commuting subsets of the orbit ≤ (log q)^C, via Ramsey, using only the proven Voloch order bound.

(R) is an incidence bound between the Hermitian conic T_1 and isotropic subspaces, intersected with H. It needs a power saving over Weil (q^{1/4} → q^{o(1)}) for these special subspaces. That is a finite-geometry question, which looks more approachable than explicit high-order elements.

### §125.1 Testing (R): commuting sets look random-graph-sized (≈ n), not q^{1/4}

Tool: incid.py. Graph on T_1 ⊂ F_{2^n}, with a ~ b iff Tr(c·a·b^{√q}) = 0, for random c with Tr(c) = 0. Exact maximum cliques (networkx) for |T_1| ≤ 257, greedy beyond.

| n | |T_1| | max commuting set (3 random c) | q^{1/4} | 2 log2 |T_1| (random-graph scale) |
|---|---|---|---|---|
| 10 | 33 | 5, 6, 7 | 5.7 | 10 |
| 12 | 65 | 9, 9, 8 | 8 | 12 |
| 14 | 129 | 11, 10, 13 | 11.3 | 14 |
| 16 | 257 | 12, 10, 13 | 16 | 16 |
| 18 | 513 | ≥ 12, ≥ 13 (greedy) | 22.6 | 18 |

The sizes track the random-graph clique number (≈ 2 log2 N − 2 log2 log2 N ≍ n) and fall below q^{1/4} from n = 16 on. **(R) holds numerically with α(G) ≍ n = log2 q** even for H = T_1. Smaller H only shrinks α.

**Reduction to a clean finite-field statement.** Let V := σ(U) = U^{√q}. Then T_1 ∩ U = {x ∈ U : x^{−1} ∈ V}, and isotropy says V ⊂ (cU)^⊥ for the trace form. So (R) follows from:

> **(R\*) [polylog inverse-incidence]** There is C such that for all n, all c ∈ F_{2^n}^* whose relative traces Tr_{F_{2^n}/F'}(c) are nonzero for every subfield F' with |F'| > n^C, and all F2-subspaces U, V with V ⊂ (cU)^⊥:
>   #{x ∈ U \ {0} : x^{−1} ∈ V} ≤ n^C.

- *Necessity of the trace condition.* U = aF', V = a^{−1}F' gives |F'| − 1 inverse pairs, and the isotropy condition is exactly Tr_{F_{2^n}/F'}(c) = 0.
- *Relation to known work.* Mattarei (Israel J. Math. 2007) classified inverse-closed additive subgroups (subfields, and trace-zero parts of quadratic subextensions). Csajbók proved |A^{−1} ∩ B| ≤ 2|B|/q − 2 over F_q, which is vacuous for q = 2. Mattarei later improved this to q^{d−1} + O(q^{d−3/2}), still exponential. (R\*) asks for a **polylogarithmic stability version over F2**, under an orthogonality constraint. No such bound is known; Weil gives only q^{1/4}.

**Updated conditional theorem.** Strong ETH (every eigenbasis, all matrix elements) holds along single-block odd families under any one of:
- (W') order ≥ q^{C/log log q};
- (R) polylog commuting sets;
- (R\*), plus the subfield-trace condition on c (checkable), plus the torus-eigenline structure.
With (R) or (R\*), the only order input is Voloch's **proven** exp(δ(log n)^2).

### §125.2 (R\*) as a sum-product statement, and why it is still out of reach

**Reformulation.** Take W := (cU)^⊥ ⊇ V. Then #{x ∈ U : x^{−1} ∈ V} ≤ r_{U·W}(1) := #{(u, w) ∈ U × W : uw = 1}. Here dim U + dim W = n, so |U||W| = q and the *average* multiplicity of an element of U·W is 1. (R\*) asks that the multiplicity of the single element 1 be polylog unless U and W are close to shifts of a subfield.

**Exact check.** The §125.1 clique numbers are exactly max_U |T_1 ∩ U| over isotropic U: every commuting set spans an isotropic U, and conversely T_1 ∩ U is commuting. So (R\*) is verified exhaustively in the torus case for n ≤ 16, with maxima 7, 9, 13, 13.

**What sum-product gives.** Over F_{2^n}, sum-product and energy bounds (Katz–Shen, Li–Roche-Newton, and the Bourgain–Glibichuk / Mohammadi energy estimates quoted in §124) give *power savings*: multiplicative energy ≤ |U|^{3−ε}, hence r(λ) ≤ |U|^{1−ε} for most λ, and nothing pointwise at polylog scale.
- Ramsey needs log|H| / log α → ∞. Power savings give α ≤ |H|^{1−ε}, i.e. ω ≥ O(1). That is useless.
- So (R\*) at polylog scale is a pointwise pseudo-randomness statement well beyond current sum-product technology over F2. The same holds for the subgroup version (α restricted to H).

**Map of the hard cores reached so far.** Each of these suffices for unconditional odd-ring Strong ETH along single-block families. Each is open.
1. **Order (W'):** ord α(ζ_L) ≥ q^{C/log log q} on a torus eigenline (explicit high-order elements; Artin along a thin sequence).
2. **Equidistribution below Bourgain–Glibichuk:** subgroups of size between exp(δ(log n)^2) and q^{C/log log q} in F_{2^n} equidistribute.
3. **Incidence (R\*):** polylog inverse-incidence of orthogonal subspaces over F2 (a pointwise sum-product statement).

They all express one phenomenon: the orbit {α^t} behaves like a random subset of the Hermitian conic. The data support this at every size tested.

### §125.3 Hilbert 90 on the spectral curve: torus-primitivity ⟸ Artin for a function β

- A torus eigenvalue satisfies α(ζ)·α(ζ^{−1}) = 1. So the branch α of the S-unit is ι-anti-invariant, N_{K/K^ι}(α) = 1, and by Hilbert 90 α = β/ι(β) for some β ∈ K = F2(X).
- At the place P over ζ_L: α(ζ) = β(P)^{1−√q}. Hence **torus-primitivity of α(ζ_L) ⟸ β(P) is a primitive root of F_q^*, or more weakly ord β(P)/gcd(ord β(P), √q − 1) = √q + 1.**
- *Test (hilb90.py).* Is β rational in y alone, i.e. α = ζ^e·R(ζ)/R(ζ^{−1}) with R ∈ F2[y], deg R ≤ 8? L = 13: one hit, consistent with chance (|T_1| = 65 against about 6,600 trials). L = 29: no hit among about 15,000 trials, against |T_1| = 16,385. So β is genuinely a function on the 4-sheeted curve, not a cyclotomic expression. That matches §122.3: the torus parts of cyclotomic units are just ⟨ζ⟩, of order L.
- *Consequence.* The core becomes Artin's conjecture for a single function β on X, along the thin sequence of places over ζ_L. No easier than (W').

## §126 C8 attack, step 1: a Frobenius-tower family with geometric growth of m′

**Where C8 stands (recap of §103–108).** dim U = 1 (chains are exactly the strings whose class lies in span(z)). Window ≥ W ⟺ the quadratic class map has no nonzero zero mod z on strings of width ≤ W. Two inputs are needed:
- (G′) m′ → ∞ along an explicit family (⟸ near-ordinarity: corank of the toric Hasse–Witt matrix = o(|Δ|));
- a non-degeneracy principle (Collision Lemma / dual-walk mixing, or the Castelnuovo–Severi divisor route).

**New family (frobfam.py).** Take a fixed base M0 and set M_k := M0(y^{2^{k−1}}) ⋯ M0(y^2) M0(y). This is a local TI Clifford circuit: the layers of M0 repeated with shifts multiplied by 2^j. Its depth is 8k when M0 has depth 8. Results, with dim V^ι − 1 = m′ (§107.2):

| base (depth 8) | k = 1 | k = 2 | k = 3 | k = 4 |
|---|---|---|---|---|
| seed 101: |Δ|, corank, dim V^ι | 19, 4, 8 | 59, 10, 25 | 133, **0**, 67 | 283, 4, 140 |
| seed 1 | 25, 4, 11 | 73, 4, 35 | 165, 4, 81 | 349, 8, 171 |
| seed 3 | 29, 4, 13 | 77, 8, 35 | 197, 6, 96 | 421, 26, 198 |

- |Δ| grows ≈ 2.1–2.3× per level (geometric in k), while the corank stays O(1) relative to |Δ| (≤ 26/421 ≈ 6%).
- So predicted m′ ≈ |Δ|/2 grows geometrically: ≈ 140–198 at k = 4, against ≈ 27–37 for the random depth-24–48 circuits.
- The spread R also grows like 2^k, so windows in cells must be checked against the light cone. Window certification (pumpw-type) on these circuits is next.

**Why this family may be provable.** Frobenius twists interact with Cartier through Λ(A(y^2)F) = A(y)Λ(F). The descent of M_k should therefore telescope onto the descent of M0, which suggests an inductive description of the F-crystal (N_k, Λ) and of its unit-root rank. If corank(M_k) ≤ C(M0) holds uniformly in k, then (G′) becomes a theorem for this explicit family.

**Next steps.**
1. Confirm m′ directly via the descent automaton (pumpu) for k = 2, 3.
2. Certify windows for M_k (adapt pumpw to read layer files).
3. Prove the telescoping corank bound.

**§126.1 Direct checks (pumpw_l.c = pumpw with LAYERS=file input).**
- m′ from the descent automaton matches the Hasse–Witt prediction dim V^ι − 1. Seed 101: k = 1 gives m′ = 7 (predicted 7); k = 2 gives m′ = 24 (predicted 24).
- Windows. Seed 101, k = 1: chains already at 4 sites. Seed 101, k = 2 (depth 16): no chains on ≤ 6 cells; 2 chains on 7 cells, minimal span 13. So **window = 12 sites at m′ = 24**, the same window/m′ ratio as the random depth-24 circuits (window 12 at m′ = 27).
- k = 3 (predicted m′ = 66): the global invariant space exceeds the 128-bit class-vector cap (KMAX = 128), so it is not yet certifiable. A multiword class representation is needed.
- **Reading.** The tower keeps the empirical window ≈ (m′ − 1)/2 sites while m′ grows geometrically in k. If that ratio persists, k = 3 and k = 4 would give windows of ≈ 30 and ≈ 70 sites. **The family is a concrete C8 candidate.** What remains is (G′) for the tower (corank = o(|Δ|), observed ≤ 26/421) and non-degeneracy (no zeros of the class map below width ≈ m′/4).

**§126.2 Multiword certifier (pumpw_big.cpp: 512-bit class coordinates, KMAX = 512; projects onto 64 random combinations of the a_k functionals when there are more than 64).**
- Validation: reproduces k = 2 exactly (2 chains on 7 cells, span 13).
- **Tower k = 3, seed 101 (depth 24):** global invariant space has dimension 182 (k = 2: 73). *Correction (§126.3):* the first k = 3 run used the default pumping exponent Lp = 128·Π_{d≤kdim}(2^d − 1), about 16,600 bits. That overflows the 8,192-bit bignum once kdim > 127, so its functionals were unreliable. Re-run with a correct Lp (§126.3): **no chains on ≤ 7 cells, so the window is ≥ 14 sites** (confirmed).
- Exhaustive enumeration is 2^{4w}. 7 cells took several minutes, and 8 cells would take about an hour. Certifying the predicted ≈ 30-site window needs an algebraic solver for the quadratic system Q: F2^{4w} → F2^{m′−1}: XL/Gröbner, or SAT with XOR clauses (60 variables, about 65 equations at w = 15).

## §127 Attacking (G′) through 2-group structure: provable, but it kills the window

**Idea.** Deuring–Shafarevich computes the 2-rank of a curve that is a tower of Z/2 (Artin–Schreier) covers exactly from ramification. A palindromic χ = t^4 + a t^3 + b t^2 + a t + 1 is such a tower:
- s = t + 1/t satisfies s^2 + a s + b = 0;
- then t^2 + s t + 1 = 0.
With AS forms σ^2 + σ = b/a^2 and τ^2 + τ = 1/s^2, Deuring–Shafarevich gives
  2-rank(X) = 2(r_1 − 2) + r_2 + 1,
where r_1 ≈ #distinct zeros of a in F̄2^* and r_2 ≈ #points of S over zeros of b. So m′ ≈ 2-rank/2 would be **provably** linear in the number of distinct roots of tr M and c_2. That would be (G′) for a designed family, e.g. a(y) = y^n + y^{−n} + 1 with n odd (2n distinct roots).

**When is χ palindromic?** Symplecticity gives c_3 = c̄_1 = tr M̄ = tr M^{−1}. So χ is palindromic in t ⟺ tr M = tr M^{−1}. This holds for **time-reversal-symmetric** circuits M = (V K_1 V^{−1})(W K_2 W^{−1}), with K_i on-site involutions (M is a product of two involutions, so it is conjugate to its inverse).

**Test (trs.py, seeds 1–3, half-depths d = 2–8).**
- χ is palindromic in all 12 cases. ✓
- Toric Hasse–Witt coranks are large (|Δ| = 35–59, coranks 10–31; dim V^ι = 2–21, erratic). This matches Deuring–Shafarevich: AS towers are far from ordinary, and the 2-rank is set by ramification, not genus.
- **Windows collapse.** trs_2_6 (m′ = 16): 69,439 chains on ≤ 5 cells, minimal span **2 sites**. trs_1_8 (m′ = 20): 4,319 chains, minimal span 2.

**Conclusion.** The 2-group route makes (G′) provable but destroys non-degeneracy. Time reversal makes short Paulis chains: they commute with their reversed images along whole progressions. So **thermal windows need non-2-group monodromy of the spectral curve**. That is exactly the regime where Deuring–Shafarevich does not apply and ordinarity is a genuine global statement (§108). This is a structural reason why (G′) and non-degeneracy have to be proved together, in the non-2-group regime.

### §127.1 (G′) for the tower: routes tried

1. **Telescoping.** M_k = M0(y^{2^{k−1}}) M_{k−1}(y). Powers M_k^n do not factor through Frobenius, so the identity Λ(A(y^2)F) = A(y)Λ(F) does not relate the descent of M_k to that of M_{k−1}. There is no relation between χ_k and χ_{k−1} beyond the Newton polygon.
2. **Frobenius powers of one circuit** (M^{2^k}). In char 2, χ_{M^2}(T, y) = Σ c_i(y)^2 T^i, which is the Frobenius twist of X. The 2-rank is unchanged, so this gives no growth.
3. **Explicitly ordinary families.** In char 2:
   - Artin–Schreier towers (2-groups) are computable but kill windows (§127).
   - Odd-order Kummer covers t^m = f(y) are incompatible with a degree-4 palindromic-type symplectic χ.
   - Fermat-type curves are supersingular, not ordinary.
4. **What remains.** A genuinely global argument for the unit-root rank of the rank-3 F-crystal (N_k, Λ), in the non-2-group regime. A random-matrix-type bound, Pr(corank ≥ j) ≤ 2^{−cj}, would suffice for the existence form of C8, but it needs an equidistribution theorem for Hasse–Witt matrices of spectral curves of random TI Clifford circuits. No such theorem is known (cf. Achter-type results only for full moduli families).

**Assessment.** (G′) for any explicit non-2-group family is an ordinarity statement for a structured family of curves, an open-type problem in arithmetic geometry. Combined with §127 (2-group families are provable but non-thermal), C8 has no viable proof route at present. Its evidence: certified windows 12 → ≥14 sites along the tower; m′ geometric; corank O(1) in all samples.

**§126.3 Correct pumping exponent and SAT certification.**
- *Bug.* The default Lp overflows BW·64 = 8192 bits for kdim > 127. Fix (lpcalc.py): compute the minimal polynomials of A0 and A1 by Wiedemann / Berlekamp–Massey and factor them. Then Lp = lcm over factors f^e ≠ x^e of (2^{deg f} − 1)·2^{⌈log2 e⌉}, times a power of 2 that is at least the nilpotency index. This Lp is a valid common multiple, as §111 requires.
  - k = 2: A0 minpoly factors (1,4), (1,7), (3,2), (14,2); Lp has 19 bits. It reproduces the 2 chains on 7 cells, span 13.
  - k = 3: factors (1,5), (1,6), (4,2), (14,2), (38,2); Lp has 56 bits.
- *SAT route (satwin.py, CryptoMiniSat with XOR clauses).* Variables x_p; y_pq = x_p x_q via 3 clauses; one XOR per a_k functional (KK = 64 functionals; using fewer constraints keeps UNSAT sound). Plus "nonzero" and "first cell nonzero" (translation).
  - Validated: k = 2, w = 7 gives SAT, span 13, in 10 s.
  - **k = 3, w = 7: UNSAT in 0.8 s.**
  - k = 3, w = 9 and 11: no answer within 250 s. CryptoMiniSat struggles with the quadratic structure.
- *Enumeration (exhaustive Gray code, exact up to the KK = 64 functional cap, which can only over-report chains).*
  - k = 3, w = 8 (2^32 patterns, ≈ 100 s): **0 chains**.
  - k = 3, w = 9 (2^36 patterns, ≈ 45 min): **0 chains**.

> **Record (finite).** The depth-24 Frobenius-tower circuit M_3 (base `layers 8 101`, shifts ×1, ×2, ×4) has **no chain on any 9 consecutive cells**. By §111, every local Pauli on ≤ 18 consecutive sites is thermal in every eigenbasis on every large ring. The previous record was 16 sites at depth 48. The predicted window at k = 3 is ≈ 30 sites; certifying beyond 9 cells needs a stronger algebraic solver than enumeration or CryptoMiniSat.

### §128. Frobenius recursion test for (N) — killed
M_{k+1}(y) = M_k(y²)·M0(y). Hoped-for recursion: Cartier halves (even/odd cells) of a level-(k+1) chain are level-k chains.
Data (seed 101): k=2 chains on ≤7 cells are exactly 76bb29a, 5ea2903 (span 13). Halves: 7b2a/6b9 and 5a93/e20.
None of these (nor shifts) is among the 519 k=1 chains on ≤4 cells. Conversely the pullback v(y²) of the k=1 chain cc (=c0c) is not a k=2 chain.
So the class map does not intertwine with Λ cell-wise; the M0(y) factor mixes even/odd cells. (N) cannot come from a naive halving recursion; a twisted
recursion must carry M0(y) as a coupling between the two halves (next: test Λ applied to M0(y)·v rather than v).

### §128.1. Twisted halving (apply M0(y) or M0(y)^T, then Cartier-halve) — also fails
k=2 chains 76bb29a, 5ea2903; w = M0·v or M0^T·v; halves (normalized):
 N: 6796/36d42, 7f08962/4cd272; T: 3b182ae/71ca9e, 3bdb4e/36b09e.
Every half fitting in ≤6 cells is NOT among the 133,055 level-1 chains on ≤6 cells (the 7-cell ones are undecided).
Caveat: M0^{-1} variants not tested (same symplectic family; expected same). Conclusion: no cell-local Frobenius recursion; (N) needs a global
(degree/valuation) argument on the class quadratic form, not induction on the tower.

### §129. Block lemma: a provable sufficient condition for (N)
Lemma (rank-1 avoidance). Let S_d = span(X1, B_0, …, B_{d-1}) (classes mod U). If for every nonzero a,b ∈ F2^4 the cross class
B_{w-1}(a⊗b) ∉ S_{w-1}, then no chain lives on w cells. Proof: a pattern on exactly w cells has class ≡ B_{w-1}(c_0⊗c_{w-1}) mod S_{w-1},
since the only pair at offset w-1 is (first, last); c_0,c_{w-1} ≠ 0. ∎  (Monotone: RA_w for all w ≤ W ⇒ window ≥ 2W.)
Data (seed 101 tower, 64-functional projection, which is sound for this direction):
 dim S_d: k=1: 6,6,… ; k=2: 10,23,23… ; k=3: 10,25,40,54,64(cap)…  — each new offset adds ≈15 = full block rank until saturation at m'.
 RA holds: k=2 for w≤2; k=3 for w≤5 except one rank-1 tensor at offset 3 (enumeration covers it).
So (N) in linear form: (B) the offset blocks are in general position (dim S_d ≈ min(10+15(d-1), m')) and avoid rank-1 tensors. With (G′) this gives
window ≳ 2m'/15 → ∞, i.e. C8. (B) is a statement about the F2[y]-module generated by the 16 pair classes — next: prove its growth via module structure.

### §129.1. Krylov route for (B) — killed
Hope: a linear T on the class space with T·B_d(a,b) = B_{d+1}(a,b) (then S_d is a Krylov space and grows until saturation).
Test (k=3, 64-projection): consistency rank([in|out]) vs rank(in) for d<D: D=2,3: 15/15, 30/30 (vacuous, inputs independent);
D=4: 44 vs 45; D=5: 59 vs 60. Inconsistent ⇒ no such T. Frobenius d↦2d: 64 vs 75, also no. (k=2 over d<11: 22 vs 44.)
So the cross-classes are not translates in a module on the class side. Remaining structure: dual side — each functional f gives a 4×4 matrix
sequence F_f(d) (f∘B_d), plausibly Laurent coefficients of a rational matrix; (B) = independence of these coefficient blocks. Open.

### §129.2. Dual-side structure of the cross classes B_d — none found
Computed B_d(a,b) (64-functional projection) for d<300, levels k=2,3 (LONGB mode; agrees with DUMPB for small d).
 (i) Rationality: per-functional bit sequences d↦f(B_d(a,b)) have Berlekamp–Massey linear complexity 145–154 over 299 terms (≈ n/2):
     indistinguishable from random; no rational generating function of small degree.
 (ii) 2-automatic linear kernel: no linear map sends (B_d,…,B_{d+s-1}) to B_{2d+r} for s=1,2,3, r=0,1 (rank in|out = in + 64 every time).
 (iii) dim S_D: k=2: 6,20,23,23…; k=3: 6,21,36,50,64(cap).
So B_d behaves as pseudo-random vectors in the m'-dim class space; (B) is a genuine equidistribution statement, of the same nature as the
odd-ring wall (W′), not a structural consequence. No proof route from module/recurrence/automaton structure.

## 130. C8 via Cartier exactness + Castelnuovo–Severi (proof architecture)
Setting: spectral curve X: χ(t,y)=0 (assume smooth projective model, geometrically irreducible), y: X→P¹ of degree 4, genus g.
By §107.3, class(v) = stable Cartier image of ω_v := t·q_v(t)·(dt/t∧dy/y)/χ, q_v of y-degree ≤ c0·w for a width-w string.
Chain ⟺ C^K ω_v ∈ ⟨z⟩ for K large.

Step 1 (Cartier, standard: Cartier 1957 / Serre "Sur la topologie des variétés algébriques en caractéristique p"). On a smooth curve in
char 2, Cη=0 ⟺ η = df. Iterating with C(f²η)=f·Cη: C^Kω=0 ⟹ ω = df_1 + f_2^{-?}… ; precisely ω = Σ_{j<K} d(h_j) with h_j having
pole divisor ≤ 2^j·(poles of ω). Need: explicit statement + proof of this degree bound (Lemma 130.1, to write).
Since K ≈ log2 w (§107.4), every h_j has degree ≤ c1·w².

Step 2 (Castelnuovo–Severi, standard: Accola / Stichtenoth Thm 3.11.3). If h: X→P¹ has degree d and F(h)∩F(y) = F2 (no common
subfield beyond constants), then g ≤ 3(d−1). So if c1·w² < g/3, each h_j lies in a common subfield with y, i.e. h_j factors through
a cover X→X'→P¹_y with X' ≠ X.

Step 3 (vertical case, NEW, Lemma 130.2 to prove). If all h_j factor through proper subcovers of y, then ω_v ∈ ⟨z⟩ + 0,
i.e. the string is either trivial or in class z. Plausible because exact forms pulled back from a degree-≤2 subcover have
t-structure incompatible with t·q_v/χ unless q_v is (anti)symmetric under the deck involution — the ι-anti-invariance that
defines z.

Conclusion (conditional on 130.1, 130.2, and g→∞ with m′→∞ i.e. (G′)): window ≥ c·√g. The Frobenius tower has g ~ 2^k, so window
→ ∞: C8. Note this route needs NO pseudo-randomness — only (G′), which is about the spectral curve, plus two lemmas of classical type.
Weak points: (a) the w² loss from Witt-type iteration (fine for C8, loses linearity); (b) smoothness/irreducibility of X for the tower
(checkable: Newton-nondegeneracy, §107.1); (c) X may have intermediate subcovers—Step 3 must handle them.

### §130.1. Lemma 130.1 — corrected form, and the obstruction
Char 2, separating x: every η = (u0² + u1² x) dx, C(η) = u1 dx; Cη = 0 ⟺ η = d(u0² x) exact.
Higher kernels are NOT sums of exact forms: C(h dh) = dh (write h dh with x = h: u0 = 0, u1 = 1), and more generally
C(h^{2^j−1} dh) = h^{2^{j−1}−1} dh. Hence (Illusie's B_K): C^K ω = 0 ⟺ ω = d f_0 + Σ_{1≤j<K} h_j^{2^j−1} d h_j.
Pole orders halve under C, so the TOP-down peeling gives d h_j with poles ≤ N/2^j (N = pole order of ω_v = O(w)).
OBSTRUCTION: a primitive f of a given exact form is only defined modulo K² (d(a²) = 0). Its odd-order principal parts are forced
by df (size O(w)); the even ones are free, and killing them globally is a Mittag-Leffler problem with obstruction in H¹(X,O), dim g.
So the minimal degree of f (and of each h_j) is only bounded by O(w) + O(g), and Castelnuovo–Severi (needs deg < g/3) gets nothing.
The defect is exactly at the scale of the window. Step 1 of §130 fails as stated.
Salvage candidates: (a) apply CS not to f but to the pair (f mod K²) — i.e. use the purely inseparable structure / the curve X^{(1/2)};
(b) bound the minimal representative via the 2-rank: the K²-ambiguity lives in H¹(O) on which Frobenius acts, and on the ordinary
(étale) part it might be absorbable — this ties the defect to the Hasse–Witt corank, which is O(1) in data (§108.4, mean 3.9).
If (b) works, deg f ≤ O(w) + O(corank) and C8 follows from (G′) + bounded corank.

### §130.2. Salvage (b) worked out: the obstruction is Frobenius vs the pole filtration
Let ω = df exact with poles on P_ω (total order N = O(w)). Locally f = (odd part, forced by ω) + s². Since f is global, the Mittag-Leffler
class of all principal parts vanishes in H¹(X,O):  e(ω) + F(c) = 0, where e(ω) := class(odd parts) and c := class(s), F = Frobenius on H¹(O)
(squaring principal parts induces F). Any other primitive is f + a², changing s by principal parts of a, so c is an invariant of ω and
  min deg f = N + 2·min{ m : c ∈ W_m },  W_m := span of classes of principal parts of order ≤ m supported on P_ω.
F maps W_m → W_{2m}. So a small primitive exists iff F^{-1}(e(ω)) ∈ W_{small}, where e(ω) ∈ W_N. On the ordinary part F^{-1} exists but does
NOT respect the filtration downward; for a "generic" Frobenius, F^{-1}W_N ∩ W_M has dim ≈ max(0, N + M − g).
So: Castelnuovo–Severi only bites for those ω whose Frobenius-preimage is filtration-small, and controlling how many such ω come from strings
is again a codimension-≈g condition — the same 2^{-m′} heuristic as §129. Salvage (b) does not remove the equidistribution core; it
relocates it to an explicit, classical-looking statement:
  (FW) For the tower's spectral curves, F^{-1}(W_N) ∩ W_M = 0 (mod the z-line) whenever N + M ≤ c·g.
(FW) is a "Frobenius is far from filtration-preserving" statement — cousin of Stöhr–Voloch Frobenius non-classicality. It is finite
linear algebra per curve (Hasse–Witt matrix in a Weierstrass-adapted basis), so it can at least be CHECKED for k=2,3 exactly.

### §130.3. (FW) checked exactly (cmarg/fw.py) — FALSE as stated; Cartier is depth-halving
Toric model, A_N = span{ω_u : u interior, vertical depth h(u) ≥ N} (forms vanishing to order ≥ N over y=0,∞). Computed
d(N,M) = dim{η ∈ A_N : Cη ∈ A_M} vs generic max(0,|A_N|+|A_M|−g), tower seed 101, k=1,2,3 (g = 15, 51, 125).
Dual form of (FW) is d(N,M) = generic. Data: d(N,M) = |A_N| for M ≲ N/2 + 1 (forced: C(ω_u) only involves v with 2v−u ∈ Δ, so
depth(v) ≥ depth(u)/2), and beyond that d drops by one column-width per step, e.g. k=3, N=10: 65 for M≤5, then 59,53,…,5,0 —
i.e. d(N,M) ≈ |A_{M + ⌈N/2⌉}|, NOT generic (generic would be 29 at M=6 vs actual 59).
Rows N=0,1 are generic; the excess is entirely the toric depth-halving.
Meaning: Frobenius is filtration-compatible on the toric spectral curve (pole order doubles exactly), so low-degree primitives exist
for structured ω; the Castelnuovo–Severi route cannot work through (FW). BUT the excess is an explicit lattice-point formula, not
randomness: the Cartier operator on A_N is (block) triangular in depth with diagonal blocks indexed by depth classes mod 2.
New angle: (B)/(N) might be provable by tracking a string's form t·q_v·ω through depth layers exactly (each C step halves depth,
z-line sits at the bottom) — i.e. an explicit "depth descent" bookkeeping instead of an equidistribution bound.

### §130.4. Depth descent is vacuous on ordinary curves (cmarg/fw2.py)
Stable Cartier projection π restricted to depth layers: k=3 (g=125): curve is ORDINARY (stable rank 125), π injective on every layer
(rank 6 per full layer = layer size), π(A_N) = |A_N|. k=2 (g=51): stable rank 43, corank 8 at the shallow/deep end only.
So C is invertible on H⁰(Ω) for the tower at k=3; depth bookkeeping carries no information. The entire content of (N) is in the
quadratic map v ↦ ω_v = t·q_v·ω (q_v = v(1/y)ᵀ J adj(t−M) v(y)) from width-w strings into the 2-torsion: chains = its zeros mod z.
Every route (§128–130.4) lands on this one statement; it is an equidistribution/avoidance property of a quadratic map into Prym[2]
and none of the structural tools (module, recurrence, automaton, Castelnuovo–Severi, Frobenius filtration) touches it.

## 131. Explicit family: Artin–Schreier spectral curves (route 1)
Take one qubit per cell, M_a = [[a(y), 1],[1, 0]] ∈ SL2(F2[y^±]) (realizable: = H·(controlled phase pattern a(y)); a Laurent poly).
χ(t) = t² + a t + 1. With t = a s: s² + s = 1/a², an Artin–Schreier curve X_a.
(G′) is FREE here: Deuring–Shafarevich ⇒ 2-rank J(X_a) = (#distinct poles of 1/a² over F̄2) − 1 = (#distinct roots of a) − 1 (+ boundary at y=0,∞).
For squarefree a of degree n: 2-rank = n − 1 + O(1) → ∞ with n.
Explicit class (heuristic, §107.3 dictionary specialised): the étale 2-torsion of X_a is spanned by differences of the ramification
points P_α (a(α)=0, where t² = 1, t = 1). adj(t − M) at t=1, y=α is [[1,1],[1,1]] = (1,1)ᵀ(1,1), and Jᵀ·that is the same rank-1 matrix.
So the α-coordinate of class(v) is   p_v(α)·p_v(1/α),  p_v := v_1 + v_2 (a Laurent poly of width ≤ w).
Chain ⟺ p_v(α)p_v(1/α) = 0 for all roots α (mod the single z-relation).
Counting lemma (elementary): p_v must vanish on at least one of {α, 1/α} for every root, i.e. on ≥ n/2 − O(1) distinct points, so
width(v) ≥ n/2 − O(1), unless p_v ≡ 0 (then v is in the trivial/z sector, to be checked).
⇒ window ≥ n − O(1) sites for M_a with deg a = n squarefree: UNBOUNDED. This would be C8 with an explicit, elementary proof.
Gaps to close, in order:
 (i) The thermal ⟺ class ∉ U theory (§111) was developed for Sp4 (2 qubits/cell); redo or embed for Sp2 (e.g. M_a ⊕ M_a).
 (ii) Prove the class formula p_v(α)p_v(1/α) (the residue/Abel–Jacobi computation at ramification points) — this is now a concrete
      local calculation, not equidistribution.
 (iii) Identify z and U in this family; check p_v ≡ 0 strings.
 (iv) Numerically certify windows for a few a (deg 4..12) with the pumpw pipeline after (i).

### §131.1. First tests of the Sp2 / Artin–Schreier family (cmarg/as_test.py, as2.py, as3.py)
Class computed by toric Cartier on t·q_v (§107.3 dictionary, applied to Sp2 with χ = t² + τt + 1), 40 steps.
(a) M = [[a,1],[1,0]] (time-reversal-symmetric shape): FAILS — zero-class strings of width 2 (e.g. v=(y,1)) for every a. Consistent
    with §127 (TRS kills windows). The p_v(α)p_v(1/α) formula of §131 is wrong for it.
(b) Generic M = [[a, ab+1],[1, b]], τ = a+b. Class map verified quadratic (all third derivatives vanish). Shortest zero-class string,
    exhaustive over width ≤ 6:  deg τ = 5: 3 cells;  deg τ = 9: 5 cells;  deg τ = 13: none (≥ 7).  Zero fractions 91, 4, 0 of 4095.
    So windows GROW with deg τ in this explicit 1-qubit family (subject to the Sp2 version of §111).
(c) Corrected local formula: at a root α of τ (so a(α)=b(α), t=1), adj(1−M) = (1+a, 1)ᵀ ⊗ (1, 1+a) is rank one, giving the
    α-coordinate ℓ(α)·ℓ′(1/α) with ℓ = v1 + (1+a)v2. Test (deg τ = 9, W=5, all 1023 strings): predicts zero-class correctly on 1007;
    7–14 false zeros (expected: boundary coordinates at y=0,∞ not included) and 2 MISSED zeros (0x1a6, 0x269) in every variant
    (orientation/inversion choices). So the ramification-point formula is nearly but not exactly the class; the 2 missed zeros are
    unexplained. Next: add the boundary (y=0,∞) coordinates explicitly and recheck the two strings by hand.

### §131.2. The two missed zeros (cmarg/as4.py, as5.py)
τ = (y²+y+1)(y⁷+y⁵+y⁴+y³+1). Self-reciprocal factor y²+y+1: both missed strings have ℓ ≡ ℓ′ ≡ 0 there (fine).
Degree-7 factor: ℓ, ℓ′ are NONZERO (e.g. 0x1a6: ℓ = y⁵+y⁴+1, ℓ′ = y⁴+y³+y mod f), so ℓ(α)ℓ′(1/α) ≠ 0 in F_128, yet the
toric-Cartier class is exactly 0. Symmetrised rule for self-reciprocal factors changes nothing. So the rank-1 "product at the
ramification point" is NOT the étale coordinate; the true coordinate at α is a quadratic form in v that does not factor (likely
ℓℓ′ plus a correction from the second-order term of adj(t−M) along the fibre, since t=1 is a double root of χ at α).
Status: generic Sp2 family has growing shortest-zero width (3,5,≥7) and the class is an explicit quadratic map in ~dim 2-rank, but
the closed form for it is not yet right. Next: compute the local expansion at the ramified point to second order (t = 1 + u,
u² ≈ τ) instead of evaluating adj at t = 1.

### §131.3. Exact structure of the Sp2 class map (cmarg/as6.py–as8.py)
Norm-form element: t·q_v = g·t + c1 in K = F(y)[t]/(t²+τt+1), with (J swaps the two components, adj = [[t+b, ab+1],[1, t+a]])
  c1 = v1(1/y)v2(y) + v2(1/y)v1(y),   c0 = v1(1/y)(v1 + a v2)(y) + v2(1/y)(b v1 + (ab+1) v2)(y),   g = c0 + c1·τ.
Verified (deg τ = 9, all 1023 strings of width ≤ 5):
 (1) class(v) is an F2-LINEAR function of the pair (g, c1)  [rank(g,c1)=19, rank(joint)=19]; not of g alone (16 vs 18).
 (2) mod τ: class is linear in (g mod τ, c1 mod τ) up to ONE extra dimension (rank 12 → joint 13); class rank 9 = (#roots − 1) + 1.
     The extra dimension is not g(1), c1(1), g(0), c1(0) or parity features (boundary, still unidentified).
 (3) The two zero-class strings 0x1a6, 0x269 have (g, c1)(α) = (7, 25) in F_128 (same for both) and vanish at the F4 roots.
So the class is: a linear map of the values (c0(α), c1(α)) at the roots of τ (note g ≡ c0 mod τ), plus one boundary bit.
The §131 rank-1 formula was the wrong linear combination; the right object is the pair (c0(α), c1(α)) with a fixed linear map L_α.
Next: determine L_α exactly (fit the 8-dim class from the 18-dim root data), check whether it is F_{2^d}-linear
(class_α = λ_α c0(α) + μ_α c1(α)); if so, chain ⟹ c0 + κ c1 ≡ 0 mod τ (κ = μ/λ), a single polynomial congruence of degree
~2w + deg a, which forces 2w + deg(a)+deg(b) ≳ deg τ ⇒ window ≳ (deg τ − deg a − deg b)/2: C8 for this family once a,b are chosen
with deg τ ≫ deg a + deg b — impossible since τ = a + b! ⇒ need the bound to use the extension-field structure, not degree. To check.

### §131.4. Is the root map F_{2^d}-linear? (cmarg/as9.py) — evidence NO
Features (g mod τ, c1 mod τ) ∈ (F2[y]/τ)² (dim 18). Strings of width ≤ 5 / ≤ 7 span only 12 / 14 of the 18 dims; joint rank with class
13 / 15 (the one boundary bit). Kernel (class-0 combinations inside the span): dim 4 / 6. F_{2^d}-linearity ⟺ kernel closed under ×y mod τ.
At W=7 one kernel vector k has y·k inside the feature span, and y·k is NOT in the kernel. So (modulo the unidentified boundary bit, which
could perturb this) the per-root map is not of the form λ_α c0(α) + μ_α c1(α). The congruence route of §131.3 does not apply as hoped.
State of the Sp2 family: exact structural description (class = linear in norm-form element, essentially root values of (c0,c1) plus one
boundary bit), strong numerics (shortest zero width 3, 5, ≥7 for deg τ = 5, 9, 13), but no proof of growth yet.

### §131.5. EXACT class formula for the Sp2 Artin–Schreier family (cmarg/as10.py, as11.py)
Derivation. Use the form q_v·dt∧dy/(yχ) (NOT t·q_v: the log form already carries 1/t); residue along t gives η = q_v dy/(yτ).
With t = τs (s²+s = 1/τ²) and q_v = c0 + c1 t:  η = (c0/τ) dy/y + s·c1 dy/y.
Cartier: C(sφ) = sC(φ) + C(φ)/τ (from s = s² + τ^{-2} and C(f²ω) = fC(ω)), C on base log forms decimates exponents, and
Res_α(Cω) = Res_α(ω)^{1/2}. Tracking the Frobenius-normalised residues lim Res_α(ψ_k)^{2^k} at each root α of τ gives the invariant
  I_α(v) = c0(α)/D_α + Σ_{n≠0} c1[n] α^n Σ_{j=1}^{v2(n)} D_α^{-2^j},     D_α := α τ′(α),
and the s-part leaves only the constant coefficient c1[0] (boundary bit).
Claim: class(v) ∈ ⟨z⟩ ⟺ c1[0] = 0 and I_α(v) = 0 for every root α of τ (squarefree τ).
Verified, deg τ = 9 (a = 1+y³+y⁵+y⁸+y⁹, b = y+y²), ALL strings width ≤ 5 and ≤ 6 (1023, 4095): zero missed chains; the 2 / 6
"false zeros" all have the SAME nonzero class, supported on t·τ — that is z. So the formula is exact modulo z, which is exactly the
chain criterion. This also explains §131.4: I_α is not F_{2^d}-linear in (c0(α), c1(α)) because of the 2-adic digit weights.
Status: an explicit, essentially proved (rigor: squarefree τ, behaviour at y = 0, ∞) closed form of the chain condition for a whole
family with (G′) free. Next: (1) check other (a,b); (2) use the cheap formula to compute minimal chain width for large deg τ;
(3) attack the window bound from I_α directly.

### §131.6. Formula verified on more circuits; shortest chains from the formula (cmarg/as12.py, as13.py)
Exhaustive (width ≤ 5) agreement of the §131.5 criterion with toric-Cartier classes, modulo the single class z = [t·τ]:
 a=100101,b=01 (τ factors 1,4): 0 missed, 8 false-zero all = z.   a=1101001,b=0011 (1,5): 0 missed, 7 all = z.
 a=10010100110101,b=011 (13): exact, 0/0.   a=1001010011,b=0110 (2,7): 0 missed, 2 = z.
 (Excluded: τ(0)=0, i.e. a root at y=0 — boundary case, D_α = 0.)
Shortest chain width (chains = class ∈ ⟨z⟩, exact width), via the formula: deg τ = 5 → 3 cells; 9 → 5; 13 → 6.

## 132. C8 for an explicit family, modulo three lemmas
Family: b = y, a = A(y²) (A ∈ F2[y], A(0)=1), M = [[a, ab+1],[1, b]], τ = A(y²) + y, N := deg τ = 2 deg A.
Key: τ′ = 1, so τ is automatically squarefree and D_α = α τ′(α) = α for every root. Also a ≡ b = y mod τ.
Then the §131.5 invariant becomes the evaluation at α of ONE Laurent polynomial independent of A:
  R_v(y) := y^{-1} c0′(y) + Σ_{n≠0} c1[n] Σ_{j=1}^{v2(n)} y^{n−2^j},
  c0′ := v̄1(v1 + y v2) + v̄2(y v1 + (y²+1) v2),  c1 := v̄1 v2 + v̄2 v1  (v̄(y) = v(1/y)).
Chain ⟺ c1[0] = 0 and τ | R_v.   R_v has exponents in [−2W, W], so span(R_v) ≤ 3W.
THEOREM (conditional). If (L) R_v ≢ 0 for every nonzero string v with c1[0]=0, then every chain has 3W ≥ N, i.e.
  window ≥ N/3 − O(1) cells → ∞ as deg A → ∞.  This is C8 for the family, with (G′) automatic (Deuring–Shafarevich).
Evidence:
 (L) exhaustively true for all strings of width ≤ 10 (cmarg/univ.c, 2.5 s): no "universal chains".
 Formula checked against toric Cartier for a = 1+y²+y⁶, b = y (0 missed, false zeros = z).
 Shortest chains (formula): N = 6 → 5 cells, N = 10 → 6, N = 14 → > 8 cells.
Remaining gaps: (L) for all widths (a leading/trailing-term argument on a quadratic Laurent identity);
rigorous write-up of the residue derivation (§131.5); the Sp2 (one-qubit) version of the thermal criterion §111.

### §132.1. Toward (L)
Exhaustive: no universal chains for width ≤ 13 (univ.c, 3 min).
Simplification. Let S(v) := v̄v = |v| + Σ_{i<j}(y^{j−i}+y^{i−j}) (symmetric; top coefficient at y^{span} is 1). Then
  c1[0] = 0 automatically,   c0′ = S1 + y·c1 + (y²+1)S2,   R = y^{-1}S1 + (y + y^{-1})S2 + c1 + E,
  E = Σ_{n even≠0} c1[n] Σ_{j=1}^{v2(n)} y^{n−2^j}  (only even exponents).
Lemma 132.2 (proved). R ≡ 0 ⇒ S1_even = 0 and (y+y^{-1})·S2_even = c1_odd.
 Proof: the odd-exponent part is R_odd = y^{-1}S1_even + (y+y^{-1})S2_even + c1_odd (E is even). S_even, c1_odd are
 symmetric under ι: y↦1/y, so R_odd + ι(R_odd) = (y+y^{-1})S1_even. If R ≡ 0 this vanishes, so S1_even = 0. ∎
Reformulation: split v1 = p(y²) + y·q(y²). S1_even = S(p)(y²) + S(q)(y²), so S1_even = 0 ⟺ p̄p = q̄q in F2[y^±]
 (p and q have the same autocorrelation; in particular |p| ≡ |q| mod 2 and span p = span q).
Trivial cases proved: v2 = ∅ ⇒ R = y^{-1}S1 ≠ 0;  v1 = ∅ ⇒ R = (y+y^{-1})S2 ≠ 0.
Top-term case (both nonempty): with m = top exponent of c1, m ≥ (s1+s2)/2, and the configuration s1−1 = s2+1 forces m = s1−1
 too, giving three coefficient-1 terms at the top ⇒ R ≠ 0. Remaining: the cases where exactly two of {s1−1, s2+1, m} tie.
Next: finish the case analysis using Lemma 132.2 (autocorrelation constraint on v1) and the even part.

### §132.2. Clean consequences of R ≡ 0 (u := y + y^{-1})
Symmetrising the whole R (c1, S1, S2 are ι-symmetric; ι(E) reindexes n ↦ −n using c1[n] = c1[−n]):
  R + ι(R) = u·S1 + E + ιE,   E + ιE = Σ_{n even≠0} c1[n] yⁿ Σ_{j=1}^{v2(n)} u^{2^j}.
So R ≡ 0 implies the three identities
  (I1) S1 = Σ_{n even≠0} c1[n] yⁿ Σ_{j=1}^{v2(n)} u^{2^j − 1}       (RHS has only ODD exponents ⇒ S1_even = 0, recovering 132.2)
  (I2) u·S2_even = c1_odd                                              (odd part of R)
  (I3) y^{-1}S1_odd + u·S2_odd + c1_even + E = 0                       (even part of R)
(I1) is strong: the autocorrelation of v1 is determined by the even-shift cross-correlation of (v1, v2) through a 2-adic
digit transform. (I2) ties v2's even autocorrelation to the odd cross-correlation.
Proof of (L) should come from (I1)+(I2) by comparing top degrees: S1 top s1 (coeff 1), c1 top m ≥ (s1+s2)/2.
Status: (L) verified to width 13; full proof not finished.

### §132.3. Which identities do the work? (cmarg/univ2.c)
Counts of exact-width-W strings satisfying: odd part of R = 0 (I2) | symmetrised (I1) | both | R ≡ 0:
 W=4: 28 | 12 | 2 | 0;  W=6: 166 | 40 | 4 | 0;  W=8: 954 | 432 | 34 | 0;  W=10: 5066 | 1408 | 48 | 0.
So (I1)+(I2) do NOT suffice; the even part (I3), which contains the 2-adic tail E, is needed to kill the last cases.
A pure top-degree argument on (I1) gives only s1 = max_{n} (n + 2^{v2(n)}) − 1 ≤ 2m − 1 (consistent, no contradiction).
(L) remains open in general; verified to width 13.

### §132.4. The residual after (I1)+(I2) (cmarg/univ3.c)
For strings satisfying (I1) and (I2), R is ι-symmetric with only even exponents and NO constant term, i.e.
R = Σ_{k≥1} r_k (y^{2k} + y^{-2k}). Examples (W=6..10): aaa → y^{±6}; 802 → y^{±4}+y^{±6}; 557d → y^{±2}; 80002 → y^{±8}+y^{±10}.
In every case the top term sits at exponent ≥ 2 and is nonzero. So (L) ⟸ "on the (I1)∩(I2) locus, the top coefficient of the
symmetric even residual is 1". Next: compute that top coefficient in closed form from S1, S2, c1, E on the locus.

### §132.5. New handle on (L): vanishing order of R_v at y = 1 (cmarg/univ5.c)
Histogram of ord_{y=1}(R_v) over all exact-width-W strings (W ≤ 11) is FINITE for every v and exactly self-similar:
 W=4: [72,0,54,0,9,4,4,0,1]; W=8 entries 10..16 = [54,0,9,4,4,0,1] = W=4 entries 2..8; generally hist_{2W}[k+8] = hist_W[k+?] pattern,
 each doubling of width multiplies the low bins by 4 and appends a shifted copy; max order ≈ 2W − c.
Odd orders 1,3,7,9,11,15 never occur except 5,13 (pattern 4k+1). R(1) = |v1| + Σ_{n even} c1[n]·v2(n) (mod 2).
Strategy: prove (L) in the stronger form ord_{y=1}(R_v) ≤ 2·width(v) by 2-adic induction (Frobenius splitting v = p(y²)+y q(y²) on each
component; the self-similar histogram says ord increases by a fixed amount under the descent). Finite order at one point ⇒ R_v ≢ 0.
Dilation test v ↦ v(y²): ord 0 ↦ 0, ord k ≥ 2 ↦ k+2 (mostly). Exact recursion still to be found.

### §132.6. Looking for the 2-adic recursion for ord_{y=1}(R_v) — not found yet
Empirical (1466 random strings with ord ≥ 2): no simple rule from the Frobenius halves (p_i, q_i) of v_i = p_i(y²) + y q_i(y²):
 ord = 2 + min(ord R_{(p1,p2)}, ord R_{(q1,q2)}): 969/1466;  ord = min(ord R_{p+q}, 2 + min(...)): 1238/1466; others worse.
Algebra for the even half P = p(y²): E_P = E_p(y²) + y^{-2} c1(p)(y²) (each n doubles, v2 +1), hence
 R_P = R_p(y²) + y^{-2}(y+1)·S1(p)(y²) + (u + u²)·S2(p)(y²) + y^{-2}·c1(p)(y²),  u = y + y^{-1} = y^{-1}(y+1)².
The correction terms have z-order 1, 2, 0 (z = y+1), so R_P is not simply a Frobenius twist of R_p; the cross term B(P, yQ) of the
quadratic map also enters. A clean induction needs the right normalisation (likely a z-adic filtration weighting S1, S2, c1
differently). (L) still: verified to width 13, ord finite to width 11, proof open.

### §132.7. (L) PROVED outside the "tie" case e1 = e2 + 1
Notation: z = y+1; e_i = ord_z v_i (v_i ≠ 0); u = y + y^{-1} = z²/y.
Facts.
 (a) Every ι-symmetric Laurent polynomial is a polynomial in u; S1, S2, c1 are symmetric, so their z-orders are EVEN.
 (b) S_i = v̄_i v_i: v̄_i = (z/y)^{e_i} ḡ_i with g_i(1) = 1, so S_i = z^{2e_i}·(unit with value 1 at z=0).
     Hence ord(y^{-1}S1) = 2e1 and ord(u S2) = 2e2 + 2, both with leading coefficient 1.
 (c) c1 = v̄1v2 + v̄2v1 has leading z^{e1+e2} coefficient g1(1)g2(1)·2 = 0, so ord c1 ≥ e1+e2+1, and being even (a),
     ord c1 ≥ 2⌈(e1+e2+1)/2⌉.
 (d) E = Σ_{j≥1} y^{-2^j} D_j(c1), D_j = projection onto exponents ≡ 0 mod 2^j. Writing c1 = C(u), D_1 c1 = G_1(u(y²)) where
     G_1(w²) = even part of C(w); iterating, D_j c1 = G_j(u(y^{2^j})) and u(y^{2^j}) = z^{2^{j+1}}/y^{2^j}. Since taking the even
     part never lowers w-order and halving the variable halves the order, ord_z D_j c1 ≥ ord_z D_{j−1} c1 ≥ … ≥ ord_z c1.
     Hence ord E ≥ ord c1.
Proposition. If e1 ≠ e2 + 1 then ord_z R_v = 2·min(e1, e2+1) ≤ 2·width(v); in particular R_v ≢ 0.
 Proof. If e1 ≤ e2: the term y^{-1}S1 has order 2e1 with coefficient 1; uS2 has order 2e2+2 > 2e1; c1 and E have order ≥ e1+e2+1 > 2e1.
 If e1 ≥ e2+2: uS2 has order 2e2+2, coefficient 1; y^{-1}S1 has order 2e1 > 2e2+2; c1, E ≥ e1+e2+1 ≥ 2e2+3. ∎
 Degenerate v1 = 0 or v2 = 0 covered by the trivial cases (§132.1).
Numerics agree: ord(R) = 2min(e1, e2+1) in all 3750 non-tie samples; in the tie case the two leading terms cancel (both coefficient 1).
REMAINING for (L): the tie case e1 = e2 + 1 (≈ 1/6 of random strings): need the next z-adic order.

### §132.8. (L) PROVED in full (tie case)
Tie case e1 = e2 + 1. Expand everything in u = z²/y: u^k = z^{2k} y^{-k} = z^{2k}(1 + k z + O(z²)).
Lowest u-terms: S1 = u^{e1}+…, S2 = u^{e2}+…, c1 = u^{e1}+… (coefficient 1: the z^{2e1} coefficient of c1 is
 [(e2+1)+a+b] + [e2+a+b] = 1, a, b the first z-coefficients of g1, g2), and D_j c1 = (u(y^{2^j}))^{e1/2^j} + … = z^{2e1}y^{-e1}+…
 exactly when 2^j | e1 (higher terms have z-order ≥ 2e1 + 4).
Coefficient of z^{2e1} in R = y^{-1}S1 + uS2 + c1 + E:  1 + 1 + 1 + v2(e1)  ⇒ ord R = 2e1 if v2(e1) is even.
If v2(e1) is odd (so e1 even), coefficient of z^{2e1+1}:
 y^{-1}u^{e1} = z^{2e1}y^{-e1-1} → e1+1 = 1;  u·u^{e2} = u^{e1} → e1 = 0;  c1 → e1 = 0;  y^{-2^j}z^{2e1}y^{-e1} → e1+2^j = 0.
 Total 1 ⇒ ord R = 2e1 + 1.
THEOREM (L). For every nonzero string v: ord_{y=1} R_v ∈ {2min(e1, e2+1), 2e1+1} (precisely: 2min(e1,e2+1) unless e1 = e2+1 with
v2(e1) odd, then 2e1+1). In particular R_v ≢ 0.  Numerics: 23,000 random strings, all match (incl. 574 tie/odd cases, ord = 2e1+1).
COROLLARY (C8 for the family b = y, a = A(y²), τ = A(y²)+y, N = deg τ), modulo the residue formula (§131.5, verified exhaustively
mod z on 5 circuits) and the one-qubit form of the §111 criterion: every chain v satisfies τ | R_v ≠ 0, and span R_v ≤ 3·width(v),
so width(v) ≥ N/3. Windows → ∞.

### §132.9. Closing the dictionary gap: automaton descent = Cartier on the spectral curve (proof, any number of species)
Setting: M ∈ Sp_{2r}(F2[y^±]), χ(t) = det(t − M), K = F2(y)[θ]/χ (assume χ separable in t), h_v := q_v(θ)/χ′(θ) ∈ K,
B_n(v) = Tr_{K/F}(θ^n h_v)  (adjugate/Euler formula, §107.3 — valid for any r).
Lemma (trace–Cartier compatibility; standard for separable K/F, e.g. Tate "Residues of differentials on curves", or Serre,
Algebraic Groups and Class Fields II.13): for a differential ω on K, C_F(Tr_{K/F} ω) = Tr_{K/F}(C_K ω).
Apply to ω = θ^{2i} θ^d h_v dy/y (the log-normalised descent; Λ is C_F on f·dy/y):
  (D_d S)_i = Λ(B_{d+2i}) = C_F Tr(θ^{2i}·θ^d h_v dy/y) = Tr(C_K((θ^i)²·θ^d h_v dy/y)) = Tr(θ^i · C_K(θ^d h_v dy/y)).
So the descent automaton acting on the sequence (B_n(v))_n is conjugate, via h ↦ (Tr(θ^n h))_n, to the operators
  T_d : η ↦ C_K(θ^d η)  on differentials of K,
and the class of v (stable image under the D_d) is the stable image of h_v dy/y under the semigroup generated by the T_d.
Since θ is a unit and C_K(θ^d η) for d ∈ {0,1} generates the same stable part as C_K on the log forms used in §107.3, this PROVES
the §107.3 dictionary (previously verified numerically) for every r, in particular for the Sp2 family of §131–132.
(The map h ↦ (Tr(θ^n h))_n is injective on K by nondegeneracy of the trace form, so no information is lost.)
Remaining items for unconditional C8 in the §132 family:
 (i) §111 items 1–3 are stated for Sp4 but use only the descent automaton, the pump identity and the light cone — none uses r = 2.
     Need: re-read the proofs line by line for r = 1 (bookkeeping).
 (ii) The residue computation of §131.5 on the Artin–Schreier curve (now justified via C_K) needs the y = 0, ∞ boundary and the
     identification of z = [t·τ] written out.

### §132.10. Check of §111 for r = 1 — a real gap found: U for the Sp2 family is NOT yet determined
§111 items 1–3 are r-agnostic (descent automaton, pump identity, light cone; no step uses r = 2). So "class ∉ U ⇒ thermal" holds
for the Sp2 family. BUT the window bound needs U = {0, z}, and dim U = 1 (§103) was established only NUMERICALLY for four Sp4
circuits (full enumeration / functional rank). For the §132 family U has not been computed.
U = common zero set of the pump functionals x ↦ c_x(a(2^L−1)), c_x(m) = [y^0]B_m = Res_{y=0} Tr(θ^m η_x).
Concern: by the residue theorem on the y-line, Res_0 = Res_∞ + Σ_α Res_{P_α}(θ^m η_x), and at the ramified points θ(P_α) = 1, so
the finite-root part is m-INDEPENDENT (= Σ_α I_α for simple-pole stable forms). All m-dependence sits at y = ∞. Whether the pump
functionals still separate the 2^{rank} classes down to a 1-dim kernel is therefore a genuine question for this family, not a formality.
If U were larger than {0, z}, more strings would be chains and the N/3 bound would not follow.
Next: compute U for the Sp2 family directly (needs an Sp2 version of the pump/U computation, or an Sp4 embedding of M_a ⊕ M_{a′}
with coprime τ, τ′ built from on-site gates + species shifts), and/or compute Res_∞ Tr(θ^m η) in closed form on the AS curve.

### §132.11. SERIOUS CORRECTION: in the §132 family the y = 0 boundary blocks the thermal certificate (cmarg/pumpsp2.py, therm.py)
Direct computation of c_v(m) = [y^0]B_m(v), B_m = (c0 T_m + c1 T_{m+1})/τ, T_m = θ^m + θ^{-m} (checked against explicit M^m for m ≤ 11).
Search for anticommuting progressions {A·2^{jL+s}}_{j<4} (L ≤ 20, s ≤ 3, A ≤ 16), circuit a = 1+y²+y⁶, b = y, all 255 strings of
width ≤ 4: only 12 certified thermal; none of them is a formula chain, but 243 non-chains are NOT certified.
Mechanism: for a single-site Pauli, c(m) = T_m(0)/τ(0) = θ0^m + θ0^{-m} with θ0 ∈ F4 a root of t²+t+1 (since τ(0) = 1), so c(m) = 0
iff 3 | m. Any 4-term progression has a difference divisible by 3 (2^{2L} ≡ 1 mod 3), so no anticommuting progression exists.
The F4-points of the spectral curve over y = 0 (and ∞) carry an order-3 torus action that the pump identity cannot get past.
Consequence: in this family U is much larger than {0, z} (the boundary contributes), so "chain ⟺ τ | R_v" does NOT give the window.
The algebra of §132.7–132.8 (Lemma (L)) and §132.9 (dictionary) stand; the C8 corollary of §132.8 is WITHDRAWN as stated.
Fix to try: choose the family so the boundary fibres are unipotent (θ = 1 over y = 0, ∞, i.e. τ(0) = 0 and τ has no constant…
which puts a root at y = 0 and breaks D_α ≠ 0), or redo §111 with progressions adapted to the boundary torus (times in 3·2^k·…),
which needs the pump theory for non-2-power periods.

### §132.12. Unipotent-boundary repair fails; Sp2 route closed
τ(0) = 0 (θ = 1 over y = 0), e.g. a = 1+y²+y⁶, b = 1+y and a = 1+y³+y⁵+y⁸+y⁹, b = 1+y+y³: certified-thermal strings of width ≤ 4
rise to 96/255 and 120/255 (vs 12/255 with τ(0)=1), but every single-site Pauli now commutes with ALL its evolutions
(c(m) ≡ 0 for m ≤ 96), so the window is 0. With τ(0) = 1 the boundary fibre is an F4-torus (period 3, at most 3 pairwise
anticommuting copies); with τ(0) = 0 it is unipotent and single sites never anticommute. Either way the y = 0 boundary of a
one-qubit circuit kills the window. Plausible general statement: for r = 1, [y^0]B_m is governed by the 2×2 boundary matrix at
y = 0 (an element of SL2(F2) of order 1, 2 or 3), which can't support long anticommuting progressions. The Sp2 family is closed
as a C8 route. What survives as mathematics: Lemma (L), the dictionary §132.9, the residue formula §131.5.
Lesson for Sp4: the window needs the boundary fibres to be "rich" (dim U = 1 was observed there); the C8 proof must control the
boundary contribution to the pump functionals, not just the étale classes at finite roots.

## 133. Two-sided family: a = A(y²), b = y + y^{-3} (boundary obstruction removed, numerically)
Motivation (§132.11–12): with M polynomial in y, [y^0] of single-site commutations is M(0)^m, an element of SL2(F2) of order ≤ 3.
Making b two-sided breaks that. b = y + y^{-1} is ι-symmetric and has universal width-2 chains, e.g. v = (y, 1) (time-reversal, cf. §127).
Asymmetric b = y + y^{-3}:
 - single-site commutation sequences look aperiodic to m = 64 (no period-3 or all-zero pattern);
 - τ = A(y²) + y + y^{-3}, τ′ = 1 + y^{-4} independent of A, D_α = α + α^{-3} independent of A; a ≡ b mod τ;
   so again chain ⟺ τ | R̃_v with R̃_v := y^S D^{2^J}·I_v A-INDEPENDENT (cmarg/as2L.py with general D_α = Σ_{e odd ∈ τ} α^e);
 - formula vs toric Cartier, A = 1+y²+y⁶ (τ factors 3, 4, 8), all strings width ≤ 5: no zero classes, no misses, no false zeros;
 - universal chains (R̃_v ≡ 0): none for width ≤ 7.
Open for this family: (L′) R̃_v ≢ 0 for all v (the z-adic proof of §132.7–8 must be redone with D = y + y^{-3});
the span bound (D^{2^J} has degree ~4·2^J ≤ 4W ⇒ span R̃ = O(W), window ≥ N/O(1)); and above all the thermal certificate
(U = {0, z}): pump times ~2^{3L} are out of reach of direct computation; needs an Sp2 pump/descent implementation.

### §133.1. CERTIFIED: the two-sided family has growing windows (full pump pipeline, boundary included)
pumpw_big now accepts MDIRECT=file (4×4 Laurent matrix entries "a c n e1..en"); cmarg/mkM.py builds the block-diagonal Sp4 circuit
M_{a,b} ⊕ M_{a′,b′} (species 0 on comps 0,2; species 1 on comps 1,3). LP from lpcalc.py; WIN = exhaustive pump-certified chain search
(64-functional projection: can only over-report chains, so "0 chains" is sound).
Sanity check (polynomial b = y, the §132.11 family): EVERY pattern is a chain (15/15 on 1 cell, 4095/4095 on 3 cells) — the pipeline
sees the boundary obstruction, as it must.
Two-sided b = b′ = y + y^{-3}, a = A(y²), a′ = A′(y²):
  deg A = 2 (A=1+y, 1+y+y²):     first chains on 2 cells
  deg A = 3 (1+y+y³, 1+y²+y³):     none ≤ 4 cells, first chains on 5 cells (span 9 sites)
  deg A = 4 (1+y²+y⁴, 1+y+y⁴):     none ≤ 5 cells, first chains on 6 cells (span 11)
  deg A = 6 (1+y²+y⁶, 1+y+y⁵):     none ≤ 6 cells (window ≥ 12 sites)
  deg A = 8 (1+y+y³+y⁸, 1+y²+y⁵+y⁸): none ≤ 7 cells (window ≥ 14 sites)
So the window grows with deg A in an explicit one-parameter family whose chain condition is the closed form τ | R̃_v (§133).
(The printed m′ = 16 is capped by the program's offset search, not the true class dimension.)
For a proof of C8 in this family the remaining pieces are: (L′) R̃_v ≢ 0 (z-adic argument with D = y + y^{-3}); the span bound;
and a proof that U = {0, z} (pump functionals separate classes) — now certified numerically for each tested member.

### §133.2. Toward (L′) for b = y + y^{-3}: two-ended degree argument
Since a ≡ b (mod τ) and b = D = y + y^{-3}:  c0 = S1 + D·c1 + (D²+1)S2, and
  I_v = S1/D + c1 + (D + D^{-1})S2 + E′,   E′ = Σ_{j≥1} D^{-2^j}·D_j(c1)   (D_j = exponents ≡ 0 mod 2^j).
z-adic orders do NOT give a clean formula here (ord_z D = 4; E′ terms can dominate; exact match with min-term order only 1552/2372).
Use the two ENDS instead (s_i = span v_i, m = top exponent of c1 when its top coefficient survives, i.e. t2−b1 ≠ t1−b2):
 top degree candidates:    S1/D → s1−1,  D·S2 → s2+1,  c1 → m;  E′ has degree < m.
 bottom (y→0) candidates:  S1/D → −s1+3, D^{-1}S2 → −s2−3, c1 → −m; E′ ≥ −m+6.
All candidate coefficients are 1, so R ≡ 0 needs an exact two-way tie at each end; with m ≥ (s1+s2)/2 the only consistent
configuration when the c1 top survives is  s1 = s2 + 4,  m = s2 + 3  (top: m = s1−1; bottom: m = s2+3).
Remaining cases for (L′): (A) s1 = s2+4, m = s2+3 (next-order terms at both ends); (B) c1's top coefficient cancels
(t2 − b1 = t1 − b2). Universal-chain search: none to width 7 (§133).

## 134. Better family: a = A(y²), b = y + y^{-2}  (D_α = α, unit at y = 1)
Choice: only ONE odd exponent in b ⇒ τ′ = 1 (τ squarefree automatically) and D_α = α, exactly as in §132, while b stays two-sided and
asymmetric (no boundary obstruction, no time reversal).
 - Residue formula vs toric Cartier (all strings width ≤ 5): A = 1+y²+y⁶: 0 zero classes, exact; A = 1+y²+y³: 6 zero classes, 0 missed,
   0 false zeros.
 - Certified windows (pumpw_big MDIRECT, block-diagonal pair, sound "0 chains"): first chains at
   deg A = 2 → 3 cells,  3 → 4 cells,  4 → 5 cells,  6 → ≤ 6 cells (span 11).  Linear growth in deg A.
 - Chain ⟺ τ | R_v, R_v = y^{-1}c0 + E with c0 = S1 + b·c1 + (b²+1)S2 (a ≡ b mod τ), span R_v ≤ 3W + O(1).
(L″) status: R_v ≢ 0 in 20,000 random strings (width ≤ 10). z-adic orders: since b(1) = 0 and b² + 1 is a unit at y = 1,
 the §132.7 argument goes through verbatim when e1 ≠ e2: ord_z R_v = 2·min(e1, e2) [verified]. Tie e1 = e2 = e: observed
 ord ∈ {2e+2, 2e+3} (the z^{2e+1} coefficient (e+1)+e … vanishes here because the b·c1 and E corrections shift), needs the
 second u-coefficients of S1, S2 — open.

### §134.1. (L″) PROVED (family b = y + y^{-2})
Notation: z = y+1, v_i = z^{e_i} g_i(z), g_i(0) = 1, u = z²/y, b = y + y^{-2} = y^{-2} z (1+z+z²) (ord 1), R_v = y^{-1}c0 + E,
c0 = S1 + b·c1 + (b²+1)·S2.
Key expansions (char 2, z/y = z + z² + z³ + …):
 S_i = v̄_i v_i = z^{2e_i} y^{-e_i} · g_i(z) g_i(z/y) and g(z)g(z/y) = 1 + O(z⁴)   (z, z², z³ coefficients cancel identically);
 if e1 = e2 = e:  c1 = z^{2e+2} y^{-e}·[(a+b′) + O(z)],  a, b′ = first z-coefficients of g1, g2;
 E = Σ_j y^{-2^j} D_j(c1), ord E ≥ ord c1, and D_j keeps the lowest u-term u^{k} iff 2^j | k (§132.7(d)).
Non-tie (e1 ≠ e2): ord R_v = 2·min(e1, e2), from y^{-1}S1 (if e1 < e2) or y^{-1}S2 (if e2 < e1), all other terms strictly higher.
Tie (e1 = e2 = e):
 y^{-1}(S1+S2) = O(z^{2e+4}) (leading terms cancel, next three vanish identically);
 y^{-1}b²S2 = z^{2e+2} y^{-e-5}(1+z²+…): coefficient 1 at z^{2e+2}, (e+1) at z^{2e+3};
 y^{-1}b·c1: order ≥ 2e+3, coefficient (a+b′) at z^{2e+3};
 E: coefficient (a+b′)·v2(e+1) at z^{2e+2}, 0 at z^{2e+3} (only even orders, y-expansion terms even).
 ⇒ coefficient at z^{2e+2} = 1 + (a+b′)v2(e+1). If it vanishes then a+b′ = 1, v2(e+1) odd (so e+1 even), and the
   coefficient at z^{2e+3} = (e+1) + (a+b′) + 0 = 1.
THEOREM (L″). ord_{y=1} R_v = 2min(e1,e2) if e1 ≠ e2; = 2e+2 or 2e+3 if e1 = e2 = e. Hence R_v ≢ 0 for every nonzero string.
(Matches data: tie orders observed only 2e+2 and, for e = 1 with a+b′ = 1, 2e+3 = 5.)
COROLLARY. In the family a = A(y²), b = y + y^{-2}, τ = A(y²) + y + y^{-2} (N = deg τ ~ 2 deg A + 2), every chain v satisfies
τ | R_v ≠ 0 with span R_v ≤ 3·width(v) + O(1), so width(v) ≥ N/3 − O(1).
Combined with (G′) (free) and the certified pump data, C8 for this family now rests on exactly two items:
 (1) rigorous write-up of the residue formula for two-sided b (derivation §131.5 + dictionary §132.9; verified exactly on 2 members);
 (2) U = {0, z} for every member (pump functionals separate classes; certified numerically for deg A = 2, 3, 4, 6).

### §134.2. U is NOT {0, z} in the b = y + y^{-2} family (CLASSU on block-diagonal pairs)
Exact U computation (pumpw_big CLASSU, MDIRECT block pair M_{A(y²),b} ⊕ M_{A′(y²),b}):
  deg A = 2:  class span 12, dim U = 2      deg A = 3:  class span 18, dim U = 3
  deg A = 4:  class span 22, dim U = 4      deg A = 6:  class span 28, dim U = 5
U is a linear subspace each time. Two dimensions are expected from the two blocks (z_A, z_B); the rest grows slowly with deg A.
So the corollary of §134.1 must be restated: chain ⟺ class ∈ U, and U ⊋ ⟨z⟩. The window bound needs a description of U:
if every u ∈ U is represented by a residue vector coming from a polynomial r_u of degree O(1), then chain ⟹ τ | (R_v + r_u),
and (L″)-type nonvanishing of R_v + r_u plus the span bound still give width ≥ N/3 − O(1). Certified windows still grow
(§134), so the extra U-directions are not hit by short strings in the tested range.
Next: identify the extra U-directions (likely boundary/F4-type classes at y = 0, ∞ or the two-block cross terms) — compute U for a
single block via an Sp4 embedding with a trivially thermalizing partner, and match U-vectors to residue data.

### §134.3. Per-block U is bounded (fixed partner A0 = 1+y)
dim U(A ⊕ A0) with A0 = 1+y fixed (A0 alone contributes 1):
 A = 1+y+y² : 2 | 1+y+y³ : 2 | 1+y²+y³ : 2 | 1+y²+y⁴ : 3 | 1+y+y⁴ : 3 | 1+y²+y⁶ : 3 | 1+y+y⁵ : 3 | 1+y+y³+y⁸ : 2.
So a single block contributes 1 or 2 dimensions to U, NOT growing with deg A (deg 8 gives 1). The growth seen in §134.2
(2,3,4,5) was the sum of two blocks each contributing 1–2. Which members get the extra dimension is not explained by
squarefreeness of A or by a y²+y+1 factor of τ (both tried; counterexamples). Working hypothesis: U_block = ⟨z⟩ or ⟨z, w⟩ with
w a boundary class (y = 0/∞) of bounded "degree". If so, chain ⟹ τ | R_v or τ | (R_v + r_w) with deg r_w = O(1), and the
§134.1 argument extends once R_v ≠ r_w is shown. Next: extract w's residue vector from CLASSU output and compute r_w.

### §134.4. Matching pipeline chains to R_v mod τ — inconclusive (convention issue suspected)
Species-A-only chains (patterns with per-cell bits ⊆ {x0, z0}) from WIN ALL on pairs A ⊕ (1+y), reading x→v1, z→v2:
 A = 1+y²+y⁴ (6 cells): 4 chains; two have τ | R_v (formula chains), two have R_v ≡ y⁸ (mod τ) — consistent with U_A = ⟨z, w⟩.
 A = 1+y+y⁴, 1+y+y⁵ (≤7 cells): chains spread over 10 resp. 5 DIFFERENT residue classes mod τ — impossible if each block's U
   has ≤ 4 elements and class ↔ (R_v mod τ, boundary bit). So either the x/z ↔ v1/v2 (or M vs Mᵀ) convention between mkM.py and
   the §131.5 formula is off for these members, or "species-A-only" patterns still interact with the partner's U-directions.
Next: fix the convention by testing all four (v1,v2)/(M,Mᵀ) readings against exact CLASSU membership on single strings.

### §134.5. Convention settled; U_block = {0, z, w, z+w} confirmed via toric Cartier
A = 1+y+y⁴ (pair with 1+y): 38 A-only pipeline chains (≤ 7 cells). Toric-Cartier classes (as2L form/cls):
 reading x→v1, z→v2: exactly 4 distinct classes (6 of them class 0) — matches dim U_A = 2;  reading z→v1: 10 classes (wrong).
So the pipeline/Cartier dictionary is consistent with x→v1. The 10 residue classes of §134.4 come from my R_v mod τ map, which
correctly detects class ∈ {0, z} (verified repeatedly) but is NOT injective-compatible on nonzero classes (the Frobenius-normalised
residue is not the full class coordinate). Consequence: the extra direction w must be identified on the Cartier side, not via R_v.
Plan: take the w-class chains, compute their stable Cartier image, and decide whether w is a boundary class (support over y = 0, ∞).

### §134.6. CORRECTION of §134.4–134.5: the U-directions are boundary monomials {1, y^{deg a}}
§134.4's "10 residue classes" was a harness bug (wrong A substituted, and a modulus divided by y^40). Redone correctly
(A = 1+y+y⁴, a = 1+y²+y⁸, τ = a + y + y^{-2}, irreducible of degree 10), the 38 A-only pipeline chains have R_v mod τ in
  {0 (6 strings), 1 (2), y⁸ (10), 1 + y⁸ (20)}  = span_F2{1, y^{deg a}}.
So: chain ⟺ τ | (R_v + ε0·1 + ε∞·y^{deg a}), ε ∈ F2. The two extra U-directions are the two BOUNDARY classes (y = 0 ↔ 1,
y = ∞ ↔ y^{deg a}), consistent with U_block = 1–2 dims (some members have one of them degenerate).
Bounded representatives: y^{deg a} ≡ (a − y^{deg a}) + b (mod τ). Choosing A = y^m + A0 with a fixed low-degree A0 makes this
r∞ := A0(y²) + b a FIXED Laurent polynomial independent of m. E.g. A = y^m + 1 + y: r∞ = 1 + y + y² + y^{-2}.
Then for the family a = y^{2m} + A0(y²), b = y + y^{-2}: chain ⟹ τ | (R_v + ε0 + ε∞ r∞) with ε-term of bounded degree, so either
R_v = ε0 + ε∞ r∞ identically (only possible for bounded width, to be shown: (L‴)) or width ≥ N/3 − O(1). This is C8 for that
subfamily modulo (L‴), the residue write-up, and U = ⟨z, boundary classes⟩ in general (verified here).

### §134.7. Subfamily A = y^m + 1 + y: (L‴) checked, windows certified
(L‴) "R_v ∉ {1, r∞, 1 + r∞} identically", r∞ = 1 + y + y² + y^{-2}: no string of width ≤ 8 hits any of them.
Certified (pipeline, pairs m ⊕ m+1, sound "0 chains"): m = 3,4: first chains on 5 cells; m = 5,6: first chains on 6 cells.
Status of C8 for this subfamily: window ≥ N/3 − O(1) follows from (L″) [proved] + (L‴) [verified to width 8, proof to do]
+ span bound + U = ⟨z, boundary classes 1, y^{deg a}⟩ [verified on members; general proof to do] + residue write-up.

### §134.8. (L‴) partly proved
r∞ = 1 + y + y² + y^{-2} = y^{-2}(1+y)(1+y+y³) vanishes at y = 1 to order exactly 1. By (L″) the order of R_v at y = 1 is
2min(e1,e2) (non-tie), 2e+2 (tie), or 2e+3 with e odd (so ≥ 5) — never 1. Hence R_v ≠ r∞ for every string. ∎
Remaining: R_v ≠ 1 and R_v ≠ 1 + r∞ = y + y² + y^{-2}. Both have order 0 at y = 1, which by (L″) forces e1 ≠ e2 with
min(e1,e2) = 0 (exactly one of v1, v2 has an odd number of sites). Trivial sub-cases: v2 = ∅ gives R = y^{-1}S1 (ι-symmetric after
multiplying by y, never a constant or y+y²+y^{-2}); v1 = ∅ gives R = y^{-1}(1 + y² + y^{-4})S2, degree span ≥ 6. Both-nonempty
case: needs the two-ended degree analysis (top candidates s1−1, s2+1, m; bottom −s1−1, −s2−5, −m−3, E ≥ −2m). Verified to width 8.

### §134.9. (L‴): R_v ≠ 1 proved; R_v ≠ y + y² + y^{-2} reduced to e-pattern (0,1)/(1,0) at order ≥ 4
Order-0 case means {e1, e2} = {0, e′} with e′ ≥ 1. Expansions at z = y+1 (y^{-1} = 1+z+z²+z³+…, S_i = z^{2e_i}y^{-e_i}(1+O(z⁴))):
 e1 = 0 < e2: R = y^{-1}S1 + [order ≥ 2] = 1 + z + O(z²);  e2 = 0 < e1: R = y^{-1}(b²+1)S2 + [order ≥ 2] = 1 + z + O(z²).
 Target 1 has zero z-coefficient ⇒ R_v ≠ 1 always. ∎
 Target 1 + r∞ = y + y² + y^{-2} = 1 + z + z⁴ + … (z², z³ coefficients 0).
 If e′ ≥ 2: R = 1+z+z²+z³+O(z⁴) (all other terms have order ≥ 4) ⇒ R ≠ target. ∎
 If e′ = 1 (e1 = 0, e2 = 1): z² coefficient 1 + 1 = 0 (y^{-1}S1 and y^{-1}(b²+1)S2), z³ coefficient 1 + 0 + 1 = 0
 (y^{-1}S1; (b²+1)S2 term; y^{-1}b·c1 with c1 = z² + …), so the target is matched through z³ — need z⁴ (involves second
 coefficients of g1, g2 and E's first contribution). Case e1 = 1, e2 = 0 analogous. Still: no counterexample to width 8.

### §134.10. Last (L‴) case: z-expansions separate R_v from 1 + r∞ (data; proof sketch pending)
Target 1 + r∞ = y + y² + y^{-2}: z-coefficients (z⁰..z⁵) = (1,1,0,0,1,0).
Random strings (5074) in the order-0 case:  (e1,e2) = (1,0): R ≡ (1,1,1,1,*,*) — z² coefficient 1 ≠ 0, so R ≠ target (and
 §134.9's "analogous" claim for this orientation was wrong in detail but the conclusion holds);
 (e1,e2) = (0,1): R ≡ (1,1,0,0,0,0) or (1,1,0,0,1,1) — the z⁴ and z⁵ coefficients are always EQUAL, while the target has (1,0).
So R_v ≠ 1 + r∞ in every sample; a proof needs the identity [z⁴]R = [z⁵]R in the (0,1) case (second-order coefficients of g1, g2
and E). Combined with §134.8–134.9 this would complete (L‴).

### §134.11. (L‴) PROVED
Order-0 cases, z = y+1, u = z²/y, write symmetric polys as series in u:
 S1 = Σ p_k u^k, S2 = u^{e2}(1 + q1 u + …), c1 = u(1 + γ2 u + …) (leading coefficient 1 computed directly),
 and p1 = 0 when e1 = 0 (since g(z)g(z/y) = 1 + O(z⁴) kills the z² term).
Needed expansions: (1+z)^{-1} = Σ z^k; (1+z)^{-2} = 1+z²+z⁴; (1+z)^{-3} = 1+z+z⁴+z⁵; b = y + y^{-2} = z + z² + z⁴ + …;
 b² + 1 = 1 + z² + z⁴ + …;  D_1 keeps u², D_j (j ≥ 2) starts at u⁴ (order 8).
Case (e1,e2) = (0,1): coefficients of z⁴, z⁵ in R = y^{-1}S1 + y^{-1}b c1 + y^{-1}(b²+1)S2 + E:
 y^{-1}S1: (1+p1+p2, 1+p2);  y^{-1}(b²+1)S2: (q1, q1);  y^{-1}b c1: (1, 1+γ2);  E: (γ2, 0).
 [z⁴]R − [z⁵]R = p1 = 0. The target y + y² + y^{-2} has ([z⁴],[z⁵]) = (1, 0). Hence R_v ≠ target. ∎
Case (1,0): [z²]R = 1 (from y^{-1}S1 = z²y^{-2}+…; y^{-1}(b²+1)S2 contributes 1+1 = 0; b c1 and E have order ≥ 3), target has 0. ∎
With §134.8–134.9: R_v ∉ {1, r∞, 1 + r∞} for every nonzero string. (L‴) holds.

### §134.12. Item 3 (U = ⟨z, β0, β∞⟩): reformulation and a first wrong turn
Wrong turn: if stable forms had only simple poles at the ramified points P_α, then since θ(P_α) = 1 the residue theorem would make
every pump functional see the finite part only through Σ_α Tr r_α — forcing codim U ≤ 1 + (boundary), contradicting the data
(dim U = 1–2 per block). So stable classes are NOT dlog-type at the P_α; the residue invariant I_α of §131.5 is a Frobenius-
normalised limit, not a literal residue of the stable form. (This is also why R_v mod τ detects {0,z} but is not a faithful coordinate.)
Correct frame: V = stable class space, λ0 = the [y^0]-functional, and the pump times m = a(2^L−1)2^{iL} act through the
descent semigroup ⟨T_0, T_1⟩ (T_d η = C_K(θ^d η), §132.9). U = the largest ⟨T_d⟩-stable... more precisely the common kernel of
{λ0 ∘ T_w : words w realising the pump times}. Proving U = ⟨z, β0, β∞⟩ means: the descent semigroup acts on V/⟨z,β0,β∞⟩
with λ0 a cyclic co-vector. Natural route: decompose V over the Frobenius-orbits of the roots of τ (the étale part is
⊕_orbits F_{2^d}) and show λ0 is nonzero on each orbit summand; the boundary summands (y = 0, ∞) and z are where λ0 vanishes.
Open.

### §134.13. dim U along A = y^m + 1 + y (pair with 1+y; partner contributes 1)
 m = 3: 2;  m = 4, 5, 6: 3;  m = 7, 8: 2;  m = 9, 10: 1.   Class span: 14, 16, 18, 20, then stuck at 21 for m ≥ 8.
The class span saturating at 21 is the CLASSU basis cap (offsets ≤ 5 / 64-functional limit), so for m ≥ 7 the U count is unreliable
(truncated class span can drop U-directions). Reliable range m ≤ 6: block contributes 1 (m=3) or 2 (m=4..6) — consistent with
⟨β0, β∞⟩ modulo z, with one boundary class degenerate at m = 3. Needs CLASSU with a larger cap to go further.

### §134.14. CORRECTION: with enough pump functionals, U = {0, z} per block
The extra U-directions of §134.2–134.13 were an artifact of testing only pump multipliers a ≤ KK = 64 (the computed U is a
SUPERSET of the true U, §111 item 2). Raising KK (pumpw_big_kk1024.cpp; also CLASSU offset range 6 → 24):
 pair (y^m+1+y) ⊕ (1+y):  KK=64: dim U = 2,3,3,4,4,4,7 (m = 3,4,6,7,8,10,12)
                          KK=256: m=7 → 2, m=12 → 3
                          KK=1024: m = 4, 6, 8, 10, 12 → dim U = 2 EVERY time  (= one z per block).
So U_block = ⟨z⟩, and the original chain criterion is exact: chain ⟺ τ | R_v (§131.5/§134). With (L″) [proved] and the span
bound: every chain has width ≥ N/3 − O(1). (L‴) and the boundary-class discussion (§134.6–134.11) are not needed (they handled
spurious classes), though they remain true statements.
The §134.4–134.6 "w-chains" came from the WIN mode's 64-functional projection, which over-reports chains by design.
Remaining for C8 in the family a = A(y²), b = y + y^{-2}:
 (1) prove U = ⟨z⟩ for every member (now the clean statement: the [y^0] covector is cyclic for the descent semigroup on V/⟨z⟩;
     data: true for all tested members once a ≤ 1024);
 (2) span bound; (3) residue formula write-up for two-sided b.

### §134.15. How long must pump words be?
Pair (y^m+1+y) ⊕ (1+y), smallest tested KK giving dim U = 2 (= ⟨z_A, z_B⟩):
 m = 4, 6: KK = 128 suffices;  m = 8, 10, 12: KK = 128 gives 3, 3, 4, KK = 512 gives 2.
So the multipliers a needed to separate classes grow with the curve (the pump words lengthen with N). Any proof of U = ⟨z⟩ must
handle words of length growing with N — consistent with cyclicity of λ0 over a module of dimension ~N, and ruling out a
"bounded-length word" argument. Proof still open.

### §134.16. Explicit model of the class module (setup for the cyclicity proof)
Curve: t = τ s, s² + s = τ^{-2}. Every form on K is η = s·φ + ψ with φ, ψ base forms (F2(y)·dy/y). Rules (char 2):
 C(s·φ) = s·C(φ) + τ^{-1}C(φ)     (from s = s² + τ^{-2}, C(f²ω) = fC(ω)),
 θ·(sφ + ψ) = τ s²φ + τ sψ = s·τ(φ + ψ) + τ^{-1}φ   (using s² = s + τ^{-2}).
So the descent operators T_d(η) = C(θ^d η) act on pairs (φ, ψ) of base log-forms by explicit F2(y)-semilinear 2×2 rules:
 T_0(φ, ψ) = (Cφ, Cψ + τ^{-1}Cφ),   T_1(φ, ψ) = (C(τ(φ+ψ)), C(τ^{-1}φ) + τ^{-1}C(τ(φ+ψ))),
where C on base forms is C(Σ c_k y^k dy/y) = Σ c_{2k} y^k dy/y. A string v enters as (φ, ψ) = (c1·dy/(yτ)·τ, c0·dy/(yτ)), i.e.
h_v = q_v/τ = (c0 + c1 τ s)/τ. The pump functional is λ0(φ, ψ) = [y^0](Tr-part) = constant coefficient of 2-component trace
(Tr s = 1, so Tr(sφ + ψ) = φ). Everything is now one-variable F2[y^±, τ^{-1}] linear algebra with poles only at roots of τ and
at y = 0, ∞. Cyclicity of λ0 on V/⟨z⟩ can be attacked by valuations at the roots (pole orders) and at 0, ∞ (degrees).

### §134.17. Dual (observability) form of U = ⟨z⟩
Pump observables are compositions λ0∘T_w. Every such functional has the shape ℓ_{k,P,Q}(φ, ψ) = [y^k](P·φ + Q·ψ) with Laurent
P, Q ∈ F2[y^±, τ^{-1}]. Using P·C(φ) = C(P²φ) and τ^{-1}C(φ) = C(τ^{-2}φ):
  ℓ_{k,P,Q}∘T_0 = ℓ_{2k, P² + Q²τ^{-2}, Q²},
  ℓ_{k,P,Q}∘T_1 = ℓ_{2k, (P²+Q²τ^{-2})τ + Q²τ^{-1}·?, …}   (same calculus with θ's rule: φ,ψ ↦ τ(φ+ψ), τ^{-1}φ)
starting from λ0 = ℓ_{0,1,0}. U = ⟨z⟩ ⟺ the reachable family {ℓ_{k,P,Q}} separates V/⟨z⟩. Since V consists of pairs with
bounded pole order at each root of τ and bounded degree at 0, ∞, separation reduces to: the reachable (P,Q) mod (τ^{big}, y^{big})
span a subspace of the dual of dimension dim V − 1. This is a statement about the orbit of (1,0) under two explicit "squaring" maps
on pairs of Laurent polynomials — the natural next object to analyse (and to compute exactly, independently of pumpw, as a check).

### §134.18. Clean observable calculus; but "all words" is too strong (cmarg/obs.py)
T_1 rule derived: ℓ_{k,P,Q}∘T_1 = ℓ_{2k, (P²+Q²τ^{-2})τ + Q²τ^{-1}, (P²+Q²τ^{-2})τ}. Since λ0 has k = 0, k stays 0, and with
X := P, Y := Q/τ every observable is  v ↦ [y^0](X·c1 + Y·c0)  with (X, Y) ∈ F2[y^±]² evolving by
  T_0*: (X, Y) ↦ ((X+Y)², τ·Y²),      T_1*: (X, Y) ↦ (τ·X², (X+Y)²),     start (1, 0).
Truncating to exponents in [−D, D] (D ≥ deg τ) is CLOSED under both maps, so the orbit is finite and computable.
Test: annihilator of the FULL orbit (all words) vs τ | R_v: on members with τ | R_v chains (A = 1+y, 1+y², 1+y+y², 1+y²+y³; W ≤ 5)
the full orbit kills every string (0 "chains") while τ | R_v has 63, 12, 21, 6 — so the full orbit = "commutes with ALL evolved
copies", which is strictly stronger than the pump criterion. U must be computed with the words of the pump times m = a(2^L−1)·2^{iL}
only (L = Fitting period). Next: restrict the orbit to those words (a regular language in the binary digits of m) and recompare.

### §134.19. Exact log-time commutation formula; independent confirmation of U = ⟨z⟩ (cmarg/obs2.py–obs4.py)
THEOREM-level identity (verified against explicit M^m for m ≤ 19): for the Sp2 family (any A, b = y + y^{-2}) and any string v,
  [y^0] B_m(v) = [y^0](X_m·c1 + Y_m·c0),
where (X_m, Y_m) is obtained from (1, 0) by applying T_0*: (X,Y) ↦ ((X+Y)², τY²) or T_1*: (X,Y) ↦ (τX², (X+Y)²) for the binary
digits of m read from the MOST significant digit. Exponent truncation to [−D, D] (D ≥ deg τ + 2·width) is exact.
So the commutation of a Pauli with its time-m copy is computable in O(log m) for astronomically large m.
Independent thermal test (no pumpw): for every string of width ≤ W, search anticommuting progressions {a·2^{jL+s}}_{j<J}
(J = 5–6, L ≤ 24 or ≤ 60, s ≤ 3, a ≤ 32) using the exact formula, and compare with the chain criterion τ | R_v:
  A = 1+y+y³ (W=5): 1023/1023 agree;  A = 1+y+y⁴ (W=5): 1023/1023;  A = 1+y²+y³ (W=4): 255/255;
  A = 1+y²+y⁴: 854/1023 at L ≤ 24, but 255/255 (W=4) once L ≤ 60 — the misses were search range only;
  A = 1+y (τ of degree 2, degenerate): 12/255 disagree (formula chains that are certified thermal) — tiny-τ edge case.
So, for nondegenerate members: every string with τ ∤ R_v is certified to have long anticommuting progressions, and every string
with τ | R_v has none in range — exactly U = ⟨z⟩, now confirmed by a method independent of pumpw and of the KK cutoff.

### §134.20. Adjoint form + explicit square roots mod τ (toward proving U = ⟨z⟩)
Adjoint under the pairing [y^0](X f + Y g) (using [y^0](X²f) = [y^0](X·Λf), Λ = keep even exponents and halve):
  T0: (f, g) ↦ (Λf, Λ(f + τg)),     T1: (f, g) ↦ (Λ(τf + g), Λg),     readout c(m) = [y^0] f after the digits of m (LSB first),
  start (f, g) = (c1, c0). This is the descent automaton written on pairs of Laurent polynomials.
Structure of τ in this family: τ = A(y²) + y + y^{-2} = S² + y with S := A(y) + y^{-1}. Hence in F2[y^±]/τ, y = S², i.e. square
roots are explicit: for h = h_e(y²) + y·h_o(y²), h ≡ (Λh + S·h_o)² (mod τ), so the inverse Frobenius on F2[y]/τ is
ρ(h) = Λh + S·Λ(y^{-1}h_odd-part). Goal: find a linear invariant Φ(f, g) (mod τ) with Φ∘T_d ≡ ρ∘Φ for d = 0, 1; then the finite
(root) part of the class is Φ mod τ, chain ⟺ Φ ≡ 0 (recovering τ | R_v), and U = ⟨z⟩ reduces to showing the readout [y^0]f
separates the Φ-classes — a statement about one explicit semilinear map ρ on F2[y]/τ. Not yet found Φ.

### §134.21. R_v is not the equivariant invariant (cmarg/phi.py)
Tested Φ(f, g) := y^{-1}g + E(f) (the §134 chain polynomial) for Φ∘T_d ≡ ρ∘Φ (mod τ), A = 1+y+y⁴ (τ irreducible, deg 10):
holds 1/200; not even up to a constant multiplier in F_{2^10} (60/60 distinct ratios). So R_v detects the zero class but does not
intertwine the descent with inverse Frobenius; the correct equivariant coordinate is still to be found (likely Φ must use the
2-adic weights differently, e.g. a Frobenius-normalised limit Σ_j ρ^{-j}(…) rather than a finite polynomial).

### §134.22. Φ = y^{-1}g + E(f) IS ρ-equivariant for T0, not for T1
Bug fix in §134.21: S = A(y) + y^{-1} must use A(y) (exponents of a halved), not a. With the correct S, ρ is well defined mod τ
(ρ(τk) ≡ 0, 50/50) and:
 Φ∘T0 ≡ ρ∘Φ (mod τ) EXACTLY: 200/200 random pairs, and on every basis monomial in a window (cmarg/phidiff.py).
 Φ∘T1 ≢ ρ∘Φ: defects on basis monomials nonzero; on stabilised states only 32/100 agree; defect space rank 9 (of 10).
Writing T1 = T0∘σ with σ(f, g) = (τf + g, f) (multiplication by θ in pair coordinates), T1-equivariance ⟺ Φ∘σ ≡ Φ; the linear
system "T0- and T1-equivariant Φ" on a window K = 14 has only the zero solution (cmarg/phisolve.py). So no linear coordinate mod τ
intertwines both descent steps with ρ: the T1 step does not act as "θ = 1" on the class space, confirming (§134.12) that the
stable classes are not localised at the ramification points. The coordinate that makes the T1 step tractable is still missing;
Φ remains the correct ZERO-detector (τ | R_v) but is not a module coordinate.

### §134.23. Two-coordinate attempt (Φ, Φ∘σ) fails
Since σ² = τσ + 1 (θ² = τθ + 1) and C(θ²η) = θC(η), the pair Ψ = (Φ, Φ∘σ) would close under T0, T1 if Φ(τ·w) ≡ 0 mod τ.
It does not (0/100), and neither Φ∘σ∘T0 ≡ ρΦ nor Φ∘σ∘T1 ≡ ρ(Φ∘σ) holds (0/100 each). Φ is not τ-linear because the 2-adic tail
E is not multiplicative. The T1-compatible coordinate must treat E differently (it is the source of every failure so far).

### §134.24. Single-operator Krylov is NOT enough (cmarg/kry.py)
Test: replace the pump functionals by the orbit of ONE operator after normalisation (x = T0^{12}(c1,c0); observables [y^0]f of
W^k x, k ≤ 200) and compare "all zero" with τ | R_v (W = 5):
 W = T1:      A = 1+y+y³: 71 disagreements; 1+y+y⁴: 52; 1+y²+y³: 71.
 W = T0T1:    147, 183, 145 disagreements.
So U = ⟨z⟩ genuinely needs the mixed words of the pump language (several a); it cannot be reduced to the rational canonical form
of a single descent operator. Proof of U = ⟨z⟩ remains open.

### §134.25. Literature check for the U = ⟨z⟩ step (Dec 17)
- Trace–Cartier commutation for Artin–Schreier covers (our §132.9 lemma) is standard; char-2 explicit form: arXiv:2107.12555 §8 (Fact 8.1).
- Powers of the Cartier operator on AS covers (kernel dims / Ekedahl–Oort): Groen, arXiv:2208.06504; Booher–Cais bounds.
- Explicit bases of H^1(O), H^0(Ω), H^1_dR for AS and Kummer covers: arXiv:2511.19696 — candidate source for a T1-compatible
  coordinate system on the class module.
- TI Clifford QCA ergodic theory: arXiv:2601.00511 (ergodic ⟺ mixing ⟺ r-mixing; weak thermalization of near-infinite-temperature
  states). No eigenstate/ETH statements and nothing on commutation sequences or the pump functionals in the parts read.
None of these proves the cyclicity statement we need; 2511.19696's explicit H^1_dR basis is the most promising input.

### §134.26. arXiv:2511.19696 is p ≥ 3 only; the p = 2 analogue for our curves
The explicit H^0(Ω)/H^1(O)/H^1_dR bases of 2511.19696 assume characteristic p ≥ 3 and do not treat the Cartier operator.
For our curves in normal form s′² + s′ = 1/τ (simple poles at every root of τ, l_i = 1), the p = 2 count gives no s-dependent
holomorphic forms (m = 0, t = 0): H^0(Ω) = {h(y) dy/τ : deg h ≤ N − 2}, all pulled back from the y-line, with Cartier
  C(h dy/τ) = C(hτ dy)/τ  ⇒  h ↦ (odd-exponent part of hτ, halved).
So the Cartier–Manin matrix is explicit and the curve is ordinary iff this map is bijective. The descent step T1 (multiplication
by θ = τ s′ + …) does not preserve s-free forms; it re-creates an s-part that must be reduced modulo exact forms back to the
h dy/τ basis. Computing that reduction explicitly is the concrete next step toward a T1-compatible coordinate.

### §134.27. Reduction of the s′-part modulo exact forms (family b = y + y^{-2}, τ′ = 1)
From s′² + s′ = 1/τ: ds′ = d(τ^{-1}) = τ′τ^{-2}dy = τ^{-2}dy. Hence for any Laurent G:
  d(s′G) = s′G′dy + Gτ^{-2}dy  ⇒  s′·G′dy ≡ G·τ^{-2}dy  (mod exact).
In char 2, G′ has only even exponents, and every even-exponent k is a derivative: k = (y·k)′. So
  s′·k dy ≡ y·k_even·τ^{-2} dy + s′·k_odd dy   (mod exact),
i.e. the EVEN part of an s′-coefficient folds into the base part with weight y/τ², and only the ODD part survives as s′-part.
Under Cartier, C(s′·k_odd dy) = s′·C(k_odd dy) + C(k_odd τ^{-1} dy) with C(y^{2i+1}dy) = y^i dy, so odd parts feed the next step.
This "fold the even part, carry the odd part" recursion is exactly the 2-adic digit bookkeeping that produces E: E counts how
many times an exponent is folded before it becomes odd (v2). A T1-compatible coordinate should therefore be built on the
quotient by exact forms, where this recursion is an identity, rather than on raw (f, g) pairs.

### §134.28. The exact-form quotient is not T1-invariant
T0 = C kills exact forms (C(dF) = 0), but T1(dF) = C(θ dF) = C(d(θF) − F dθ) = C(F dθ) ≠ 0 in general. So "forms mod exact"
is a T0-module but not a T1-module; the fold/carry identity of §134.27 cannot be used as a coordinate for both steps.
The relevant quotient is forms modulo {η : C(θ^w η) = 0 for all words w} — i.e. the T-semigroup's common kill-space — which is
exactly what the pump computation finds numerically and what we cannot yet describe in closed form. Wall confirmed at this point.

### §134.29. Span bound (proved)
String of width W: v1, v2 ⊆ [0, W−1], so S1, S2, c1 have exponents in [−(W−1), W−1].
c0 = S1 + b·c1 + (b²+1)·S2 with b = y + y^{-2}, b² + 1 = y² + 1 + y^{-4}: exponents of c0 ⊆ [−(W−1)−4, (W−1)+2].
y^{-1}c0 ⊆ [−W−4, W].  E = Σ_{n∈c1, n≠0} Σ_{1≤j≤v2(n)} y^{n−2^j}: since 2^j ≤ 2^{v2(n)} ≤ |n|, each exponent lies in
[n − |n|, n − 2] ⊆ [−2(W−1), W−3].
Hence R_v ⊆ [−2W−2, W] (for W ≥ 2), span R_v ≤ 3W + 2. If τ | R_v with R_v ≠ 0 then span R_v ≥ span τ = N, so
  W ≥ (N − 2)/3.
Combined with (L″): every chain (class ∈ ⟨z⟩) in the family a = A(y²), b = y + y^{-2} has width ≥ (N − 2)/3, where N = span(τ) = 2 deg A + 2.
Conditional only on U = ⟨z⟩ (verified by two independent methods; proof open) and the residue write-up.

## 135. A module-theoretic route to U ⊆ ker(Φ mod F2) (new idea)
Ingredients already in hand:
 (i) Φ: V → F2[y]/τ intertwines T0 with ρ (inverse Frobenius) EXACTLY (§134.22).
 (ii) U is T0-stable: the pump set {a(2^L−1)} is closed under a ↦ 2a, and a trailing binary 0 is a T0 step. So U is an F2[T0]-submodule,
      and Φ(U) is a ρ-submodule of F2[y]/τ.
 (iii) If τ is irreducible of degree N, F2[y]/τ = F_{2^N} and (normal basis theorem) F_{2^N} ≅ F2[x]/(x^N − 1) as a ρ-module
      (ρ ↔ x^{-1}). Its ρ-submodules are the ideals (g(x)) for g | x^N − 1.
Choose N = 2^k (possible: span τ = 2 deg A + 2, take deg A = 2^{k−1} − 1, τ irreducible). Then x^N − 1 = (x − 1)^N, the module is
UNISERIAL: submodules form a single chain 0 ⊂ F2 ⊂ F4 ⊂ F16 ⊂ … ⊂ F_{2^N} (the ρ-fixed subfields F_{2^{2^j}}).
Hence Φ(U) = F_{2^{2^j}} for some j, or 0, and:
  Φ(U) ⊆ F2  ⟺  NO class in U has Φ-value in F4 \ F2.
And Φ(U) ⊆ F2 suffices for the window bound: a chain then has R_v ≡ 0 or 1 (mod τ); by the span bound R_v ∈ {0, 1} exactly,
and R_v ≠ 0 (L″), R_v ≠ 1 (§134.9). So chain width ≥ (N − 2)/3.
Remaining claim to prove: (★) no class x ∈ U has Φ(x) ∈ F4 \ F2. Since F4 ⊂ F_{2^N} is the ρ²-fixed part, Φ(x) ∈ F4 means
Φ(T0² x) = Φ(x), a strong rigidity; (★) should follow by exhibiting, for classes with Φ ∈ F4\F2, a single explicit pump word
whose readout is nonzero — a finite, N-independent computation if the readout restricted to {Φ ∈ F4} factors through F4.
This converts the wall into one explicit verification over F4. Next: (a) find irreducible τ of degree 2^k in the family;
(b) characterise classes with Φ ∈ F4 and test (★) via the exact log-time formula.
§135(a) done: irreducible τ of degree 2^k exist in the family: deg 8: A = 1+y²+y³, 1+y+y³; deg 16: A = 1+y⁴+y⁵+y⁶+y⁷, …;
deg 32: A = 1+y^{13}+y^{15}, 1+y⁹+y^{15}, …  So the uniserial subfamily is nonempty at every tested level.
§135(b) first test (cmarg/f4.py): A = 1+y²+y³ (τ irreducible, degree 8), all strings width ≤ 6 (4095):
 R_v mod τ ∈ F2: 36 strings;  ∈ F4 \ F2: 46 strings;  other: 4013.  All 46 strings with Φ ∈ F4\F2 are CERTIFIED THERMAL
 (explicit anticommuting progressions, exact log-time formula). So (★) holds on every string class tested. Caveat: (★) is about
 all of U (a subspace), not only string classes; since U is spanned inside the span of string classes this is strong evidence
 but not a proof. Proof of (★) still needed: show the pump readout cannot vanish identically on a T0-stable subspace whose
 Φ-image is F4.
§135(c) Does the readout factor through Φ on stable states? (cmarg/lamphi.py; τ irreducible of degree 10)
 On 400 stabilised states (40 random descent steps): rank of Φ-values = 9 (Φ maps stable states onto a hyperplane of F_{2^10}),
 rank of [Φ | λ0] = 10. So λ0 is NOT a function of Φ: stable states carry at least one coordinate beyond Φ, and λ0 sees it.
 Hence route 2 ("a pump functional factoring through Φ") needs a pump word whose readout kills that extra coordinate on the
 relevant subspace — not available from λ0 alone. (★) remains open.
§135(d) Structure of stable states (τ irreducible, degree 10; 300 stabilised states, all words of length ≤ 10):
 raw stable state span: 18; Φ rank: 9; rank of all-word readouts: 16; rank [readouts | Φ]: 17.
 The single direction invisible to ALL words but with Φ ≠ 0 has Φ = 1 exactly (the constant, i.e. the F2 ⊂ F_{2^N}).
 So for the full word set: Φ(U_all) ⊆ F2 holds on stable states — the analogue of (★) is TRUE for all words, and the F2 slack is
 exactly the one handled by R_v ≠ 1 (§134.9). The remaining gap is pump words vs all words (U_pump ⊇ U_all).
§135(e) Pump words vs all words (cmarg/pumpspan.py; same member, 300 stabilised states, L = T0-period on stable states):
 readout rank of pump words m = a(2^L−1): a ≤ 16: 8;  a ≤ 64: 15;  a ≤ 256: 16 = all-word rank (§135(d)).
 So pump words span the full all-word readout space on stable states: U_pump = U_all, and with §135(d), Φ(U_pump) ⊆ F2 —
 the window bound follows for this member (R_v ≡ 1 excluded by §134.9). Consistent with U = ⟨z⟩ found by pumpw/obs3.
 Proof gap now isolated as a word-combinatorics statement: the readouts λ0∘P_{a(2^L−1)} (a ≥ 1) span the same space as λ0∘(all words)
 on stable states; plus the structural statement that all-word-invisible directions have Φ ∈ F2.
§135(f) Route to (P2) via the residue theorem
For κ ∈ F2[y]/τ (τ′ = 1): Tr_{F_{2^N}/F2}(κ·Φ(x)) = Σ_α κ(α)Φ(α) = Σ_α Res_α(κΦ dy/τ) = Res_0 + Res_∞ of κΦ dy/τ, i.e. the
y^{-1}-coefficients of the Laurent expansions of (κ/τ)Φ at y = 0 and y = ∞. With Φ = y^{-1}g + E(f) and
[y^0](X·E(f)) = [y^0](X̃·f), X̃[−n] := Σ_{1≤j≤v2(n)} X[2^j − n], every trace functional x ↦ Tr(κΦ(x)) is an explicit pairing
[y^0](X̃_κ f + Y_κ g), with (X̃_κ, Y_κ) built from the expansions of κ/τ at 0 and ∞.
(P2) ⟺ for every κ with Tr_{F/F2}(κ) = 0, the pair (X̃_κ, Y_κ) lies in the span of the descent orbit O of (1, 0) (modulo
pairs vanishing on stable states). Since O is closed under T0*, T1* and Φ∘T0 = ρΦ gives Tr(κΦ∘T0) = Tr(κ^2…) (Frobenius
twist of κ), it suffices to show ONE κ with Tr κ = 0 generating the trace-zero hyperplane under κ ↦ κ² lies in span O —
for N = 2^k the trace-zero hyperplane is the unique maximal ρ-submodule, so any κ outside the next submodule works.
§135(g) (P2) in dual form, checked (cmarg/p2.py; τ irreducible deg 10, 300 stable states, all words ≤ 9, readout rank 16):
 the trace functionals x ↦ Tr(κ·Φ(x)) that lie in the readout span form EXACTLY a hyperplane of κ-space (512 of 1024 incl. 0).
 In the script's representation Φ carries a factor y^{80}, so the hyperplane is {κ : Tr(κ·y^{-80}) = 0} = the trace-zero hyperplane
 in true coordinates — precisely what (P2) predicts (the only invisible Φ-value is 1). (P2) holds for this member.
§135(h) Words whose readout IS a trace functional (cmarg/p2b.py; τ irreducible deg 10, stable states)
 294 of the 1023 words of length ≤ 9 have readout λ0∘P_w = Tr(κ_w·Φ) exactly on stable states (e.g. w = 0101, 0111, 00011, 00101 …;
 the extra non-Φ coordinate is killed by these words). The κ_w span a 9-dimensional space = the trace-zero hyperplane.
 This is a CONSTRUCTIVE certificate of (P2) for this member: every κ with Tr κ = 0 is a combination of κ_w's, so every all-word-
 invisible state has Tr(κΦ) = 0 for all trace-zero κ, i.e. Φ ∈ F2.
 No word with 0 ones factors; 1/45 with one '1'; roughly 1/3–1/2 of words with ≥ 2 ones. Mechanism (which words kill the extra
 coordinate) not yet understood — that is the remaining step for a general-N proof of (P2).
§135(i) Exact stable span and the boundary bit (cmarg/ker2.py; τ irreducible deg 10, window ±20)
 Stable span computed exactly (closure of the window under T0, T1, converged in 5 steps): dim 22; Φ has full rank 10 on it;
 ker Φ ∩ stable span: dim 12.  T0 maps 1 of 12 basis vectors of ker Φ outside ker Φ; T1 maps 9 of 12 outside.
 Explanation of the T0 failure: Φ = y^{-1}g + E(f) ignores the constant coefficient f[0] (E skips n = 0), but T0 carries f[0] into
 g′ = Λ(f + τg). Strings have f[0] = c1[0] = 0, stable states need not. So the exact relation is
   Φ(T0 x) = ρΦ(x) + f[0]·δ   for a fixed δ ∈ F2[y]/τ.
 Repair: Φ̂ := Φ + f[0]·κ0 is T0-equivariant iff κ0 + ρ(κ0) = δ — an Artin–Schreier equation in F_{2^N}, solvable iff Tr(δ) = 0.
 So the boundary bit f[0] is (part of) the "extra coordinate" of §135(c), and it enters through an Artin–Schreier twist.
 Next: compute δ and Tr δ; then the analogous correction for T1.
§135(j) T0 boundary repair works; no rank-one coordinate handles T1
 δ = Φ(T0(f = 1, g = 0)) = y^{-1} (mod τ), and Tr_{F_{2^10}/F2}(y^{-1}) = 0, so κ0 + ρ(κ0) = y^{-1} is solvable and Φ̂ = Φ + f[0]κ0 is
 exactly T0-equivariant on the whole stable span.
 But on the exact stable span (dim 22) there is NO nonzero linear Ψ: span → F_{2^10} with Ψ∘T0 = ρΨ and Ψ∘T1 = ρ(cΨ) for ANY
 constant c ∈ F_{2^10}* (all 1023 values tried; c = 1 included). So T1 cannot be put in "rank-one" form over F_{2^N}: the class module
 needs at least a rank-2 structure (F_{2^N}² with a 2×2 matrix twist for T1) — consistent with θ satisfying a quadratic
 (θ² = τθ + 1) whose two branches are swapped/mixed by the descent. Next: search for Ψ: span → F_{2^N}² with Ψ∘T0 = ρΨ, Ψ∘T1 = ρ(MΨ),
 M a 2×2 matrix over F_{2^N} (try M = [[0,1],[1,0]] and [[1,1],[0,1]] first, then general).
§135(k) Rank-two coordinates with F2 twists: none (cmarg/rank2.py)
 Ψ: stable span → F_{2^10}², Ψ∘T0 = ρΨ (componentwise), Ψ∘T1 = ρ(MΨ): for all 16 matrices M with entries in F2 (swap and unipotent
 included) the only solution is Ψ = 0. General M over F_{2^10} (2^40 choices) is out of brute-force reach; finding M needs theory
 (e.g. M from the action of θ on the two branches of the curve over each root orbit, which lives in F_{2^{2N}}, not F_{2^N} — the
 coordinate may need to take values in the quadratic extension, i.e. on the curve's points rather than on the base's roots).
§135(l) The factoring words have MONOMIAL κ's (cmarg/kw.py; deg-10 member, true coordinates)
 Readout of word w on stable states = Tr(κ_w·Φ) with:
   0111 → κ = y⁴,  00111 → y⁸,  10111 → y⁰ = 1,  10101 → y⁴,  001001 → y^{-8} + y⁸,
   0101 / 01010 → y^{-12}+y^{-10}+y^{-7},  00011 / 000110 → y^{-5}+y^{-3}+y,  00101 / 001010 → y^{-7}+y^{-2}+y³.
 Pattern: a leading T0 squares κ (0111 → y⁴, 00111 → y⁸ = (y⁴)²), as Φ∘T0 = ρΦ predicts; the block "111" yields monomials y^{2^j}.
 Conjecture (W): for every member, the readout of T1³ (after suitable T0's) equals Tr(y^{2^{j}}·Φ̂) on stable states.
 If (W) holds, the T0-orbit gives all Tr(y^{2^j}Φ̂), whose span is the ρ-submodule generated by y. For N = 2^k (uniserial) this is the
 trace-zero hyperplane iff y lies in W_{N−1} \ W_{N−2} (W_j = ker(ρ−1)^j), i.e. Tr(y) = 0 and (ρ−1)^{N−2}y ≠ 0 — explicit conditions
 on τ. Then (P2) follows for those members. Next: test (W) on other members and prove the T1³ identity symbolically.
§135(m) Conjecture (W) fails on other members
 a = 1+y⁴+y⁶ (τ deg 8): among short words only 00111 factors, with κ = y^{-10}+y⁵+y⁸ (not a monomial); 0111, 10111, 10101 don't factor.
 a = 1+y²+y⁶: 00111 factors with κ = 1; the others don't.
 So the monomial pattern of §135(l) is member-specific; which words factor, and their κ's, depend on τ. (P2) still has a per-member
 certificate (factoring words whose κ's span the trace-zero hyperplane) but no uniform symbolic identity yet.
§135(n) Uniformity along A = y^m + 1 + y: untestable with current code for m = 5,6,7 (τ reducible there; the κ-extraction assumes
F2[y]/τ is a field). m = 4 reproduces §135(l). A per-factor (CRT) version of the κ machinery is needed to test uniformity.

## 136. The description: how θ and Cartier interact, made explicit at the boundary y = 0
Family: a = A(y²), b = y + y^{-2}; χ(t) = t² + τt + 1, τ = A(y²) + y + y^{-2}. τ has a double pole at y = 0, so the curve is
UNRAMIFIED over y = 0 with two points P∞ (θ has a pole) and P0 (θ has a zero), exchanged by θ ↦ θ^{-1}.
(1) Local branch. Let Θ ∈ F2((y)) be the root of t² + τt + 1 = 0 with a pole at y = 0:
      Θ = τ + τ^{-1} + τ^{-3} + … (Θ = τ·(1 + τ^{-2}Θ^{-1}… ) converges y-adically since τ^{-1} = O(y²)),  ord_y Θ = −2,
    and Θ^{-1} = the other root, ord_y Θ^{-1} = +2.
(2) Readout = constant term of a power. For a string v, h_v = (c0 + c1θ)/τ, and
      c_v(m) = [y^0] B_m(v) = [y^0]( (c0·T_m + c1·T_{m+1}) / τ ),  T_m = Θ^m + Θ^{-m}.
    Since Θ^{-m}/τ = O(y^{2m+2}) and c0, c1 have exponents ≥ −W−4, the Θ^{-m} terms drop out once m > W + 2:
      c_v(m) = Σ_e c0[e]·[y^{-e}](Θ^m/τ) + Σ_e c1[e]·[y^{-e}](Θ^{m+1}/τ)       (m > W + 2).
    So the ENTIRE commutation dynamics is: the window of coefficients of y^{-W-4} … y^{W+4} in the Laurent series G_m := Θ^m/τ.
(3) Where Cartier enters. In char 2, Θ^{2m}(y) = Θ^m(y²), so G_{2m}(y) = Θ^m(y²)/τ(y) = τ(y²)/τ(y) · G_m(y²); the coefficient window of
    G_{2m} is obtained from that of G_m by "spread to even exponents, multiply by τ(y²)/τ(y)". Reading m's binary digits rebuilds G_m from
    G_1 = Θ/τ by the two steps m ↦ 2m and m ↦ 2m+1 (extra factor Θ). Dually, on the string side, this is exactly the descent T0, T1 —
    the T1 step is "multiply by Θ", i.e. multiplication by the LOCAL BRANCH of θ at P∞, which has a pole of order 2. This is the precise
    sense in which T1 is not a ρ-twist of anything on the base: on the base's roots θ = 1, but the readout only sees θ through its
    pole at P∞.
(4) Consequence for (P1)/(P2)/U. The pump readouts are c_v(a(2^L−1)): constant-window coefficients of Θ^{a(2^L−1)}/τ, i.e. coefficients
    of y^{O(W)} in a power of a fixed algebraic Laurent series whose leading exponent is −2a(2^L−1). These are "deep middle" coefficients
    of high powers; by Christol's theorem the sequence m ↦ window(G_m) is 2-automatic (that is our finite descent automaton). U = ⟨z⟩ says
    that along the pump subsequence these windows span everything orthogonal to z. Equivalently: the 2-automatic vector sequence
    W(m) := window(Θ^m/τ), restricted to m ∈ {a(2^L−1)}, spans the same space as along all m (= P1), and that space is the annihilator of
    z plus the F2-slack (= P2).
(5) What this says about a proof. Root-side (Φ, ρ) coordinates see θ at ramified points where θ = 1 and therefore cannot carry T1. Any
    proof of (P1)/(P2) must work at P∞: with the local field F2((y)), the series Θ, and the Frobenius y ↦ y². The natural tool is the
    Christol/automaton description of Θ's powers (Lagrange-type identities [y^k]Θ^m for algebraic Θ), not the Jacobian of the curve.
§136 verified (cmarg/theta.py): Θ computed as the y-adic fixed point Θ = τ + Θ^{-1}; for v = (y⁰+y², y), the formula
c_v(m) = [y^0]((c0 Θ^m + c1 Θ^{m+1})/τ) agrees with the exact commutation for every m = 9…20 (and the explicit-matrix check of §134.19).
§136.1 Closed forms for Θ and its powers (σ := 1/τ ∈ y²F2[[y]])
 Θ^{-1} = u solves u = σ(1 + u²), whose solution in char 2 is the lacunary series
      Θ^{-1} = Σ_{k≥0} σ^{2^{k+1}−1} = σ + σ³ + σ⁷ + σ^{15} + …   (check: σu² = Σ σ^{2^{k+2}−1} = u − σ).
 Hence Θ = τ + Θ^{-1} = τ(1 + w), w := Σ_{k≥1} σ^{2^k} = σ² + σ⁴ + σ⁸ + …, and w² + w = σ² = τ^{-2}: w IS the Artin–Schreier coordinate
 of the curve, expanded at the boundary point where θ has its pole.
 Powers (Lucas): Θ^m/τ = τ^{m−1}(1+w)^m, (1+w)^m = Π_{i ∈ bits(m)} (1 + w^{2^i}),  w^{2^i} = w + σ² + σ⁴ + … + σ^{2^i}.
 Writing (1+w)^m = Σ_j β_{m,j} σ^j gives Θ^m/τ = Σ_j β_{m,j} τ^{m−1−j}, so every pump readout is an F2-combination of the
 "moments" [y^{-e}] τ^k (|e| ≤ W+4) with coefficients β_{m,j} determined by the binary digits of m alone (independent of A).
 This separates the problem into (i) the A-independent digit combinatorics β_{m,j} along m = a(2^L−1), and (ii) the moment
 functionals g ↦ [y^0](g·τ^k), whose joint kernel over k is a divisibility-type condition — the natural place where τ | R_v
 should reappear. Next: compute the moment kernel exactly and express β_{m,j} for pump m.
§136.2 What the moment kernel is (residue theorem along the cover y ↦ τ(y))
 Moments: g ↦ [y^0](g·P(τ)) = Res_{y=0}(g·P(τ)·dy/y) for polynomials P. View τ: P¹_y → P¹_τ as a cover of degree N = span(τ)
 (τ = A(y²) + y + y^{-2}: poles at y = 0 (order 2) and y = ∞ (order 2 deg A)). Pushing forward,
   Σ_{Q over τ=∞} Res_Q(g·P(τ)·dy/y) = Res_{τ=∞}( P(τ)·Tr_{F2(y)/F2(τ)}(g dy/y) ).
 The fibre over τ = ∞ is {y = 0, y = ∞}; so [y^0]-moments plus the y = ∞ residue together equal the residue at τ = ∞ of
 P(τ)·Tr(g dy/y). Vanishing for all P ⟺ Tr_{F2(y)/F2(τ)}(g dy/y) is regular at τ = ∞ (no polar part there).
 Hence (modulo the y = ∞ term, which is controlled for strings by degree) the joint moment kernel is
   { g : the trace of g dy/y down the τ-cover is holomorphic at τ = ∞ }.
 This is the conceptual home of "τ | R_v": divisibility by τ upstairs ↔ regularity of the trace downstairs at τ = ∞ (where the
 roots of τ sit over τ = 0 — the two conditions are linked by the residue theorem on P¹_τ, Res_0 + Res_∞ = 0).
 To do: make the link exact (which g's arise from (c0, c1) with the β_{m,j} weights) and then check the pump-digit coverage.
§136.3 Residue theorem on the CURVE: root contributions collapse to two bits
 c_v(m) = [y^0]B_m = Σ_{P over y=0} Res_P(θ^m h dy/y), h = (c0 + c1θ)/τ. On X the form θ^m h dy/y has poles only over y = 0, y = ∞ and at
 the ramified points P_α (roots of τ). At P_α: τ = π²·unit (π a uniformiser), θ = 1 + π·ε, so θ^m = Σ_i C(m,i)π^iε^i and, since h has
 at most a double pole there, Res_{P_α}(θ^m h dy/y) = A_α + m·B_α (mod 2) — only the parity of m enters (Lucas).
 Hence  c_v(m) = Res_{y=∞}(θ^m h dy/y) + A_v + m·B_v,  A_v = Σ_α A_α, B_v = Σ_α B_α  (two bits).
 So the root data I_α of §131.5 are invisible to any single readout except through two global bits; everything else the pump sees
 comes from the two boundary fibres (y = 0 and y = ∞), where θ has a pole/zero. The chain criterion τ | R_v must therefore be the
 statement that the BOUNDARY coefficient sequences (deep coefficients of Θ_0^m and Θ_∞^m) vanish along the pump set — confirming §136
 that the proof lives at the boundary, and showing that root-side arguments can at best supply the two bits A_v, B_v.
§136.4 Closed form for the pump readout at m = 2^K − 1 (derivation; numerical check pending)
 With Θ = τ(1+w), w = Σ_{k≥1}σ^{2^k}, σ = 1/τ, and 1 + w^{2^K} = 1 + w + S_K, S_K := Σ_{k=1}^{K} σ^{2^k}:
   (1+w)^{2^K−1} = (1 + w^{2^K})/(1+w) = 1 + S_K/(1+w) = 1 + τ S_K Θ^{-1}.
 Using Θ^{-1} = Σ_{j≥0} σ^{2^{j+1}−1}:  Θ^{2^K−1}/τ = τ^{2^K−2} + Σ_{k=1}^{K} Σ_{j≥0} τ^{e(k,j)},  e(k,j) := 2^K − 2^k − 2^{j+1} − 1.
 Terms with e < 0 are σ^{|e|} = O(y^{2|e|}) and drop out of the [y^0]-window once 2|e| > W + 4. So the readout at m = 2^K − 1 is a FINITE
 sum of moments:  c_v(2^K−1) = Σ_{e ∈ E_K} [y^0](c0·τ^e) + (analogous c1-terms from Θ^{2^K}/τ = τ^{2^K−1}(1 + w + S_K)),
 with E_K = {2^K − 2} ∪ {e(k,j) ≥ −(W+4)/2}. Everything is explicit in terms of the moments [y^0](g·τ^e), and the index sets are
 A-independent binary patterns (differences of powers of 2). General pump m = a(2^L−1) gives products of such factors (Lucas).
 This turns (P1)/(P2) into: (i) which moments are hit by the pump index sets (pure combinatorics of 2-power differences),
 (ii) the joint kernel of those moments on (c0, c1) (§136.2: trace-regularity along the τ-cover).
§136.4 CORRECTED and VERIFIED (cmarg/mom.py)
 Correct exponents: τ^{2^K−2}·τ S_K Θ^{-1} = Σ_{k=1}^{K} Σ_{j≥0} τ^{2^K − 2^k − 2^{j+1}}  (no −1), and
 Θ^{2^K}/τ = τ^{2^K−1}(1 + w^{2^K}) = τ^{2^K−1}(1 + Σ_{k>K} σ^{2^k}) = τ^{2^K−1} + Σ_{k>K} τ^{2^K−1−2^k}.
 So, exactly:
   c_v(2^K − 1) = [y^0]( c0·( τ^{2^K−2} + Σ_{1≤k≤K, j≥0} τ^{2^K−2^k−2^{j+1}} ) + c1·( τ^{2^K−1} + Σ_{k>K} τ^{2^K−1−2^k} ) ),
 a finite sum of τ-moments (negative powers drop out of the window). Checked against the exact commutation for 3 strings × K = 5, 6:
 6/6 agree (after fixing a series-truncation bug: lower coefficients of τ^e need truncation height ≥ 2e).
 The pump readouts are therefore explicit F2-combinations of moments [y^0](c0 τ^e), [y^0](c1 τ^e) over index sets made of differences
 of powers of 2 — A-independent combinatorics. Remaining: (i) the general pump m = a(2^L−1) (Lucas product of such factors);
 (ii) show these moment combinations span the annihilator of {τ | R_v} (+F2 slack) — via the trace-regularity picture of §136.2.
§136.5 Consolidated moment test (cmarg/momtest.py — single self-contained script, member passed as argument)
 Strings of width ≤ 5, τ-moments [y^0](c0 τ^e), [y^0](c1 τ^e), 0 ≤ e ≤ 30:
  a = 1+y⁴:        12 chains; chain moment-vectors (8 distinct) never coincide with a non-chain's; R mod τ NOT in moment span (joint rank +1).
  a = 1+y²+y⁴:     21 chains; disjoint; R mod τ IS in the moment span (rank 17 = 17).
  a = 1+y⁴+y⁶:      6 chains; disjoint; R mod τ in moment span (19 = 19).
  a = 1+y²+y⁸:      0 chains; R mod τ in moment span (19 = 19).
 So in 3/4 members the chain functional R mod τ is a LINEAR combination of τ-moments of (c0, c1); the exception (a = 1+y⁴, small
 degenerate τ) is off by exactly one dimension (plausibly the F2 / boundary slack). Combined with §136.4 (pump readouts are explicit
 moment combinations), (P1)+(P2) reduce to a finite linear-algebra identity between two explicit families of moment functionals.
§136.6 Explicit form of the chain functionals as boundary residues
 For κ ∈ F2[y] with deg κ < N − W − O(1): Tr_{F/F2}(κ·R_v mod τ) = Σ_α κ(α)R_v(α) = Σ_α Res_α(κR_v dy/τ)  (τ′ = 1)
   = Res_{y=0}(κR_v dy/τ) + Res_{y=∞}(κR_v dy/τ),
 and Res_∞ vanishes for such κ by degree (κR_v/τ = O(y^{-2}) at ∞). Hence
   τ | R_v  ⟺  [y^{-1}] (κ · R_v · σ)|_{y=0} = 0 for all κ = y^i, 0 ≤ i < N,   σ = 1/τ ∈ y²F2[[y]],
 i.e. the chain functionals are the "σ-moments" [y^{-1-i}](R_v σ) = [y^{-i}](c0 σ) + [y^{-1-i}](E(c1) σ) of the string data at y = 0.
 Pump readouts (§136.4) are τ^e-moments (e ≥ 0) of (c0, c1) at y = 0. Both live at the same boundary point y = 0; the remaining identity
 is between σ-moments (negative powers of τ, i.e. the expansion of 1/τ) and τ^{e}-moments with 2-power index patterns. Since Θ^{-1} =
 Σ σ^{2^{j+1}−1} and Θ = τ + Θ^{-1}, the pump's τ^e-patterns arise exactly from expanding (1+w)^m with w = Σσ^{2^k}: the σ-moments enter
 through w. This is the precise algebraic link to establish next.

## 137. Pump readouts = coefficients of one algebraic power series at multiples of 2^K
Setup at y = 0: u := Θ^{-1} = Σ_{j≥0} σ^{2^{j+1}−1} ∈ y²F2[[y]], σ = 1/τ; Θ = τ + u.
Key: Θ^{2^K} = τ^{2^K} + u^{2^K} and u^{2^K} = O(y^{2^{K+1}}) — invisible in the readout window for K large.
(a = 1) m = 2^K − 1:  Θ^m/τ ≡ τ^{2^K−1}u,  Θ^{m+1}/τ ≡ τ^{2^K−1}, and τ^{2^K} = τ(y^{2^K}) (Frobenius). Hence, with
   Q_1 := σ·(c0·u + c1)  (a power series-with-finite-tail at y = 0, linear in the string data),
   c_v(2^K − 1) = Σ_{e ∈ supp τ} Q_1[−e·2^K] = Q_1[0] + Q_1[2^{K+1}]   (only e = 0 and e = −2 survive for large K).
 VERIFIED: 3 strings × K = 4, 5, 6: 9/9 agree with the exact commutation (cmarg/rk.py; needs series precision > 2^{K+1}).
(general a) m = a(2^K − 1): Θ^m = (τ^{2^K} + u^{2^K})^a·u^a, so
   c_v(a(2^K−1)) = Σ_{i} C(a,i) Σ_n P_i[n]·Q_a[−n·2^K],   P_i := τ^{a−i}u^i,  Q_a := σ·(c0·u^a + c1·u^{a−1}),
 and for K large only n ∈ [−2(a−i), 0] contribute: the readout is a fixed F2-combination of the coefficients Q_a[j·2^K], 0 ≤ j ≤ 2a.
CONSEQUENCE. The pump criterion becomes: for every a, Σ_j γ_{a,j}·Q_a[j·2^K] = 0 for all large K in the pump progression, where
Q_a is an ALGEBRAIC power series over F2(y) (built from u, which satisfies u = σ(1+u²)), linear in the string. By Christol, n ↦ Q_a[n]
is 2-automatic, so K ↦ Q_a[j·2^K] is eventually periodic. U = ⟨z⟩ ⟺ these eventually-periodic "2-adic tails" of the Q_a vanish only for
chains (τ | R_v). This is now a statement about the 2-adic tails of explicit algebraic series — the natural object, with Christol/
Cartier machinery (Q[j·2^K] is read off by K applications of the Cartier operator Λ to y^{-j}·Q... i.e. Λ^K(y^{?}Q) at 0).
§137.1 Cartier on the Q-form is just T1 again (no new leverage)
 Using u = σ + σu² and Λ(g²h) = gΛ(h): Λ(σ c0 u) = σ(1+u)Λ(c0), Λ(σ c1) = σΛ(τ c1), so
   Λ(σ(c0 u + c1)) = σ(c0′u + c1′),  (c0′, c1′) = (Λc0, Λc0 + Λ(τc1)) = T1 in the (f, g) = (c1, c0) convention.
 So Q1[j·2^K] = [y^j]Λ^K Q1 is exactly K applications of T1 — the §137 identity is a faithful but EQUIVALENT rewriting of the
 automaton (a = 1 ↔ all-ones words). The algebraic-series form gives closed formulas but no new handle on cyclicity by itself.

## 138. New idea: the pump language is exactly {u·ū} — complement-doubled words
For 1 ≤ a ≤ 2^L: a(2^L − 1) = (a−1)·2^L + (2^L − a). With u := the L-bit word of 2^L − a (LSB first), the high block a − 1 =
(2^L − 1) − (2^L − a) is the BITWISE COMPLEMENT ū of u. So the pump words (LSB first) are exactly
      w = u · ū,   u ∈ {0,1}^L \ {0…0},
and the pump readouts are λ0 ∘ P_ū ∘ P_u (reading u first). Larger a just adds higher blocks (Lucas), but a ≤ 2^L already spans
in the data (§135(e): a ≤ 256 sufficed for L ≈ 8 there).
So (P1) becomes a clean word-combinatorics statement:  span{ λ0 P_ū P_u : u ∈ {0,1}^L }  =  span{ λ0 P_w : all words w }
on stable states (where T0^L acts as the identity-period). Complementing a word swaps every T0 ↔ T1.
Mechanism to look for: an involution J on the class module with J T0 J^{-1} = T1 (a "digit-swap" symmetry). If it exists then
P_ū = J P_u J^{-1} and the pump readouts are λ0 J P_u J^{-1} P_u — a "twisted square" of P_u — and (P1) becomes a statement about
twisted squares generating the full word algebra, which is a standard type of argument (e.g. via polarisation / the linear span of
squares in a finite matrix semigroup). Candidate for J: the deck involution of the curve (s ↦ s + 1, θ ↦ θ^{-1}) composed with a
boundary correction; at y = 0 it swaps the two points P0, P∞ where θ has a zero/pole — exactly the asymmetry between T0 (no θ) and
T1 (multiply by θ). To test next: does such J exist on the stable span (solve J T0 = T1 J linearly)?
§138.1 The digit-swap symmetry EXISTS (cmarg/jsym.py; τ irreducible deg 10, exact stable span of dim 22)
 On the stable span, T0 and T1 have the same rank (17) and are SIMILAR: the solutions of J T0 = T1 J form a 54-dim space containing
 invertible J. Imposing both J T0 = T1 J and J T1 = T0 J leaves a 5-dim space (32 elements): 16 singular, 12 invertible non-involutive,
 and 4 INVOLUTIONS J (J² = I) that swap T0 ↔ T1. None of the 32 fixes λ0.
 Consequence: with J an involutive swap, P_ū = J P_u J for every word u, so every pump readout is
      λ0 ∘ P_ū ∘ P_u = λ0 ∘ J P_u J P_u = λ0 ∘ (J P_u)²   — a SQUARE.
 (P1) becomes: span{ λ0 ∘ X² : X ∈ J·P_{u}, u ∈ {0,1}^L } = span{ λ0 ∘ P_w : all w } on stable states.
 This is the structural reason the pump language suffices (when it does): squares of the "twisted words" J P_u generate the readout
 algebra. Next: (i) identify J concretely (deck involution θ ↦ θ^{-1} at y = 0 swapping P0, P∞, plus boundary correction) and prove
 its existence for every member; (ii) prove the squares statement (polarisation: X² + Y² + (X+Y)² = XY + YX, so squares of a set
 closed under T0/T1-composition generate all anticommutators; need that the anticommutators plus squares reach every word).
§138.2 J is the coordinate swap — exact for EVERY member (proof)
 In the adjoint pair coordinates (f, g) = (c1, c0) with T0(f,g) = (Λf, Λ(f + τg)), T1(f,g) = (Λ(τf + g), Λg), let J(f, g) := (g, f). Then
   T1(J(f,g)) = T1(g, f) = (Λ(τg + f), Λf) = J(Λf, Λ(f + τg)) = J T0(f,g),
   T0(J(f,g)) = T0(g, f) = (Λg, Λ(g + τf)) = J(Λ(τf + g), Λg) = J T1(f,g).
 So J T0 = T1 J, J T1 = T0 J, J² = I identically — no dependence on A, N, or stability. (The deck involution θ ↦ θ^{-1} was the wrong guess;
 the symmetry is the exchange c0 ↔ c1 of the two halves of the norm form q_v = c0 + c1θ.)
 Hence for every member and every word u:  P_ū = J P_u J, and every pump readout is  λ0 ∘ P_ū ∘ P_u = λ0 ∘ (J P_u)²,  λ0∘J = [y^0]g.
 Item (i) of §138.1 is DONE in general. Remaining for (P1): the squares statement.
§138.3 Pump language = block-sum ≡ 0; a padding argument for (P1) and why it doesn't yet apply
 Since 2^L ≡ 1 (mod 2^L − 1), m is a multiple of 2^L − 1 iff the sum of its L-bit blocks is ≡ 0 (mod 2^L − 1). So (with the 2^{iL} shifts)
 the pump words are exactly the block-words whose block-sum vanishes mod 2^L − 1 — a much larger and cleaner language than u·ū.
 Padding idea: if T0^{p0} and T1^{p1} acted as the identity on the readout-relevant space, then inserting 0^{p0} or 1^{p1} anywhere would
 leave P_w unchanged while changing the residue by 2^k(2^{p}−1)·(…), reducing the block-sum constraint to one mod 2^{gcd(p0,p1)} − 1;
 if gcd(p0, p1) = 1 the constraint disappears and (P1) follows.
 Test (cmarg/per.py, deg-10 member): the eventual image of the descent has dim 22, the observable-functional space dim 20, but T0, T1 are
 SINGULAR on both (rank 17/22 and 15/20), so they have no periods and the padding argument fails as stated. The nilpotent parts of
 T0, T1 (rank defect 5) are exactly what a refined argument must handle; on the invertible (Fitting) parts the padding argument works.
§138.4 Refined padding: pad only inside long runs
 Fitting: T0^{a+p0} = T0^a for all a ≥ ν0 (ν0 = nilpotency index of T0's nilpotent part, p0 = period of its invertible part); same for T1
 with (ν1, p1). So inserting 0^{p0} into an existing zero-run of length ≥ ν0 (or 1^{p1} into a one-run of length ≥ ν1) leaves P_w unchanged
 while shifting the block-sum by 2^k(2^{p}−1)·(value of the higher part). Hence:
  (P1′) Every word readout λ0∘P_w with w containing a zero-run ≥ ν0 and a one-run ≥ ν1 (suitably placed) is a pump readout, provided
        gcd(p0, p1) = 1 (or after reducing the constraint mod 2^{gcd}−1).
 What remains: words without long runs. On x ∈ eventual image E: if λ0 P_w x = 1 for some w, is there also a long-run word w′ with
 λ0 P_{w′} x = 1? Candidates: prefix-pad (apply first) 0^c or 1^c with c ≥ ν; this fails only for x whose visibility is carried entirely
 by the nilpotent parts N0 ∩ N1-type subspace. So (P1) ⟸ (P1′) + "no visible x ∈ E lies in the joint transient part" — a finite
 invariant-subspace statement about the Fitting decompositions of T0, T1 on E. Next: compute ν0, p0, ν1, p1 and the joint transient
 subspace on the deg-10 member.
§138.5 Padding gives nothing: p0 = p1 = N
 deg-10 member: on E, T0 and T1 have (ν, p) = (4, 10); on observables (3, 10). Both periods equal N = 10 (the Frobenius order of F_{2^10}).
 Padding moves therefore shift the block-sum only by multiples of 2^{10} − 1, i.e. they preserve the residue mod 2^N − 1 — which is
 exactly the pump constraint for L = N. So padding cannot relax the constraint; (P1) genuinely requires that words with nonzero
 residue mod 2^N − 1 contribute no new readouts. The residue r(w) mod 2^N − 1 is a natural Z/(2^N−1)-grading on words (it is the
 "eigenvalue label" under Frobenius: y ↦ y^2 acts on F_{2^N}^× with order N). Next idea: decompose the readout space under this grading —
 readouts of words with residue r should live in the r-isotypic part of a Z/(2^N−1)-action; (P1) then says all visible isotypic parts
 are the r = 0 part, i.e. the readout functional is Frobenius-INVARIANT.
§138.6 Generate–kill round on (P1)
 G1 Non-geometric certificates t_j = a_j 2^{jL}: pairwise condition → λ0 P_{a_j−1} T1^r P_{ā_i} x = 1; Ramsey on the finite sets forces a single a
    playing both roles → back to the pump (u·ū) condition. KILLED (equivalent).
 G2 Writing a = b·1·0^k: (a−1, ā) = (b·0·1^k, b̄·0·1^k): pump readout = λ0 P_{b01^k} T1^r P_{b̄01^k} x = λ0 P_{b01^k} T1^r J P_b J P_{01^k} x.
    The pair (b, b̄) is unbreakable inside one certificate. CONSTRAINT: any proof must exploit J-twisted pairs, not single words.
 G3 Summing over b of fixed length ℓ: Σ_b P_b ⊗ P_b̄ = (T0⊗T1 + T1⊗T0)^ℓ — but the readout is a composition P_b ∘ (…) ∘ J P_b J, i.e. the
    contraction of Z^ℓ (Z := T0⊗T1^J + T1⊗T0^J on End V) against x and λ0. (P1) ⟺ these contractions, over ℓ, k, r, span all word readouts.
    Plausible via the Fitting decomposition of Z, but Z acts on End V (dim 22² here): a finite but large linear-algebra statement. OPEN.
 G4 Moment/trace bound on twisted averages instead of cliques (thermality via ‖Ō_θ‖ → 0): needs counting of products Q_{t1}…Q_{t2k} = ±I,
    i.e. higher correlations, not just the pairwise c(m). Strictly more information required than (P1). KILLED as a shortcut.
 G5 Choose the family so that λ0 is J-invariant (λ0∘J = λ0): then pump readouts λ0 (J P_u)² become λ0 J (P_u J)²… no simplification;
    and λ0∘J = [y^0]g ≠ [y^0]f by construction. KILLED.
 Net: (P1) ⟺ a spanning statement for contractions of Z = T0⊗T1 + T1⊗T0 (twisted by J) on End V. This is the sharpest form reached.
§138.7 Option "simple boundary branch" killed
 If the local branch Θ at y = 0 were a monomial y^{-k}, then τ = Θ + Θ^{-1} = y^{-k} + y^{k} is ι-symmetric (y ↦ 1/y). Symmetric τ is the
 time-reversal case: §127 and §133 (b = y + y^{-1}) show it produces universal short chains (e.g. v = (y, 1)), so windows stay bounded.
 More generally any family where Θ (hence T1) is "simple" forces τ close to symmetric. Asymmetry of τ is exactly what makes T1 complicated
 and windows grow — the difficulty of (P1) is intrinsic to the C8 mechanism, not an artefact of the chosen family.

## 139. NEW IDEA: a Liouville/Padé (norm) bound for the stable series — injectivity of the pump readouts
Ingredients. (§137, §137.1) The stable state after K descent steps is encoded by the series
   S(y) := σ·(C0·u + C1),   C0, C1 ∈ F2[y^±] of bounded degree D (window), u = Θ^{-1} ∈ y²F2[[y]],
and Λ (Cartier) maps this form to itself. Pump readouts at m = a(2^K − 1) are fixed F2-combinations of the coefficients S_a[j·2^K]
(j ≤ 2a) of the analogous series with u^a, u^{a−1}; for K in the pump progression these are low coefficients [y^j], j ≤ 2a, of the
Cartier-stable cycle.
Key observation. u is QUADRATIC over F2(y): u² + τu + 1 = 0, with conjugate u′ = 1/u (u·u′ = 1, u + u′ = τ). For any nonzero (C0, C1)
the NORM
   N(C0, C1) := (C0u + C1)(C0u′ + C1) = C0² + τ·C0C1 + C1²   ∈ F2[y^±]
is a NONZERO Laurent polynomial (u ∉ F2(y)), of degree span ≤ 2D + N. Since u′ = 1/u has a pole of order 2 at y = 0, ord_y(C0u′ + C1)
≥ −2 − D, hence
   ord_y(C0u + C1) = ord_y N − ord_y(C0u′ + C1) ≤ (2D + N) + D + 2 = O(D + N).
That is a LIOUVILLE-TYPE bound: a nonzero element of the stable form cannot vanish to high order at y = 0. Consequently the first
O(D + N) coefficients of S determine (C0, C1) completely (two stable states agreeing to that order are equal — apply the bound to the
difference). This is the injectivity that every root-side coordinate lacked: it uses the QUADRATIC (Galois) structure u ↔ 1/u at the
boundary, i.e. the two points over y = 0 — exactly where §136.3 located all the information.
Route to (P1)+(P2): (i) show the pump weights γ_{a,j} (from P_i = τ^{a−i}u^i) are "triangular" in j (leading term j = 2a with
coefficient 1), so taking a = 1, 2, …, A with 2A ≥ the Liouville bound recovers the first 2A coefficients of the stable series by
back-substitution; (ii) then pump-invisible ⇒ all those coefficients vanish ⇒ (by the norm bound) the stable state is 0 — except for
the finitely many explicit exceptions where the window/Frobenius bookkeeping degenerates (z and the F2 slack), which should be the
states with N(C0, C1) ≡ 0 mod the relevant power of y.
This replaces the unproved cyclicity statement by (i) a triangularity check of explicit binomial/Lucas weights and (ii) an elementary
norm inequality. Next: verify triangularity of γ_{a,j} and test the bound numerically.
§139 sanity (cmarg/liou.py): A = 1+y+y⁴ (span τ = 10), window D = 6, 3000 random nonzero (C0, C1): max ord_y(C0u + C1) = 8, below the
proved bound 3D + N + 2 = 30 (bound is far from tight; the true order is ~D + small). The norm argument is consistent with the data.
§139.1 Triangularity check — the naive version of §139 fails
 Since u² = τu + 1, u^a = α_a(τ)u + β_a(τ) with α_a, β_a ∈ F2[τ] (Chebyshev/Dickson type, degree ≈ a in τ). Hence Q_a = σ(c0u^a + c1u^{a−1})
 = σ(C0^{(a)}u + C1^{(a)}) with C0^{(a)} = c0α_a + c1α_{a−1}, C1^{(a)} = c0β_a + c1β_{a−1}: every pump readout is a coefficient functional
 of a series of the SAME quadratic form. Within one a the weights are triangular: the i = 0 term P_0 = τ^a has leading y^{-2a} with
 coefficient 1, so the readout is [y^{2a}](Λ^K Q_a) + (lower coefficients).
 BUT: deg C^{(a)} ≈ D + a·N, so the Liouville bound for Q_a is ≈ 3aN + O(D) ≫ 2a. One readout per (a, K mod period) reads coefficient 2a,
 far below the bound — no injectivity. Back-substitution across different a fails because the series changes with a.
 Salvage needed: control the stable images Λ^K Q_a directly (their degree is bounded by the window, not by aN — Cartier contracts
 degrees), i.e. apply the norm bound to the STABLE pair (C0^{(a,K)}, C1^{(a,K)}) of bounded degree D_stab, where the bound is
 O(D_stab + N), and then ask whether coefficient 2a ≥ that bound for large a: since a is unbounded and D_stab is not, this works IF
 the readout at large a reads the 2a-th coefficient of the bounded-degree stable series — which is ZERO beyond the bound unless the
 series is nonzero there… needs care: for 2a beyond the series' support pattern, the readout is a deep coefficient again.
§139.2 Salvage killed; reduction of (P1) to a semigroup identity
 Kill: the stable pair has bounded degree D_stab, so for 2a > 3D_stab+N+2 the coefficient [y^{2a}] of the stable series is read far
 ABOVE its support pattern — the Liouville bound controls only low orders. Salvage gives nothing at large a. Norm method closed.
 Reduction (exact, all members): on the eventual image V (finite-dim over F2) let S = semigroup generated by T0, T1. With J T0 = T1 J
 (§138.2), the pump word u·ū acts as P_ū P_u = J P_u J P_u. Hence
   (P1)  ⟺  span{ λ0 ∘ (J g)² : g ∈ S } = span{ λ0 ∘ g : g ∈ S }   (as functionals on V).
 This is now a statement about the involution J on the finite semigroup S, not about series. Sufficient condition: S contains an
 element h with (J h)² = id on the observable quotient and h S ⊆ {(Jg)²}-span — e.g. if S∩J S J contains a group whose squaring map
 is onto (odd order ⇒ squaring is a bijection). Period p = 10 (§138.5): the unit group of S on the eventual image has order dividing
 a power-of-2 times odd part; squaring is bijective on its odd part. Next: prove the 2-part is killed by the observable quotient.
§139.3 (P1) via u·ū words alone — finite certificate on the jsym member
 Functionals λ0 P_{u ū} on the observable space (dim 20), |u| ≤ n: span 2, 6, 12, 18, 20, 20, … (both word orders).
 So the u·ū words with |u| ≤ 5 already span ALL observables: (P1) holds on this member with no long pump times needed, certified
 by an exact F2 rank computation (pumpuu.py). Mechanism: λ0 P_{uū} = λ0 P_u J P_u J, a quadratic map u ↦ (λ0 P_u J)·P_u J;
 general (P1) ⟸ this quadratic map's image spans the observable space. Next: prove spanning by polarization over the free monoid
 (prefix/suffix splitting u = xy gives λ0 P_x P_y J P_x P_y J, bilinear-in-pieces terms), for all members.
§139.4 (P1) certified on six members by u·ū words; member-label correction
 Correction to §139.3: lamphi.py's A-replacement targets phisolve.py, which has no A line (no-op); the true member is set in phi.py
 line 4 (A={0,2,8}). §139.3 is therefore the A={0,2,8} member (observable dim 20). Substituting in phi.py directly:
   A exps        obs dim   u·ū span reaches full at |u| ≤
   {0,2,8}         20          5
   {0,4,6}         16          5
   {0,2,4}         12          ≤4
   {0,2,6}         16          ≤4
   {0,2,10}        24          ≤4
   {0,2,8,12}      28          5
 (P1) holds exactly on all six. Full span at |u| ≤ 5 independent of observable dimension (12…28) — suggests a uniform,
 dimension-free mechanism (the polarization route of §139.3), not a counting accident.
§139.5 Abstract polarization lemma is FALSE — the proof must use the specific T0, T1
 Abstract setting: O cyclic module generated by λ under ⟨D0, D1⟩, involution J with J D0 J = D1, λJ = λ. Claim "span{λ D_u D_ū} = O"
 fails in general: take D0 = D1 = D (J = id). Then D_u D_ū = D^{2|u|}, so the pump span is span{λ D^{2n}}, which misses λD whenever
 λD ∉ span{λD^{2n}} (e.g. D a single nilpotent Jordan block, λ its cyclic vector). So no argument from the swap symmetry alone works.
 Necessary conditions extracted: (N1) even-length words already span O; (N2) the "J-twist" D0 + D1 ≠ 0 must be large enough to
 separate u from ū. The family-specific input will have to be the explicit pair automaton
   T0(f,g) = (Λf, Λ(f+τg)),  T1(f,g) = (Λ(τf+g), Λg),
 whose difference T0+T1 = (Λ(τf+g+f), Λ(f+τg+g)) is the Cartier image of (1+τ)-twisted swap — i.e. the τ'=1 structure
 (b = y + y^{-2}) is what has to be used. Next: prove (N1),(N2) from this explicit form.
§139.6 (N1) holds; T0+T1 is INVERTIBLE on the eventual image (all members tested)
 Word form: T_x = Λ∘N_x with N0 = [[1,0],[1,τ]], N1 = [[τ,1],[0,1]] on (f,g); Λ(h²k) = hΛk gives T_w = Λ^n ∘ (Frobenius-twisted
 product of N's); readout [y^0] is Λ-invariant, so readouts are [y^0] of first rows of twisted N-products (= §134.19 recursion).
 (N1) checked on A={0,2,8}: even-length words ≤6 span all 20 observables (odd also).
 NEW structural fact: D := T0+T1 = Λ∘[[1+τ,1],[1,1+τ]], det = τ². Exact F2 rank on E:
   A={0,2,8}: 22/22, order 20 | {0,4,6}: 18/18, ord 16 | {0,2,4}: 14/14, ord 8 | {0,2,10}: 26/26, ord 20 | {0,2,8,12}: 30/30, ord 56.
 D is invertible on E for every member, but of EVEN order, so the naive parity trick (λD_w = λD_wD^{ord}) does not convert odd to even.
 Why D should be invertible: det N_D = τ² and Λ(τ²h) = τΛh, so D² ∝ Λ²∘(twisted adj)… conjecture: D² = Λ∘(τ·something unipotent)
 on E. Proving D invertible on E is a clean target and is the (N2) "u vs ū separation" in concrete form.
§139.7 T0+T1 triangularizes; its kernel is explicit
 In coordinates s = f+g, f:  D(f,g) = (Λ((1+τ)f+g), Λ(f+(1+τ)g)) becomes
     s' = Λ(τ s),      f' = Λ(s) + Λ(τ f)          (block lower-triangular, both diagonal blocks = K := Λ∘τ).
 Kernel of K on all Laurent polynomials (uses τ' = 1, i.e. τ = y + q², which holds for b = y + y^{-2}):
   write h = A² + yB²; then Λh = A, Λ(yh) = yB, so K h = yB + qA. Hence K h = 0 ⟺ h = yτ·C² for some Laurent C.
   (Check: τ·yτC² = y(τC)², an odd element, killed by Λ.)
 Consequence (exact): since s(E) is K-stable and finite-dim, D is invertible on E ⟺
   (i)  s(E) contains no nonzero element of yτ·F2[y^±]^(2) (squares), and
   (ii) no nonzero (f,f) ∈ E has f ∈ yτ·F2[y^±]^(2).
 So invertibility of T0+T1 = a "no τ-multiple of y·square" condition on the eventual image — a Cartier-type statement about E.
 Iterates: K^n h = Λ^n(τ^{2^n−1} h) (from τΛx = Λ(τ²x)) — K is the descent operator twisted by τ^{-1}, i.e. Cartier on the
 differential h·dy/τ … next: identify E with a space of regular differentials on the Artin–Schreier curve s²+s=1/τ², where
 "Cartier injective" = the curve's Hasse–Witt matrix is invertible = ORDINARY, which Deuring–Shafarevich (§ earlier: (G′) free)
 already gives. That would prove D invertible on E for every member.
§139.8 THEOREM: T0+T1 is invertible on the eventual image, for every member (a = A(y²), b = y + y^{-2})
 Step 1 (K is Cartier). For ω_h := h·dy/(yτ), the Cartier operator C(F²G dy) = F·C(G dy), C(y^{2k−1}dy) = y^{k−1}dy gives
   C(ω_h) = Λ(y·h/(yτ)·…) — directly: C(h dy/(yτ)) = Λ(τh)·dy/(yτ) = ω_{Kh}   (use 1/(yτ) = y·(1/(yτ))², C(φ²ψ dy)=φC(ψ dy)).
   So K = Λ∘τ is the Cartier operator on differentials on P¹ with poles at 0, ∞ and the zeros of τ.
   Kernel check: ker C = exact forms ⟺ h ∈ yτ·squares, matching §139.7.
 Step 2 (window). τ = A(y²) + y + y^{-2}: ord_0 τ = −2, deg τ = 2·degA, and τ is squarefree (τ' = 1). ω_h has at most SIMPLE poles
   everywhere ⟺ h ∈ W := span{y^{−2},…,y^{2degA}}. dim W = 2degA+3 = (#poles: 0, ∞, the 2degA+2 zeros of y²τ) − 1, so
   W·dy/(yτ) = the full space of logarithmic differentials on P¹ with those poles. Cartier acts on log forms Σ c_r dlog(y−r) by
   c_r ↦ c_r^{1/2} (permuting conjugate r): BIJECTIVE. Hence K: W → W is bijective.
 Step 3 (E ⊆ W×W). Every T_x output component is Λ(f), Λ(τf+g) or Λ(f+τg); Λ halves degree spans, so long words land in W²
   (direct: T0, T1 map W² into W², and contract any larger Laurent window toward it).
 Step 4. On E ⊆ W², D = T0+T1 is block-triangular (§139.7) with both diagonal blocks K|_W bijective ⇒ D injective, hence invertible on E. ∎
 Consistency: dim E observed = 22, 18, 14, 26, 30 for degA = 4, 3, 2, 5, 6 = 2·(2degA+3) exactly. So in fact E = W² on all members.
 Order of D = order of Frobenius on the roots of τ (lcm of factor degrees) × unipotent part — even orders observed are explained.
 Consequence: (N2) is a THEOREM for the whole family; it is the log-differential Cartier structure of the τ'=1 choice.
 Remaining for (P1): turn D invertible + the cyclic structure into "u·ū readouts span" (§139.3–139.4 certified on six members).
§139.9 The unobservable subspace is exactly Z = span{(y,0), (0,y)}
 Computed kernel of all observable functionals on E = W²: 2-dim, = span{(y,0),(0,y)} on A={0,2,8},{0,4,6},{0,2,8,12}
 (dim O = dim E − 2 on all five members of §139.6).
 Proof that Z is invariant and invisible (all members): Λ(y) = 0 and Λ(τy) = y (τy = yA(y²) + y² + y^{-1}, even part y²). So
   T0(y,0) = 0, T0(0,y) = (0,y), T1(y,0) = (y,0), T1(0,y) = 0, and [y^0] of f ∈ {0, y} is 0. ∎  (These are the two residue bits of §136.3.)
 Hence the full target is now a single explicit statement on the (4degA+4)-dim quotient W²/Z:
   (P1)+(observability):  the functionals v ↦ [y^0] first-comp of P_{u ū} v, u ∈ {0,1}*, separate W²/Z.
 Everything is explicit: W = span{y^{−2..2degA}}, T0 = Λ∘[[1,0],[1,τ]], T1 = Λ∘[[τ,1],[0,1]], T0+T1 invertible (§139.8).
§139.10 Residue coordinates; cyclicity under T0+T1 alone is FALSE
 Residue coordinates on W: with P := y²τ (polynomial, P(0)=1, P' = y²·τ' = y²), ω_h = h dy/(yτ) = yh/P dy has
   Res_{y=r} ω_h = r·h(r)/P'(r) = h(r)/r   for each root r of τ,   plus the residue at 0 (fixed by Σ Res = 0 with ∞).
 So h ↦ (h(r)/r)_r is the coordinate in which K = Λ∘τ is a Frobenius-semilinear permutation (Cartier on log forms).
 Kill: is λ cyclic for D* alone? dim span{λ D^n} vs observables: 17/20, 12/16, 8/12, 19/24, 20/28 (A = {0,2,8},{0,4,6},{0,2,4},
 {0,2,10},{0,2,8,12}). No — D alone sees a proper subspace; the separation needs genuinely two-generator words. (Consistent with
 D being "residue-permutation", which cannot see the Λ-off-diagonal coupling to the 0/∞ part.)
§139.11 Block form of T0, T1 on W² and the two scalar readouts
 With L := Λ|_W (W → W, since Λ maps [−2, 2degA] into [−1, degA]) and K := Λ∘τ|_W (bijective, §139.8):
   T0 = [[L, 0], [L, K]],     T1 = [[K, L], [0, L]]     acting on columns (f, g),     J = swap.
 L is "Cartier on f dy/y": Λ(y^{−2}) = y^{−1}, Λ(y^{−1}) = 0, Λ(y) = 0, Λ(y²) = y, Λ(1) = 1, so L^n = π (projection
 f ↦ [y^0]f · 1) for n ≥ ⌈log2(2degA)⌉+1: L is unipotent-on-constants ⊕ nilpotent, while K is a residue permutation.
 Two scalar functionals generate everything: [y^0](L a) = a_0 and [y^0](K a) = [y^0](τ a) = Σ_i τ_i a_{−i} =: κ(a).
 The readout of any word is therefore a sum over paths in the 2×2 block matrix product of terms
   a_0 ∘ (K^{j1} L^{i1} K^{j2} …)   or   κ ∘ (…),
 i.e. a "two-letter K/L automaton" with readouts {a_0, κ}. The u·ū constraint pairs each K-step in one component with an
 L-step in the other (J swaps the diagonal roles of K and L). Next: show the {a_0, κ}-orbits under words in K, L separate W/⟨y⟩
 using: K bijective (residue permutation), L → π, and κ(y^k) = τ_{−k} with τ = A(y²) + y + y^{−2} having the isolated odd
 coefficient τ_1 = 1 (this is where τ' = 1 enters the separation).
§139.12 Dual index model: observability becomes a combinatorial spanning problem on indices
 Functionals on W: e_k := coefficient of y^k, k ∈ I := [−2, 2degA]; e_m := 0 for m ∉ I. Duals (Λ*e_k = e_{2k}):
   L*: e_k ↦ e_{2k},      K*: e_k ↦ Σ_i τ_i e_{2k−i} = Σ_j A_j e_{2k−2j} + e_{2k−1} + e_{2k+2}.
 Readout functionals of words on (f,0) = span of the orbit of e_0 under the monoid ⟨L*, K*⟩ (T1 acts as K on (f,0); T0 gives L
 into both comps). Invisible direction explained combinatorially: e_1 is produced only as the odd term e_{2k−1} with k = 1, so the
 orbit of e_0 never contains e_1 unless it already did — exactly Z.
 First steps: K*e_0 = e_0 + A_1e_{−2} + e_{−1} + e_2;  L*K*e_0 = e_0 + e_{−2} + e_4;  L* doubles indices, K* doubles and adds the
 τ-stencil {+2, −1, −2j: A_j = 1}. Target lemma (all members): orbit of e_0 spans {e_k : k ∈ I, k ≠ 1}. The stencil's isolated
 odd tap (−1, from τ_1 = 1) is the only source of odd indices; even indices come from doubling. This is a 2-adic carry argument:
 every k ∈ I∖{1} is reached by a doubling chain ending with one odd tap — to be proved by induction on |k| with A_0 = 1 as the
 diagonal pivot. Then lift to W² via J and the off-diagonal L-coupling.
§139.13 Observability on (f,0): reduction to odd (or y²+odd) kernel elements
 Ker := {f ∈ W : a_0(w f) = 0 for all words w in K, L}. Ker is K- and L-stable, contains y (Ky = y, Ly = 0). Want Ker = ⟨y⟩.
 (a) a_0∘L = a_0, so for f ∈ Ker, L^n f = a_0(f)·1 = 0: L is NILPOTENT on Ker; K is bijective on Ker (K-stable subspace of W).
 (b) If Ker ≠ ⟨y⟩, take g ∈ Ker∖⟨y⟩ with Lg ∈ ⟨y⟩ (last nonzero class of the nilpotent L on Ker/⟨y⟩). ker Λ = odd parts, and
     Λg = y ⟺ g = y² + odd. So there is g ∈ Ker∖⟨y⟩ with g ODD or g = y² + ODD.
 (c) K on odd h = Σ h_{2i+1}y^{2i+1}: τh has even part y·h (the even part of τ times odd h is odd), so
       K h = Λ(yh) = Σ_i h_{2i+1} y^{i+1}   (index map 2i+1 ↦ i+1, a "halving shift"),   a_0(Kh) = h_{−1}.
     So h ∈ Ker forces h_{−1} = 0, and Kh is again in Ker with exponents in [1, d]: degrees halve under K on odd elements.
 Remaining: iterate (c) together with the even part (K on even e: Λ(τe) = Λ(A(y²)e + y^{-2}e) = (A + y^{-1})·Λe) to show the
 halving forces every coefficient except h_1 to vanish (descent to exponent 1 = the y direction). The even-part formula
   K(even e) = (A(y) + y^{−1})·Λ(e)
 is the key clean identity: on even inputs K = multiplication by A(y)+y^{−1} after Λ. With (c), K is explicitly "halve, then
 multiply by A + y^{-1} on the even part / shift on the odd part" — a triangular form in which the descent is now mechanical.
§139.14 Descent: structure of the observability proof on (f,0) and first coefficient kills
 Exact formula (all members): K f = (A(y) + y^{−1})·Λ(f) + Λ(y f).
 Plan (finite-dim linear algebra, complete modulo (i),(ii)): on Ker, L is nilpotent and L(y) = 0. If
   (i)  odd h ∈ Ker ⇒ h ∈ ⟨y⟩,   and   (ii) no element y² + (odd) lies in Ker,
 then L: Ker/⟨y⟩ → Ker/⟨y⟩ is injective (its kernel would be odd elements or y²+odd mod y) and nilpotent, so Ker = ⟨y⟩. ∎(mod i,ii)
 Progress on (i): h = Σ_{i≥−1} h_{2i+1} y^{2i+1} ∈ Ker.
   a_0(Kh) = h_{−1} ⇒ h_{−1} = 0;  p := Kh = Σ_{i≥0} h_{2i+1} y^{i+1} ∈ Ker, exponents in [1, d].
   For q ∈ W with exponents ≥ 1:  a_0(Kq) = Σ_j A_j (Λq)_{−j} + (Λq)_1 + q_{−1} = q_2   (first sum vanishes: Λq has exps ≥ 1).
   Apply to q = L^k p: (L^k p)_m = p_{2^k m}, so a_0(K L^k p) = p_{2^{k+1}} = h_{2^{k+2} − 1}.
   ⇒ h_{2^j − 1} = 0 for all j ≥ 2 (and h_{−1} = 0).  Odd exponents NOT of the form 2^j − 1 (5, 9, 11, …) need longer words:
   next use a_0(K q) on q = K L^k p (exponents can drop to ≤ 0 via the y^{−1}Λ term) — the index map is 2-adic, and the general
   kill should follow by induction on the binary length of the exponent.
§139.15 Positive-exponent sector S is K- and L-stable inside Ker; relations
 S := {q ∈ Ker : q has only exponents ≥ 1}. Claim: KS ⊆ S, LS ⊆ S.
   L: Λ of exps ≥ 1 has exps ≥ 1. K: Kq = (A + y^{−1})Λq + Λ(yq) has exps ≥ 0 and constant term (Λq)_1 = q_2; and q_2 = a_0(Kq) = 0
   because Kq ∈ Ker. So Kq has exps ≥ 1. ∎
 Hence every q ∈ S satisfies the linear relations ρ(q) := q_2 = 0 on all of its K/L-images:
   (Lq)_2 = q_4 ⇒ q_{2^k} = 0 (k ≥ 1);
   (Kq)_2 = Σ_j A_j q_{4−2j} + q_6 + q_3 = q_6 + q_3   (A-terms hit q_4, q_2, q_0 = 0)  ⇒  q_3 = q_6;
   (K L q)_2: L q has (Lq)_m = q_{2m} ⇒ q_{12} = q_6 … so q_3 = q_6 = q_{12} = … = q_{3·2^k} → 0 (top exponent bound 2d) ⇒ q_3 = 0.
 Same chain for any odd m: (Kq)_{2}-type relations at higher depth give q_m = q_{2m} + (A-taps at lower even indices, already 0),
 and doubling to the top of the window kills it. Pattern: the even taps of K only reach indices already shown zero; the odd tap
 relates q_m to q_{2m}; doubling exits the window. This is the 2-adic induction — writing it cleanly is next (induct on m upward over
 odd m, using that all even indices reduce by halving to odd ones).
 Applied to p = Kh from §139.14 (p ∈ S): p_m = h_{2m−1} = 0 for all m ≥ 2 once the induction is written ⇒ (i).
§139.16 LEMMA (proved, all members): the K/L-monoid readouts a_0∘w on W have common kernel exactly ⟨y⟩
 Setting: W = span{y^{−2..2d}}, d = deg A, L = Λ, K f = (A + y^{−1})Λf + Λ(yf); Ker := {f : a_0(wf) = 0 ∀ words w in K, L}.
 Step 1 (S ⊆ ⟨y⟩). S = Ker ∩ {exps ≥ 1} is K, L-stable (§139.15). Let M = {n : q_n = 0 ∀ q ∈ S}; indices ∉ [1, 2d] are in M.
   Coefficient identities (q ∈ S):  (Lq)_n = q_{2n};   (Kq)_n = Σ_j A_j q_{2n−2j} + q_{2n+2} + q_{2n−1}.
   So n ∈ M ⇒ 2n ∈ M, and n ∈ M ⇒ [q_{2n−1} = q_{2n+2} + Σ_j A_j q_{2n−2j}] on S.
   2 ∈ M (q_2 = a_0(Kq)). 3 ∈ M: q_3 = q_6 + A_0q_4 + A_1q_2 + A_2q_0 = q_6 = (Lq)_3, so q_3(q) = q_3(Lq) = … = q_{3·2^k} = 0.
   Upward induction on k ≥ 4 assuming [2, k−1] ⊆ M: k even ⇒ k = 2(k/2), k/2 ∈ M. k odd ≥ 5: n = (k+1)/2 ∈ M, and the right side
   involves q_{k+3} = q_{2(n+1)} with n+1 ≤ k−1 (k ≥ 5), q_{k+1} = q_{2n}, and q_{k+1−2j} (j ≥ 1) ≤ k−1 — all in M. So k ∈ M.
   Hence [2, 2d] ⊆ M: S ⊆ ⟨y⟩.
 Step 2 (odd elements). Odd h ∈ Ker: h_{−1} = a_0(Kh) = 0, and Kh = Σ_{i≥0} h_{2i+1}y^{i+1} ∈ S ⊆ ⟨y⟩ ⇒ h_{2m−1} = 0 for m ≥ 2 ⇒ h ∈ ⟨y⟩.
 Step 3 (no y² + odd). If g = y² + o ∈ Ker (o odd): K(y²) = yA + 1, K(o) = Σ_{i≥−1} o_{2i+1}y^{i+1}; a_0(Kg) = 0 ⇒ o_{−1} = 1, then
   Kg = yA + Σ_{i≥0} o_{2i+1}y^{i+1} ∈ S ⊆ ⟨y⟩ ⇒ o_{2m−1} = A_{m−1} (m ≥ 2). So g ≡ y² + y^{−1} + yA(y²) = yτ mod ⟨y⟩.
   But yτ has the term y^{2d+1} (A_d = 1) ∉ W — contradiction. [The would-be invisible vector is yτ, killed by the window.]
 Step 4. L^n f = a_0(f)·1 = 0 on Ker for large n (Λ^n kills W except constants), so L is nilpotent on Ker/⟨y⟩; by Steps 2–3 its
   kernel there is 0 (Lx ∈ ⟨y⟩ ⇒ x odd or y² + odd). Injective + nilpotent ⇒ Ker = ⟨y⟩. ∎
 CAVEAT (lift to the actual system): the true readouts on (f,0) are not exactly a_0∘w(K,L) — T0(f,0) = (Lf, Lf) feeds the second
 component, and T1's first row is K(first) + L(second). The lemma is the single-component core; next: show the true readout space on
 W² contains the K/L-monoid readouts on each component (via T0-prefixes, which act as L on both components and are J-symmetric).
§139.17 Lift to W²: structure of the true invisible space N (partial)
 N := {v ∈ W² : [y^0](first comp of P_w v) = 0 ∀ words w}; T0, T1-stable, Z ⊆ N. Goal N = Z.
 Words: T0^n = [[L^n, 0], [Σ_{i=0}^{n−1} K^i L^{n−i}, K^n]],  T1^n = J T0^n J. L^m = a_0(·)·1 for m ≥ m0 := ⌈log2 2d⌉+1.
 (a) For v = (f, g) ∈ N, a_0(f) = 0, so T0^n v = (0, g_n) for n ≥ m0 with g_n = K^{n−m0}( K^{m0}g + Σ_{k=1}^{m0} K^{m0−k}L^k f ).
 (b) N' := {h : (0, h) ∈ N} is K-stable (T0(0,h) = (0,Kh)), and T1(0,h) = (Lh, Lh) ∈ N gives a_0(h) = 0 on N'.
 (c) IF N' = ⟨y⟩, then since K is bijective and K⟨y⟩ = ⟨y⟩, (a) gives   g ≡ Σ_{k=1}^{m0} K^{−k}L^k f  (mod y),   and by J-symmetry
     (T1^n) the mirror f ≡ Σ_k K^{−k}L^k g (mod y) holds only for the second-comp readout — NOT available (readout is first comp).
 Sub-lemmas now needed: (S1) N' = ⟨y⟩ — the K/L lemma §139.16 applies once N' is shown L-stable mod the Λ-coupling;
 (S2) a v with g ≡ Σ K^{−k}L^k f is invisible only if f ∈ ⟨y⟩ — use T1-words whose first row K(first)+L(second) then reduces to
 a K/L-monoid word on f alone (substituting g), and apply §139.16. Both are finite manipulations of the explicit block form.
§139.18 (S1) attempt: K realized on N', L only through the operator Φ
 For h ∈ N': T0(0,h) = (0, Kh) ⇒ K N' ⊆ N' (K bijective on N'). T1(0,h) = (Lh, Lh), then T0^n with n ≥ m0 kills the first comp
 (L^m h = a_0(h)·1 = 0) and, after cancelling the invertible K^{n+1−m0}, gives
     Φ(h) := Σ_{j=1}^{m0−1} K^{m0−j} L^j h ∈ N'.
 So N' is stable under K and Φ, not visibly under L. §139.16's descent used L-nilpotency + the odd/y²+odd kernel description; with
 Φ = K^{m0−1}L + (terms with L^{≥2}) the leading term is K^{m0−1}L, so on the L-height filtration (h ↦ smallest r with L^r h = 0)
 Φ acts as K^{m0−1}L modulo LOWER... but K does not preserve L-height, so this filtration argument does not close directly.
 Status: (S1) open. Candidate fix: replace the L-height filtration by the Laurent-degree filtration used in §139.16 Step 1 (the M-index
 induction), where K's action on coefficients is explicit; Φ's coefficient identities are computable from (Lq)_n = q_{2n},
 (Kq)_n = Σ_j A_j q_{2n−2j} + q_{2n+2} + q_{2n−1}.
§139.19 A two-parameter word family already separates W²/Z
 Exact F2 ranks of readout families (a, b < 12; "T0^b first, then T1^a" = functional λ∘T1^a∘T0^b):
   member      T1^a T0^b   T0^b-then... (reverse)   T1^a alone   T0^b T1^a T0^c
   {0,2,8}       20/20          10/20                10/20          20/20
   {0,2,8,12}    28/28          12/28                12/28          28/28
 So observability (N = Z) is equivalent to: the doubly-indexed functionals v ↦ [y^0] first comp of T1^a T0^b v (T0 applied first)
 separate W²/Z. Words T1^a alone see exactly HALF (10/20, 12/28 … = dim W − 1 for {0,2,8}: 11−1; for {0,2,8,12}: 15−3? — record only).
 This replaces the S1/S2 detour: prove separation for the explicit family
   R_{a,b}(f,g) = a_0( K^a L^b f ) + Σ_{i<a} a_0( K^i L^{a−i} G_b ),   G_b = K^b g + Σ_{i<b} K^i L^{b−i} f,
 using §139.16 (K/L lemma) on each component: b ≥ m0 makes L^b f = a_0(f)·1, isolating the g-part through G_b.
§139.20 Exact splitting of the observability problem along T0^∞
 For b ≥ m0: T0^b(f,g) = (a_0(f)·1, K^{b−m0}Γ),  Γ := K^{m0}g + Σ_{j=1}^{m0−1}K^{m0−j}L^j f.
 Im T0^∞ = {(c·1, h)} (dim W + 1: 12, 16 on {0,2,8}, {0,2,8,12} ✓ computed);
 ker T0^∞ = {(f, Σ_{j=1}^{m0−1} K^{−j}L^j f) : a_0(f) = 0} (dim W − 1).
 Hence N = Z ⟸ (A) + (B):
  (A) the large-b readouts λ∘T1^a∘T0^b separate Im T0^∞ modulo (0, y).   Computed: rank 11 of 12, 15 of 16 — exactly (A). ✓ numerically.
      In closed form (A) is: h ↦ a_0(Σ_{i<a} K^i L^{a−i} K^c h) (all a, c) plus c ↦ c separate W mod ⟨y⟩ — a pure K/L statement
      on ONE component, the §139.16 setting restricted to words of the form (Σ_{i<a}K^iL^{a−i})K^c.
  (B) the readouts with b < m0 separate ker T0^∞ modulo (y, 0), where the state is determined by f alone (g = Σ K^{−j}L^j f).
 Both are now single-component statements about explicit K/L expressions; (A) is the closest to §139.16 and is next.
§139.21 (A) in progress: recursion for the readout operators and first relations
 X_a := Σ_{i<a} K^i L^{a−i} (first comp of T1^a(0,·)) satisfies X_1 = L, X_{a+1} = K X_a + L^{a+1}.
 H := {h ∈ W : a_0(X_a K^c h) = 0 ∀ a ≥ 1, c ≥ 0}; (A) ⟺ H = ⟨y⟩. H is K-stable.
 From X_1: a_0(K^c h) = 0 ∀c. From the recursion: a_0(K X_a x) = 0 for x ∈ H (the L^{a+1} term gives a_0(x) = 0).
 Positive sector S_H = H ∩ {exps ≥ 1} is K-stable (constant term of Kq is q_2 = a_0(Kq) = 0). Relations on S_H:
   a_0(Kq) = q_2 = 0;   a_0(KLq) = (Lq)_2 = q_4 = 0;   (Kq)_2 = 0 ⇒ q_3 = q_6;
   a_0(K X_2 q) = a_0(K²Lq) + a_0(KL²q) = [x_8 + A_1x_4 + x_12 + x_6] + x_8 ⇒ q_6 = q_12.
 So q_3 = q_6 = q_12; each larger a contributes one more L-power. Unlike §139.16, L is not a free operator on H, so the doubling
 chain q_m = q_{2m} = q_{4m} = … must come from the a-recursion, one step per a. Conjecture (A'): a_0(K X_a ·) ≡ Σ over the
 binary expansions …, i.e. the X_a-relations generate the same index constraints as the free K/L monoid. Proving (A') completes (A).
§139.22 (A) saturation profile: K-cyclic part does most, X_a fills a small deficiency
 Rank of {λ T1^a T0^c : a ≤ amax, c large} on Im T0^∞ (target = dim W; full means separation mod (0,y)):
   {0,2,8} (target 11):    a≤1: 10, a≤2: 11.
   {0,2,10} (target 13):   a≤1: 11, a≤2: 12, a≤4: 13.
   {0,2,8,12} (target 15): a≤1: 11, a≤2: 12, …, a≤5: 15.
 So span{a_0∘K^c} (+ the constant) has deficiency 1, 2, 4 = number of K*-cyclic components a_0 misses; each extra a adds ≤ 1.
 Structural reading: K on W ≅ Cartier on log forms = Frobenius-permutation of residues at roots of τ, orbits = irreducible
 factors of τ·y² over F2. a_0 = residue at y = 0 pairing; its K*-cyclic span sees the orbits a_0 "touches"; the X_a (which carry
 L = Cartier on f·dy/y, a DIFFERENT pole set {0, ∞}) couple in the remaining factors one at a time.
 Conjecture: deficiency = (#irreducible factors of y²τ over F2) − 1 (or similar), and each a ≤ deficiency+1 adds exactly one.
 Next: factor y²τ for these members and compare with deficiencies 1, 2, 4.
§139.23 Deficiency = number of irreducible factors of y²τ over F2 (3/3 members)
 y²τ = y²A(y²) + y³ + 1 factors over F2:
   {0,2,8}: one factor (deg 10)                    → deficiency 1 ✓
   {0,2,10}: degs 2, 10 (two factors)              → deficiency 2 ✓
   {0,2,8,12}: degs 1, 2, 4, 7 (four factors)      → deficiency 4 ✓
 Interpretation: K = Frobenius-permutation of log residues; W = ⊕_{factors F} (residues on roots of F) ⊕ (0/∞ part). The K*-cyclic
 span of a_0 loses exactly one dimension per Frobenius orbit (per irreducible factor) — the "trace" direction of each orbit block
 — and each X_a (a ≥ 2) restores one, through L = Cartier on f·dy/y which mixes the orbit blocks via the 0/∞ residues.
 Precise conjecture (A''): span{a_0∘K^c} = annihilator of the r-dim space spanned by one K-eigen(-trace) vector per factor (r = #factors),
 and a_0∘K∘X_a, a = 2..r+1 (suitably ordered), hit these r vectors triangularly. Proving (A'') proves (A) for every member, with the
 factorization of y²τ as the only member-dependent input.
§139.24 PROPOSITION: the K-cyclic readouts miss at least r = #irreducible factors of P := y²τ (all members)
 K on W ≅ Cartier on log forms ω_h = h dy/(yτ) with poles {0, ∞} ∪ roots(P) (P(0) = 1, P' = y², P squarefree).
 K-fixed vectors: log forms with F2 residues constant on Frobenius orbits ⇒ dim Fix(K) = (#orbits) − 1 = (r + 2) − 1 = r + 1
 (orbits: roots of each irreducible F | P, plus {0}, {∞}; minus one for the residue theorem). Explicit basis:
   ω = dlog F  ⇒ h_F = yτ·F'/F = (P/F)·F'/y      (one per factor F),      ω = dy/y ⇒ h = τ.
 a_0 on Fix(K): a_0(τ) = A_0 = 1;  a_0(h_F) = [y^1]((P/F)F') = G_0F'_1 + G_1F'_0 = G_1F_1 with G = P/F; since P_1 = 0 and
 F_0 = G_0 = 1, G_1 = F_1, so a_0(h_F) = F_1 (the linear coefficient of F).
 Every a_0∘K^c restricts to a_0 on Fix(K), so the common kernel of {a_0∘K^c} contains Fix(K) ∩ ker a_0, of dimension (r+1) − 1 = r.
 Hence deficiency ≥ r. ∎  Observed deficiency = r exactly on 3/3 members (§139.23).
 Explicit invisible-to-K-cyclic vectors: h_F + F_1·τ for each factor F (they span Fix ∩ ker a_0).
 Remaining for (A): (1) equality (the non-fixed, Jordan part of K on each orbit block is seen by a_0∘K^c — a normal-basis-type
 statement for the a_0 functional); (2) the X_a readouts (a ≥ 2) separate the r vectors h_F + F_1τ — compute a_0(K X_a (h_F + F_1τ))
 explicitly: L = Λ acts on h_F = (P/F)F'/y concretely.
§139.25 The invisible fixed vectors sum to y; the X_a readouts separate them mod y (3/3 members, standalone check)
 Identity (all members): Σ_F v_F = Σ_F (h_F + F_1τ) = h(dlog P) + P_1·τ = y·τ·P'/P = y·τ·y²/(y²τ) = y   (P' = y², P_1 = 0).
 So the r-dim space Fix(K) ∩ ker a_0 contains Z's direction y, and (A) needs the X_a readouts to have rank r − 1 on {v_F}.
 Standalone exact check (fixA.py: own Laurent arithmetic, no harness): v_F are K-fixed with a_0 = 0 ✓; rank of {a_0(X_a v_F)}:
   {0,2,8}: r = 1, need 0 → 0 ✓.   {0,2,10}: r = 2, need 1 → 1 at a ≤ 2 ✓.   {0,2,8,12}: r = 4, need 3 → 3 at a ≤ 5 ✓.
 This matches the harness saturation profile (§139.22) exactly, so on these members (A) = [deficiency of K-cyclic part is exactly
 r] + [X_a separate the v_F mod y]. Closed form for the first new readout on K-fixed v with a_0(v) = 0:
   a_0(K X_1 … ) → ψ_2(v) = a_0(KLv) = v_4 + v_{−2}   (from a_0(Kx) = Σ_j A_j x_{−2j} + x_2 + x_{−1}),
 and for v_F: (v_F)_{−2} = F_1, (v_F)_4 = [y^5]((P/F)F') + F_1A_2. General ψ_a on v_F is a finite Laurent computation in F, P/F.
 Remaining for (A): (1) exactness of the K-cyclic deficiency (normal-basis statement); (2) the X_a-separation of {v_F} mod y in
 general — a statement about the coefficients of (P/F)F' for the irreducible factors F of P.
§139.26 Tool for (A)(1): cyclic-module (normal-basis) formula for the K-cyclic readout span
 Over F2, K on W decomposes by Frobenius orbits: W ≅ T ⊕ ⊕_{F | P irreducible} L_F, with L_F ≅ F_{2^{n_F}} (n_F = deg F), K acting as
 inverse Frobenius σ; T = the 1-dim {0,∞} block (K = id). Normal basis theorem: L_F ≅ F2[x]/(x^{n_F} − 1) as F2[σ]-module, same for L_F*.
 For a functional ℓ = (ℓ_T, ℓ_F)_F: dim span{ℓ∘K^c} = deg lcm( ann(ℓ_T), ann(ℓ_F) : F ), with
   ann(ℓ_F) = (x^{n_F} − 1)/gcd(ℓ_F(x), x^{n_F} − 1)  (ℓ_F written in the dual normal basis), ann(ℓ_T) = x − 1 (ℓ_T = a_0(τ) = 1 ≠ 0).
 So the K-cyclic deficiency = dim W − deg lcm(...) is a pure finite-field quantity: it depends on (i) the gcds of the block degrees
 n_F (shared cyclotomic factors x^m − 1 of x^{n_F} − 1 collapse in the lcm), and (ii) whether each ℓ_F = a_0|_{L_F} is a
 normal-basis functional. The fixed-vector bound of §139.24 is the (x − 1)-collapse alone.
 CAUTION: the §139.22 numbers were measured on Im T0^∞ = {(c,h)} (dim W + 1, target dim W), not on W; the a = 1 family there is
 a_0 composed with X_1 = L, which also reads c. Before claiming "deficiency = r exactly", recompute the K-cyclic span on W alone
 and compare with this lcm formula; with block degrees {2, 10} (member {0,2,10}) the lcm already predicts extra collapse from the
 shared factor (x+1)² unless the ℓ_F fail to be normal in a compensating way. Next: compute ℓ_F per block and check the formula.
§139.27 Corrected count on W alone: K-cyclic deficiency = r + 1 (3/3 factored members), consistent with the lcm formula
 Standalone (cyc2.py), K-cyclic span of a_0 on W (no constant channel):
   {0,2,8}: dim 11, span 9, deficiency 2 (r = 1)   {0,2,10}: 13, 10, 3 (r = 2)   {0,2,8,12}: 15, 10, 5 (r = 4)
   {0,4,6}: 9, 6, 3   {0,2,4}: 7, 4, 3   {0,2,6}: 9, 7, 2   (r not yet computed for these three).
 So §139.23's "deficiency = r" was the Im T0^∞ count (which has the extra constant channel c); on W itself it is r + 1.
 lcm-formula check: {0,2,8}: one block n = 10 with ℓ_F(1) = F_1 = 0 ⇒ gcd ⊇ (x+1), ann = (x^10−1)/(x+1) still ∋ (x+1)
   (since (x+1)² | x^10 − 1) ⇒ lcm with T's (x+1) has degree 9 ⇒ deficiency 2 ✓.
   {0,2,10}: blocks n = 2, 10, ℓ normal on both ⇒ lcm((x+1)², (x+1)²Φ5², x+1) has degree 10 ⇒ deficiency 3 ✓.
 Mechanism of the "+1": every n_F here is even, so x^{n_F} − 1 = (x^{n_F/2} − 1)² has (x+1)² — the Jordan block of K at eigenvalue 1
 has size 2, and the cyclic span of a_0 cannot separate the generalized-eigenvector direction from T. In odd-degree-only cases the
 count should drop to r. The constant channel c (from T0^∞) supplies exactly this one missing direction (§139.22 profile).
 Restated (A): the r+1 directions missed on W are {v_F} (spanning y) plus one generalized-1-eigenvector direction; the X_a family
 together with c must separate them mod y.
§139.28 KILL: K-cyclic deficiency is member-specific number theory; the T1^aT0^b family is not universal. (P1) survives.
 Sweep over A = {0, 2m1, 2m2, 2d}, d ≤ 7 (fac2.py): K-cyclic deficiency of a_0 on W vs r = #factors of y²τ ranges over
 r, r+1, r+2, …, up to r + 6 (e.g. {0,2,8,14}: factors (1,15), r = 2, deficiency 8). The r+1 of §139.27 was coincidence.
 So any proof that leans on the K-cyclic span (normal-basis per factor, lcm collapse) is member-dependent — abandon as a uniform route.
 Second kill: the two-parameter family λ∘T1^a∘T0^b (§139.19) is NOT universal: {0,2,8,14}: 30/32 even with a, b < 40;
 {0,4,10,14}: 31/32, {0,4,6,12}: 27/28 at a, b < 12. So (A)/(B) as stated (via this family) are false in general.
 BUT on {0,2,8,14} the all-word observable dim is still 32 = dim E − 2 and the u·ū pump words with |u| ≤ 5 span all 32.
 So (P1) holds there too — 7 members now — and it is STRONGER than what the simple families give: the mixing of T0, T1 inside u·ū
 is essential. The single-component K/L lemma (§139.16, proved) remains valid; the decomposition along T0^∞ (§139.20) does not lead
 to a uniform proof. Next route: prove (P1) directly with the full K/L monoid on both components (the §139.16 descent applied to
 the 2×2 block system), not via restricted word families.
§139.29 Full 2×2 descent attempt in (s, f) coordinates — reaches the same core obstacle
 With s = f + g:  T0: (s, f) ↦ (K(s + f), L f),   T1: (s, f) ↦ (K f, K f + L(s + f)),   readout a_0(f).  Z = span{(y,0), (y,y)}.
 N_s := {s : (s,0) ∈ N}, N_f := {f : (0,f) ∈ N}. Facts: K N_s ⊆ N_s (T0), L N_s ⊆ N_f (T1), K N_f ⊆ N_f (T0(0,f) + T1(0,f) = (0, Kf)),
 a_0 = 0 on N_s, N_f; and T0^m v ∈ (N_s, 0) for m ≥ m0 (the f-component L^m f dies), with
   T0^m(0, h) = (Ψ_m h, 0),  Ψ_m = Σ_{j<m0} K^{m−j} L^j.
 So N_s is stable under K and under the MIXED operator s ↦ Ψ_m(L s) = Σ_j K^{m−j} L^{j+1} s, but not visibly under pure L.
 This is exactly the obstruction of §139.18 (Φ) in different coordinates: the system realizes K freely but L only inside fixed
 K-weighted sums. The §139.16 descent needs pure L (for the doubling chain q_m = q_{2m}). Core open lemma, now stated cleanly:
   (Core) A subspace V ⊆ W with K V ⊆ V, a_0|_V = 0, and Σ_{j≥1} K^{c−j} L^j V ⊆ V (for the relevant c) satisfies V ⊆ ⟨y⟩.
 Since K is invertible on V of finite order, one may replace K^{c−j} by K^{−j} (absorbing K^c), so the hypothesis is
   Θ V ⊆ V with Θ := Σ_{j≥1} K^{−j} L^j = (1 − K^{−1}L)^{−1} − 1 (formal, L nilpotent on a_0-kernel).
 Then (1 + Θ) = (1 − K^{−1}L)^{−1} preserves V, hence so does its inverse 1 − K^{−1}L, hence K^{−1}L V ⊆ V, hence L V ⊆ V (K V = V).
 ⇒ V is K- and L-stable with a_0 = 0 ⇒ V ⊆ ⟨y⟩ by §139.16.  [Needs: L nilpotent on V (true: L^n = a_0(·)·1 = 0 on V) and the
 K-reweighting step K^{c−j} → K^{−j}, i.e. that the m-dependence can be factored as K^c·Θ — check the exponents.]
§139.29a CORRECTION: the resolvent trick in §139.29 is invalid as written
 Σ_{j≥1} K^{−j} L^j ≠ Σ_{j≥1} (K^{−1}L)^j because K and L do not commute (K = (A + y^{−1})Λ + Λ∘y, L = Λ). So
 Θ ≠ (1 − K^{−1}L)^{−1} − 1 and the deduction "L V ⊆ V" does not follow. (Core) stays open. What does hold: Ψ_m = K^m Σ_{j<m0} K^{−j} L^j,
 so V is stable under Θ' := Σ_{1≤j<m0} K^{−j} L^j (the K^m factor is harmless since K V = V). Need a different way to extract pure L
 from Θ' — e.g. use that L^j kills V for j ≥ height, and induct on the L-height filtration of V with Θ' acting as K^{−1}L + (higher L).
§139.30 In (s,f) coordinates the target is N_f = 0, N_s = ⟨y⟩; proved: N_f = 0 ⇒ N_s = ⟨y⟩
 Z in (s,f) = span{(y,0), (y,y)}, so the expected structure is N_f = {f : (0,f) ∈ N} = 0 and N_s = {s : (s,0) ∈ N} = ⟨y⟩.
 Lemma: if N_f = 0 then N_s = ⟨y⟩.
   T1(s,0) = (0, Ls) ∈ N ⇒ Ls ∈ N_f = 0 ⇒ N_s ⊆ ker Λ = odd elements. N_s is K-stable with a_0 = 0. On odd h, K is the halving shift
   y^{2i+1} ↦ y^{i+1} (§139.13(c)), injective on exponents. Kh ∈ N_s must again be odd, so every coefficient landing on an even
   exponent vanishes; y^{−1} ↦ y^0 is excluded by a_0 = 0. Following each odd exponent e > 1 along e ↦ (e+1)/2 (strictly decreasing
   for e > 1) it reaches an even exponent after finitely many steps, forcing h_e = 0; e = 1 is fixed (y ↦ y). Hence N_s ⊆ ⟨y⟩. ∎
 Remaining single target: N_f = 0, i.e. no nonzero f with (f, f) [in (f,g) coordinates] invisible. Known: N_f is K-stable, a_0 = 0
 on it, and T0(0,f) = (Kf, Lf), T1(0,f) = (Kf, Kf + Lf) lie in N. (These are states (f,g) = (Kf+Lf, Lf)-type; their T0^m images land
 in N_s.) Next: combine the T0^m-collapse into N_s with N_s ⊆ odd∩⟨stuff⟩ to force f = 0 — a joint induction on L-height.
§139.31 N_f = 0 attempt — stuck on the same core; exact bookkeeping recorded
 In (s,f): T0^m(s,f) = (K^m s + Σ_{j<m0} K^{m−j}L^j f, 0) for m ≥ m0 (f-component dies). So T0^∞ maps N into N_s, with
   N ∩ ker T0^∞ = N ∩ {(R f, f)},  R := Σ_{j<m0} K^{−j}L^j   (contains (y,y): R y = y).
 Available closure: K N_s ⊆ N_s, L N_s ⊆ N_f, K N_f ⊆ N_f, R-type mixed sums map N_f into N_s. Each route to N_f = 0 needs L acting
 alone on N_f (or on N_s), which the dynamics only provide inside the non-commuting sum R. J-stability of N would help but does not
 hold a priori (second-component readouts are not readouts).
 Diagnosis: the single missing ingredient for observability of the whole family is "extract pure L from R = Σ K^{−j}L^j on a
 K-stable, a_0-null subspace". All other pieces are proved (§139.8, .9, .16, .30). Candidate idea for next round: use the
 Cartier/log-differential model of K (§139.8) together with the f·dy/y model of L to compute K^{−j}L^j explicitly on residues —
 K^{−1} is Frobenius on residues, so K^{−j}L^j may collapse to a residue-wise formula in which R is visibly triangular.
§139.32 CORRECTION to §139.30/.31: N_f = ⟨y⟩, not 0
 Z in (f,g) = span{(y,0),(0,y)}. Map (f,g) ↦ (s,f) = (f+g, f): (y,0) ↦ (y,y), (0,y) ↦ (y,0), and (y,y)+(y,0) = (0,y).
 So Z in (s,f) = span{(y,0),(0,y)} and the expected structure is N_s = ⟨y⟩ AND N_f = ⟨y⟩. §139.30's target "N_f = 0" was wrong,
 and its lemma's hypothesis can never hold. Repaired lemma: if N_f = ⟨y⟩ then N_s = ⟨y⟩.
   L N_s ⊆ N_f = ⟨y⟩, so each s ∈ N_s is odd or y² + odd (Λs = y). Odd part: the halving-shift chain argument of §139.30 applies to
   N_s ∩ odd. For s = y² + o: exactly §139.16 Step 3 — K-stability and a_0 = 0 force s ≡ yτ mod ⟨y⟩, and yτ ∉ W (term y^{2d+1}).
   Then L is nilpotent on N_s/⟨y⟩ with trivial kernel ⇒ N_s = ⟨y⟩. ∎ (repaired)
 Remaining target: N_f = ⟨y⟩. Same obstruction as §139.31 (only the mixed sum R reaches L).
§139.33 Sufficient condition for N_f = ⟨y⟩: diagonal splitting N_f ⊆ N_s
 If N_f ⊆ N_s (in (f,g) terms: (f,f) invisible ⇒ (0,f) invisible), then L N_f ⊆ L N_s ⊆ N_f, so N_f is K- and L-stable with a_0 = 0,
 hence N_f ⊆ ⟨y⟩ by §139.16; then N_s = ⟨y⟩ by §139.32 and N = Z. Observability for the whole family ⟸ diagonal splitting.
 Note the J-mirror structure: on (0,f) [f,g-coords], T0 ↦ (0,Kf), T1 ↦ (Lf,Lf); on (f,0), T1 ↦ (Kf,0), T0 ↦ (Lf,Lf) — the two
 axes are swapped by J, which exchanges T0 ↔ T1 but NOT the readout (first component). Diagonal splitting is therefore the precise
 place where the readout's asymmetry must be overcome. Not yet proved.
§139.34 Diagonal splitting as a 3-state path automaton
 Pieces: X(h) = (h,0), Y(h) = (0,h), Δ(h) = (h,h) [(f,g) coords]. Exact transitions (K, L on W):
   T0: X(h) → Δ(Lh);  Y(h) → Y(Kh);  Δ(h) → Δ(Lh) + Y(Kh)
   T1: X(h) → X(Kh);  Y(h) → Δ(Lh);  Δ(h) → Δ(Lh) + X(Kh)
   readout ρ: X(h), Δ(h) ↦ a_0(h);  Y(h) ↦ 0.
 The swap σ: T0 ↔ T1, X ↔ Y, Δ fixed, is an automorphism of the transition graph but sends ρ to ρ' (reads Y, Δ).
 Every readout of a word w on X(f) is Σ over σ-labelled paths of a_0(path word in K, L applied to f).
 Diagonal splitting ⟺: if for all w, X_w(f) + Y_w(f) = 0 then X_w(f) = 0 ∀w, where X_w, Y_w = ρ-readouts from X(f), Y(f).
 By σ: Y_w(f) = ρ'-readout from X(f) under w̄. So the hypothesis is ρ_w(X f) = ρ'_{w̄}(X f) for all w — a self-duality between the
 two readouts along mirrored words; the claim is that self-duality forces both to vanish. Paths that stay at X (all-T1 words) give
 a_0(K^a f) for ρ and 0 for ρ' (X not read by ρ'): so hypothesis on w = 1^a ⇒ a_0(K^a f) = ρ'_{0^a}(Xf) = [path X→Δ via T0 …].
 Next: exploit the all-T1 / all-T0 extremes to force a_0(K^a f) = 0, then single-T0-insertion words to force a_0(K^a L K^b f) = 0,
 etc. — an induction on the number of T0 letters, which is the number of L's on the main path. Not yet proved.
§139.35 THEOREM (diagonal splitting, all members): readouts of X(h) and Y(h) lie in the span of readouts of Δ(h)
 Notation: for a word w (letters applied left to right, first letter first), X_w(h), Y_w(h), Δ_w(h) := readout ρ of P_w applied to
 X(h) = (h,0), Y(h) = (0,h), Δ(h) = (h,h). Linear in h; Δ_w = X_w + Y_w since Δ(h) = X(h) + Y(h).
 From the transition table (§139.34), for every word u:
   (1) Y_{T0 u}(h) = Y_u(Kh)                      [T0 Y(h) = Y(Kh)]
   (2) Y_{T1 u}(h) = Δ_u(Lh)                      [T1 Y(h) = Δ(Lh)]
   (3) Δ_{T0 u}(h) = Δ_u(Lh) + Y_u(Kh) = Y_{T1u}(h) + Y_{T0u}(h)
   (4) Δ_{T0 u}(h) + Δ_{T1 u}(h) = Y_u(Kh) + X_u(Kh) = Δ_u(Kh)      [T1 Δ(h) = Δ(Lh) + X(Kh)]
 Claim: Y_w ∈ span{Δ_v : |v| ≤ |w|} for every w. Induction on |w|. Y_∅ = 0. If Y_u = Σ c_v Δ_v (|v| ≤ |u|), then by (1),(4)
   Y_{T0u} = Y_u∘K = Σ c_v Δ_v∘K = Σ c_v (Δ_{T0v} + Δ_{T1v})      (lengths ≤ |u| + 1),
 and by (3) Y_{T1u} = Δ_{T0u} + Y_{T0u}. ∎  Hence X_w = Δ_w + Y_w is in the same span.
 Consequence: Δ(f) invisible ⇒ X(f) and Y(f) invisible ("diagonal splitting"). Verified numerically depth-by-depth (dsplit.py:
 rank Δ = rank Δ+X at every depth on {0,2,8}, {0,2,8,14}).
 Corollaries (with §139.16, §139.32, §139.33):
   N_Δ := {f : Δ(f) ∈ N} is K-stable (by (4)-type identity D Δ(f) = Δ(Kf)), a_0-null, and L-stable: f ∈ N_Δ ⇒ Y(f) ∈ N ⇒ T1 Y(f) = Δ(Lf) ∈ N.
   So N_Δ ⊆ ⟨y⟩ (§139.16), i.e. N_Δ = ⟨y⟩; and N_Y := {s : Y(s) ∈ N} ⊇ … = ⟨y⟩ by §139.32. Likewise N_X = ⟨y⟩.
 Remaining for N = Z: a general invisible v = X(a) + Y(b) with neither piece separately invisible. From T0^m v ∈ Y(N_Y) = Y(⟨y⟩)
 (§139.31) one gets b ≡ R'a (mod y), R' := Σ_{j≥1} K^{−j}L^j; need to show (a, R'a) invisible ⇒ a ∈ ⟨y⟩. Small, next.
§139.36 THEOREM (observability, all members a = A(y²), b = y + y^{−2}): the all-word unobservable space is exactly Z
 Setting: E = W² (§139.8), Z = span{(y,0),(0,y)} invariant and invisible (§139.9), N = all-word invisible space ⊇ Z.
 Step 0 (axes). N_Δ := {a : Δ(a) ∈ N} = ⟨y⟩ (§139.35 + §139.16). N_Y := {s : Y(s) ∈ N} = ⟨y⟩ (§139.32, now unconditional).
   N_X := {h : X(h) ∈ N}: K-stable (T1 X(h) = X(Kh)), a_0-null, and T0 X(h) = Δ(Lh) ∈ N ⇒ Lh ∈ N_Δ = ⟨y⟩, so h is odd or y² + odd;
   the halving-chain argument and the yτ ∉ W exclusion (§139.16 Step 3, §139.30) give N_X = ⟨y⟩.
 Step 1 (N/Z is a graph). Write v = Δ(a) + Y(c). If v ∈ N then readout ρ(v) = a_0(a) = 0. Modulo Z, N/Z meets each axis trivially
   (Step 0), so N/Z is a T0, T1-stable subspace of W²/Z.
 Step 2 (T0 nilpotent on N/Z). T0(Δ(α) + Y(β)) = Δ(Lα) + Y(K(α+β)). For m ≥ m0: L^m a = a_0(a)·1 = 0, so T0^m v = Y(β_m) ∈ N ⇒
   β_m ∈ N_Y = ⟨y⟩ ⇒ T0^m v ∈ Z. So T0 is nilpotent on N/Z.
 Step 3 (T0 injective on N/Z). If T0 v ∈ Z: La ∈ ⟨y⟩ and K(a + c) ∈ ⟨y⟩ ⇒ a + c ∈ ⟨y⟩ (K bijective, Ky = y) ⇒ v ≡ Δ(a) + Y(a) = X(a)
   (mod Z); X(a) ∈ N + Z = N ⇒ a ∈ N_X = ⟨y⟩ ⇒ v ∈ Z.
 Step 4. Nilpotent + injective on a finite-dim space ⇒ N/Z = 0, i.e. N = Z. ∎
 So dim(all-word observables) = dim E − 2 = 4·deg A + 4 for EVERY member — matches all computed members (12…32).
 Remaining for U = ⟨z⟩: (P1) pump words u·ū span the same space (certified on 7 members), and (P2).
§139.37 (P1): no word-level depth identity; but the pump language is a MONOID for each L — use stability
 Depth test (pdepth2.py): words ≤ 1, 2 ⊆ pumps |u| ≤ same; words ≤ 3 needs pumps ≤ 4 on {0,2,8} but ≤ 5 on {0,2,8,14}. No uniform
 "length-k words ⊆ length-(k+c) pumps" identity ⇒ the diagonal-splitting style triangular recursion does not transfer verbatim.
 Key structural lever: for fixed block length L the pump language (L-block sum ≡ 0 mod 2^L − 1) is closed under concatenation and
 contains u·ū (|u| = L), 0^L·? … in particular the monoid M_L generated by {P_{uū} : |u| = L} consists of pump words.
 So N_{p,L} := {v : ρ(P v) = 0 ∀ P ∈ M_L} is STABLE under every P_{uū}, |u| = L — unlike the all-u·ū invisible space.
 Plan: prove N_{p,L} = Z for some L (≥ 1) by the §139.36 template: find a generator of M_L that is nilpotent on N_{p,L}/Z and a
 second one injective there, using the 3-state automaton. E.g. L = 1: generators M0 := P_{01} = T1T0, M1 := P_{10} = T0T1.
 In pieces: T1T0 X(h) = T1Δ(Lh) = Δ(L²h) + X(KLh); T1T0 Y(h) = T1 Y(Kh) = Δ(LKh); T1T0 Δ(h) = …  — compute and test next.
 Also record: (P1) certified exactly on 7 members (|u| ≤ 5).
§139.38 Fixed-L pump monoid test — and why small L does NOT count
 Monoid generated by ALL L-block words with block-sum ≡ 0 mod 2^L − 1 (≤ 3 blocks as generators): full readout span (= 4degA+4)
 at L = 1, 2, 3 on {0,2,8}, {0,2,8,14}, {0,4,6,12}, {0,2,10}. Monoid generated by u·ū alone (L = 1, 2): NOT full (12/20, 16/20, …).
 CAUTION — not a proof of (P1): in §111 item 1–2 the pump block length L is forced to be a common multiple of the D0-, D1-orders on
 their Fitting parts with L ≥ nilpotency indices (+ digits of a). At L = 1 the constraint "sum ≡ 0 mod 1" is vacuous, so the L = 1
 "pump language" is all words and the test merely re-confirms observability (§139.36). The admissible L are large (multiples of the
 periods, e.g. 10, 20, 56 on our members), where 2^L − 1 is a genuine constraint.
 Correct (P1) target: for admissible L, the L-block-sum-zero language's readouts span 4degA+4. Route: §138.4 refined padding — inside
 runs of length ≥ ν, inserting 0^{p0}/1^{p1} is free, which rotates the block-sum residue; combine with observability (now proved).
§139.39 (P1) reduced to a lift mod 2^p − 1 → mod 2^L − 1; the mod 2^p − 1 language already spans (on {0,2,8})
 Residue DP (padres.py): states (value mod 2^p − 1, length mod p), functionals f ↦ f∘T_x on prepending digit x (first-applied),
 value update r ↦ r + x·2^{len}. With p = lcm(period T0, period T1) = 10, (ν0, ν1) = (4, 4) on {0,2,8}:
   readouts of words with value ≡ 0 (mod 2^10 − 1) [and length ≡ 0 mod 10] span 20 = 4degA + 4 (all observables). ✓
 Since every admissible L is a multiple of p, 2^p − 1 | 2^L − 1, and §138.3–138.5 show padding cannot relax below mod 2^{gcd(p0,p1)} − 1
 = 2^p − 1 here — so the mod 2^p − 1 language is exactly what padding can reach, and it suffices on this member.
 Remaining gap (the lift): show every residue class needed mod 2^L − 1 inside (2^p − 1)Z is reachable by inserting 0^p / 1^p into
 interior runs of length ≥ ν (Δm = (2^p − 1)·2^k·h, h = value of the part above position k), without changing P_w. Caveats: leading
 zeros are free (the starting dual state (1,0) is T0*-fixed) but inserting into the LEADING zero-run has h = 0 and changes nothing;
 interior runs must be created inside the word — e.g. by using words of the form w1·0^{ν+?}·w2, at the cost of the readout span
 (check that words with a guaranteed interior run still span — next computation).
§139.40 (P1) at ADMISSIBLE L, exactly — no lift needed; and a correction to §139.3–139.4
 Pump readouts at admissible L (multiple of p = lcm periods, L ≥ ν + digits) are λ∘P_w for w = MSB-first (a−1)(2^L−a) = u'·ū'.
 In primal order (first-applied first) the MSB is applied LAST, and λ∘T0 = λ (a_0(Lf) = a_0(f)), so trailing zeros are free.
 Taking u' = 0^{L−ℓ}u0 gives the primal word  v0 · 1^{L−ℓ} · v̄0 (· free zeros), v0 := ū0 reversed. On runs ≥ ν, T1^{L−ℓ} = T1^{r}
 with r ≥ ν, r ≡ −ℓ (mod p) (L ≡ 0 mod p). So for every large admissible L the pump readouts INCLUDE  λ∘P_{v0 · 1^r · v̄0}, all v0.
 Exact spans (pumpL.py):  {0,2,8} (p=10): full 20 at |v0| ≤ 7;  {0,2,8,14} (p=30): full 32 at |v0| ≤ 6;
   {0,2,10} (p=20): full 24 at |v0| ≤ 7;  {0,4,6,12} (p=12): full 28 at |v0| ≤ 6.   (assert λT0 = λ checked.)
 Together with observability (§139.36: all-word span = 4degA+4), this CERTIFIES (P1) at genuine pump times on these 4 members.
 CORRECTION: the §139.3–139.4 "u·ū with |u| ≤ 5" certificates used inadmissible short L; they are superseded by this.
 For a uniform proof: show span{λP_{v0 1^r v̄0}} = all-word span for every member — the 1^r spacer is K-heavy (T1 = [[K,L],[0,L]]),
 so by the 3-state automaton T1^r X(h) = X(K^r h), T1^r Δ(h) = Δ(L^r h) + Σ X(K^i L^{r−i} h): with r ≥ ν the Δ-part collapses to a_0·1.
 Next: use this collapse + diagonal splitting to prove the spacer words span.
§139.41 Closed form of the spacer readouts
 F_{v0} := λ∘P_{v̄0}∘T1^r∘P_{v0} (v0 applied first), ℓ = |v0|, r ≥ max(ν, m0), r ≡ −ℓ (mod p).
 T1^r = [[K^r, Γ_r], [0, L^r]] with Γ_r = Σ_{i<r} K^i L^{r−i}; for r ≥ m0, L^r g = a_0(g)·1. If ord(K|_W) | p (K is a block of T1's
 Fitting part, so its order divides T1's period p) then K^r = K^{−ℓ}. Hence, with (f, g) := P_{v0} v,
   F_{v0}(v) = λ∘P_{v̄0}( K^{−ℓ} f + Γ_r g ,  a_0(g)·1 ),   P_{v̄0} = J P_{v0} J.
 So the spacer readouts are "v0 forward, scramble (f,g) ↦ (K^{−ℓ}f + Γg, a_0(g)), v0 mirrored back". The K^{−ℓ} twist exactly undoes
 the K-weight that the forward pass gives to the f-component along all-T1 stretches — the mechanism by which u·ū-type words recover the
 all-word span. Uniform proof target: show the map v ↦ (F_{v0}(v))_{v0} has kernel Z, mimicking §139.36 (nilpotent + injective on
 the quotient) with the spacer collapse replacing T0^∞. Not yet done.
§139.42 Spacer-span attempt: no stability, structure recorded
 N_P := {v : F_{v0}(v) = 0 ∀ v0} is NOT stable under T0, T1: extending v0 → v0x puts x inside (middle M_x = T_{x̄}T1^{r'}T_x with r' shifted)
 and v0 → xv0 adds an outer pair (T_x first, T_{x̄} last) — neither is a pre-composition of the readout family by a fixed operator.
 J-form: F_{v0} = ρ'∘P_{v0}∘T0^r∘J∘P_{v0}, ρ' := λ∘J (reads [y^0]g); T0^r (r ≥ m0) = (f,g) ↦ (a_0(f)·1, Γ'_r f + K^r g). So F_{v0} is
 "quadratic in P_{v0}" with the spacer as a rank-collapsing middle — the same squares structure as §138.1. The §139.36 template needs an
 operator under which the invisible space is stable; for pump words the natural candidates are the middles M_x, which nest INWARD,
 so the right induction is on the inner word with the outer word fixed: define N^{(u)} := {v : λ P_{ū} M P_u v = 0 for all middles M
 in the closure} and induct on |u| from the outside. Not done; (P1) uniform proof remains open; per-member certificates (§139.40) stand.
§139.43 Long-run decomposition of admissible pump words; the leading-spacer family sees only dim W
 For huge admissible L, any u = x·1^s·y (one long run) gives the pump word x 1^s y x̄ 0^s ȳ with s ≡ −(|x|+|y|) mod p (runs reduced
 by periodicity). Subfamily x = ∅: 1^s y 0^s ȳ — saturates at 11/20 ({0,2,8}) and 17/32 ({0,2,8,14}) = dim W exactly: the leading
 T1^s collapses g to a_0(g)·1, so only the f-component (dim W, minus y, plus the a_0(g) bit) is visible. Subfamily y = ∅ (spacer,
 x 1^s x̄) is full (§139.40). So the information-carrying mechanism is the spacer BETWEEN v0 and v̄0, not before them; the uniform proof
 must exploit that the spacer collapse happens mid-word, after P_{v0} has mixed f and g.
§139.44 Middle-operator recursion for spacer readouts (setup for a uniform (P1) induction)
 Generalize: F^M_u(v) := ρ'(P_u M P_u v) with ρ' = λ∘J. Genuine spacer readouts: M = C_ℓ := T0^{r(ℓ)} J, ℓ = |u| (since λP_ū = ρ'P_u J… ).
 Outer-letter recursion (x applied first, u = x·u1):  F^M_{x u1}(v) = F^{T_x M}_{u1}(T_x v).
 So peeling the outer letter moves T_x INTO the middle (left-multiplied) and applies T_x to the input. The middles reached from C_ℓ by
 peeling are T_{x_k}…T_{x_1} C_ℓ = P_{x̄...}-type products, i.e. 𝓜 = {P_s · T0^{r} J : |s| + r ≡ 0 mod p, r ≥ m0}: the middle carries
 the residue constraint. Induction target: Inv(k) := {(v, middles)} pairs invisible at outer depth k; the base k = 0 is the statement
 "ρ'(M v) = 0 ∀ M ∈ 𝓜 ⇒ …", which reads ρ'∘P_s∘T0^r∘J — all-word-type readouts of J v through T0^r. Since T0^r J v keeps
 (a_0(·), Γ'f + K^r g)-information only, depth 0 sees ≤ dim W + 1 directions; each outer layer adds information. Formalizing the gain
 per layer (an analogue of the nilpotent/injective step) is the open core of uniform (P1).
§139.45 THEOREM: (P2) holds for every member (a = A(y²), b = y + y^{−2})
 (P2): every all-word-invisible stable direction has Φ ∈ F2, where (§135(f)) Φ(f,g) = y^{−1}g + E(f) mod τ,
 E(f) = Σ_{n≠0} f[n] Σ_{1≤j≤v2(n)} y^{n−2^j}, on stable states (f,g) = (c1, c0).
 By §139.36 the all-word-invisible stable states are exactly Z = span{(y,0), (0,y)} (stable states = E = W², same (f,g) coordinates
 as the adjoint pair automaton T0, T1). Evaluate:
   Φ(y, 0) = E(y) = (n = 1, v2(1) = 0 ⇒ empty inner sum) = 0;      Φ(0, y) = y^{−1}·y = 1.
 So Φ(Z) = {0, 1} = F2. ∎  (Consistent with §135(d): the only invisible Φ-value is 1.)
 C8 status: U = ⟨z⟩ ⟺ (P1) + (P2). (P2) is now proved in general; (P1) is certified at genuine pump times on 4 members (§139.40)
 and its uniform proof is the single remaining step.
§139.46 (P1) splits along T0^∞: spacer-invisible space is T0^{≥m0}-stable
 Lemma (all members): for k ≥ m0 and any u, the spacer word for v0 = 0^k u is 0^k u 1^r 1^k ū = 0^k · [u 1^{r+k} ū], with r + k ≡ −|u|
 (mod p) the correct spacer for u. Hence F_{0^k u}(v) = F_u(T0^k v), so N_P := spacer-invisible space satisfies T0^k N_P ⊆ N_P.
 Consequence: N_P = Z ⟸ (I) + (II):
   (I)  N_P ∩ Im T0^∞ = ⟨(0,y)⟩,  Im T0^∞ = {(c·1, h)};
   (II) N_P ∩ ker T0^∞ = ⟨(y,0)⟩, ker T0^∞ = {(f, Σ_{j≥1}K^{−j}L^j f) : a_0(f) = 0} (§139.20).
  Proof of ⟸: v ∈ N_P ⇒ T0^m v ∈ N_P ∩ Im = ⟨(0,y)⟩ ⊆ Z; T0 fixes (0,y), kills (y,0), so v ∈ Z + ker T0^∞, and v − z ∈ N_P ∩ ker ⊆ Z.
 Numerics (split2.py): spacer rank on Im = dim Im − 1 (11/12, 17/18) and on ker = dim ker − 1 (9/10, 15/16) on {0,2,8}, {0,2,8,14} ✓.
 So uniform (P1) = two half-size separation statements on explicit subspaces. Next: (I) on states (c·1, h).
§139.47 (I) partial: the Y-slice of N_P is K-stable
 On Im T0^∞: T0^k(c·1, h) = (c·1, K^k h + c·Γ'_k 1) (L fixes 1), invertible on Im. Taking c = 0 and k ∈ {m0, m0+1} (both give
 T0^k N_P ⊆ N_P by §139.46), H := {h : Y(h) ∈ N_P} is stable under K^{m0} and K^{m0+1}, hence under K (K bijective on finite-dim H).
 Missing for (I): (a) a_0-type vanishing on H and an L-type closure, so §139.16 applies; the empty-u spacer readout on Y(h) is
 a_0(Γ_r h) (Γ_r = Σ_{i<r} K^i L^{r−i}), not a_0(h); (b) the c-direction. Other prefix moves (1^k u) change the middle to T0^kT1^r,
 suffix moves give nothing new (trailing zeros free; u1^k re-merges into the spacer). Not done.
§139.48 Y-slice: a_0 IS in the spacer span (combination), but no single universal word realizes it
 Spacer readouts restricted to Y(h) = (0,h): span 10/11 ({0,2,8}), 16/17 ({0,2,8,14}) = dim W − 1, and a_0 lies in the span on both
 ⇒ a_0 = 0 on H := {h : Y(h) ∈ N_P} for these members. A single u with spacer readout ≡ a_0 on the Y-slice exists only on {0,2,8}
 (u = 10100); none with |u| ≤ 5 on {0,2,8,14}, {0,2,10}, {0,4,6,12}. So the a_0-vanishing on H comes from member-specific combinations —
 a uniform proof of (I) cannot rest on one explicit word; it needs a structural identity (diagonal-splitting style) for spacer readouts.
 Status: uniform (P1) remains the single open step of C8; it is needed because C8 (unbounded windows) requires infinitely many members,
 while per-member (P1) certificates (§139.40) are finite checks.
§139.49 Spacer readouts at depth ≡ 0 (mod p): idempotent middle
 For |u| ≡ 0 (mod p) the spacer is T1^R with R ≡ 0 (mod p), R ≥ ν: E1 := T1^R is idempotent, and (ord K | p) E1(f,g) = (f + Γg, a_0(g)·1).
 With λP_ū = λ J P_u J:  S_u(v) = ρ'( P_u Ξ P_u v ),  Ξ := J E1 : (f,g) ↦ (a_0(g)·1, f + Γ g),  ρ' = [y^0](second comp).
 So the pump readouts are the "Ξ-squares" of P_u. Ξ has rank dim W + 1 and Ξ² = J E1 J E1 = E0 E1 (E0 := T0^R = J E1 J).
 A structural route: find a Ξ-adapted splitting of W² in which P_u acts triangularly (as X/Y/Δ did for diagonal splitting), so that
 S_{xu} is expressible through S_u, S_{u'} with shorter/equal words. The X/Y/Δ pieces are not Ξ-adapted (Ξ maps X(h) to Y(h),
 Y(h) to (a_0(h)·1, Γh)), which is why the §139.35 recursion does not transfer. Open.
§139.50 NEW IDEA: linearize the pump squares on V*⊗V — (P1) becomes an observability problem for a linear monoid
 Pump readout (depth ≡ 0 mod p): S_u(v) = ρ'∘P_u∘Ξ∘P_u(v) = Σ_{j,k} (ρ'P_u)_j Ξ_{jk} (P_u v)_k = ⟨Ξ, (P_u^T ⊗ P_u)(ρ' ⊗ v)⟩.
 Since P_u = T_{x_ℓ}…T_{x_1}, we get P_u^T ⊗ P_u = A_{x_1}…A_{x_ℓ}-type products of the TWO fixed operators
   A_x := T_x^T ⊗ T_x   on V*⊗V   (order: (P_u^T⊗P_u) = (T_{x_1}^T⊗·)…; transpose reverses the left factor's order — careful:
   P_u^T = T_{x_1}^T…T_{x_ℓ}^T, so the pair (P_u^T, P_u) is NOT a word in A_x; fix by using the dual action on the left:
   write ρ'P_u = (P_u^T ρ'^T)^T and act on V*⊗V by A_x(α⊗β) := (α∘T_x) ⊗ (T_x β); then (ρ'P_u) ⊗ (P_u v) = A_{x_ℓ}∘…∘A_{x_1}(ρ'⊗v)
   with all letters in the same order. ✓)
 So S_u(v) = Ξ̂( A_u (ρ' ⊗ v) ), Ξ̂(α⊗β) := α(Ξβ), A_u := A_{x_ℓ}…A_{x_1}: a LINEAR monoid ⟨A_0, A_1⟩ on V*⊗V with one readout Ξ̂.
 Hence: N_P = {v : ρ'⊗v ∈ 𝒩}, 𝒩 := largest ⟨A_0,A_1⟩-invariant subspace of ker Ξ̂ (restricted to words of length ≡ 0 mod p —
 generated by A-words of length p, still a monoid). (P1) ⟺ 𝒩 ∩ (ρ' ⊗ V) = ρ' ⊗ Z.
 This is the standard Kronecker linearization of quadratic readouts; it turns the non-stable pump family into a stable observability
 problem, so the §139.36 nilpotent+injective template applies on V*⊗V (with the X/Y/Δ pieces tensored: 3×3 piece types).
 Next: work out A_0, A_1 on the 3×3 piece types and run the template.
§139.51 Verified the idempotent-middle assumptions; tensor template status
 chkXi.py (exact): for R = least multiple of p ≥ ν: E1 = T1^R idempotent, K^R = I on W, and E1's second component is exactly a_0(g)·1
 (second row-block = e_0 e_0^T, no f-dependence) on {0,2,8} (p=10), {0,2,8,14} (p=30), {0,4,6,12} (p=12). So Ξ = J E1 :
 (f,g) ↦ (a_0(g)·1, f + Γg) and the linearization S_u(v) = Ξ̂(A_u(ρ'⊗v)) of §139.50 rest on checked facts.
 Template on V*⊗V: the pump-invisible tensors along the diagonal orbit {(ρ'P_u) ⊗ (P_u v)}. The §139.36 argument needs an operator
 under which ρ'⊗N_P's tensor closure is stable and which is nilpotent+injective mod ρ'⊗Z; A_0^m gives the T0-stability (§139.46) but on
 tensors it acts on BOTH factors (ρ'T0^m ⊗ T0^m v), and ρ'∘T0^m (f,g) = a_0(Γ'_m f + K^m g) ≠ ρ' — the left factor drifts. The
 missing ingredient: a dual observability statement for the left factor (the dual orbit {ρ'P_u} spans V*/Z^⊥ — true by §139.36 applied
 to ρ' via J) combined with a "rank-one separation" lemma: if Ξ̂(α_u ⊗ β_u) = 0 along a monoid orbit whose left factors span, then
 β ∈ Z. Not yet proved; this is the honest frontier of uniform (P1).
§139.52 Rank-one separation attempt fails to close; WEAKENING: C8 does not need full (P1)
 Attempt: ψ_u := ρ'P_uΞP_u. Peeling the outer letter (u = x u') gives ψ_{xu'} = λP_{ū'} T_{x̄} E1 P_{u'} T_x: middles evolve as
 M ↦ T_{x̄} M with T_x on the input, and the middle at inner depth is itself M_{u_i} = P_{ū_i} E1 P_{u_i} — self-similar, no triangular
 recursion found. Not closed.
 Weakening (route change): C8 = unbounded certified thermal windows. A window of width W is certified iff no nonzero class of a string
 of width ≤ W lies in U_pump. Since U_pump ⊇ U_all and U_all ∩ (stable states) = Z with Φ(Z) ⊆ F2 (§139.36, §139.45), it suffices that
   (P1_W) pump readouts separate, modulo Z, the stable states coming from strings of width ≤ W,
 with W → ∞ as deg A → ∞ (e.g. W ≥ c·deg A). Short strings give states of bounded Laurent support (span ≤ 3W+2, §134.29), so (P1_W) is a
 separation statement on a LOW-DEGREE subspace of W² — where the spacer readouts of short v0 already act triangularly in degree?
 Next: identify the image of width-≤W strings in W² and test whether spacer readouts with |v0| ≤ O(log) separate it uniformly.
§139.53 Short strings occupy a small, member-INDEPENDENT subspace of E — (P1_W) is genuinely weaker than (P1)
 strspan.py: all string pairs (v1, v2) with support in [0, W), initial (c1, c0) from §131.5 with a = A(y²), b = y + y^{−2}, pushed into E
 by 0^{12} and 1^{12} (asserted inside W²). Span of pushed states:
   W = 1, 2, 3, 4:   {0,2,8}: 6, 12, 19, 21 of 22;   {0,2,8,14}: 6, 12, 19, 24 of 34.
 The dimensions agree across members until the small member saturates — the width-≤W image looks like a fixed, member-independent
 low-complexity subspace of dimension ≈ 6W. So for fixed W and large deg A, (P1_W) asks for separation on a vanishing fraction of E,
 and the subspace is plausibly described uniformly (low Laurent degree in suitable coordinates).
 Next: identify this subspace explicitly (degrees/coordinates) and prove spacer readouts with short v0 separate it mod Z — a finite
 statement in W only, whose proof can be uniform in A because the subspace does not depend on A beyond its embedding.
§139.54 Where exactly (P1_W) enters the C8 certificate; subspace is A-dependent
 Logic (all members): string v of width ≤ W. If class(v) ∉ U_pump ⇒ thermal (§111). If class(v) ∈ U_all, then its stable state ∈ Z
 (§139.36) ⇒ Φ ∈ F2 (§139.45) ⇒ τ | R_v or R_v ≡ 1 (mod τ); R_v ≢ 0, ∉ {1, r∞, 1+r∞} (§134.8–134.11) and span R_v ≤ 3W+2 (§134.29)
 ⇒ impossible when 3W + 2 < deg τ = 2deg A + 2. So for W < (2deg A)/3 every width-≤W class is outside U_all. The ONLY gap is
 U_pump ⊋ U_all on such classes, i.e. (P1_W): pump readouts separate the width-≤W stable states modulo Z.
 Correction to §139.53: the pushed subspace is NOT literally member-independent — pushing uses K (A-dependent) and c0 contains a·v2
 (degree 2deg A); only its DIMENSION (6, 12, 19 at W = 1, 2, 3) agrees across members. A uniform description must be in pre-push
 coordinates (c1, c0) or via R_v. Not proved.
§139.55 (P1_W) via §136.3 residues: reduces to the boundary deep-coefficient problem again (no closure)
 §136.3: c_v(m) = Res_{y=∞}(θ^m h dy/y) + A_v + m·B_v, h = (c0 + c1θ)/τ. At y = ∞ the small branch (θ ~ 1/τ) contributes 0 for large m
 (h has a bounded pole); the big branch Θ_∞ ~ τ (pole order 2deg A) gives a DEEP coefficient of Θ_∞^m·h — the mirror image at ∞ of the
 §137 boundary series at 0. So for short strings, (P1_W) ⟺ the deep-coefficient sequence m ↦ Res_∞(Θ_∞^m h) along pump m together with
 the two bits (A_v, B_v) detects every non-chain short string. This is the same obstruction met in §137–139.1 (pump reads deep
 coefficients of a bounded-degree series); the short-string restriction bounds h's degree but not the depth. No new leverage found here.
 Net state of C8 after §139: proved for every member — observability, (P2), diagonal splitting, E = W², T0+T1 invertible, Z exact,
 certificate logic (§139.54). Open — (P1_W) (equivalently the pump-vs-all-word gap on short-string states). Certified per member: (P1) on 4.
§139.56 NEW IDEA: replace the pump progression by a REPETITION progression — the residue constraint disappears
 Thermality (§111 item 3) only needs J pairwise anticommuting time-evolved copies. Commutation of Q_{t_i}, Q_{t_j} depends on t_j − t_i,
 and c(2^{iL}m) = c(m) for L a multiple of the T0-period on the normalized x (§111 item 1). Choose a block word b of length L (L a multiple
 of p, L ≥ ν) and times
     t_j := b·(2^{jL} − 1)/(2^L − 1)   (= the word b repeated j times),   j = 1..J.
 Then t_j − t_i = 2^{iL}·[b^{j−i}] (concatenation, no carries since b < 2^L), so the copies pairwise anticommute iff c(b^k) = 1 for all
 1 ≤ k < J, i.e. λ P_b^k x = 1 for all k. Take b := w^N with N a multiple of the period of P_w, N ≥ index, and |w|N ≡ 0 (mod p): then
 e_w := P_b = P_w^ω is IDEMPOTENT, c(b^k) = λ e_w x for every k, and the condition is the single LINEAR readout λ e_w x = 1.
 The old pump family (differences a(2^L − 1)) is the special case of two-block words; the residue condition mod 2^L − 1 never appears here.
 New criterion: class x is thermal if λ∘e_w(x) = 1 for some word w, e_w = P_w^ω (the Fitting projection of P_w: identity on the part
 where P_w is invertible, zero on its nilpotent part). Same rate √(2/J), J ≈ log2(L_ring)/L.
 Hence U_new := {x : λ e_w x = 0 ∀w}, and U_new = Z ⟺ span{λ∘e_w} = all-word observable dual (dim 4degA+4).
 Exact check (idem.py, e_w computed as the idempotent power, asserted e² = e): span{λ e_w : |w| ≤ 7} = 20/20 ({0,2,8}), 32/32
 ({0,2,8,14}), 28/28 ({0,4,6,12}). So the new criterion certifies U = Z on these members WITHOUT (P1).
 Remaining (uniform): span{λ∘(Fitting projection of P_w)} = observable dual for every member. This is a statement about the spectral
 projections of words in the semigroup ⟨T0, T1⟩ — structurally simpler than pump squares: no residues, no squares, linear in each e_w.
§139.57 Idempotent criterion: simple word families do not suffice; target lemma stated
 idem2.py: span{λ e_w} over w = 0^a1^b (a,b ≤ 8): 13/20, 23/32, 20/28, 18/24; over 0^a1^b0^c: 15/20, 24/32, 21/28, 18/24 — not full.
 Full span needs general words (|w| ≤ 6–7, §139.56). So no explicit two/three-parameter family; a structural lemma is required.
 Target lemma (would finish C8 with §139.36, §139.45, §139.54): I := span{λ∘P_w^ω : w} is invariant under right multiplication by T0, T1.
 Then I ∋ λ (= λ∘T0^ω, since λT0 = λ) and I ⊇ λ·⟨T0,T1⟩ = all-word observable dual. Tools: λT0 = λ, the semigroup identity
 (gh)^ω g = g(hg)^ω, finiteness (ω), and E = W² structure (T0+T1 invertible, K/L blocks). Not yet proved.
§139.58 Reduction of the idempotent criterion to a monoid on F = Im E0 (dim W + 1)
 The periodicity lemma (§111 item 1) normalizes the class to x ∈ F0 = Fitting part of T0 = Im E0 = {(c·1, h)} (E0 := T0^R, R a multiple of
 p, R ≥ ν). On F, E0 = id and λ = (c,h) ↦ c. For a word s set Q_s := E0 P_s E0|_F. Then:
   all-word readouts on F: λ∘P_s|_F = λ∘Q_s (λE0 = λ);   Q_t Q_s = Q_{s 0^R t};  Q_∅ = id_F.   So 𝒬 := {Q_s} is a MONOID on F.
   idempotent readouts include λ∘(Q_s)^ω (from w = s 0^R: e_w|_F = (E0P_s)^ω|_F = Q_s^ω), hence λ∘g^ω for every g ∈ 𝒬.
 So C8 (with §139.36, .45, .54) follows from the finite-monoid lemma
   (M) for the monoid 𝒬 of operators on F:  span{λ∘g^ω : g ∈ 𝒬} ⊇ span{λ∘g : g ∈ 𝒬}   (restricted to F mod Z∩F).
 Partial tool: if 𝒬 contains a rank-one idempotent ε = u ⊗ φ, then for g ∈ 𝒬, gε has rank ≤ 1 and (gε)^ω = gε if φ(gu) = 1, else 0;
 so λ(gε)^ω = [φ(gu) = 1]·λ(gu)·φ. Whether such ε exist in 𝒬 (and enough of them) is the next check. (M) is false for general monoids
 (a group gives only λ), so the K/L structure must enter — e.g. via the collapse E1 (which lowers rank to W+1 on V and further on F).
§139.59 (M): the idempotent-invisible space is stable under the T0-group; reformulation of what remains
 K_id := {x ∈ F : λ e x = 0 for all idempotents e ∈ 𝒬}. If K_id is 𝒬-stable then, since id ∈ 𝒬 is idempotent (λ vanishes on K_id), K_id ⊆
 all-word-invisible ∩ F = Z ∩ F (§139.36) — which is (M).
 Proved: K_id is stable under H0 := ⟨T0|_F⟩ (invertible on F: (c,h) ↦ (c, K^k h + c·Γ'_k 1)). For h ∈ H0 and idempotent e: h^{−1} ∈ H0 ⊆ 𝒬
 (finite group), e' := h^{−1}eh ∈ 𝒬 is idempotent, and λh = λ (λT0 = λ), so λ e (h x) = λ h e' x = λ e' x = 0.
 Remaining: stability under Q_1 = E0 T1 E0|_F (then all of 𝒬, generated by Q_1 and H0 together with Q_{s} for longer s — note
 Q_t Q_s = Q_{s0^Rt}, so 𝒬 is generated by {Q_s : s ending without 0^R …}; need a generating set). λ is NOT Q_1-invariant, so the
 conjugation trick fails there; needs the K/L structure of T1 (E1 collapse) — next.
§139.60 Correction to §139.59's plan + what (M) concretely needs
 𝒬 = {Q_s = E0P_sE0|_F} is closed under products (Q_tQ_s = Q_{s0^Rt}) but NOT generated by T0|_F and Q_1: e.g. Q_{11} = E0T1T1E0 ≠ Q_1Q_1.
 So 𝒬-stability of K_id must be shown for every Q_s, not just two generators.
 Useful identity: X_{a+1}-type recursion on F: Q_{s1}|_F vs Q_s — first comp of T1(f,g) = Kf + Lg. On F (f = c·1): T1(c·1, h) = (c(A+y^{-1}) + Lh·…)
 — the K/L block form gives Q_{sx} = E0 T_x (P_s E0) and P_sE0 has image outside F in general, so no clean recursion in s on F.
 Status: (M) [hence C8] holds exactly on the 3 tested members via §139.56; uniform proof open. The cleanest remaining formulation:
   for the finite monoid S = ⟨T0, T1⟩ on E and λ with λT0 = λ:  span{λ∘e : e ∈ E(S)} ⊇ λ·S  modulo Z^⊥.
§139.61 Low-rank idempotents suffice
 Idempotents e_w (|w| ≤ 7), grouped by rank; cumulative span of λ∘e:
   {0,2,8}:      rank ≤ 1: 15/20, ≤ 2: 19/20, ≤ 3: 20/20.
   {0,2,8,14}:   rank ≤ 1: 8/32, ≤ 2: 11/32, ≤ 3: 29/32, ≤ 4: 32/32.
 Many short words have NILPOTENT P_w (rank-0 idempotent): 24 resp. 26 words — e.g. those mixing T0, T1 so that the K/L collapses chain.
 Structure: a rank-1 idempotent is e = u ⊗ φ (φ(u) = 1, u = a unit-eigen fixed vector of P_w, φ the left one); its readout is λ(u)·φ.
 So the rank-1 contribution is span{φ_w : P_w^ω rank 1, λ(u_w) = 1} — the LEFT fixed functionals of "rank-one-recurrent" words.
 This is a concrete, uniform-looking object: words whose operator has a 1-dim recurrent part. Next: characterize rank-1-recurrent words
 via the K/L block form (the recurrent part of a word lives where all its K-steps act bijectively and L-steps have collapsed to constants)
 and compute their φ_w explicitly; then show {φ_w} plus a few rank-2/3 terms span. Uniform proof still open.
§139.62 Explicit collapse algebra: E0, E1 and the alternating loop on F
 Block form gives T1^R = [[K^R, Γ],[0, L^R]], T0^R = [[L^R, 0],[Γ, K^R]] with the SAME Γ := Σ_{i<R} K^i L^{R−i}. With K^R = I (§139.51) and
 L^j = a_0(·)·1 for j ≥ m0:
   Γ h = R' h + a_0(h)·κ,   R' := Σ_{j=1}^{m0−1} K^{−j} L^j,   κ := Σ_{i=0}^{R−m0} K^i 1.
   E0(f,g) = (a_0(f)·1, Γf + g),   E1(f,g) = (f + Γg, a_0(g)·1).
 Alternating loop (word 0^R 1^R, restricted to F = Im E0 ∋ (c·1, h)):  E0E1(c·1, h) = (c'·1, h') with
   c' = c + a_0(Γh) = c + a_0(R'h) + a_0(h)a_0(κ),   h' = c·Γ1 + Γ²h + a_0(h)·1.
 So the recurrent (idempotent) parts of collapse-words are governed by the single operator Γ on W (equivalently R' and the vector κ).
 Rank-1/low-rank idempotents arise when Γ² has small recurrent part. Next: show R' is nilpotent on ker a_0 (L lowers L-height; check
 that K^{−j} does not undo it) ⇒ Γ restricted to ker a_0 is nilpotent ⇒ (E0E1)^ω has rank ≤ 2 explicitly, giving explicit idempotents
 and φ's; then build enough such words (with short insertions between collapses) to span.
§139.63 Γ·1 = 0 (proved) and Γ² = 0 (computed); collapse words become rank ≤ 2 idempotents with explicit readouts
 Proof of Γ1 = 0: T1^{2R} = T1^R; top-right block of T1^{2R} = K^R Γ + Γ L^R = Γ + Γπ (π := a_0(·)·1), so Γπ = 0, i.e. Γ1 = 0. ∎
 Computed (gam.py): rank Γ = 5, 8, 7 and Γ² = 0 exactly on {0,2,8}, {0,2,8,14}, {0,4,6,12}. (Proof of Γ² = 0 pending.)
 Consequence (given Γ² = 0): on F = {(c·1, h)},
   E0E1(c·1, h) = ((c + a_0(Γh))·1, a_0(h)·1),
 a RANK-≤2 IDEMPOTENT on F (on its image {(c·1, d·1)} it is the identity since Γ1 = 0, a_0(1) = 1), with readout
   λ∘(E0E1)|_F : (c, h) ↦ c + a_0(Γh).
 More generally, words  0^R s 1^R t  (s, t short) give operators E1? P_s … sandwiched between collapses, all of rank ≤ dim span{1, Γ(·)}
 — explicit low-rank idempotents whose readouts are of the form c + a_0(Γ Q h) for short-word operators Q. This is the uniform,
 explicit source of the low-rank idempotents seen in §139.61. Next: (i) prove Γ² = 0; (ii) show the functionals {c + a_0(ΓQh)} over
 short Q, plus λ itself, span F*/(Z∩F)^⊥ — reducing again to a one-component K/L spanning lemma of the §139.16 type for the functional
 a_0∘Γ, which is exactly the kind of statement already proved.
§139.64 Toward Γ² = 0: the commutation identity (proved) and what it gives
 T1 commutes with E1 = T1^R. Block multiplication (T1 = [[K, L],[0, L]], E1 = [[I, Γ],[0, π]], Lπ = π since L1 = 1):
   T1E1 = [[K, KΓ + π],[0, π]],  E1T1 = [[K, L + ΓL],[0, πL]]  ⇒  (*)  KΓ + ΓL = L + π.   (T0E0 = E0T0 gives the same identity.)
 Also proved: Γπ = 0 (§139.63), hence Γ1 = 0; and πL = π? (a_0(Lf) = a_0(f) ⇒ πL = π) consistent with the second row.
 From (*): Γ(*) gives ΓKΓ + Γ²L = ΓL; (*)Γ gives KΓ² + ΓLΓ = LΓ + πΓ. Products tested (gam2.py): ΓK ≠ KΓ, ΓL ≠ 0, LΓ ≠ 0 — no single
 commutation shortcut. Γ² = 0 holds exactly on 3 members but is not yet derived; candidate route: (*) is a Sylvester-type equation
 KΓ + ΓL = L + π with K invertible (finite order) and L nilpotent modulo π — its solution is unique and equals Σ_{i<R}K^iL^{R−i};
 compute Γ² from the Sylvester form using L^{m0} = π and Γπ = 0. Not finished.
§139.65 Collapse-sandwich idempotents certify on F (the space that actually matters)
 Correct target: classes are normalized into F = Im E0 (§139.58), dim F = W + 1, and Z ∩ F = ⟨(0, y)⟩, so the certificate needs
 span{λ∘e|_F} of dimension dim F − 1 (NOT 4degA+4 on all of V — the earlier V-counts were stronger than needed).
 Family w = 0^R s 1^R t (e = (P_t E1 P_s E0)^ω), coll.py, restricted to F:
   |s|,|t| ≤ 3:  10/11, 16/17, 14/15, 12/13 (one short) on {0,2,8}, {0,2,8,14}, {0,4,6,12}, {0,2,10};
   |s|,|t| ≤ 4:  11/11 ({0,2,8}), 13/13 ({0,2,10}) — FULL.
 So two collapses with short words between them already certify U = Z on F. These idempotents are explicit: on F the map
 x ↦ P_t E1 P_s x factors through E1, whose image {(F', c·1)} has the rigid form of §139.62, so e and λ∘e are computable in closed
 form from the short operators P_s, P_t and Γ. Next: write λ∘(P_tE1P_sE0)^ω|_F in closed form and prove the spanning by the
 §139.16-style descent (the functional now involves a_0∘Γ and short K/L words). Γ² = 0 (§139.63) would simplify this; still unproved.
§139.66 One-parameter collapse families on F: none is universal
 e = (P_t E1 P_s E0)^ω with t a function of s, |s| ≤ 5, rank on F (target dim F − 1):
   t = ∅:  11/11, 12/13, 15/17;   t = s̄: 11/11, 11/13, 17/17;   t = s: 10/11, 13/13, 15/17   ({0,2,8}, {0,2,10}, {0,2,8,14}).
 Each one-parameter family fails on some member; the two-parameter family (independent s, t) succeeds on all tested (§139.65).
 So the spanning lemma genuinely needs both slots. The idempotent readout λ(P_tE1P_sE0)^ω mixes P_s and P_t through the ω-power;
 its closed form is the next real computation (no further family-guessing).
§139.67 Closed-form attempt for λ(P_tE1P_sE0)^ω|_F — no collapse in rank, stuck
 On F ∋ (c,h): P_s(c·1,h) = (f_s, g_s); E1 ↦ (Φ, d·1), Φ := f_s + Γg_s ∈ W, d := a_0(g_s); P_t ↦ (f', g'); E0 ↦ (a_0(f')·1, Γf' + g').
 The middle E1 keeps the full W-component Φ, so M := E0P_tE1P_s has generic rank up to dim F — no automatic low-rank structure, and the
 ω-power is not computable from the rigid shape of E1 alone. The low-rank idempotents of §139.61 must come from specific (s,t) where
 P_t, P_s themselves collapse (contain further long runs or nilpotent K/L chains). Frontier unchanged: uniform spanning of idempotent
 readouts on F. Honest assessment: needs a structural idea about the idempotents of ⟨T0,T1⟩ (e.g. a description of the minimal ideal /
 the rank-≤3 J-classes via the log-differential model of K and the f·dy/y model of L) — not more family testing.
§139.68 FOUND: single-defect words 0^a 1 0^b alone certify; reduction to one rank-one idempotent per N under the T0-group
 r1.py: every rank-1 idempotent among words |w| ≤ 6 on {0,2,8} comes from a word with exactly ONE minority letter (0^a10^b or 1^a01^b).
 one1.py: span{λ e_w|_F : w = 0^a 1 0^b} = dim F − 1 on {0,2,8} (11/11), {0,2,10} (13/13), {0,2,8,14} (17/17). [1^a01^b alone: not enough.]
 Reduction (all members, exact): with N = a + b and G_N := T1 T0^N, the identity (gh)^ω = g(hg)^{ω−1}h (g = T0^b, h = T1T0^a) and λT0 = λ give
   λ(T0^bT1T0^a)^ω = λ G_N^{ω−1} T1 T0^a = λ G_N^ω T0^{−b}   on F   (T0 is invertible on F).
 So the certificate family is {λ∘e_N∘h : N ≥ 1, h ∈ H0 = ⟨T0|_F⟩}, e_N := (T1T0^N)^ω — the H0-orbits of ONE functional per N.
 For N ≥ m0: T0^N = [[π, 0],[Γ_N, K^N]], so G_N(f,g) = (a_0(f)·(A + y^{−1}) + L(Γ_N f + K^N g),  L(Γ_N f + K^N g)), and e_N (observed
 rank 1) = u_N ⊗ φ_N with readout λ(u_N)·φ_N; H0 acts on F by (c,h) ↦ (c, K^k h + c·Γ_k 1), i.e. essentially by K.
 So C8 reduces to:  the K-cyclic (H0-)spans of the functionals φ_N (N ranging over residues mod p, λ(u_N) = 1) together cover F*/(Z∩F)^⊥.
 This is a concrete, uniform statement about ONE explicit rank-one projection per residue class — computable in the log-differential
 model of K. Next: compute u_N, φ_N in closed form.
§139.69 Correction + exact reduction of G_N = T1T0^N to an operator on W × F2
 Correction to §139.68: e_N = (T1T0^N)^ω is NOT always rank 1 — on {0,2,8} its rank cycles with N mod p (=10): N≡4,5: rank 1 (λ(u)=0);
 N≡9: rank 1 (λ(u)=1); others rank 2–4 (uN.py). The reduction "λ(T0^bT1T0^a)^ω = λ e_N T0^{−b} on F" stands; only the rank-1 claim fails.
 Exact structure (all members, N ≥ m0): G_N(f,g) = (a_0(f)·κ1 + w, w), w := L(Γ_N f + K^N g), κ1 := K·1 = A + y^{−1} (a_0(κ1) = 1).
 So the image of G_N lies in {Δ(w) + c·X(κ1)} and G_N acts on these by
   (w, c) ↦ ( B_N w + c·LΓ_Nκ1 ,  a_0(w) + c ),   B_N := L·Σ_{i=0}^{N} K^i L^{N−i},
 with readout λ(Δ(w) + cX(κ1)) = a_0(w) + c. So e_N is the idempotent power of the explicit (dim W + 1) matrix
   Ĝ_N = [[B_N, LΓ_Nκ1],[a_0, 1]]   on W × F2,
 and the certificate family is {λ e_N h}. Everything is now in terms of L, K on W (no 2×2 blocks). Next: B_N's recurrent part —
 L lowers degree (halving) and K permutes log residues, so B_N = L∘(K-twisted sum) should have a small, computable Fitting part.
§139.70 B_N decomposed; why e_N has small rank; the remaining obstacle is the K-orbit step again
 For N ≥ m0: Σ_{i=0}^{N} K^iL^{N−i} = κ_N ⊗ a_0 + K^N(I + R'),  κ_N := Σ_{i=0}^{N−m0} K^i 1,  R' := Σ_{j=1}^{m0−1} K^{−j}L^j.
 Hence B_N = Lκ_N ⊗ a_0 + L K^N (I + R'), and on ker a_0, B_N = L K^N (I + R'). Both L and K are Cartier-type (K f = (A + y^{−1})Λf + Λ(yf)),
 so L K^N is a degree-contracting map whose recurrent (Fitting) part sits in a bounded low-degree core — this is why rank e_N ∈ {1,…,4}
 independently of deg A (§139.69).
 But the certificate family is {λ e_N h : h ∈ H0}, and H0 acts on F through K (bijective on all of W). The span therefore depends on the
 K-cyclic spans of the few functionals λ e_N — and §139.28 showed K-cyclic spans are member-specific (deficiency r … r+6). So the
 uniform proof is again blocked at a K-orbit (normal-basis-type) statement, now for an explicit small set of functionals
 {λ e_N : N mod p}. Honest status: the reduction is as small as it gets; the missing input is a number-theoretic statement about how these
 low-degree functionals sit relative to the Frobenius orbits of the roots of τ (the factorization of y²τ). Not proved.
§139.71 Route around the K-orbit obstacle: 2-power degrees make the K-module UNISERIAL (trace criterion)
 K on W ≅ T ⊕ ⊕_{F | P} F_{2^{d_F}}, K = inverse Frobenius on each block (§139.26), P := y²τ. As F2[σ]-modules, F_{2^d} ≅ F2[x]/(x^d − 1).
 If d = 2^k then x^d − 1 = (x+1)^{2^k}: the module is UNISERIAL, its submodules form a chain, and the unique maximal one is the image of
 σ − 1 = the trace-zero hyperplane. So a functional Tr(β·) generates the whole dual block under K iff Tr_{F_{2^d}/F2}(β) ≠ 0.
 Consequence: on members with P irreducible of degree 2^k (deg A = 2^{k−1} − 1), the K-cyclic span of the certificate functionals
 {λ e_N} is FULL on the F-block as soon as ONE of them has nonzero trace component, and the T-block is 1-dim. So the uniform step
 reduces to: (a) a single trace computation Tr(β_N) ≠ 0 for some N (β_N := the F-block representative of λ e_N, explicit from the
 low-degree core of §139.70), and (b) infinitely many such members.
 Note P = y²A(y²) + y³ + 1 = E(y)² + y³ with E(z) := zA(z) + 1 (char 2), so (b) asks for infinitely many irreducible E² + y³ of
 degree 2^k over F2 — existence examples at degrees 8, 16 (§135(a)); a proof needs an irreducibility-with-prescribed-odd-part result
 (odd part of P is exactly y³). This is now the precise number-theoretic input C8 needs on this route.
§139.72 Literature check for (b): prescribing all odd coefficients is beyond current technology
 (b) asks for infinitely many irreducible P = E(y)² + y³ over F2 of degree 2^k, i.e. irreducible polynomials with ALL odd-index coefficients
 prescribed (odd part exactly y³) — about n/2 prescribed coefficients over q = 2. State of the art (Ha; Pollack; Granger arXiv:1610.06878;
 Tuxanidy–Wang arXiv:1605.00351): r ≤ (1/4 − ε)n prescribed coefficients for q large, r ≤ δn for some small δ for all q; Granger quotes
 Panario that arbitrary prescribed coefficients are "completely out of reach". So the uniserial route (§139.71) trades the K-orbit step for
 an open problem in the theory of irreducible polynomials. Not a viable unconditional route.
 Assessment of C8 after §139: everything is proved uniformly EXCEPT one normal-basis-type statement (the K-orbits of the explicit
 functionals {λ e_N} cover F mod Z). Each attempted uniform route lands on Frobenius-orbit arithmetic of y²τ: either member-specific
 (general factorization) or an open irreducibility problem (2-power irreducible subfamily). Per-member certification is exact and fast.
§139.73 LOCAL route: short strings are separated by single-1 idempotents with BOUNDED a, b — no global Frobenius arithmetic needed
 Target for C8 is only (P1_W)-type: separate the normalized short-string states S_W (⊂ F) modulo Z. shortsep.py: S_W = span of
 normalized initial states of all string pairs with support in [0, W); readouts λ(T0^b T1 T0^a)^ω with a, b ≤ B. Required rank = dim S_W − dim(S_W ∩ Z).
   W = 2 (dim S = 6, S∩Z = 0): B = 6 suffices on {0,2,8}, {0,2,8,14}, {0,2,10}, {0,4,6,12} (rank 6).
   W = 3 (dim S = 9): {0,2,8}: S ∋ Z-direction, need 8 → 8 at B = 6;  {0,2,8,14}, {0,2,10}, {0,4,6,12}: need 9 → 9 at B ≤ 6.
 So the needed idempotents have N = a + b ≤ 12, i.e. the separation of short strings uses only SHORT single-defect words, with a bound that
 looks independent of A. This sidesteps the K-orbit/normal-basis obstacle of §139.70–72 entirely: that obstacle concerns spanning all of F,
 which C8 does not need.
 Next (the real proof step): show these readouts on short-string states are LOCAL — they depend only on boundedly many low-order data of A
 (a lemma of the form: for deg A ≥ D(W), λ(T0^bT1T0^a)^ω x_v depends only on v and the coefficients A_0..A_{c(W)}). Then for each W the
 separation is a finite A-independent check; and an induction in W (or a uniform pattern) gives unbounded windows.
§139.74 KILL: the locality lemma of §139.73 is false
 local.py: readout tables [λ(T0^bT1T0^a)^ω x_v] (a, b ≤ 6, strings width W) for members sharing all low coefficients of A but differing in
 the top term — {0,2,8} vs {0,2,8,14}, {0,2,8,16}; {0,2,10} vs {0,2,10,16}; {0,4,6,12} vs {0,4,6,12,18} — differ in 30–48% of entries
 (W = 2, 3). Reason: the idempotent power ω is a LONG-time object; (T0^bT1T0^a)^ω runs the K-dynamics around full Frobenius cycles of the
 roots of τ, so every value is global in A even for short words and short strings. What §139.73 found is a RANK fact (bounded a, b suffice
 to separate), not a locality of values; it cannot be converted into an A-independent finite check this way.
 Remaining honest frontier unchanged: a uniform reason why the (global) idempotent readouts separate short-string states.
§139.75 Controlled-factorization attempt via monomial A: no control
 A = y^m gives P = y^{2m+2} + y³ + 1 (a trinomial). Factor degrees for m = 1..39 (galois): irreducible only at m = 1, 2, 4, 5, 8, 9, 13, 25, 32;
 otherwise mixed factorizations (e.g. m = 3: 3+5, m = 7: 3+13, m = 15: 6+26, m = 31: 3+4+13+44). The 2-power-degree members (m = 2^{k−1}−1)
 are NOT irreducible for k = 3, 4, 5, 6. No structural control of the Frobenius orbits from this choice.
 Status: the single unproved uniform step of C8 is a finite-field statement about Frobenius orbits of the roots of y²τ relative to explicit
 low-degree functionals; every route (general A, uniserial subfamily, locality, monomial A) either depends on the member or on open
 problems about irreducible polynomials with prescribed coefficients.
§139.76 KILL: Frobenius-period averaging of idempotent readouts
 Idea: Σ_{b over a full period} λ(T0^bT1T0^a)^ω is a sum over the H0-orbit (a "Frobenius trace"), which by the residue theorem should collapse
 to boundary data and become local in A. Result (tracelocal.py): over F2 these period sums vanish identically on short-string states for
 {0,2,8} (rank 0) — periods are even, so orbit sums cancel — and the comparison is meaningless/non-local for others. Over F2 averaging over
 an even-length orbit kills the signal; partial (sub-orbit) sums reintroduce the factorization dependence. Route closed.
§139.77 Family redesign with CONTROLLED Frobenius orbits: split members P | y^{2^k−1} + 1
 Any squarefree P with P(0) = 1 and odd part exactly y³ is y²τ for a valid member (τ = P/y², a = A(y²) from the even part, b = y + y^{−2};
 τ' = 1 holds automatically). Choose P to divide y^{2^k−1} + 1: then all roots lie in F_{2^k}, every Frobenius orbit has length dividing k,
 and K (Cartier on log forms) has order dividing k on the residue part — the orbit structure is known by construction.
 split_family.py (partial search, subsets of the factors of y^{2^k−1}+1 with odd part y³):
   k=3: deg 4, 3;  k=4: deg 6, 4, 3;  k=5: deg 6;  k=6: deg 18 (6+6+6), 14, 12, 10, 8, 6;  k=7: deg 22 (1+7+7+7), 14, 8.
 Such members exist with growing degree. Open for this route: (i) prove existence of split members with deg P → ∞ (an odd-part condition on
 sub-products of the cyclotomic factorization of y^{2^k−1}+1 — a linear-algebra/character-sum count over subsets, plausibly provable since
 there are 2^{#factors} ≈ 2^{2^k/k} subsets vs 2^{k−1}·… constraints); (ii) with orbit lengths | k, the normal-basis step of §139.70 becomes a
 statement inside F_{2^k}[σ]/(σ^k − 1) acting on a module of dimension ≈ deg P — small cyclic group, explicit idempotents. Next: (ii) on the
 k = 6 (deg 18) and k = 7 (deg 22) members, then (i).
§139.78 Split members: periods are small (p = 2k) as designed; certificate passes on k = 7 (deg 22), one k = 6 member fails
 splittest.py (single-1 idempotents λ(T0^bT1T0^a)^ω, a, b ≤ p+1, rank on F vs dim F − 1):
   k = 6, P deg 18, A exps [10,16]:            p = 12, rank 15 / 19  — FAILS (note A_0 = 0: a(0) = 0, so a_0(κ1) = A_0 = 0 — the §139.69
                                                 normalisation a_0(κ1) = 1 breaks; this member is degenerate for the single-1 mechanism).
   k = 6, P deg 12, A exps [4,10]:             p = 12, rank 13 / 13  ✓ (also A_0 = 0 — so A_0 = 0 alone is not fatal).
   k = 7, P deg 22, A exps [0,2,4,12,14,20]:   p = 14, rank 23 / 23  ✓
   k = 7, P deg 22, A exps [6,8,10,14,16,20]:  p = 14, rank 23 / 23  ✓
 So the controlled-orbit design gives period exactly 2k (K order | k, doubled by the nilpotent/sign structure), and the certificate works on
 most split members. Next: diagnose the deg-18 failure (all-word idempotents vs single-1; check whether U = Z genuinely fails there), and
 restrict the split family by a simple condition (e.g. A_0 = 1) if needed; then attack existence (i) and a uniform proof inside ⟨σ⟩ ≅ Z/k.
§139.79 Deg-18 split member is fine: U = Z certified by general idempotents; existence heuristics for split members
 diag18.py (A exps [10,16], P deg 18, k = 6): all-word rank 36/38 on V (observability ✓), 19 of dim F 20 on F; idempotent readouts over all
 |w| ≤ 7 reach 19/19 on F ✓. So only the single-1 sub-family is short there; the general idempotent criterion certifies U = Z.
 All 4 split members tested are now certified. T0+T1 invertible ✓.
 Existence (i), heuristic: for prime k, y^{2^k−1}+1 = (y+1)·∏ of N = (2^k−2)/k irreducibles of degree k. Products of m of them: ~C(N, m)
 ≈ 2^{m(k − log2 k − log2 m)} choices vs ≈ mk/2 binary constraints (odd part = y³). Expected count ≫ 1 while log2 m < k/2 − log2 k, i.e.
 degrees up to ≈ 2^{k/2}: unbounded in k. A proof needs equidistribution of the odd part over sub-products (multiplicative, not linear) —
 a character-sum statement over F_{2^k}; plausible via Weil bounds but not done.
§139.80 Existence of split members ⟺ a clean finite-field condition; trace-set constructions fail beyond k = 4
 Let M = 2^k − 1, T ⊂ F_{2^k}^* Frobenius-stable (roots of P), C = F^* ∖ T, Q_C := ∏_{s∈C}(y + s), so P·Q_C = y^M + 1.
 For deg P ≥ 3: P' = y² ⟺ P'(r) = r² ∀ r ∈ T. Since ∏_{s∈F^*, s≠r}(r + s) = (y^M+1)'(r) = r^{−1}, we get P'(r) = r^{−1}/Q_C(r). Hence
     split member  ⟺  Q_C(r) = r^{−3} for every r ∈ T   ⟺   G := y³Q_C takes only the values 0 (on C) and 1 (on T) on F^*.
 So existence = a Frobenius-stable subset C whose "complement product" times y³ is a {0,1}-valued function on F_{2^k}^*. Degree bound:
 deg P = |T| and G(G+1) ≡ 0 mod y^M + 1 forces nothing beyond |C| ≥ … (deg considerations give deg P ≤ (M+3)/2 when using P | y³Q_C + 1).
 Explicit attempt: C = {r : Tr(β r^j) = c} (natural {0,1}-valued sets): works only for k = 3, 4 (deg P ≤ 4); none for k = 5, 6, 7
 (tracecon.py; k ≥ 8 timed out). So no trace-type explicit family; existence for large k rests on the counting heuristic (§139.79).
§139.81 Split members ⟺ power-moment conditions on the root set T (coding-theory form)
 With G = y³Q_C ∈ F2[y], deg G = 3 + M − n < 2^k (n := |T|), and G = 1_T as functions on F_{2^k}, the two polynomials coincide.
 Interpolation: 1_T(y) = Σ_{r∈T}(1 + (y+r)^M) = Σ_{i=1}^{M} S_i y^i, S_i = Σ_{r∈T} r^{−i} (all C(M,i) odd since M = 2^k − 1).
 Matching with y³Q_C (monic, degree 3 + M − n, no y¹, y² terms) and using S_{M−j} = p_j(T) := Σ_{t∈T} t^j:
     split member with root set T  ⟺  T ⊂ F_{2^k}^* Frobenius-stable, n = |T| ≥ 4 even, and
        p_j(T) = 0 for 1 ≤ j ≤ n − 4,   p_{n−3}(T) = 1,   p_{−1}(T) = Σ 1/t = 0   (p_{2j} = p_j², so only odd j matter).
 (Caution: in char 2 vanishing power sums do NOT force vanishing elementary symmetric functions — Newton fails at even indices — so this
 does not make P sparse; consistent with the non-sparse deg-22 members.)
 This is a "design/code" condition: the indicator of T is orthogonal to the monomials t^j, j ≤ n − 4 — i.e. 1_T lies in a dual-BCH-type code
 of designed distance ≈ n. Affine subspaces a + V have p_j = 0 for j ≤ |V| − 2 but p_{−1} ≠ 0 and p_{n−3} = 0, so they just miss. Existence
 for large k ⟺ near-affine Frobenius-stable sets with this exact moment profile — a coding-theory construction problem (next).
§139.82 Moment characterization VERIFIED on the deg-22 member; BCH reformulation of existence
 k = 7, P deg 22 (factors 1+7+7+7), root set T ⊂ F_128^*: p_j(T) = 0 for all 1 ≤ j ≤ 18, p_19(T) = 1 (= p_{n−3}), Σ1/t = 0 — exactly §139.81.
 T is not affine (F2-rank 7, |T+T| = 112).
 Coding form: a 0/1 vector c on F^* with Σ_t c_t t^j = 0 (1 ≤ j ≤ δ−1) is a codeword of the narrow-sense binary BCH code of length 2^k−1 and
 designed distance δ. So split members of degree n ⟺ Frobenius-invariant (cyclotomic-coset-union support) codewords of weight n in the BCH code
 of designed distance n − 3, whose (n−3)-rd syndrome is 1 and whose "(−1)-syndrome" Σ1/t vanishes — i.e. codewords of weight designed
 distance + 3 with prescribed next syndrome. Existence for unbounded n would follow from results on low-weight codewords of BCH codes
 (Kasami–Lin-type weight results / Reed–Muller subcode structure), plus the two extra syndrome conditions. Subspace-based sets (V∖{0},
 V Δ W) have moments vanishing one step too far (p_{n−3} = 0), so the needed codewords are genuinely non-RM. Next: literature on weights
 d+1, d+2, d+3 in BCH codes with cyclotomic-invariant supports.
§139.83 Literature anchor for split-member existence: IDEMPOTENT low-weight BCH codewords
 A 0/1 vector on F^* with Frobenius-stable support is an IDEMPOTENT of the cyclic algebra F2[x]/(x^M−1). So split members = idempotent
 codewords of weight δ+3 in BCH(k, δ) (δ = n−3) with two extra syndrome conditions (p_δ = 1, Σ1/t = 0).
 Directly relevant literature:
   • Augot–Sendrier, IEEE IT 1994: characterize narrow-sense primitive BCH codes whose designed distance is attained by an idempotent;
     table for δ ≤ 49 (lix.polytechnique.fr/~augot/IEEE_IT94.pdf).
   • Augot–Charpin–Sendrier: locator polynomials of minimum-weight words; Newton-identity method for existence of words of given weight.
   • Kasami–Lin (1972): extended BCH of designed distance d(m,s,i) = 2^{m−1−s} − 2^{m−1−i−s} have minimum distance = designed distance;
     Shany–Berman arXiv:2305.17764 give explicit supports via Gold functions; Shany–Berman arXiv:2408.08218: the generating idempotent is
     a minimum-weight codeword for some BCH codes.
   • Charpin's conjecture d ≤ d_B + 4 (cf. arXiv:1603.07007) — our weight is d + 3, inside that window.
 Plan for (i): adapt the Augot–Sendrier idempotent machinery from weight δ to weight δ + 3 with the extra syndrome constraints, or find a
 Kasami–Lin/Gold-type explicit family whose weight-(δ+3) idempotent words satisfy p_δ = 1 and Σ1/t = 0. (ii) remains separate.
§139.84 Trace/Gold-level-set constructions for split members: moment computation and why single-trace sets fail
 For T = {x ∈ F^* : Tr(x^d) = 1}: 1_T(x) = Tr(x^d) on F (F2-valued), so p_j(T) = Σ_x x^j Tr(x^d) = Σ_l Σ_{x∈F^*} x^{j + d·2^l}
 = #{l : j ≡ −d·2^l (mod M)} (mod 2). Hence the moments of T vanish EXCEPT on the cyclotomic coset of −d: the first nonzero moment is at
 m(−d) := min of the cyclotomic coset of −d mod M.
 Split member needs: n = |T|, first nonzero moment exactly at n − 3, Σ1/t = p_{−1} = p_{M−1} = 0.
 Balanced case gcd(d, M) = 1: n = 2^{k−1}, need m(−d) = 2^{k−1} − 3. The coset of 2^{k−1} − 3 (bit pattern with zeros at positions k−1 and 1)
 contains the smaller rotation 3·2^{k−3} − 1 for k ≥ 4, so m = 3·2^{k−3} − 1 < n − 3: single-trace level sets ALWAYS have their first nonzero
 moment too early. (Consistent with tracecon.py: only k = 3, 4 worked.)
 Next candidates: intersections/unions of trace level sets {Tr(x^{d1}) = c1, Tr(x^{d2}) = c2} (indicator = product of traces: moments live on
 cosets of −(d1 2^a + d2 2^b)), unbalanced Gold/Kasami exponents (|T| = 2^{k−1} ± 2^{(k+e)/2−1}), aiming for first nonzero moment exactly
 at |T| − 3. This is the Augot–Sendrier-type locator/idempotent analysis in our specific weight.
§139.85 Two-trace intersections explain the known split members but stop at k = 7
 twotrace.py (moment criterion, T = {Tr(x^{d1}) = c1, Tr(x^{d2}) = c2}, d_i coset representatives):
   k = 5: deg 6 (e.g. d = 1,5);  k = 6: deg 18 = {Tr(x³) = 0, Tr(x^{15}) = 1}, deg 6;  k = 7: deg 22 = {Tr(x⁵) = 1, Tr(x⁷) = 1};
   k = 8, 9: NONE.
 So the largest split members found (deg 18, 22) are exactly two-trace sets, but the two-trace family does not continue. Existence for large k
 needs more trace conditions (higher-order Boolean structure, |T| ≈ 2^{k−r}) — the moment profile requirement "first nonzero exactly at |T|−3"
 gets harder as |T| grows relative to the coset structure. Assessment: split members may be SPORADIC (k ≤ 7); infinitude unclear.
§139.86 Split members are NOT sporadic: exact linear-algebra search finds degree 46 at k = 8
 linsearch.py: unknowns = indicator of each cyclotomic coset (T = union of cosets); the moment conditions of §139.81 (p_j = 0 for odd
 j ≤ n−4, p_{n−3} = 1, p_{−1} = 0) are F2-LINEAR in these indicators (each coset contributes Σ_{x∈coset} x^j ∈ F_{2^k} = k bits); solve the
 affine system, enumerate the solution space when nullity ≤ 18, keep |T| = n.
   k = 7: degrees 8, 14, 22 (all found);   k = 8: degrees 40, 42, 46 (n ≤ 32 skipped — nullity too large to enumerate, not excluded).
 So the two-trace family's stop at k = 7 (§139.85) was an artifact of that family; split members exist at k = 8 with degree 46 > 22.
 The search is a linear system whose nullity decreases as n grows — exactly the counting heuristic of §139.79 in exact form; it ran out
 of time at k = 9. Infinitude is now strongly supported; a proof = showing the affine system has a weight-n solution for some n → ∞
 (a covering/weight-distribution statement for an explicit binary code built from coset power sums).
§139.87 U = Z certified on the degree-46 split member (k = 8)
 Member (k8cert.py): P | y^{255} + 1, deg P = 46, A exps [0,2,8,14,22,30,34,38,40,42,44] (deg A = 22, dim W = 47, dim E = 94).
 Periods of T0, T1: 16 = 2k (as designed), nilpotency index 6. k8run.py: single-1 idempotent readouts λ(T0^bT1T0^a)^ω, a, b ≤ 17
 (words whose power-period exceeded 4000 skipped; computed with an exact hashed power iteration, idfast.py): rank on F = 47 = dim F − 1 ✓.
 So U = Z on this member, by the idempotent (repetition-progression) criterion — the largest certified member (deg A = 22 vs 10 before),
 giving a thermal window ≈ (2·22)/3 ≈ 14 cells. Split members: degrees 22 (k=7) → 46 (k=8), periods exactly 2k, all certified.
§139.88 Split member of degree 112 at k = 9 — maximal degree roughly doubles with k
 k9.py (same exact linear search, n ∈ [60,140), nullity ≤ 20 enumerated): split member with deg P = 112 at k = 9 (n ≤ 90 skipped by nullity).
 Max degrees found: k = 7: 22, k = 8: 46, k = 9: 112  (≈ 0.17·2^k, 0.18·2^k, 0.22·2^k). Growth is exponential in k, i.e. deg A ≈ c·2^k,
 so certified windows ≈ (2/3)deg A would grow without bound IF (i) continues and (ii) holds on these members.
 Structural observation for a proof of (i): the moment conditions are F2-linear in the coset indicators; the number of independent constraints
 for target weight n is ≈ (number of exponents ≤ n in distinct cosets) · k, while unknowns ≈ 2^k/k; nullity stays positive for n up to a constant
 fraction of 2^k, and the weight constraint is met empirically. A proof needs a weight statement for this affine code (e.g. via MacWilliams /
 character sums over the coset power-sum matrix). Next: certify U = Z on the deg-112 member (dim E ≈ 224 — needs the C pipeline), then theory.
§139.89 U = Z certified on the DEGREE-112 split member (k = 9; deg A = 55) — C pipeline
 Member: A exps [0,2,8,18,20,36,38,56,64,74,92,110] (k9A.txt), P | y^{511}+1, dim W = 113, dim E = 226, dim F = 114.
 C certifier (c/cert3.c): idempotent of a word = Fitting projection onto Im(P^256) along Ker(P^256) (exact, no period search — the hashed
 power iteration skipped most words because their periods exceed 6000). Validated on the deg-46 member: 47/47 (matches Python).
 Degree-112 member: single-1 words (a, b ≤ 19): rank 107/113; adding idempotents of ALL words |w| ≤ 4: 113/113 ✓.  Runtime < 1 s.
 So U = Z on a member with deg A = 55: certified thermal window ≈ (2/3)·55 ≈ 37 cells (previous best ≈ 14).
 Certified split members so far: deg A ∈ {5, 8, 10, 10, 22, 55}; the window grows ~ (2/3)·0.2·2^k per member.
§139.90 k = 10: no split member found yet (search method limit, not a negative result)
 Exhaustive enumeration needs nullity ≤ 20; at k = 10 the affine solution space for n ∈ [150, 258] has nullity 46 → 14, and for n > 258 the
 system is inconsistent. Random sampling (2^20 samples per n, k10r.py) found no weight-n solution: random solutions concentrate near weight
 ≈ |F^*|/2 ≈ 512, so weight ≈ 0.2·2^k is a far tail — finding it is a LOW-WEIGHT CODEWORD problem (information-set decoding / Stern),
 not sampling. For n with nullity ≤ 20 (n ≥ 240) exhaustive enumeration found nothing. So k = 10 is open: either split members of degree
 ≈ 200 exist only at the low-weight tail (need ISD), or the max degree at k = 10 is < 240 and lies in the 150–238 band.
 Implication for (i): the growth 22 → 46 → 112 is established for k = 7, 8, 9; k = 10 needs a weight-targeted solver.
§139.91 k = 10: Prange-type low-weight solver reaches the right weight range, no exact hit yet
 c/isd.c: random column order + Gaussian elimination + sparse random free variables on the affine moment system (k10dump.py exports it).
 Lowest weighted weights found (target n in parentheses): 165 (168), 191 (194), 156 (150), 160 (152), 170–200 for n ∈ [154, 192].
 So solutions of weight ≈ n exist in the solution space (weights at and BELOW the targets 168, 194 occur), but the exact equality
 Σ sizes·x = n has not been hit (weights move in steps of the coset sizes 10, 5, 2, 1). This strongly suggests k = 10 split members of
 degree ≈ 150–200 exist; an exact hit needs a smarter local search (flip small sets of free variables around a low-weight base solution
 to adjust the weight by the needed amount). Not a negative result.
§139.92 k = 10 still unresolved; both solvers validated on the known k = 9 instance
 c/anneal.c: simulated annealing over the nullspace coordinates (exact affine parametrisation) targeting weighted weight = n.
 Validation: on k = 9, n = 112 both anneal.c and isd.c find the known split member within seconds.
 k = 10, n ∈ {150,…,224}: no exact hit from either (nullity 20–46; nullspace generators are dense, so single moves change the weight by
 ≈ 100 and the landscape is rough). Status: k = 10 split members of degree 150–238 are neither found nor excluded; the evidence (low-weight
 solutions at 156–200) is suggestive only. The growth record for (i) remains k = 7, 8, 9 → 22, 46, 112.
§139.93 Structural form of split members: weights of trace sums (route to a proof of (i))
 Any Frobenius-invariant 0/1 function on F^* is a sum of trace monomials: 1_T = f_D := Σ_{d∈D} Tr(x^d) (D ⊂ coset representatives; checked:
 the deg-112 member's indicator lies in span{Tr(x^d)}; it is NOT an intersection of ≤ 3 trace level sets).
 Moments of f_D (full-size cosets): p_j(T) = Σ_x x^j f_D(x) = Σ_{d∈D} [j ∈ coset(−d)] (mod 2). Hence, with μ(d) := min coset rep of −d mod M:
   split member ⟺  wt(f_D) = 3 + μ_min,  μ_min := min_{d∈D} μ(d) attained an ODD number of times,  1 ∉ coset-set of D (p_{−1} = 0),
   n = wt(f_D) even.
 Since −d is the bitwise complement of d, μ(d) is LARGE exactly when d has SMALL binary weight. So D must consist of low-binary-weight
 exponents ⇒ f_D is a LOW-DEGREE Boolean function (algebraic degree = max binary weight in D), and the condition is a statement about the
 Hamming weight of a low-degree trace polynomial: wt(f_D) = 3 + μ_min ≈ 2^{k−1} − 2^{k−1−g} + 2 (g = gap structure of D).
 Quadratic D (weight-2 exponents): weights are 2^{k−1} or 2^{k−1} ± 2^{k−1−h/2} (rank theory) — the "+2" offset is unattainable, consistent with
 the two-trace sets needing degree ≥ 3 (Tr(x⁵)·Tr(x⁷) is cubic+). So (i) ⟺ existence, for infinitely many k, of CUBIC (or low-degree) trace
 sums with prescribed weight 3 + μ_min — a question about weight distributions of punctured Reed–Muller-type codes R(3,k)/cyclic codes,
 where explicit families (Kasami–Welch-type cubics) with computable weights exist. Next: search cubic D at k = 8, 9, 10 with the weight
 formula, then look for an infinite family.
§139.94 Trace-sum form validated; small low-degree D do not reach k ≥ 8
 The k = 7 deg-22 member decomposes as f_D with D = {3, 5, 9, 19, 27} (binary weights 2,2,2,3,4; μ = 31,47,55,27,19): μ_min = 19 = n − 3 ✓,
 attained once ✓ — the §139.93 criterion holds exactly, and the minimum is carried by the weight-4 exponent 27 (Boolean degree 4).
 Search over D ⊂ {binary weight ≤ 4, full cosets, 1 ∉ D}, |D| ≤ 5, weight criterion wt(f_D) = 3 + μ_min (quart.py):
   k = 7: recovers exactly the deg-22 member;  k = 8, 9, 10: none.
 So the known k = 8, 9 members (deg 40–46, 112) need |D| ≥ 6 and/or higher-degree terms. The criterion is right; an infinite explicit family
 needs a structured choice of D (e.g. D = all exponents of a given binary-weight profile, or Kasami/Welch-type exponent sets) with a
 computable weight. Not found yet.
§139.95 Trace-sum decompositions of the known split members; small-D search incl. subfield cosets
 decomp.py (subfield traces for short cosets):
   k = 7, n = 22:  D = {3, 5, 9, 19, 27}            binary weights 2,2,2,3,4   μ_min = 19 at 27.
   k = 8, n = 46:  D = {3,5,19,37,45,51,53,85}      weights 2,2,3,3,4,4,4,4    μ_min = 43 at 53.
   k = 9, n = 112: D = {3, 5, 41, 73, 75}           weights 2,2,3,3,4 (73 a short F_8-coset)   μ_min = 109 at 75.
 Bug fixed: earlier searches excluded short (subfield) cosets; with them (quart2.py, |D| ≤ 6, binary weight ≤ 4):
   k = 7: the deg-22 member; k = 9: the deg-112 member; k = 8, 10: none with |D| ≤ 6;  k = 11 (D ⊇ {3,5}, |D| ≤ 6): none.
 Pattern: D always contains the Gold exponents 3, 5, and the minimum μ is carried by ONE binary-weight-4 exponent; Boolean degree 4.
 An explicit infinite family would need a rule for D (weight-3/4 exponents as functions of k) with a provable weight — not found; k = 11
 small-D search negative. (i) remains open; evidence k = 7, 8, 9.
§139.96 Exact reformulation as a code search; split members are RARE (unique at k = 9, n = 112)
 In the trace basis the moment conditions are not equations but a SUPPORT restriction: D ⊂ S_n := {d ≠ 1 : μ(d) ≥ n − 3}, with an odd number
 of d at μ = n − 3, and then the only remaining condition is wt(f_D) = n. So split members of degree n ⟺ codewords of weight exactly n in the
 binary code spanned by {Tr(x^d) : d ∈ S_n} (with the odd-boundary condition).
 Exhaustive enumeration (ex10.py, all 2^{|S_n|} combinations, |S_n| ≤ 20):
   k = 9:  n = 94, 96, 106, 110, 120, 174 → 0;  n = 112 → EXACTLY ONE solution (the known member).
   k = 10: n = 240, 248, 346, 350, 366 → 0.  (n ≤ 238 has |S_n| ≥ 21: Lee–Brickell search lb10.py found nothing; not exhaustive.)
 So split members are rare objects (unique where found at k = 9), not a dense family — the counting heuristic of §139.79 overestimated.
 Infinitude (i) is genuinely in doubt. The degrees found (22, 46, 112) may be sporadic. Honest status of the split route: certified
 members up to deg A = 55, but no evidence of an infinite family beyond k = 9.
§139.97 Original family: U = Z certified on 18/18 random members up to deg A = 60
 sweep.sh: random A with A_0 = 1, top term y^{2degA}, other even exponents w.p. 0.3; two members each at deg A = 12, 16, 20, 24, 30, 36, 44,
 52, 60; C certifier (Fitting-projection idempotents). All 18 pass (rank on F = dim F − 1):
   deg A ≤ 36: single-1 words (a, b ≤ 12) already suffice;  deg A = 44, 52, 60: all words |w| ≤ 4–6 needed.
 Largest certified: deg A = 60, dim F = 124 ⇒ thermal window ≈ (2/3)·60 = 40 cells. Runtime seconds per member.
 So in the ORIGINAL family the certificate passes generically (no failures observed); what is missing for C8 is a proof that it holds for an
 infinite sequence of members (the Frobenius-orbit statement), not new members. The split route (§139.77–96) is not needed for evidence.
§139.98 Candidate proof strategies for the last step, assessed (no new computation)
 (1) Probabilistic/generic: show the bad set of A (some nonzero short-string state x ∉ Z killed by all idempotent readouts) is "small" for each
     degree. Obstacle: coefficients live in F2 — no Schwartz–Zippel over a large field; the condition is a rank-deficiency over F2 of a matrix
     whose entries are idempotents (Fitting projections), which are not polynomial in A. Would need a lift to F_{2^r}-coefficients (A over an
     extension) — changes the circuit family (qubit → qudit-like), probably not allowed.
 (2) Induction on deg A (A ↦ A + y^{2m}): killed by §139.74 (readouts are global in A).
 (3) Explicit sub-family with known factorization of y²τ: split route — rare (§139.96); monomial A — uncontrolled (§139.75).
 (4) Frobenius-orbit statement head-on: per irreducible factor F | y²τ, the K-module is F2[x]/(x^{deg F} − 1); need the explicit low-rank
     idempotent readouts to generate the dual of each block modulo the (x−1)-collapse. Requires knowing where the readouts' F-block components
     lie relative to the Frobenius-cyclic submodules — an equidistribution/normal-element statement for specific explicit elements of F2[y]/F.
     This is the genuine open core; no known theorem covers it.
 Conclusion: C8 = proved reduction + one open normal-element-type statement; extensive certification (U = Z on every member tested, deg A ≤ 60).
§139.99 Frontier attack: make the Frobenius-orbit step LOCAL via uniserial blocks; abundant 2-power members
 Module picture: F*/Z^⊥ is a module over F2[H0] (H0 = ⟨T0|_F⟩, acting via K); its blocks are F2[x]/(x^{n_F} − 1), one per irreducible factor F | y²τ
 (n_F = deg F) plus the 1-dim {0,∞} block. The single-1 readouts {λe_N} generate everything ⟺ for every irreducible φ | x^{n_F} − 1 (every block,
 every "layer"), some λe_N has nonzero φ-top component. Only the (x − 1)-layer is a TRACE (Σ over the roots of F), and traces of residues are
 computable by the residue theorem from the boundary points y = 0, ∞ — i.e. LOCALLY (the §136.3 mechanism). Other φ-layers are character sums.
 If every n_F is a power of 2 then x^{n_F} − 1 = (x + 1)^{n_F}: every block is uniserial with the (x−1)-layer as its ONLY top layer ⇒ spanning
 reduces to: the trace components (one bit per block) of the readouts λe_N span F2^{#blocks} — a finite LOCAL computation at y = 0, ∞.
 Frequency (random A, galois factorization): members whose y²τ has only 2-power-degree factors: deg A = 8: 15/300; 12: 1/300; 16: 10/300;
 24: 0/300; 32: 3/300; 48: 0/299. Striking pattern: deg A = 2^{m−1} ⇒ y²τ = (y² + y + 1)·Q with Q IRREDUCIBLE of degree 2^m (all examples).
 Plan: (a) prove the local trace-spanning statement for "2-power members" (this would make (ii) a theorem on that subfamily);
 (b) infinitude of 2-power members = an irreducibility statement for Q = y²τ/(y²+y+1) with constrained coefficients (Hansen–Mullen type; likely
 open), giving C8 CONDITIONAL on (b) with everything else proved. Next: (a).
§139.100 (a) for 2-power members reduces to a 2-dimensional nonvanishing on the T0-fixed space
 Checked (cert3): U = Z on the 2-power members A(z) = [0,2,3,5,6,7,8] (deg A 8, y²τ = (y²+y+1)·Q16), [0,4,…,16] (deg A 16, Q32), and
 [0,6,8,9,12,19,21,24,26,30,32] (deg A 32, Q64) — single-1 words suffice (19/19, 35/35, 67/67).
 Structure (fixcrit.py): T0|_F is UNIPOTENT (order 32, 64 — a 2-power, as predicted by the uniserial blocks). For a unipotent generator h, a set of
 functionals generates F*/Z^⊥ as an F2[⟨h⟩]-module ⟺ their restrictions to Fix := ker(h − 1) span Fix*/(Z∩Fix)^⊥.
 Measured: dim Fix = 3 (= number of blocks: {0,∞}, y²+y+1, Q), Z∩Fix = ⟨(0,y)⟩, and rank{λ e_N|_Fix : N} = 2 = target, using only N ≤ 39.
 So on this subfamily the whole separation step is: two explicit readouts λ e_N, λ e_{N'} are independent on the explicit 3-dim space
   Fix = {(c·1, h) : Kh + h = c·1}  (spanned by (0,y), (0, h_{y²+y+1}) — the dlog of the quadratic factor — and one vector with c = 1).
 This is a closed-form, LOCAL-able statement (fixed vectors are dlog's of the factors; readouts of T1-moves on them reduce via the residue theorem).
 Next: compute λ e_N on these three vectors in closed form for general Q (prove the 2×2 determinant ≠ 0).
§139.101 The T0-fixed space is explicit: Fix = Y(⟨τ + y, h₁, y⟩); the readouts realizing the 2×2 are found
 fixvals.py (deg A 8 and 16 two-power members): every fixed vector has f = 0, i.e. Fix ⊂ Y-axis, with basis
   Y(τ + y)  [τ + y = A(y²) + y^{−2}, the even part of τ],   Y(h₁)  [a second K-fixed vector],   Y(y)  [= Z ∩ Fix].
 Proof that Y(τ + y) is fixed (all members): T0 Y(h) = Y(Kh) and, for even h = A(y²) + y^{−2}, Λh = A(y) + y^{−1}, so
   K h = (A + y^{−1})·Λh + Λ(yh) = (A + y^{−1})² + 0 = A(y²) + y^{−2} = h. ∎
 Readouts λ(T1T0^N)^ω on (Y(τ+y), Y(h₁), Y(y)), N = 0..23 (deg-8 member): N = 0 → (1,0,0), N = 3 → (1,1,0), N = 11 → (0,1,0); the Y(y) column
 is always 0 (Z ✓). So {N = 0, N = 3} already give rank 2 = target.
 Remaining closed-form tasks on the 2-power subfamily: (1) λE1·Y(τ + y) = 1 for every member (E1 = T1^ω; readout of T1^R on Y(τ+y) =
 a_0-moments of s := Λ(τ+y) = A(y) + y^{−1} under the K/L words — a single explicit sum); (2) identify h₁ (dlog of the quadratic factor
 y²+y+1, up to the K-fixed span) and one N with λe_N·Y(h₁) = 1. Both are explicit finite computations in K, L on low-degree inputs.
§139.102 Task (1): λE1·Y(τ + y) = 1 holds on EVERY member tested (25/25 random), with a reduction to orbit sums
 e1tau.py: random A (deg A 3–14, A_0 = 1): λ·T1^ω·Y(τ + y) = 1 in all 25 cases — not special to 2-power members.
 Reduction (3-state automaton, all members): T1Y(h) = Δ(Lh), T1Δ(x) = Δ(Lx) + X(Kx), T1X(x) = X(Kx). With h = τ + y, s := Lh = A(y) + y^{−1}
 (a_0(s) = A_0 = 1), R a multiple of p ≥ ν, K^R = I:
   λT1^R Y(h) = a_0(L^{R−1}s) + Σ_{i=1}^{R−1} a_0(K^i L^{R−1−i} s) = 1 + Σ_{i=1}^{R−m0} a_0(K^i·1) + Σ_{j=0}^{m0−2} a_0(K^{−1−j} L^j s).
 So task (1) ⟺ Σ_{i=1}^{R−m0} a_0(K^i 1) + Σ_{j=0}^{m0−2} a_0(K^{−1−j}L^j s) = 0. Known: Σ_{i=0}^{R−1} K^i 1 = 0 (from Γ1 = 0, §139.63); and
 (*) KΓ + ΓL = L + π applied to the K-fixed h gives KΓh + Γs = s + 1. Closing (1) = combining these into the needed a_0-identity. In progress.
§139.103 Task (1) partial: h = τ + y = s² and a recursion for Γ; the general "a_0Γ = a_0 on K-fixed vectors" is FALSE
 (a) h = A(y²) + y^{−2} = (A(y) + y^{−1})² = s², so Lh = s and Kh = (A + y^{−1})s + Λ(ys²) = s² (K-fixedness re-derived).
 (b) Γ_n := Σ_{i<n} K^iL^{n−i} satisfies Γ_{n+1} = KΓ_n + L^{n+1} (top-right of T1^{n+1} = T1·T1^n), so Γ = Γ_R = KΓ_{R−1} + π, and
     Γh = Σ_{i<R}K^iL^{R−1−i}s = K^{−1}s + Γ_{R−1}s = K^{−1}(s + 1 + Γs)   (a_0(s) = 1).
     Hence task (1) ⟺ a_0(K^{−1}(s + 1 + Γs)) = 1, equivalent to (*) applied to h — no new information yet.
 (c) gfix.py: a_0(Γx) = a_0(x) fails on 11 of 56 K-fixed vectors (15 random members) — so task (1) is specific to x = s², not a general
     property of K-fixed vectors. A proof must use that h is a SQUARE (the Frobenius structure L(s²) = s).
§139.104 Task (1) recast: equivalent to λE1·Δ(s²) = 0 (D-fixed diagonal state)
 E1(f, 0) = (f, 0), so λE1X(h) = a_0(h) = A_0 = 1 for h = s² = τ + y. Since Δ(h) = X(h) + Y(h):
   task (1) [λE1Y(h) = 1]  ⟺  λE1Δ(h) = 0.
 Δ(h) is fixed by D = T0 + T1 (DΔ(h) = Δ(Kh) = Δ(h)), and T1X(s²) relations: T0X(h) = Δ(s) = T1Y(h); T1Δ(h) = Δ(s) + X(h), so (E1T1 = T1E1)
   λT1E1Δ(h) = λE1Δ(s) + 1.
 Not yet closed: E1 commutes with T1 but not with D, so D-fixedness of Δ(h) does not transfer through E1 directly. Recorded as the cleanest form.
§139.105 Task (1) reduced to a finite telescoping identity; key Frobenius identity K(u²) = s·u
 Via the 3-state formula, λE1Δ(h) = Σ_{i=1}^{R−1} a_0(K^i L^{R−1−i} s) (verified = 0 on 4 random members, seqt.py). Using Σ_{i<R} K^i 1 = 0 and
 L^j s = a_0(s)·1 = 1 for j ≥ m0, this becomes the FINITE statement
     task (1)  ⟺  Σ_{j=1}^{m0−1} a_0( K^{−j}(1 + L^{j−1}s) ) = 1,      s = A(y) + y^{−1}.
 New identity (all members, exact): for any Laurent u,  K(u²) = (A + y^{−1})·Λ(u²) + Λ(y u²) = s·u + 0 = s·u.  Hence K^{−1}(s·u) = u², and in
 particular K(s²) = s² (the fixed vector), K^{−1}(s) = 1·… (u = 1: K(1) = s ⇒ K^{−1}(s) = 1).
 So K^{−1} is explicit on the ideal s·(Laurent): it is "divide by s, then square". The terms K^{−j}(1 + L^{j−1}s) unwind by repeated
 division by s where possible; the remaining non-divisible parts are what must sum to 1. This is a short explicit computation — next.
§139.106 Explicit inverse of K: K^{−1}u = u²/y + (kernel correction yτ·v²)
 For odd x, Λx = 0, so K x = Λ(yx). Taking x = u²/y (odd): K(u²/y) = Λ(u²) = u. Hence on all Laurent series K(u²/y) = u, and on the window W
     K_W^{−1}(u) = u²/y + yτ·v²   for the unique v making the right side lie in W   (ker K = yτ·squares, §139.7).
 Examples: K(y^{−1}) = 1 ⇒ K^{−1}(1) = y^{−1} (already in W, v = 0);  K(u²) = s·u (§139.105).
 First term of task (1): j = 1: K^{−1}(1 + s) = y^{−1} + 1 ⇒ a_0 = 1. So task (1) ⟺ Σ_{j=2}^{m0−1} a_0(K^{−j}(1 + L^{j−1}s)) = 0.
 With the explicit inverse (square/y plus a yτ·v² window correction, a_0(u²/y) = 0 always since u²/y is odd), each term is
 a_0(yτ·v_j²) = [y^{−1}](τ v_j²) — a boundary (y = 0) coefficient of the window correction. So task (1) is a statement about the
 window corrections v_j only — a local computation at the low-degree end. Next: compute v_j.
§139.107 Boundary formula: a_0∘K_W^{−1}(u) = u_{−1} + u_{−2}   (all members)
 K_W^{−1}u = u²/y + yτ·v². Since yτ = y·a + y² + y^{−1} (a = A(y²), a_0 = 1) and v² is even:
   a_0(yτ v²) = [y^0](y² v²) = [y^{−2}](v²) = v_{−1}   (the y·a and y^{−1} parts give odd exponents);  a_0(u²/y) = 0 (odd).
 The low end fixes v: u²/y has y^{−5}, y^{−3} terms u_{−2}, u_{−1} (outside W ⊂ [−2, 2d]); yτv² contributes v_{−2} at y^{−5} and v_{−1} + v_{−2}
 at y^{−3} (from y^{−1}·v_{−1}² y^{−2} and y·a_0·v_{−2}² y^{−4}). Cancelling: v_{−2} = u_{−2}, v_{−1} = u_{−1} + u_{−2}. Hence
     a_0(K_W^{−1}u) = u_{−1} + u_{−2}.
 Check: u = 1 + s ⇒ s = A + y^{−1}: u_{−1} = 1, u_{−2} = 0 ⇒ 1 ✓ (matches §139.106).
 Iterating needs v_0 (fixed by the HIGH end of the window), so a_0∘K^{−j} for j ≥ 2 mixes both boundary ends: not yet closed.
§139.108 Task (1): terms j ≥ 2 are polynomials; remaining dependence is the high-end coefficient v_0
 L s = Λ(A + y^{−1}) = Λ(A), so w_j := 1 + L^{j−1}s = 1 + Λ^{j−1}(A) for j ≥ 2 — polynomials with zero constant term and no negative powers.
 With β := a_0∘K^{−1} = (u ↦ u_{−1} + u_{−2}) (§139.107): β(w_j) = 0, and a_0(K^{−j}w_j) = β(K^{−(j−1)}w_j).
 For a polynomial w (w_{<0} = 0) the low-end correction vanishes (v_{−2} = v_{−1} = 0), so [y^{−1}](K^{−1}w) = w_0 + v_0 and [y^{−2}](K^{−1}w) = 0,
 where v_0 is fixed by the HIGH end of the window (cancelling u²/y above y^{2d} with yτ·v²). So every term of task (1) reduces to high-end
 window-correction coefficients — the dependence on all of A re-enters exactly there. Task (1) holds on every tested member but its proof
 needs control of the high-end corrections (a degree-2d boundary computation at y = ∞). Pausing this sub-route.
§139.109 New-idea attempt: lacunary family A = A_low + z^{2^m} (self-similar Cartier cascade) — readouts NOT stable in m
 Idea: with a single far top term z^{2^m}, Λ maps y^{2^{m+1}} → y^{2^m} → … deterministically, so the high-end window corrections should be a
 self-similar cascade, making the idempotent readouts stable (or periodic) in m and enabling induction on m.
 Test (lacun.py, short strings W = 2, single-1 words a, b ≤ 3): readout tables for m = 3, 4, 5 with A_low = 1 + z and 1 + z + z² are pairwise
 DIFFERENT. The idempotent ω-power still runs the full Frobenius cycles of the roots of y²τ, which change with m. Killed as stated
 (stability of values); ranks/certificates still pass. Records: the global dependence is through the root structure of y²τ, not through the
 window ends specifically.
§139.110 Why every route hits "global in A": a structural explanation (meta)
 Thermality needs J → ∞ pairwise anticommuting copies, i.e. control of c(·) along an infinite progression. Any progression's differences form an
 infinite set of words; linear certificates arise only through idempotents e = P_b^ω (the repetition criterion) — and conversely if λP_b^k x = 1
 for all k then P_b^k x stays in an affine set, forcing control of the recurrent (Fitting) part of P_b. The recurrent part of any word operator
 lives on the Frobenius-periodic part of W (log forms at roots of y²τ, K = inverse Frobenius on residues). Hence: ANY certificate for unbounded J
 must evaluate functionals on the Frobenius-recurrent part — information about the Galois orbits of the roots of y²τ. Local (boundary y = 0, ∞)
 data alone can only see trace-type layers ((x−1)-layers), which is exactly what the uniserial 2-power idea exploited (§139.99).
 Consequence: an unconditional C8 for an explicit infinite family needs EITHER (α) an infinite family where all Frobenius layers are trace-type
 (2-power factor degrees — existence = Hansen–Mullen-type open problem), OR (β) a normal-element/equidistribution theorem for the explicit
 low-degree functionals relative to the roots of y²τ. Both are number theory beyond the current toolkit. The natural deliverable is a theorem
 conditional on (α) [with the local 2-power argument completed] — tasks (1), (2) of §139.101.
§139.111 The trace-layer statement holds on GENERAL members (14/14) — the local part is universal
 fixall.py: 14 random members (deg A 3–10). Fix := ker(T0 − 1) on F has dim 3–5 (= 1 + #Frobenius orbits of K-fixed log forms, i.e. the trace
 layers), Z∩Fix = 1, and rank{λ e_N|_Fix : N ≤ 29} = dim Fix − 1 in every case.
 Interpretation: the (x−1)-layer (trace-layer) part of the spanning problem is solved by the single-1 readouts on EVERY member, not just 2-power
 ones. This is the part reachable by local (boundary/residue) arguments. For 2-power members it is the whole problem (§139.100); for general
 members the remaining non-trace layers carry the global Frobenius content (§139.110).
 Target theorem (local, all members): rank{λe_N|_Fix} = dim Fix − 1, where Fix = Y(K-fixed vectors) ⊕ ⟨c-branch⟩ — K-fixed vectors are the dlogs
 of the irreducible factors (Y(τ + y) = Y(s²) being the dlog-sum combination). Proving it ⇒ (ii) on the 2-power subfamily ⇒ C8 conditional on (α).
§139.112 Local (trace-layer) theorem: no universal small set of N; residue/Cartier view of the needed functional
 fixmin.py (14 members): the smallest N_max with rank{λe_N|_Fix : N ≤ N_max} = target ranges over 1, 2, 3, 4, 5, 7, 12 — member-dependent.
 So the local theorem cannot be proved by evaluating a fixed finite list of readouts; it needs a structural argument over all N.
 Useful formulation: on K-fixed h, the N = 0 readout is ψ(h) = a_0(Γh). In the differential model, with τ = y + s² (s = A + y^{−1}) and ω_F := dlog F
 (Cartier-fixed), L acts on h_F dy/y = τ·ω_F as C((y + s²)ω_F) = C(yω_F) + s·ω_F — so the readouts of K-fixed vectors are Cartier iterates of
 y·dlog F, a residue-computable object at the roots of F and at 0, ∞. Next: compute ψ(h_F) = a_0(Γh_F) via this Cartier formula.
§139.113 Structure of ψ := a_0∘Γ on K-fixed vectors: it is the "dy/y-coordinate" (residue at 0/∞)
 K-fixed vectors (§139.24): h_F := (P/F)F'/y ↔ dlog F (one per irreducible factor F of P = y²τ) and τ ↔ dy/y; Σ_F h_F = y (§139.25).
 psiF.py (27 factors over 10 random members): ψ(h_F) = a_0(Γh_F) = 0 for EVERY factor F (while a_0(h_F) = F_1 varies), and ψ(τ + y) = 1 (§139.102),
 ψ(y) = 0 ⇒ ψ(τ) = 1. So on the K-fixed space ψ is exactly the coefficient of the dy/y basis vector τ:
     ψ(c·τ + Σ_F c_F h_F) = c.
 This is the shape of a residue identity: Γ built from Cartier operators; dlog F has residues only at roots of F, dy/y only at 0 and ∞; a_0 is a
 residue at 0. Conjecture (residue form): ψ(h) = Res_{y=0}(ω_h) for the log form ω_h = h dy/(yτ) — which is 0 for dlog F and 1 for dy/y.
 If proved, task (1) follows (ψ(τ + y) = ψ(τ) = 1). Task (2) then needs further readouts (N ≥ 1) that separate the h_F among themselves (mod Σh_F = y).
§139.114 Exact form of ψ: a_0(Γx) = x_{−2} for every K-fixed x (56/56 verified); reduction
 Res_0 of the log form ω_x = x dy/(yτ) equals [y^{−2}](x/P)·… = x_{−2} (P = y²τ, P(0) = 1, x has no terms below y^{−2}). So the residue conjecture
 of §139.113 is: ψ(x) = x_{−2} on Fix(K). gfix2.py: 56 K-fixed vectors (15 random members) — 0 violations.
 Proof reduction: with β := a_0∘K^{−1} = (u ↦ u_{−1} + u_{−2}) (§139.107), apply β to (*) KΓx = Lx + a_0(x)·1 + ΓLx:
     a_0(Γx) = β(Lx) + a_0(x)β(1) + β(ΓLx) = x_{−2} + 0 + β(ΓLx)        ((Lx)_{−1} = x_{−2}, (Lx)_{−2} = x_{−4} = 0, β(1) = 0).
 So ψ(x) = x_{−2} on Fix(K)  ⟺  β(ΓLx) = 0 for K-fixed x. Low-coefficient transfer rules (exact): (Kx)_{−2} = x_{−2}, (Kx)_{−1} = x_0 + x_{−2},
 (Lx)_{−1} = x_{−2}, (Lx)_{−2} = 0; but (Kx)_0 = x_0 + x_2 + x_{−1} climbs, so the remaining claim again couples to higher coefficients.
§139.115 Residue-model attempt for ψ(x) = x_{−2}: Cartier preserves residues, but the τ-twist blocks closure
 Models: K ↔ Cartier C on ω_u = u dy/(yτ); L ↔ C on η_u = u dy/y = τ·ω_u; a_0(z) = Res_0(z dy/y). In the η-model K^i acts as η ↦ τ·C^i(η/τ),
 so each term of ψ(x) = a_0(Γx) is Res_0( τ·C^i( C^{R−i}(η_x)/τ ) ). Cartier preserves residues (Res C(ω) = Res(ω)^{1/2} = Res(ω) over F2), but
 the outer multiplication by τ = y + s² does not commute with C: s²C^i(β) = C^i(s^{2^{i+1}}β) is fine, y·C^i(β) is not. The y-part of τ (the τ' = 1
 term) is exactly what breaks a one-line residue proof. Status: ψ(x) = x_{−2} on Fix(K) verified 56/56, unproved.
§139.116 Universal identity: the y^0-row of Γ is exactly e_{−2}, i.e. a_0(Γx) = x_{−2} for ALL x ∈ W (20/20 members)
 a0gam.py / gam0.py: on 20 random members the row of Γ (top-right block of E1 = T1^ω) at y^0 has support {y^{−2}} only. (The §139.114 restriction to
 K-fixed x was unnecessary; mu.py found the obstruction μ = 0 identically.)
 Consequences: task (1) is immediate from it — ψ(τ + y) = (τ + y)_{−2} = 1 and ψ(h_F) = 0 (h_F starts at y^{−1}).
 Also: λE1(f, g) = a_0(f + Γg) = a_0(f) + g_{−2} — the N = 0 idempotent readout is an explicit LOCAL functional.
 Proof structure (partial): Γ = Σ_{j=1}^{R} K^{−j}L^j (K^R = I). The j = 1 term is a_0K^{−1}L = β∘L = e_{−2} exactly (β = e_{−1} + e_{−2}, (Lx)_{−1} = x_{−2},
 (Lx)_{−2} = 0). So the identity ⟺ Σ_{j=2}^{R} a_0∘K^{−j}∘L^j = 0 on W. Checked by hand for x = 1: Σ_{j=2}^{R} K^{−j}1 = K^{−1}1 = y^{−1} (orbit sum 0),
 a_0 = 0 ✓. General x: the terms with j ≥ m0 give a_0(x)·a_0(Σ K^{−j}1) and the finitely many j ∈ [2, m0) remain — next.
§139.117 Low rows of Γ and an induction proving a_0∘Γ = e_{−2} modulo ONE row identity
 gamlow.py (6 members): rows of Γ at y^{−2}: 0;  at y^{−1}: e_{−2};  at y^0: e_{−2}. I.e. (Γz)_{−2} = 0, (Γz)_{−1} = z_{−2}, (Γz)_0 = z_{−2}.
 Induction (on L-height; base z = c·1: Γ1 = 0): write Γz = K^{−1}w, w := Lz + ΓLz + a_0(z)·1 (from (*)), and use the exact low-end rules for K^{−1}
 (§139.107): [y^{−2}]K^{−1}w = w_{−2}, [y^0]K^{−1}w = w_{−1} + w_{−2}. With (Lz)_{−2} = 0, (Lz)_{−1} = z_{−2}:
   (Γz)_{−2} = (ΓLz)_{−2} = 0                                    (induction)
   (Γz)_0   = z_{−2} + (ΓLz)_{−1} + (ΓLz)_{−2} = z_{−2} + (Lz)_{−2} + 0 = z_{−2}   — provided the y^{−1}-row identity holds for Lz.
 So a_0∘Γ = e_{−2} (hence task (1)) ⟸ the y^{−1}-row identity (Γu)_{−1} = u_{−2} (needed only for u ∈ Im L, where it reads (Γu)_{−1} = 0).
 The y^{−1} row is the one coefficient that K^{−1} ties to the HIGH end (v_0 in §139.107); it is the single remaining local/global interface.
§139.118 The y^{−1}-row identity: the two available relations coincide (no closure)
 From (*) read at y^{−1}: (ΓLz)_{−1} = (KΓz)_{−1} + (Lz)_{−1} = (Γz)_0 + (Γz)_{−2} + z_{−2}   (using (Kx)_{−1} = x_0 + x_{−2}).
 Combined with the K^{−1}-route relation (Γz)_0 = z_{−2} + (ΓLz)_{−1} + (ΓLz)_{−2} (§139.117) this yields only (ΓLz)_{−2} = (Γz)_{−2} — the two relations
 are the same identity (*), so they cannot pin down the y^{−1} row on their own. Independent input is required: the idempotence E1² = E1 and
 T1E1 = E1T1 are both already encoded in (*) and Γπ = 0. The remaining information is the explicit form Γ = Σ_{i<R}K^iL^{R−i} with R ≥ m0 — whose
 y^{−1} row involves (K^{i−1}x)_0, which climbs through the window (or, via K^{−1}, the high-end correction v_0).
 Status: a_0∘Γ = e_{−2} (task (1)) verified 20/20, proved modulo the y^{−1}-row identity; that identity is the precise local/global interface.
§139.119 The y^{−1}-row identity is not a finite-n identity (kills induction on n)
 Computed Γ_n = Σ_{i<n}K^iL^{n−i} via Γ_n = KΓ_{n−1}+L^n for n = 1..39 on 5 random members and tested (Γ_n u)_{−1} = 0 for u ∈ Im L
 (rowrec.py). It FAILS for almost every n ≥ 2; it holds only on sporadic n, e.g. on A-support {0,1,3,5,6} the pattern is periodic with period 5.
 So the identity holds at the idempotent exponent R because R is idempotent (E1 = T1^R a projection), not by any recursion in n.
 Consequence: any proof of a_0∘Γ = e_{−2} must use the idempotence of E1 itself (equivalently the Fitting decomposition of T1, i.e. the
 period of T1 on its invertible part — Frobenius-orbit data again). Local row recursions (§139.117–118) cannot close it, by this computation.
 Task (1) therefore sits behind the same number-theoretic wall as §139.110, not on the local side of it. Remaining honest route: express Γ
 through the Fitting projection directly, Γ = (top-right of the projection onto Im T1^∞ along Ker T1^∞), and read row −1 from the structure
 of Ker T1^∞ (the nilpotent part), which IS local (Cartier nilpotence near y = 0). This is the next attack.
§139.120 THEOREM (Fitting series for Γ; no periodicity data). For every member,
   Γ = Σ_{j≥1} K^{−j} L^j (1 − π)   (finite sum).
 Proof. E1 = [[I,Γ],[0,π]] is the Fitting projection of T1, so Ker T1^∞ = Ker E1 = {(Γg, g) : g_0 = 0}. L = Λ preserves {g_0 = 0}
 ((Λg)_0 = g_0) and is nilpotent there (every monomial y^k, k ≠ 0, in the window reaches an odd exponent or leaves the window under
 halving). K is invertible on W. For (f,g) ∈ Ker T1^∞ the first component of T1^n(f,g) is K^n f + Γ_n g = 0 for n ≥ nilpotency index,
 so f = K^{−n}Γ_n g = Σ_{j=1}^{n} K^{−j}L^j g. Together with Γ·1 = 0 this is the formula. ∎  (Checked against the C/idfast idempotent, 5/5.)
 This corrects §139.119's conclusion: the STABLE Γ is a local, R-free object; the failure of the identity at generic n is only because
 Γ_n ≠ Γ off the Fitting exponent. Supporting facts proved: (Kx)_{−2} = x_{−2}, hence (K^{−j}x)_{−2} = x_{−2}; (Λx)_{−2} = 0.
 Status of task (1): a_0Γg = g_{−2} + (ΓLg)_{−1} (from a_0K^{−1} = e_{−1}+e_{−2}); so still need (Γh)_{−1} = 0 on h ∈ L(ker π).
 With the series, (Γh)_{−1} = Σ_j (K^{−j}L^jh)_{−1}; the obstruction is now concrete: row −1 of K^{−1} is e_{−1}+e_0 plus HIGH-END terms
 (e.g. y^{13},…,y^{24}) coming from the window correction yτv². Next: show those high-end contributions telescope over j (they hit
 L^jh, whose support shrinks under halving, so high coordinates of L^j h vanish for j ≥ 1 once h ∈ Im L has small top degree? — test).
§139.121 Dual form of K and L (proved; checked 8/8, kdual.py)
 Identify functionals on W with Laurent polys φ(z) = Σ φ_k z^k on the window [−2, 2d]; Tr = truncation to the window.
   L^T φ = Tr(φ(z²))   (Frobenius),      K^T φ = Tr(σ(z)·φ(z²)),   σ(z) = z^{−1} + z^2 + A(z^{−2}) = τ(1/z).
 Proof: e_k(Kf) = Σ_i A_i f_{2k−2i} + f_{2k+2} + f_{2k−1} read off K f = (A+y^{−1})Λf + Λ(yf). ∎
 So K^T is the Frobenius twisted by the family polynomial τ itself (in 1/z), and Γ^T = Σ_j F^j (σF)^{−j}(1−π)^T.
 Untruncated, F^j(σF)^{−j} = σ^{−(2^j−1)} (telescoping), so formally e_{−1}ΓL = Σ_{j≥1} z^{−2}σ^{−(2^{j+1}−2)} = z^{-2}·Σ_j τ(1/z)^{-(2^{j+1}-2)}.
 Target of task (1) in this language: this functional, computed with truncation Tr at every step, lies in span(e_0).
 The truncations are the whole content; the next attack is to model Tr as reduction in a quotient ring (functionals on W = dual of
 W ⊂ k((y)) ≅ k[z,z^{-1}]/(window)), where σ-multiplication by τ(1/z) and the pole/zero structure of τ at y = ∞ vs y = 0 should decide it.
§139.122 Cartier-residue form of each term of Γ (proved), and the reduced target
 Write ω = dy/(yτ), ω0 = dy/y, C = Cartier. K u·ω = C(uω), L h·ω0 = C(hω0), and C(g^{2}η) = g·C(η).
 For u_j := K^{−j}L^j h (h ∈ W, h_0 = 0):  C^j(uω) = (L^j h)ω = τ^{−1}C^j(hω0) = C^j(h τ^{−2^j} ω0), hence
    u_j = h·τ^{1−2^j} + τ·κ_j   with  Λ^j κ_j = 0   (κ_j has no exponents divisible by 2^j).
 Valuations: τ^{−1} = y^2/P, so hτ^{1−2^j} has degrees ≥ 2^{j+1}−4; with u_j ∈ W (degrees ≥ −2) this forces deg κ_j ≥ 0.
 a_0 u_j = [y^0](hτ^{1−2^j}) + [y^0](τκ_j) = δ_{j1}h_{−2} + κ_{j,2}   (τ = y^{−2} + A(0) + y + …, κ_{j,0} = 0).
 j = 1: κ_{1,2} = 0 since 2 | 2  ⇒  a_0u_1 = h_{−2}.  Therefore
    a_0Γh = h_{−2} + Σ_{j≥2} κ_{j,2}.
 Task (1) ⟺ Σ_{j≥2} κ_{j,2} = 0. Each κ_{j,2} is the y^2-coefficient of a series killed by Λ^j; the single linear relation
 κ_{j,2} = (u_j)_0 + (u_j)_{−2} is tautological (it is a_0u_j = a_0u_j). The non-trivial constraints are κ_{j,2^j m} = 0 for m ≥ 1,
 which involve window coefficients u_2, u_4, … — the honest remaining problem, now stated as a vanishing of a Λ^j-kernel coefficient sum.
§139.123 Termwise vanishing (computed 8/8, j = 2..11, kapj.py) and the sharpened target
 a_0 K^{−j} L^j (1−π) = 0 for EVERY j ≥ 2, individually. So task (1) ⟺ for each j ≥ 2: κ_{j,2} = 0 ⟺ (K^{−m}L^m h')_{−1} = 0 for all
 m ≥ 1, h' ∈ L(ker π)  (via a_0K^{−1} = e_{−1}+e_{−2} and (L^j h)_{−2} = 0).
 Characterisation: u = K^{−m}L^m h' is the UNIQUE u ∈ W with u ≡ h'τ^{1−2^m} mod τ·Ker Λ^m (uniqueness = injectivity of K^m on W).
 Every single-coefficient reading of this congruence at the low end is tautological (checked for κ_1, κ_2, ρ_2 and the squared form
 u² = hτ^{2−2^{m+1}} + τ²ρ). The vanishing therefore comes from membership u ∈ W at the TOP of the window (degree ≤ 2d), i.e. from
 the requirement that the Ker Λ^m correction τκ cancel all of h'τ^{1−2^m}'s coefficients above 2d. Next: write the top-end
 cancellation as a linear system in κ's odd-exponent coefficients and show its solution has κ_1 = 0 when h' ∈ Im L.
§139.124 THEOREM. a_0∘Γ = e_{−2} for EVERY member. (Task (1) proved.)
 Ingredients (all elementary):
  (i) Semilinearity: K(g²t) = g·K(t) for Laurent g,t  [Λ(g²t) = gΛt in K f = (A+y^{−1})Λf + Λ(yf)].
  (ii) K(y^{−1}) = 1  [Λ(y^{−1}) = 0, Λ(1) = 1].  Hence K(w²/y) = w, so K^{−1}w = w²/y whenever w²/y ∈ W (K injective on W).
  (iii) Γ = Σ_{j≥1} K^{−j}L^j(1−π)   (§139.120), and a_0K^{−1} = e_{−1}+e_{−2} (§139.107).
 Proof. Let h ∈ W, h_0 = 0. j = 1: a_0K^{−1}Lh = (Lh)_{−1} + (Lh)_{−2} = h_{−2} + 0.
 j ≥ 2: a_0K^{−j}L^jh = (e_{−1}+e_{−2})(U_{j−1} z), z := Lh, U_m := K^{−m}L^m. Note z_0 = h_0 = 0, z_{−2} = 0, deg z ≤ d.
 Claim: for m ≥ 1, U_m z = q^{2^{m−1}} / y^{2^{m−1}... } built as follows and has all exponents ≥ 1:
   U_m z = K^{−(m−1)}(U_1 q),  q = L^{m−1}z,  and U_1 q = K^{−1}Lq = q_ev/y with q_ev the even part of q (by (ii): (Lq)²/y = q_ev/y).
   This needs q_ev/y ∈ W: q_0 = z_0 = 0 and q_{−2} = 0, so q_ev/y has exponents in [1, deg q − 1].
   Then apply (ii) m−1 times: w ↦ w²/y keeps exponents ≥ 1 and sends top degree e ↦ 2e−1; starting from e_0 ≤ d/2^{m−1} − 1
   the top degree stays < d throughout, so every w²/y lies in W and (ii) applies at each step.
 Hence U_{j−1}z has no coefficients at y^{−1}, y^{−2}, so a_0K^{−j}L^jh = 0 for j ≥ 2. Summing: a_0Γh = h_{−2} on ker π;
 Γ·1 = 0 and e_{−2}(1) = 0 finish it. ∎   (Matches 20/20 numerics; also explains the termwise vanishing of §139.123.)
 Side result: K^{−1}Lx = x_ev/y + x_{−2}·τ/y exactly, for all x ∈ W (checked 8/8, mform.py).
 Consequence: task (1) of §139.116, λE1Y(τ+y) = 1, holds for every member. Remaining for the local trace-layer theorem: task (2).
§139.125 Task (2) set-up after §139.124; readout table on dlog vectors
 With task (1) proved, N = 0 gives the functional ψ = (τ-coefficient) on Fix(K) = ⟨τ, h_F⟩ (exactly, all members: ψ(h_F) = (h_F)_{−2} = 0).
 Task (2) = the functionals h ↦ λe_N Y(h), N ≥ 1, separate the h_F modulo Σ_F h_F = y.
 Reduction used: for K-fixed h, T0^N Y(h) = Y(h), so λe_N Y(h) = readout of Ĝ_N^{ω−1} on (Lh, 0) in the W×F2 model of §139.69.
 readF.py (8 members, N = 1..24): rows for members with exactly two factors coincide (forced by Σh_F = y and λe_N Y(y) = 0 — consistency ✓);
 every member has some N ≤ 3 with a nonzero readout on each factor, but the N-patterns are irregular (no common N, no clean period in N),
 consistent with §139.112 (no universal finite N-list). The proof must therefore evaluate λe_N Y(h_F) structurally: the next step is the
 Fitting part of Ĝ_N on the explicit input (Lh_F, 0), where L h_F ↔ C(y·dlog F) + s·dlog F (§139.112).
§139.126 The N ≡ 0 readout: exact reduced model, and it is blind to every dlog vector
 For N ≡ 0 mod the period with N ≥ m0, T0^N = E0 = [[π,0],[Γ,I]]. Writing x := Γf + g, c := a_0(f), the map T1E0 descends to F2 × W:
    Φ(c, x) = ( c + x_0 ,  c·Γκ1 + KΓx + x_0·1 ),   κ1 = K·1 = A + y^{−1},   readout = c,   input Y(h) ↦ (0, h).
 (Derivation: E0(f,g) = (πf, x); T1(πf, x) = (cκ1 + Lx, Lx); then x' = cΓκ1 + (Γ+I)Lx and (Γ+I)L = KΓ + π by (*).)
 phiE0.py: λ(T1E0)^ω Y(e_i) = Fitting readout of Φ on (0, e_i) for every basis vector, 6/6 members, 0 mismatches.
 e0F.py (14 members, all factors): λ(T1E0)^ω Y(h_F) = 0 for EVERY irreducible factor F. So, like N = 0, the N ≡ 0 readouts see only
 the dy/y (τ) coordinate. Consequence for task (2): the separating readouts are necessarily those with N ≢ 0 mod the period, i.e. with
 K^N ≠ I. The separation of the h_F is carried by the K^N twist (T0^N = [[L^N,0],[Γ_N,K^N]]), not by the idempotent parts.
 Next: the same reduction for general N: x := Γ_N f + K^N g gives Φ_N(c,x) = (c + x_0, cΓ_Nκ1 + (Γ_N + K^N)Lx·?), to be derived from
 (*)_N : KΓ_N + Γ_N L relations; then evaluate on (0, h_F) where K^N acts on the non-fixed Fitting part.
§139.127 General-N reduction (verified) and the parity theorem for Γ
 (a) For every N with L^N = π (N ≥ m0): with x := Γ_N f + K^N g, c := a_0(f), the readout λ(T1T0^N)^ω is the Fitting readout (coord c) of
    Φ_N(c, x) = ( c + x_0 ,  c·Γ_Nκ1 + KΓ_N x + x_0·1 ),   input Y(h) ↦ (0, K^N h).
  Proof: T1(c·1, x) = (cκ1 + Lx, Lx), and Γ_N L + K^N L = Γ_{N+1} = KΓ_N + L^{N+1} = KΓ_N + π. phiN.py: 0 mismatches, 5 members, all such N.
  With Γ_N = κ_N⊗a_0 + K^N(Γ + R'π) (§139.70): on x_0 = 0 the core map is x ↦ K^{N+1}Γx.
 (b) PARITY THEOREM. If x ∈ W has x_0 = x_{−2} = 0 then Γx has only ODD exponents, all ≥ 1, and Γ(Γx) = 0.
  Proof: by §139.124, K^{−j}L^jx = (w ↦ w²/y)^{j−1}(q_ev/y), q = L^{j−1}x, all inside W; q_ev/y is odd and w ↦ w²/y preserves oddness.
  For odd z, L z = Λz = 0, so Γz = Σ K^{−j}L^j z = 0. ∎  (gamF.py: Γh_F is odd, supported on ≤ 2 monomials, for all 20 factors checked.)
  This proves Γ² = 0 on {x_0 = x_{−2} = 0} (previously only computed).
 So on dlog vectors (h_F)_{−2} = 0: the orbit of Φ_N alternates between K^{N+1}(odd vector) and Γ of it; the separation of the h_F is the
 question of when K^{N+1} moves the odd vector Γh_F back to a vector with nonzero y^0-coefficient or nonzero even part. Next: compute
 Γh_F in closed form (support ≤ 2 odd monomials suggests Γh_F = (q_ev/y)^{2^{j−1}}/y^{…} for a single small j).
§139.128 THEOREM (Γ is universal off the y^{−2} column). For every member and every k ≥ −1,
    Γ y^k = Σ_{j=1}^{v_2(k)} y^{k+1−2^j}     (k ≥ 1; Γ y^{−1} = Γ y^0 = 0),
 independent of A. Equivalently, with S(w) := w²/y:  Γx = Σ_{j≥1} S^j(L^j x) = Σ_{j≥1} y^{1−2^j}·(Λ^j x)^{2^j}  for x_{−2} = 0.
 Proof: by §139.124, K^{−j}L^jx = S^{j−1}((L^{j−1}x)_ev / y) and q_ev/y = (Λq)²/y = S(Lq), so K^{−j}L^jx = S^j(L^jx);
 (Λ^jx)^{2^j} keeps exactly the exponents k with 2^j | k, and S^j multiplies by y^{1−2^j}. All exponents k+1−2^j lie in [1, 2d−1] ⊂ window. ∎
 gamform.py: matches the Fitting-idempotent Γ entrywise on all columns k ≥ −1, 10/10 members, 0 mismatches.
 Consequences: Γ² = 0 on these columns (outputs odd, Λ(odd) = 0); a_0Γ = e_{−2} is immediate (k+1−2^j is never 0); all A-dependence of
 Γ sits in the single column Γ y^{−2}. In the readout dynamics Φ_N (core x ↦ K^{N+1}Γx) the A-dependence is therefore entirely in K^{N+1}
 and that one column. Task (2) is now: the orbit of K^{N+1}∘Γ_univ on the explicit odd vectors Γh_F = Σ_{k∈supp h_F} Σ_{j≤v_2(k)} y^{k+1−2^j}.
§139.129 Killed route: "β_N(F) := λe_N Y(h_F) is a trace sequence Tr_F(r^{cN}) with recurrence F"
 Idea: if each factor's readout sequence in N satisfied the linear recurrence of F (or a polynomial built from F's roots), distinct
 irreducibles would give independent sequences and task (2) would follow from linear independence of trace sequences.
 bmF.py (Berlekamp–Massey on N = 21..69, 9 members): the minimal polynomials are products of cyclotomic factors Φ_m with m | period of
 T0 (e.g. x^12+1, x^20+1, x^9+1, x^8+1), the SAME for all factors of a member when there are two factors (forced by Σh_F = y), and
 unrelated to F (e.g. F = x^5+x^2+1, order 31, gets Φ_5-type factors). Where BM returned degrees ≥ 24 the window (49 terms) is too short
 to be trusted. Conclusion: β_N(F) is just a periodic sequence of the T0-period; the readout index N does not carry F's root data.
 So separation cannot come from recurrence-in-N. It must come from evaluating the F-dependence directly: β_N(F) as a function of the
 explicit odd vector Γh_F (§139.128) under K^{N+1}. Constraint logged: any proof of task (2) must be F-explicit, not N-spectral.
§139.130 LEMMA (N ≡ −1 mod R collapses readouts to a_0). Let R = order of K on W and N ≥ m0 with N ≡ −1 (mod R), so K^{N+1} = I.
 Then for every K-fixed h with h_{−2} = 0:   λe_N Y(h) = a_0(h)·ε_N,   ε_N := λe_N Y(K·1)  (K·1 = K^{−N}1 = κ1).
 Proof: in the model Φ_N (§139.127), K^{N+1} = I gives Φ_N(c,x) = (c + x_0, Γx + x_0·u + c·γ), u := 1 + Kκ_N + R'1, γ := Γ_Nκ1.
 Input Y(h) ↦ (0, h). Split (0,h) = (0, h − h_0·1) + h_0·(0,1). On (0, z) with z_0 = z_{−2} = 0: Φ_N(0,z) = (0, Γz), Γz odd with exponents ≥ 1
 (§139.128), so Φ_N(0,Γz) = (0, Γ²z) = 0 — nilpotent, readout 0. And (0,1) is the model image of Y(K^{−N}1). ∎
 nm1.py (13 members, one such N each): readout on h_F = F_1·ε exactly, all factors. eps2.py: ε_N over N = N_0 + qR − 1:
   deg-8 2-power member [0,2,3,5,6,7,8]: 0101… (alternates with q);  [0,3]: 1010…;  [0,1,3,4], [0,1,2,3]: constant 1.
 CONSEQUENCE (2-power members): Fix = ⟨Y(τ+y), Y(h_q), Y(y)⟩ with h_q = dlog of y²+y+1, a_0(h_q) = F_1 = 1. ψ (N = 0) reads (1,0,0);
 an N ≡ −1 with ε_N = 1 reads (∗, 1, 0) [Y(y): a_0(y) = 0]. So task (2) on the 2-power subfamily ⟸ ε_N = 1 for some N ≡ −1 mod R.
 ε_N is the readout of the explicit 2-step orbit (0,1) → (1, u) → … of Φ_N; u depends on N only through the parity of the number of
 complete K-orbits in κ_N (alternation in q). Next: compute ε_N in closed form ⇒ task (2) for 2-power members ⇒ C8 conditional on (α).
§139.131 THEOREM (ε = 1 on N ≡ −1 mod 2R). For every member and every N ≥ m0 with N + 1 ≡ 0 (mod 2R):
    λe_N Y(h) = a_0(h)   for every K-fixed h with h_{−2} = 0;  in particular λe_N Y(h_F) = F_1 for every factor F.
 Proof. Put M = N+1, O_i := K^i·1, σ := Σ_{i<R} O_i. From κ_N = Σ_{i=0}^{M−m0−1} O_i and R'1 = Σ_{j=1}^{m0−1} O_{−j}:
   u = 1 + Kκ_N + R'1 = Σ_{i=0}^{M−1} O_i = (M/R)·σ = 0   (M/R even, char 2);
   γ = Γ_Nκ1 = κ_N + K^{−1}(Γκ1 + R'1) = Σ_{i=0}^{M−2} O_i + K^{−1}Γκ1 = O_{−1} + K^{−1}Γκ1 = y^{−1} + K^{−1}Γκ1 =: γ0   (K(y^{−1}) = 1).
 Properties of γ0: Γκ1 = Γ(A + y^{−1}) is odd with exponents ≥ 1 (§139.128); K^{−1} preserves the y^{−2} coordinate and a_0K^{−1} = e_{−1}+e_{−2},
 so (γ0)_{−2} = 0 and (γ0)_0 = 0; hence Γγ0 is odd (≥1) and Γ²γ0 = 0.
 Orbit of the model state (0,1):  (0,1) → (1, u) = (1, 0) → (1, γ0) → (1, Γγ0 + γ0) → (1, Γγ0 + γ0)  (fixed; uses Γ² = 0 on x_{−2} = 0).
 So the Fitting image of (0,1) is a fixed state with c = 1: ε_N = 1. Lemma §139.130 finishes. ∎
 Check: explains eps2.py exactly — ε = 1 iff (N+1)/R even, or σ = 0 (constant-1 rows). nm2.py: readout on h_F = F_1 for all factors of
 13/13 members at N = 2R·q − 1, INCLUDING the 2-power member (which failed at odd (N+1)/R).
 COROLLARY (task (2) on 2-power members). On Fix = ⟨Y(τ+y), Y(h_q), Y(y)⟩ (§139.100–101): N = 0 reads (1,0,0) (§139.124);
 N ≡ −1 mod 2R reads (∗, a_0(h_q) = 1, a_0(y) = 0). Rank 2 = dim Fix − 1. So the local trace-layer theorem holds on the 2-power subfamily,
 modulo the two structural inputs used from §139.100–101 that are so far only computed (deg A = 8, 16, 32): (i) T0|_F unipotent,
 (ii) Fix(T0|_F) = Y(Fix K) (no c = 1 branch). These are the last gaps before "C8 conditional on (α)".
§139.132 The two structural inputs for 2-power members are PROVED. (Closes task (2) on the subfamily.)
 Setting: deg A = 2^{m−1}, P = y²τ = (y²+y+1)·Q, Q irreducible of degree 2^m (m ≥ 2). R := order of K on W.
 (0) R = 2^m. K is the Cartier operator on the log forms h·dy/(yτ); in residues these are functions c on the roots of P (plus the {0,∞}
     coordinate), and Cartier acts by (Kc)(r) = c(r^{1/2}) — the inverse-Frobenius shift on roots. Orbits have lengths 2 and 2^m, so R = 2^m.
     Hence (K+I)^R = K^R + I = 0 (char 2): K is unipotent on W.
 (ii) Fix(T0) = Y(Fix K).  T0(f,g) = (Lf, Lf+Kg) fixed ⇒ Λf = f ⇒ f = c·1 (Λ-fixed vectors in the window are multiples of 1:
     f_k = f_{2k} = f_{4k} = … forces f_k = 0 for k ≠ 0), and Kg + g = c·1. Claim c = 0: if 1 = (K+I)g then
     σ := Σ_{i<R}K^i1 = (K+I)^{R−1}·1 = (K+I)^R g = 0. But in residues, 1 ↔ c(r) = r/P'(r) = 1/r (P' = y²; no residue at 0, ∞), so
     σ ↔ Σ_{i<R} r^{−2^i} = (R/n_F)·Tr_{F}(1/r) on the roots of each factor F. For y²+y+1 the multiplicity R/2 is even → 0. For Q
     (n = R) it is Tr(1/r) = Q_1/Q_0 = Q_1. And P_1 = 0 (P' = y²) with P_1 = Q_1 + Q_0 = Q_1 + 1 gives Q_1 = 1. So σ ≠ 0: contradiction.
     Hence Fix(T0) = {Y(h) : Kh = h}, and Y(h) ∈ F = Im E0 since E0Y(h) = (0, Γ·0 + h) = Y(h).
 (i) T0|_F is unipotent. For N = 2^k R ≥ m0 (k ≥ 1): T0^N = [[π,0],[Γ_N, I]], Γ_N = κ_N⊗a_0 + Γ + R'π, and
     κ_{2N} − κ_N = Σ over N consecutive orbit points = (N/R)·σ = 0 (N/R even). So T0^{2N} = T0^N, i.e. T0^N = E0, which is the identity
     on F = Im E0. N is a power of 2, so (T0|_F − I)^N = 0. ∎
 With the standard socle criterion (F is a module over the local ring F2[C_{2^j}]; functionals generate F* modulo Z^⊥ iff their
 restrictions span Fix*/(Z∩Fix)^⊥), §139.124 (N = 0 row (1,0,0)) and §139.131 (N ≡ −1 mod 2R row (∗,1,0)) give rank 2 = dim Fix − 1
 on Fix = ⟨Y(τ+y), Y(h_q), Y(y)⟩ (dim Fix K = #factors + 1 = 3). So condition (a)/(ii) holds for EVERY 2-power member.
 STATUS: C8 is proved CONDITIONAL ON (α) (infinitely many 2-power members, i.e. infinitely many m with (y²+y+1)·Q of the required shape
 having Q irreducible). Every other step of the chain is now a proof: §139.36 (N = Z), §139.45, §139.54, §139.56 (repetition-progression
 criterion and single-1 reduction), §139.120/124/128/130/131/132. Remaining risk: a referee pass over the full chain.
§139.133 REFEREE CATCH: the socle criterion must be applied to M = F/(Z∩F), whose socle is 3-dimensional, not 2
 The functionals all vanish on Z, so they live in M* with M := F/(Z∩F). They generate M* (over the local ring F2[⟨T0⟩]) iff they span
 (soc M)* — and soc M = {v : (T0 − I)v ∈ Z∩F}/(Z∩F) is NOT just (Fix + Z)/Z. socq.py (deg A 8 and 16 two-power members):
 dim Z∩F = 1 (= ⟨Y(y)⟩), dim soc M = 3. The extra class is Y(g) with (K + I)g = y (g exists; deg-8 member: supp g = {3,4,7,8,11,12,13,14,16},
 g_0 = g_{−2} = 0), since T0Y(g) − Y(g) = Y(Kg + g) = Y(y) ∈ Z.
 So §139.132's "rank 2 on Fix" is NOT sufficient; the correct target on 2-power members is rank 3 on ⟨Y(τ+y), Y(h_q), Y(g)⟩.
 Status of the known rows on (τ+y, h_q, g): N = 0 → (1,0,0) [ψ(g) = g_{−2} = 0 since g_{−2} = (K^{-1}...)…, check]; N ≡ −1 mod 2R →
 (∗, 1, g_0 + y_0 = g_0) — the lemma applies to (0, K^Ng) = (0, g + y) and gives a_0(g)·ε = 0 here. Neither sees g.
 socv.py (deg-8 member, N < 64): rows include (0,0,1) at N = 4, 6, 10; total rank 3 — so the statement is TRUE there (consistent with the
 cert3 certificates), but the proof needs one more readout family that detects Y(g). C8-conditional-on-(α) is therefore NOT yet proved;
 the gap is exactly: some λe_N is nonzero on Y(g) modulo ⟨Y(τ+y), Y(h_q)⟩-combinations.
§139.134 The third socle class Y(g): residue description, and which readouts can see it
 Residues (2-power member, roots of Q form one Frobenius orbit r_i = r^{2^i}, i mod R = 2^m; quadratic factor roots ζ, ζ²):
   y ↔ residue 1 at every root (y²/P' = 1), and K acts by (Kc)(r) = c(r^{1/2}). So (K+I)g = y ⟺ c_g(r_{i−1}) + c_g(r_i) = 1 on each orbit;
   with Galois-equivariance c(r²) = c(r)² this forces c_g(r_i) = ω^{2^i} (ω ∈ F4 \ F2) on Q's orbit and on the quadratic pair, and
   c_g = 0 at {0,∞} (choosable since τ ∈ Fix K). In particular g_{−2} = 0. Then:
   a_0(g) = Σ_r c_g(r)/r = Tr_{F_{2^R}/F2}(ω/r) + Tr_{F4/F2}(ω/ζ) = Tr_{F_{2^R}/F2}(ω/r)   (label ζ = ω).
 Which readouts can separate Y(g):
  • N with K^{N+1} = I (any parity of (N+1)/R): by the §139.130 argument the readout on (0, z), z_{−2} = 0, is z_0·ε — always a multiple of
    a_0. Together with ψ these give only the 2 functionals ψ, a_0 on ⟨Y(τ+y), Y(h_q), Y(g)⟩: rank ≤ 2. Never enough.
  • N with N+1 EVEN: K^{N+1} fixes c_g (ω^{2^{even}} = ω), so K^{N+1}g = g and again only a_0-type information survives on the socle.
  • N with N+1 ODD: K^{N+1}g = g + y, and the core map x ↦ K^{N+1}Γx (Γx odd, exponents ≥ 1) can produce a y^0 term: the new functional is
    a_0∘K^{N+1}∘Γ on the socle. Data (socv.py, deg-8 member): the rows detecting g are exactly at N = 4, 6, 10 (N+1 odd), while N = 3, 9
    (N+1 even) give (1,1,0) — consistent.
 Remaining gap, now precise: show a_0K^{N+1}Γ (plus the rank-one x_0-corrections of Φ_N) is nonzero on g modulo h_q, τ+y for some odd N+1.
 Γ is universal (§139.128), so this is a statement about K^{odd} on the explicit odd vector Γg.
§139.135 Correction to §139.134 and new data on readouts detecting Y(g)
 socv2.py (deg-8 2-power member, R = 16; N = 1..79): N detecting g include N+1 EVEN (N = 13, 17, 21, 25, 27, 33, … with rows 011/111/101).
 So the bullet "N+1 even ⇒ only a_0-type information" in §139.134 is FALSE: the orbit of Φ_N leaves the socle (through Γx, which is not
 K-fixed), and K^{N+1} acts nontrivially there even when it fixes c_g. Only the K^{N+1} = I statement (rank ≤ 2 from those N) stands.
 (Also: the second test member [0,4,5,6,8,9,10,12,13,14,16] has R = 34, so it is NOT a 2-power member; ignore it for the subfamily.)
 Pattern on the deg-8 member, N mod 32: g-detecting rows at N ≡ 1+{3,5,9,12,16,17,19,20,21,24,25,26} … — no single clean residue class yet.
 The gap stays: a closed form for λe_N Y(g) at some N with K^{N+1} ≠ I. The cleanest candidate is N+1 ≡ 1 mod R (K^{N+1} = K), where
 (*) gives K^sΓ = ΓL^s + Σ_{i<s}K^i(L+π)L^{s−1−i}, i.e. on x_0 = 0 the core is x ↦ ΓLx + Lx — but that N is ≡ 0 mod R and is blind (§139.126).
 Next candidates: N+1 ≡ 2, 3 mod R (K^{N+1} = K², K³), where the core is ΓL^s + Γ_s with s small and a_0Γ_s is explicit via §139.124.
§140.0 Item 3 (robust all-observable strong ETH around a TI centre): the Clifford version is ALREADY IMPOSSIBLE (our C6)
 Target: a TI QCA Φ on Z such that every finite Pauli has arbitrarily large anticommuting cliques (⇒ uniquely ergodic, weakly
 mixing in norm ⇒ via the light-cone perturbation argument of 067cc7a, (O,ε)-strong ETH on an L-independent open ball, for ALL
 local O, on every large ring).
 Obstruction (clifford_strong_eth_program.md, C6 steps 1–3, proved, infinite-chain version): for every TI Clifford QCA on qubits
 there are J ≥ 1 and a local v (≤ dim C + 1 cells, Chevalley–Warning on the Cartier core) whose U^{p}-orbit commutes, p = 2^J:
 c_v(pk) = 0 for all k. Then any anticommuting clique {t_i} has pairwise differences ≢ 0 mod p, so it has ≤ p elements (pigeonhole
 on residues). So the clique criterion FAILS for every TI Clifford QCA on qubits; moreover (independence bound) the Cesàro average
 of P_v has norm ≥ 1/p on the infinite chain: no TI Clifford QCA on qubits is uniquely ergodic. (Consistent with: Sp(2) det 1
 isotropic pairs; Margolus X_jX_{j+1}; C8 windows finite and sharp on dyadic rings.)
 Consequences: (i) a TI centre for item 3 must be non-Clifford (or a qudit Clifford, where the analogous Chevalley–Warning /
 Frobenius argument in char p is expected to give the same obstruction on p-power scales — to check); (ii) the theorem
 "no TI Clifford QCA on qubits is uniquely ergodic (or even has uniform cliques for all Paulis)" is itself a clean, citable no-go.
 For a non-Clifford TI centre the clique mechanism is unavailable and the needed input is norm-uniform weak mixing of a TI
 QCA — which is exactly the kicked-Ising "wall" (STATUS.md). That is the real open problem behind item 3.
§140.1 Attack on the odd-ring core (option b): literature status, and a tower-ring reduction
 Literature (checked): Garaev–Rudnick–Shparlinski (arXiv:2309.11887) study exactly these sparse sums Σ_x e_p(Σ a_i h_i^x) as models of
 quantum-cat-map sums; even for t = 2, 3 terms they get bounds only after AVERAGING over the bases h; Bourgain (JAMS 2005) gives p^{1−δ}
 for FIXED t with inexplicit δ, prime fields. Our many-coset regime has t ≍ L/ord_L(2) → ∞ terms in char-2 fields of growing degree:
 individual bounds are beyond current technology. So the general odd-ring statement should not be attacked head-on.
 New idea — choose ring sizes where the cosets form a NORM TOWER. L = 3^m (2 is a primitive root mod 3^m; also L = p^m whenever 2 is
 primitive mod p²). The ×2-orbits on Z/3^m are the levels j = 0..m (units of Z/3^j), of sizes d_j = 2·3^{j−1}; the eigenvalue tori
 T_j (order 2^{d_j} ± 1, split/non-split) are NESTED: 2^{d_j} ± 1 | 2^{3d_j} ± 1. So every λ_j lives in the top torus T = T_m, and
 when λ_m generates T (or a subgroup containing the λ_j), λ_j^t = N_j(x)^{s_j} with x = λ_m^t and N_j: T → T_j the norm (= power map).
 Then (−1)^{c(t)} = ψ(Tr g_m(x))·Π_{j<m} ψ(Tr g_j(N_j x))·(periodic sign from ζ = 1), g_j Laurent monomial-binomials.
 Fibering over N_{m−1}: Σ_{x∈T} χ(x)(·) = Σ_{y∈T_{m−1}} G(y)·Σ_{N x = y} χ(x)ψ(Tr g_m(x)); each inner sum is a complete twisted
 Kloosterman sum over a coset of ker N, bounded by completion + Weil by C·|T|^{1/2}; there are |T_{m−1}| ≈ |T|^{1/3} fibres. So
    |Σ_{x∈T} χ(x)(−1)^{c}| ≤ C·|T|^{5/6}   for every multiplicative character χ (i.e. every frequency k).
 PROPOSITION (tower rings, 1 qubit/cell, generic M; proof as above, to be written carefully): on L = 3^m, if the top eigenvalue λ_m has
 index ι = |T|/ord(λ_m) ≤ |T|^{1/6−ε} and the top coefficient (a_m, b_m) ≠ 0 (the string sees the top level), then
 max_k |F(k)| ≤ C·ι·|T|^{5/6} = o(P), hence (Hoffman) ϑ(G_P)/P → 0 and every eigenvector in EVERY eigenbasis has |⟨O⟩| → 0.
 Remaining inputs: (H) ord(λ_m) ≥ |T|^{5/6+ε} for the eigenvalue of M(ζ) at a primitive 3^m-th root of unity (an Artin-type order
 statement in a tower; generic, but unproved), the split/non-split bookkeeping, the case where λ_j ∉ ⟨λ_m⟩, multi-qubit cells.
 Next: (1) test (H) and the |T|^{5/6} bound numerically for m = 3, 4, 5 (fields F_{2^{18}}, F_{2^{54}}: m = 4 already large; m ≤ 4 only);
 (2) look for a circuit family where λ(ζ) is explicit enough to prove (H) (e.g. τ(y) chosen so λ is a Gauss-period / norm-generator).
§140.2 Tower test at L = 27: hypothesis (H) FAILS — the eigenvalues have small order; cancellation is nevertheless random-like
 code/ti_clifford/tower.py: 1-qubit moving circuits M = x^b[[0,1],[1,f]], single-site X, exact ring orbit on L = 27 (top field F_{2^18},
 |T| ≈ 2^18, 2^18 − 1 = 3^3·7·19·73). Orbit periods P = 1026, 3591, 27594 (P/27 = 38, 133, 1022): ord(λ_top) ≲ 2^10, far below
 |T|^{5/6} ≈ 2^15. So (H) is false for every circuit tried; the tower proposition of §140.1 is vacuous here (P ≪ |T|^{5/6}).
 Yet max_{k≠0}|F(k)| / √P = 3.0–7.6 and |mean| ≤ .09: square-root-type cancellation persists in the SMALL-subgroup regime.
 Diagnosis: the orbit lives in a small subgroup H ⊂ T (|H| ≈ |T|^{1/2} or less), where Weil/completion gives nothing (it costs
 |T|^{1/2} ≥ |H|). This is precisely the Bourgain–Glibichuk–Konyagin small-subgroup regime, now in a NESTED-tower form; it is not
 bypassed by choosing L = 3^m. Killed: "tower rings make the core Weil-accessible". Kept: the norm-fibering identity (useful if a
 circuit family with ord λ ≥ |T|^{5/6} exists — none found).
 Status of option (b): the odd-ring core is a genuine small-subgroup sparse-sum problem in every regime tested; literature
 (Garaev–Rudnick–Shparlinski 2023) has only averaged bounds even for 2–3 terms. Realistic sub-targets: (i) an averaged statement
 (over circuits, or over L) in the GRS style; (ii) Bourgain–Chang for subgroups |H| ≥ |T|^δ in F_{2^n} applied to the SINGLE top
 level when the lower levels have period ≪ |H|^{small} — needs |H| ≥ |T|^δ, which the data (|H| ≈ 2^{10} vs 2^{18}) do satisfy.
§140.3 Correction to §140.2: the right torus is the REAL one, and there (H) holds in the data
 For 1-qubit cells the symplectic condition forces M = x^b·M̃ with M̃(x) = M̃(x^{−1}) (§ ce518de / 40c90b2 parity theorem). So at a
 3^m-th root ζ, λ = ζ^b μ with μ² + τ̃(ζ)μ + 1 = 0 and τ̃(ζ) in the REAL subfield F_{2^{d/2}} (fixed by ζ ↦ ζ^{−1}). Hence μ lies in
 the torus T' of order 2^{3^{m−1}} ± 1 ≈ |T|^{1/2}, not in T. ord.py (m = 2, f = 1 + x + x^{−1}): ord μ = 7 = 2³ − 1, full.
 Re-reading §140.2's periods with this: P/27 = 1022 = 2·511 (511 = 2⁹ − 1: μ generates the full split T'), and 133, 38 → top μ of order
 19 in T' of order 513 = 27·19 (index 27 = 3^m = L; v_3(2^{3^{m−1}} + 1) = m by lifting-the-exponent). So in every case
 index[T' : ⟨μ⟩] ≤ L. The ζ^{bt} factor has period L and decouples by CRT when gcd(ord μ, L) = 1.
 Corrected tower bound (same fibering as §140.1, on T' instead of T): for every frequency k,
    |F(k)| ≤ C·L·|T'_{m−1}|·|T'|^{1/2} ≈ C·L·|T'|^{5/6},   while P ≈ L·ord(μ).
 PROPOSITION' (1-qubit cells, L = 3^m): if (H') ord(μ_top) ≥ |T'|^{5/6+ε} then max_k|F(k)| = o(P), ϑ/P → 0, and every eigenvector in
 every eigenbasis has |⟨O⟩| → 0 for that string. Data: (H') holds with index ≤ L for all 5 circuits at m = 3 (and m = 2).
 Status: (H') is an Artin/Gauss-period-type multiplicative-order lower bound for τ̃(ζ)-eigenvalues; known unconditional order bounds
 for Gauss periods (Gao, von zur Gathen, Popovych) are exp(c√d)-type, far below |T'|^{5/6}. So the result is CONDITIONAL on (H').
 Still to do: (1) Weil on the real torus with the multiplicative twist written carefully (Kloosterman on the conic); (2) lower levels
 when ⟨μ_j⟩ ⊄ ⟨μ_top⟩; (3) more data on (H') for m = 4 (field F_{2^27}, feasible in C); (4) look for a provable special case.
§140.4 Attack on (H'): what can and cannot be removed
 (a) Weakening via Bourgain–Chang (Gauss sums over subgroups in ARBITRARY finite fields): the top-level sum only needs |H| ≥ q^δ plus
     a subfield condition, not |H| ≥ |T'|^{5/6}. In the non-split case x^{−1} = x^{q0} (Frobenius over the real field), so
     Tr(a x + b x^{−1}) = Tr(c x) is LINEAR and Bourgain–Chang applies directly; split case needs a subgroup Kloosterman (binomial) bound.
     The lower levels have joint period P_low ≤ |T'_{m−1}|·|T'_{m−2}|… ≈ |T'|^{1/3+1/9+…} = |T'|^{1/2}; removing them by residues mod
     P_low leaves the subgroup ⟨μ^{P_low}⟩, so the requirement becomes
        (H'') ord(μ_top) ≥ |T'|^{1/2+δ}   (+ subfield non-concentration).
     Improvement over (H') (5/6 → 1/2 + δ), but still a POWER lower bound on a multiplicative order.
 (b) Can the order bound be proved? μ + μ^{−1} = g(ζ + ζ^{−1}) for an explicit polynomial g. Counting roots of μ(ζ)^e = 1 (e ≤ K) against
     the single primitive orbit of size φ(3^m) only gives ord μ ≥ c·√L = c·(log|T'|)^{1/2}. The best unconditional bounds for orders of
     explicit elements of this type (Gauss periods / cyclotomic units: Gao, von zur Gathen, Popovych, Voloch) are exp(c√(log|T'|)) —
     sub-power. A power bound |T'|^{1/2+δ} for an explicit element is a well-known open problem (primitivity of Gauss periods,
     Artin-type). KILLED as an unconditional target.
 (c) Choosing g so that μ is explicit (μ = ζ^a, 1+ζ, …): either the order divides L (glider, P ≍ L: light-cone regime, not Weil) or
     the order is again unknown. KILLED.
 Conclusion: on tower rings, strong ETH in every eigenbasis for 1-qubit moving TI Clifford circuits is PROVED CONDITIONALLY on (H''),
 an Artin-type order hypothesis supported by all data (index ≤ L). Unconditional progress needs either a power-type order bound
 (open number theory) or an averaging statement (over ring sizes or circuits) in the Garaev–Rudnick–Shparlinski style.
§140.5 gkc on the averaged / unconditional routes for (H'')
 1. Average over m (fixed circuit, "almost all tower levels"), Erdős–Murty style: ord μ_m = e forces Φ_{3^m}(y) | R_e(y) :=
    Res_μ(μ^e − 1, μ² + g(y+y^{−1})μ + 1), deg R_e ≍ e·deg g. This only forces e ≳ 3^{m−1}/deg g ≍ log|T'|. Erdős–Murty gains from MANY
    primes sharing one fixed base; here each level has ONE orbit in a NEW field, so there is nothing to average. KILLED.
 2. Average over all odd L: reintroduces many small cosets (r → ∞ sparse terms), §139 core. KILLED (back to the open problem).
 3. Norm-compatible towers: if N_{T'_m→T'_{m−1}}(μ_m) = μ_{m−1}^{±1}, induction gives ord μ_m ≥ |T'_{m−1}| = |T'_m|^{1/3}, and fibering
    over the norm (lower levels are functions of N x) needs only |H ∩ ker N| ≥ |T'|^δ, i.e. ord μ_m ≥ |T'|^{1/3+δ}: misses by exactly
    the δ. Also, norm compatibility ∏_{ω³=1} μ(ζω) = μ(ζ³) is a char-3-type identity with no reason to hold in char 2. KILLED (borderline).
 4. Average over circuits at fixed L (g ranging over a large family): μ(g) should equidistribute in T', making (H'') true for all but a
    tiny fraction of g. Provable in principle (character sums in the parameter g are Weil-accessible), but the circuit then depends on L:
    loses "fixed circuit". KEPT only as a weaker statement.
 Verdict: no unconditional route to (H'') for a fixed circuit. The honest end state of item 3 is the conditional theorem of §140.3–4.

## §141 (2026-12-18) Single-site observables in the CZ class
- Earlier "single-site failure" (max|<X>| ~0.5, L=6..10) is an artefact of Haar-random V having eigenphase gap near pi (V^2 ~ phase): slow dynamics; typical |<X>| ~0.15 at L=14, i.e. not even typical ETH. Not scars (dimer states have zero single-site averages, computed).
- For V with gap 1.41 (V=e^{-0.45iX}e^{-0.3iZ}e^{-0.2iX}): max over all eigenvectors |<X>| = 0.134, 0.086, 0.056 at L=10,12,14 (k=1 sector); typical 0.05,0.03,0.015. Consistent with single-site strong ETH.
- Conjecture (split): in the CZ class, away from involutive V, every eigenvector is thermal for single-site observables, while bond observables fail (Thm cz).
- Structural lemma (all b,h at J=pi/4): the right-edge operator of tau^d(sigma), for sigma in-plane, is exactly Z_d (F*ZF=Z, D generates Z_{r+1} from in-plane part). Obstruction to extending Prince's rays: k_b^* Z k_b = cos2b Z + sin2b Y leaves a non-extending part of norm O(|cos 2b|) at every step, so {sigma, S^d sigma} does not decay and the summable-error clique bound ||avg||^2 <= (1+2 sum_d eps_d)/m does not apply.
