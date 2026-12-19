# Referee review of 40c90b2 (full_all_observable_strong_eth_uniquely_ergodic_qca.tex) — 2026-12-18

## Verdict
The main theorem is essentially CORRECT, but it is a much weaker statement than the abstract suggests, and one
supporting theorem (the "universal Sp(2) parity wall") is wrong as stated.

## What is right
- Lemma (complex clique bound) and Theorem (Clifford Clique Criterion): correct. Cliques of every size for every
  finite Pauli ⇒ uniform-in-θ Cesàro decay ⇒ unique ergodicity + weak mixing. Standard Hahn–Banach / weak-* argument.
- Construction (no-trapping, leading-edge seeding, parity flip, F2-telescoping echo lemma, inductive enumeration):
  checked line by line; the echo lemma's support argument is sound (gate at −s touches only (R,L) at one site; forward L
  first arrives at t1, backward R at t2; only τ = t1 survives at t = t1+t2). Later gates sit outside the light cone of
  earlier cliques, so cliques persist.
- Finite-ring strong ETH (diagonal and off-diagonal, every eigenbasis): correct. For L > 4T + 2r + 2 the ring dynamics
  agrees with the infinite one up to time T, and eigenvector matrix elements equal those of the phase-twisted Cesàro
  average.

## What the result actually is (should be said in the abstract)
- The QCA is NOT translation-invariant. Its gates sit at sparse, super-exponentially spread positions that encode an
  enumeration of all Pauli strings (stage n uses cliques at times (2^{a−1}−1)D_n, with R_n ≥ R' + 2T_n). Away from these
  sites it is three decoupled chiral shifts. "Genuinely d-dimensional connected" overstates it.
- No rate. T(O, ε) is not computable in any useful sense (it depends on the stage at which O's Paulis are enumerated),
  so the L at which ETH kicks in for a given O is astronomically large.
- So the honest statement: "there exists a fixed, finite-range, non-translation-invariant Clifford circuit (gates placed
  by a diagonal construction) whose ring restrictions satisfy strong ETH for every local observable, with no rate."

## What is wrong
- Theorem "Universal Sp(2) parity wall in all dimensions" is claimed for EVERY 1-qubit TI Clifford QCA. The proof covers
  det M = 1 (b = 0) only. For b ≠ 0 the parenthetical argument ("M^t u0 is supported near t b/2, so c_t = 0 for large t") is
  false: M = x^b·M̃ with M̃ palindromic, and M̃^t spreads at speed = range > |b|, so the light cone still covers the origin.
  The collaborator's own later commit ce518de exhibits b = 1 circuits with anticommuting cliques of size 4 and 6 (for a
  single-site string). The two-site isotropic claim at b ≠ 0 is therefore unproved, and the abstract's "every Sp(2) QCA"
  must be restricted to b = 0.
- Same theorem: "the abelian algebra admits a character with |χ(Φ^t P)| = 1" needs the commuting orbit to generate a group
  not containing −I (sign/linear-dependence issue); add the linear-independence hypothesis used in the next theorem.
- Exclusion claims (MBL LIOMs, DTCs, scars, "all non-tracial invariant states") are infinite-volume consequences of unique
  ergodicity; any finite-volume version inherits the no-rate caveat.

## Requested changes
1. Abstract/title: say "non-translation-invariant", "diagonal construction", "no rate".
2. Restrict Theorem sp2_wall to b = 0 (or prove the b ≠ 0 case properly); fix the parenthetical.
3. Add the −I / independence hypothesis to the character argument.
4. Reconcile with main README ("Nothing here is a proof of strong ETH").
