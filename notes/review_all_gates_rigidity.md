# Referee review: all_gates_conserved_charge_rigidity_and_general_su2_scars.tex, Theorem all_gates_rigidity (2026-12-18)

## Verdict
The main theorem is CORRECT. For U_M = M^{⊗L} D with D = ∏ e^{-iπ/4 Z_j Z_{j+1}},
n_z(M) ∉ {0, ±1} and Δ(M) ≠ 0, no nonzero traceless finite-range one-site-TI operator Q satisfies τ_M(Q) = λQ,
at any range. One proof step has a gap, fixed below; everything else was checked line by line.

## Gap: Lemma no_glider (τ_M(H) = T(H) ⇒ H = 0 when c ≠ 0)
The written proof compares leftmost letters only. It overlooks the fact that terms of H with identity at
the leftmost site ℓ can also put Z at site ℓ+1 in τ_M(H), so the stated contradiction does not follow.

**Corrected proof (right edge plus a norm count).** Let r be the rightmost site of H.
- τ_M(H) can carry only I or Z at site r+1, so H = R ⊗ Z_r + E ⊗ I_r.
- The Z_{r+1}-component of τ_M(H) is s · D†(M†RM ⊗ e_r)D. On T(H) it is T(R) ⊗ Z_{r+1}.
- Taking normalised Hilbert–Schmidt norms gives ‖R‖ = |s|·‖R‖. Since |s| < 1 (that is, c ≠ 0), R = 0, contradicting the choice of r.

The lemma is also confirmed numerically for widths ≤ 4 at three generic (b, h): code/collab_review/glider_check.py.

## Checked and correct
- Step 1: endpoint rigidity. D-conjugation is a bijection on Pauli strings, and {u, Z, X} is a basis.
- Step 2: the projection P^{eq,Z}. The case analysis over ℓ is complete, and equality of norms forces exact equality.
- Steps 3–5.
- Lemma star_nw: base case, the intertwining identity, Branch 1 (A = X_1 ⊗ Ã, the Z_2-parity split, descent to (⋆_{n−1,Y})) and Branch 2 (B_1 = C ⊗ Z_r + E, squaring, descent to (⋆_{r−1,wew})).

## Relevance to our paper
The kicked Ising circuit U_{b,h} = K D F at J = π/4 is conjugate to (FK)^{⊗L} D, whose normal form is M = e^{-ibX}e^{-ihZ}.
So every point of the J = π/4 plane with cos 2b ≠ 0, sin 2b ≠ 0, sin 2h ≠ 0 has no local conserved charges at any range,
and these circuits host the exact scars of thm:scarb. In particular this covers the explicit example b = 0.5, h = 0.6.
Scope: the charges excluded are one-site translation invariant. Two-step or two-site-periodic circuits, such as thm:certified, are not covered.
