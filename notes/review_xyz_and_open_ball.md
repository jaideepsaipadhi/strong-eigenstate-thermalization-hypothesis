# Referee review: nonintegrable_hamiltonian_strong_eth_disproof.tex (Theorem II) and open_ball_all_eigenstate_thermalization_and_frobenius_obstruction.tex (2026-12-18)

## Hamiltonian note, Theorem II (XYZ chain in a field)

- **(II.1) Exact product eigenstate: CORRECT.** The rotated-frame computation checks out.
  Numerical check at Jx, Jy, Jz, hz = 1.3, 0.4, −0.7, 0.9 (code/collab_review/xyz_check.py):
  - residual 3e-15 at L = 8 and L = 10;
  - energy density −0.386, at the 35th percentile of the spectrum;
  - non-degenerate.
- **(II.2) Non-degeneracy off a null set: CORRECT.** Uses the determinant polynomial and a diagonal evaluation point.
- **(II.3) Uniform-in-L thermal gap: CORRECT.** Uses Peierls plus Weyl, with β bounded through convexity of the free energy.
  Caveat: the comparison is canonical. That is the standard reading, and ensemble equivalence holds in 1D.
- **(II.5) Non-integrability: NOT NEW.** Shiraishi, EPL 128, 17002 (2019) already proves that the XYZ chain with a field has no
  local conserved quantities. Cite it rather than re-proving it. I did not check the note's own proof.
- **Novelty of II.1.** Product eigenstates of XYZ chains are classically known as factorized ground states
  (Kurmann–Thomas–Müller 1982). A mid-spectrum, non-degenerate version on a 4-parameter manifold may be known as well.
  The note itself refers to "Shiraishi's single-field slice". A literature check is needed before claiming priority.
- Theorems I, III and Proposition IV were not checked.

## Open-ball note

- **Overclaimed abstract.** The abstract says it resolves strong ETH on an open set. It does not.
  - Theorems 2 and 3 are fixed-tolerance statements: for each ε, a ball of radius δ(ε) on which every eigenstate is ε-close
    to thermal for 1-site (or 2-site) observables.
  - The two-site bound is 0.98 (refined 0.94), not → 0.
  - At the centre V_0 the 1-site rate is L^{-1/2}, which is genuine strong ETH for single-site observables at one Clifford circuit.
  - This is the same type of result as 067cc7a: an L-independent radius for fixed ε, not strong ETH on an open set.
- **The method (clique pinching plus perturbation inside a light cone) is sound in outline.** I did not verify the constants
  or the clique certificates.
- **Fractal QCA all-width bound ≤ 1/√2 and the Frobenius no-go.** Not checked. The Frobenius no-go is consistent with our
  Clifford no-go results.
