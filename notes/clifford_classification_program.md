# Clifford classification program (Dec 18 2026)

Setting: translation-invariant Clifford circuit alpha on qubits, Pauli P, orbit O_g = T^a alpha^k P, g=(k,a) in Z^2,
S_P = {g : {P, O_g} = 0}.

1. Sufficient condition (proved, paper 5 Lemma spectral): if S_P is a van der Corput set in Z^2
   (every positive measure mu on T^2 with mu_hat = 0 on S_P has mu({0}) = 0; equivalently, positive definite phi supported on
   S_P u {0} with phi(0)=1 have unbounded mass), then omega(P)=0 for every (T,alpha)-invariant state.
   Quantitatively sup|omega(P)|^2 <= 1/delta(S_P), delta = sup mass.
2. Easy converse direction: if S_P misses a finite-index subgroup Lambda (= a commuting sub-lattice of the orbit), then
   delta(S_P) <= [Z^2:Lambda] (uniform measure on Lambda^perp), so S_P is not vdC.
3. Conjectured classification: P thermal  <=>  S_P meets every finite-index subgroup  <=>  S_P is vdC (for these automatic sets).
   Needs (a) vdC <= "meets every subgroup" for Clifford anticommutation sets (false for general sets: Bourgain),
   (b) a non-thermal invariant state for P from a commuting sub-lattice (paper 2 does it for the doubled operator; sign issue for P).

Data, self-dual KIM at h = pi/4 (cliff_classify.py, subcheck.py, cosets.py, sdp_target.py, joint_obs.py):
- Z, Y, X, ZZ, YY and most 3-site strings: Delsarte mass grows with window; no commuting sub-lattice found (time, space steps <= 8).
- XX, XY, XZ, YX, YZ, ZX, ZY: mass saturates at 4; commuting sub-lattice 2Z x 2Z. XX: SDP sup omega <= 0.5 (window 6);
  joint eigenvectors |<XX>| = 0.667, 0.268, 0.383 at L=6,8,10 (not decaying). XZ: SDP 0.374 (window 6).
- XIX: commuting sub-lattice 4Z x 4Z; mass 7.1 -> 8.0 (bounded by 16).
- Every observed case is consistent with: thermal <=> no commuting sub-lattice.

## Dichotomy test (dichotomy.py, dichotomy.out)
For all 48 Pauli strings of length <= 3 in the Clifford KIM: exactly one of
 (A) a base-4 Riesz family {sum eps_i 4^i (q,r)}, depth 4, lies in S_P (directions found: (1,-1),(2,-1),(2,+-2),(4,-4),(8,-4));
 (B) a commuting sub-lattice exists (2Z x 2Z for XX,XY,XZ,YX,YZ,ZX,ZY; 4Z x 4Z for XIX).
No string has both or neither (search ranges: directions q<=8, |r|<=8; sub-lattice steps <= 8, checked to depth 80).
Depth-4 Riesz families are numerical; full proofs need the exact recursion machine (as exact_proof.py for Z0) per case.
