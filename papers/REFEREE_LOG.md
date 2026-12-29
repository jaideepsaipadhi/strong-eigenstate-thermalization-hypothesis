# Referee pass, Dec 19 2026

## Paper D (classification)
- Counts: 40 thermal + 8 nonthermal = 48 strings of length <= 3. Matches table.
- Lemma term: symmetry g -> -g forces gamma p_k palindromic when beta = 0; k = 1 gives c_{-1} = c_1. OK.
- Proof of Thm 1(1): the kernel of F2[Y^±][Λ^±] -> K is the principal ideal of Λ^2 + t(Y)Λ + 1 (monic, unit constant term, irreducible). So every relation is a sum of translates of the five-term one. Its exponents (2^{j+1},0), (2^j,∓2^j), (2^j,0), (0,0) match t(Y) = Y^-1 + 1 + Y. OK.
- Corollary ring: with the largest J, 4^{J+1} >= (L-l-1)/2^j, so 2^{-J} <= 2 (2^j/(L-l-1))^{1/2}, giving |<P>| <= sqrt2 (..)^{1/4} <= 2 (..)^{1/4}. OK.
- Anticommuting copies give Re ω(A α^n A) = 0, so f vanishes on the Riesz support. OK.

## Paper B
- Rank-one certificate: now proved symbolically. Substituting w = sqrt((1-s)/(1+s)) makes every coefficient a polynomial in u and sqrt2 over Q(w), and all of them check (code/robust/rank1_certificate_symbolic.py). The numerical check is also kept.
- Scars of bond dimension 2 and 4: U^2 fixes them at L = 4, 6, 8 (code/robust/scar_mps_check.py).
- Cluster scar: rank one, U^2-invariant, <X0X1> = -1; ring averages -1/2 and 0 (code/robust/cluster_scar_check.py).
- Removed an unchecked claim that ω(X0X1) = -1/2 for the averaged cluster state.

## Paper C
- Thm 5.1 cut to the infinite-chain claim. The ring statement needs cliques that fit on the ring; not proved.

## Paper A
- Lemma twosite: D(k⊗k)D = D·[(k⊗k)D(k⊗k)*]·(k⊗k) = e^{-iπ/4 ZZ} e^{-iπ/4 YY}(k⊗k). OK.
- Certified example: g_L is a nonzero Laurent polynomial in w with algebraic coefficients, so its zeros are algebraic. e^{-i/3} is transcendental by Lindemann–Weierstrass. OK.
- Arithmetic: 4T - β^2 = 1 - 81/256 = 175/256; sqrt(175)/16 ÷ 5/4 = sqrt7/4. OK.

## Paper C, older sections
- Thm CW: q(2e+3)-type count. The y-degrees of Λ^J(Q_v) are at most e + (n+e'-e)/p <= e+1 because p >= n+2e'+1. Chevalley–Warning needs 2mn > 4m(2e+3), which holds since n > 2(2e+3). OK. Same count in d dimensions.
- Thm nonUE / ring: the sign argument via θ(a,b)θ(b,a) = 1 is correct.
- Qudits: the cocycle vanishes on the isotropic Γ; c = 0 computation OK.
- Corollary scope: least power of ℓ that is >= 4e+2e'+8 is < ℓ(4e+2e'+8). OK.
- ERROR FIXED in Example (kicked Ising, h = 0): the paper said ED gives <Z0Z2> = 1 at L = 4 and 8. Recomputed: 1 at L = 4, 1/sqrt2 at L = 8 (code/robust/clifford_example_check.py). Both are consistent with the theorem's bound 1/2.
- The 16x16 torus example was not rechecked.
- 16x16 torus example rechecked: no anticommutation on the 2Z x 2Z sublattice for k <= 32 (code/robust/square_lattice_example_check.py).

## Paper A, later sections
- XYZ remark: the product state is an exact eigenstate at (1.3, 0.4, -0.7, 0.9), L = 8, residual 3e-15 (code/robust/xyz_product_eigenstate_check.py).
- Thm nolcq: support growth of at most three sites per edge (even, odd, odd, even layers) is correct. The rank numerics were not rerun.
- Thm anygate and Lemma schmidt: the construction closes as written; the dimension count (4 > 3) is right.
- Thm local: the reduction to a 9-site window is correct. As the paper says, δ > 0 is only numerical, so "S_L proper for every L" is not proved. The text states this honestly.

# Update, Dec 29 2026: non-genericity for every L (Paper A)
- New Lemma frames and Theorem clifwit: for G = CZ.SWAP and V = SH, no product vector P has MP ∝ P on any even ring L ≥ 6. With the L = 4 certificate this proves S_L proper for every even L. The 18-parameter window minimum is no longer needed (kept as a remark, marked numerical).
- Lemma frames: two frame sites give sum a_σ^2 <= sum u_t^2 u_t'^2 <= 1; equality forces u_t = u_t' = e_σ0. OK.
- Table of the six strings checked on rings 6..30, and stim's conventions checked against dense matrices at L = 6 (error 9e-16) (code/robust/clifford_witness_check.py).
- Five frame sites in each column of the table, read off by hand. OK.
- Contradiction: σ(j) = Z is forced by the factors Y, X of S_X(j), S_Y(j) at j; the factor Y of S_Z(j) at j+1 then contradicts σ(j+1) = Z. OK. The same four facts hold at L = 6, 8 (script).

# Update, Dec 29 2026: full-degree cycles (Paper C)
- New Theorem 4.2: if the renormalization of P ends on a cycle of degree-D polynomials, the copies at n 2^j (1, D) pairwise anticommute, so P thermalizes; holds for every degree D.
- Proof: deg(gamma p_k) = kD with top coefficient 1; palindromy and p_{-k} = p_k give the negative points. OK.
- All-or-nothing: deg (t gamma)_ev = D iff deg gamma = D. OK. Checked on all 560 cycles of all traces with D <= 5 (code/robust/full_degree_check.py).
- Count 2816 of 5401 cycles (primitive, non-glider, D <= 7) are full degree: recomputed.
- Ring rate: copy at (k,a) decided as on the chain when |a| + |k|D + l < L; clique points have |a| = |k| D <= K 2^j D. OK.
- The remark on why the edge fails for lower degree (zero coefficient at multiples of the period) was checked numerically on all lower-degree cycles with D <= 6.
