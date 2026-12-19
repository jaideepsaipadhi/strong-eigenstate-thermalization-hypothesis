# Referee pass, Dec 19 2026

## Paper D (classification)
- Counts: 40 thermal + 8 nonthermal = 48 strings of length <= 3. Matches table.
- Lemma term: symmetry g -> -g forces gamma p_k palindromic when beta = 0; k = 1 gives c_{-1} = c_1. OK.
- Proof of Thm 1(1): the kernel of F2[Y^±][Λ^±] -> K is the principal ideal of Λ^2 + t(Y)Λ + 1 (monic, unit constant term, irreducible). So every relation is a sum of translates of the five-term one. Its exponents (2^{j+1},0), (2^j,∓2^j), (2^j,0), (0,0) match t(Y) = Y^-1 + 1 + Y. OK.
- Corollary ring: with the largest J, 4^{J+1} >= (L-l-1)/2^j, so 2^{-J} <= 2 (2^j/(L-l-1))^{1/2}, giving |<P>| <= sqrt2 (..)^{1/4} <= 2 (..)^{1/4}. OK.
- Anticommuting copies give Re ω(A α^n A) = 0, so f vanishes on the Riesz support. OK.

## Paper B
- Rank-one certificate: residual < 1e-15 at five fields (code/robust/rank1_certificate_check.py). Not symbolic.
- Scars of bond dimension 2 and 4: U^2 fixes them at L = 4, 6, 8 (code/robust/scar_mps_check.py).
- Cluster scar: rank one, U^2-invariant, <X0X1> = -1; ring averages -1/2 and 0 (code/robust/cluster_scar_check.py).
- Removed an unchecked claim that ω(X0X1) = -1/2 for the averaged cluster state.

## Paper C
- Thm 5.1 cut to the infinite-chain claim. The ring statement needs cliques that fit on the ring; not proved.

## Paper A
- Lemma twosite: D(k⊗k)D = D·[(k⊗k)D(k⊗k)*]·(k⊗k) = e^{-iπ/4 ZZ} e^{-iπ/4 YY}(k⊗k). OK.
- Certified example: g_L is a nonzero Laurent polynomial in w with algebraic coefficients, so its zeros are algebraic. e^{-i/3} is transcendental by Lindemann–Weierstrass. OK.
- Arithmetic: 4T - β^2 = 1 - 81/256 = 175/256; sqrt(175)/16 ÷ 5/4 = sqrt7/4. OK.
