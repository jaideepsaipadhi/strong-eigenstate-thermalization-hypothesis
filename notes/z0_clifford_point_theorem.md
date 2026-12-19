# Strong ETH for Z0 in the self-dual kicked Ising chain at h = pi/4

**Theorem.** At h = pi/4, every state omega of the infinite chain invariant under translation T and the circuit tau has omega(Z0) = 0.
Consequently every joint eigenvector psi of (T, U) on the ring Z/L satisfies |<psi|Z0|psi>| <= 2^{-J/2} whenever 4^{J+1} < 3L,
i.e. |<Z0>| = O(L^{-1/4}), in every joint eigenbasis.

**Proof.**
1. Clifford structure. tau(Z_j) = Z_{j-1}X_jZ_{j+1}, tau(X_j) = Z_{j-1}Y_jZ_{j+1} up to sign. Z0 anticommutes with T^a tau^k Z0
   iff [y^a] p_k = 1 over F2, where p_0=0, p_1=1, p_k = t p_{k-1} + p_{k-2}, t = 1+y+1/y.
2. Line operators O_n := T^n tau^{2n}(Z0). Invariance gives omega(O_n) = m := omega(Z0) and f(n-n') := Re omega(O_{n'} O_n) is
   positive definite with f(0)=1; f(d)=0 whenever O_0, O_d anticommute, i.e. whenever c(d) := [y^d] p_{2d} = 1.
   Its spectral measure mu satisfies mu({0}) = lim (1/N^2) sum f(n-n') = lim omega(Abar_N^2) >= m^2.
3. Digit lemma. c(n) = 1 for every n != 0 of the form sum eps_i 4^i, eps_i in {-1,0,1}.
   Proof: d(k,j) = [y^j]p_k obeys d(2M,2I)=d(M,I), d(2M,2I+1)=d(M,I)+d(M,I+1), d(2M+1,2I+1)=0, d(2M+1,2I)=d(M+1,I)+d(M,I)
   (from p_{2m} = t p_m(y^2), p_{2m+1} = p_{m+1}(y^2)+p_m(y^2) in characteristic 2). Running this linear recursion on (k,j)=(2n,n)
   in product with the borrow automaton generating balanced base-4 numbers reaches only 3 states, all accepting (exact_proof.py).
4. Riesz product. phi_J := convolution of (delta_0 + (delta_{4^i}+delta_{-4^i})/2), i<J. phi_hat = prod(1+cos 4^i theta) >= 0,
   phi_J(0)=1, sum phi_J = 2^J, and supp phi_J \ {0} consists of the numbers in step 3.
   Then 1 = sum_d f(d) phi_J(d) = int phi_hat dmu >= mu({0}) phi_hat(0) >= m^2 2^J. So m^2 <= 2^{-J} for all J.
5. Finite ring: the same computation holds verbatim for a joint eigenvector as long as the operators O_d, |d| <= (4^J-1)/3, do not
   wrap around the ring (support 4|d|+1 < L).

Remarks: anticommuting cliques in this orbit appear bounded (largest found: 8), so the clique method fails; the Riesz-product
certificate only needs f to vanish on supp(phi) - {0}, not on all pairwise differences.
Checks: recursions on a table (k<=300), machine == table, direct Pauli propagation for all 121 positive n in D with n <= 341.

## Perturbation away from the Clifford point

**Theorem.** Let delta = |h - pi/4| <= 2^{-5}. Every (T, tau_h)-invariant state satisfies |omega(Z0)| <= 2 delta^{1/10}.

**Proof.** U_h = U_{pi/4} e^{-i delta' M}, M = sum_j Z_j, delta' = h - pi/4, so tau_h(B) = e^{i delta' M} tau_0(B) e^{-i delta' M}
(tau_0 := tau_{pi/4}) and ||tau_h(B) - tau_0(B)|| <= |delta| ||[M, tau_0(B)]|| <= 2 delta |supp tau_0(B)|.
Telescoping, ||tau_h^k(Z0) - tau_0^k(Z0)|| <= sum_{s=1}^k 2 delta (2s+1) = 2 delta (k^2 + 2k).
With O_n^h = T^n tau_h^{2n}(Z0) and f_h(d) = Re omega(O_0^h O_d^h): for d in D_J (balanced base-4, |d| <= (4^J-1)/3),
O_0 anticommutes with O_d at delta = 0, so |f_h(d)| <= ||O_d^h - O_d^0|| <= 2 delta (k^2+2k) with k = 2|d|, hence <= 2 delta 16^J.
The Riesz identity becomes  m^2 2^J <= sum_d f_h(d) phi_J(d) <= 1 + (2^J - 1) * 2 delta 16^J, i.e.
  m^2 <= 2^{-J} + 2 delta 16^J.
Take J = floor(log2(1/delta)/5) >= 1: 2^{-J} <= 2 delta^{1/5}, 16^J <= delta^{-4/5}, so m^2 <= 4 delta^{1/5}.

Comment: this is the first bound of this type off the Clifford point, but it is weak (it beats lambda(h) only for delta < ~5e-8).
The loss is the crude growth estimate 2 delta k^2; a light-cone-edge estimate of the anticommutators would improve the exponent.
