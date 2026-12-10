# Unconditional Vanishing of Single-Site Magnetization and Infinite Fractal Anticommuting Cliques at $h = \pi/4$

## Main Results

Let $\tau_{\pi/4}(A) = U_{\pi/4}^\dagger A U_{\pi/4}$ be the Heisenberg Floquet automorphism of the 1D self-dual kicked Ising model (SD-KIM) at the Clifford point $h = \pi/4$ ($\cos 2h = 0$, $\sin 2h = 1$), acting on local Pauli operators by
$$
\tau_{\pi/4}(Y_j) = -Z_j, \qquad
\tau_{\pi/4}(Z_j) = -Z_{j-1} X_j Z_{j+1}, \qquad
\tau_{\pi/4}(X_j) = Z_{j-1} Y_j Z_{j+1},
$$
and let $T$ be the one-site spatial translation $T(P_j) = P_{j+1}$.

**Theorem 1 (Exact Vanishing of Single-Site Magnetization at $h = \pi/4$).**
*For every $(T^2, \tau_{\pi/4}^2)$-invariant state $\varphi_0$ on the infinite spin chain (and in particular for every $(T, \tau_{\pi/4})$-invariant state $\omega$),*
$$
\varphi_0(X_0) = \varphi_0(Y_0) = \varphi_0(Z_0) = 0.
$$
*More explicitly, for every integer $K \ge 1$, the $2^K$ Hermitian involutions*
$$
Q_A := T^{-\sum_{a \in A} 4^a}\,\tau_{\pi/4}^{2\sum_{a \in A} 4^a}(Z_0), \qquad A \subseteq \{1, 2, \dots, K\},
$$
*all lie in the $(T^2, \tau_{\pi/4}^2)$-orbit of $Z_0$ and are pairwise anticommuting: $Q_A Q_B + Q_B Q_A = 2\delta_{A,B} I$. Hence $|\varphi_0(Z_0)| \le 2^{-K/2}$ for all $K \ge 1$.*

This unconditionally closes the open $h = \pi/4$ single-site magnetization problem (improving the prior $W=9$ SDP upper bound $|\omega(Z_0)| \le 0.239362$ to exact zero, while simultaneously generalizing from $(T, \tau_{\pi/4})$-invariant states to all $(T^2, \tau_{\pi/4}^2)$-invariant states).

**Theorem 2 (Universal Finite-Check Infinite-Clique Criteria for Arbitrary Width-$w$ Paulis at $h = \pi/4$).**
*Let $P$ be any non-identity Pauli string of width $w \ge 1$ (supported on $\{0, \dots, w-1\}$), and choose any integer $M \ge 2$ with $2^{M-1} > w + 1$. Denote by $\langle P, Q \rangle_{\mathrm{symp}} \in \mathbb{F}_2$ the Pauli anticommutation indicator ($1$ if $PQ = -QP$, $0$ if $PQ = QP$).*
1. *(Light-Cone Criterion)* *For every $d \ge 1$ and $\sigma \in \{+1, -1\}$,*
   $$
   \langle P,\; T^{\sigma 2^M d} \tau_{\pi/4}^{2^M d}(P) \rangle_{\mathrm{symp}}
   = \langle P,\; T^{\sigma 2^M} \tau_{\pi/4}^{2^M}(P) \rangle_{\mathrm{symp}} =: \chi_\sigma(P).
   $$
   *If $\chi_+(P) = 1$ or $\chi_-(P) = 1$, then $\{(T^{\sigma}\tau_{\pi/4})^{2^M k}(P) : k \ge 0\}$ is an infinite pairwise-anticommuting sequence in the $(T^2, \tau_{\pi/4}^2)$-orbit of $P$, whence $\varphi_0(P) = 0$ for every $(T^2, \tau_{\pi/4}^2)$-invariant state $\varphi_0$.*
2. *(Quaternary Fractal Criterion)* *Let $\mathcal{S} := \{d \in \mathbb{Z}_{\ge 1} : d = \sum_{a \ge 0} \epsilon_a 4^a,\; \epsilon_a \in \{-1, 0, +1\}\}$. For every $v \ge 0$, every odd $d \in \mathcal{S}$, and $\sigma \in \{+1, -1\}$,*
   $$
   \langle P,\; T^{\sigma 2^{M+2v-1} d} \tau_{\pi/4}^{2^{M+2v} d}(P) \rangle_{\mathrm{symp}}
   = \begin{cases}
   \kappa_\sigma^{(M,1)}(P) := \langle P,\; T^{\sigma 2^{M-1}} \tau_{\pi/4}^{2^M}(P) \rangle_{\mathrm{symp}} & \text{if } d \equiv 1 \pmod 4,\\
   \kappa_\sigma^{(M,3)}(P) := \langle P,\; T^{\sigma 3\cdot 2^{M-1}} \tau_{\pi/4}^{3\cdot 2^M}(P) \rangle_{\mathrm{symp}} & \text{if } d \equiv 3 \pmod 4.
   \end{cases}
   $$
   *If $\kappa_\sigma^{(M,1)}(P) = \kappa_\sigma^{(M,3)}(P) = 1$ for some $\sigma \in \{+1, -1\}$ and some $M$ (of either parity) with $2^{M-1} > w + 1$, then $\{T^{\sigma 2^{M-1}\sum_{a \in A} 4^a}\tau_{\pi/4}^{2^M \sum_{a \in A} 4^a}(P) : A \subseteq \{0, \dots, K-1\}\}$ is a size-$2^K$ pairwise-anticommuting clique in the $(T^2, \tau_{\pi/4}^2)$-orbit of $P$ for every $K \ge 1$, whence $\varphi_0(P) = 0$ for every $(T^2, \tau_{\pi/4}^2)$-invariant state $\varphi_0$.*

---

## 1. Symplectic Representation and Exact Frobenius-Matrix Identities

Identify each Pauli string $P = \prod_{j \in \mathbb{Z}} X_j^{a_j} Z_j^{b_j}$ (up to global phase) with the column vector $v = (a(u), b(u))^{\mathsf{T}} \in \mathbb{F}_2[u, u^{-1}]^2$, where $a(u) = \sum_j a_j u^j$ and $b(u) = \sum_j b_j u^j$. Spatial translation $T^r$ acts as multiplication by $u^r$, and $\tau_{\pi/4}$ acts as the $\mathbb{F}_2[u, u^{-1}]$-linear symplectic matrix
$$
M_\tau = \begin{pmatrix} 1 & 1 \\ 1 + L & L \end{pmatrix}, \qquad L := u + u^{-1},
$$
which has $\det(M_\tau) = 1$ and $\operatorname{tr}(M_\tau) = 1 + L$. By Cayley–Hamilton over $\mathbb{F}_2[L]$, $M_\tau^2 = (1 + L) M_\tau + I$. Define polynomials $f_t(L) \in \mathbb{F}_2[L]$ for $t \ge 0$ by
$$
f_0(L) = 0, \qquad f_1(L) = 1, \qquad f_{t+1}(L) = (1 + L) f_t(L) + f_{t-1}(L) \pmod 2.
$$
By induction on $t \ge 1$,
$$
M_\tau^t = f_t(L)\, M_\tau + f_{t-1}(L)\, I,
$$
and $f_t(L)$ is monic of degree $t - 1$ in $L$.

**Lemma 1 (Frobenius Doubling and Block-Scaling Identities).**
*Over $\mathbb{F}_2[L]$:*
1. *For all $m \ge 0$,*
   $$
   f_{2m}(L) = (1 + L)\, f_m(L)^2, \qquad f_{2m+1}(L) = \bigl(f_m(L) + f_{m+1}(L)\bigr)^2.
   $$
2. *For all $M \ge 0$ and $d \ge 1$,*
   $$
   f_{2^M d}(L) = f_d(L^{2^M})\, f_{2^M}(L), \qquad
   f_{2^M d - 1}(L) = f_d(L^{2^M})\, f_{2^M - 1}(L) + f_{d-1}(L^{2^M}),
   $$
   *where $f_{2^M}(L) = (1 + L)^{2^M - 1}$ and $L^{2^M} = u^{2^M} + u^{-2^M}$.*

*Proof.*
For (2), because $\operatorname{char}(\mathbb{F}_2) = 2$, $M_\tau^{2^M}$ has $\det(M_\tau^{2^M}) = 1$ and $\operatorname{tr}(M_\tau^{2^M}) = \operatorname{tr}(M_\tau)^{2^M} = (1 + L)^{2^M} = 1 + L^{2^M}$. Applying Cayley–Hamilton to $M_\tau^{2^M}$ gives
$$
M_\tau^{2^M d} = (M_\tau^{2^M})^d = f_d(L^{2^M})\, M_\tau^{2^M} + f_{d-1}(L^{2^M})\, I.
$$
Substituting $M_\tau^{2^M} = f_{2^M}(L) M_\tau + f_{2^M - 1}(L) I$ and equating coefficients of $M_\tau$ and $I$ yields both identities in (2) (since $I$ and $M_\tau$ are linearly independent over $\mathbb{F}_2[L]$). Setting $M = 1$ gives $f_{2m} = (1+L)f_m^2$ and $f_{2m-1} = f_m^2 + f_{m-1}^2 = (f_m + f_{m-1})^2$ (since $f_2 = 1+L$ and $f_1 = 1$), proving (1) and by induction $f_{2^M}(L) = (1+L)^{2^M - 1}$. $\square$

For $t \ge 0$ and $r \in \mathbb{Z}$, define $c(t, r) := [u^r]\, f_t(u + u^{-1}) \in \mathbb{F}_2$. Clearly $c(t, -r) = c(t, r)$, $c(0, r) = 0$, and $c(1, r) = \delta_{r, 0}$.

**Lemma 2 (Four Exact Recurrences for $c(t, r)$).**
*For all $m \ge 0$ and $j \in \mathbb{Z}$,*
$$
c(2m, 2j) = c(m, j), \qquad c(2m, 2j+1) = c(m, j) + c(m, j+1),
$$
$$
c(2m+1, 2j) = c(m, j) + c(m+1, j), \qquad c(2m+1, 2j+1) = 0.
$$

*Proof.*
Over $\mathbb{F}_2[u, u^{-1}]$, squaring maps $f_m(u + u^{-1})^2 = f_m(u^2 + u^{-2})$, which is supported strictly on even powers of $u$. From Lemma 1(1),
$$
f_{2m}(u + u^{-1}) = (1 + u + u^{-1}) f_m(u^2 + u^{-2}), \qquad
f_{2m+1}(u + u^{-1}) = f_m(u^2 + u^{-2}) + f_{m+1}(u^2 + u^{-2}).
$$
Extracting $[u^{2j}]$ and $[u^{2j+1}]$ from both equations gives all four recurrences immediately. $\square$

---

## 2. Proof of Theorem 1 (Quaternary Signed-Base-4 Induction)

Let $\mathcal{S} \subset \mathbb{Z}_{\ge 1}$ be the set of positive integers admitting a signed base-$4$ expansion $d = \sum_{a \ge 0} \epsilon_a 4^a$ with $\epsilon_a \in \{-1, 0, +1\}$. Equivalently, $\mathcal{S}$ is the smallest set containing $1$ and closed under $q \mapsto 4q$, $q \mapsto 4q + 1$, and $q \mapsto 4q - 1$ (since any $d \in \mathcal{S}$ has $d \not\equiv 2 \pmod 4$, so $d \in \{1\}$ or $d = 4q + \epsilon$ with $\epsilon \in \{-1, 0, +1\}$ and $q \in \mathcal{S}$ strictly smaller than $d$).

**Proposition 1 (Quaternary Induction).**
*For every $d \in \mathcal{S}$,*
$$
(A)\;\; c(2d, d) = 1, \qquad (B)\;\; c(2d + 1, d) = 0, \qquad (C)\;\; c(2d - 1, d) = 0.
$$

*Proof.*
By strong induction on $d \in \mathcal{S}$ using Lemma 2:
- **Base case $d = 1$:** $c(2, 1) = c(1, 0) + c(1, 1) = 1 + 0 = 1$; $c(3, 1) = 0$ and $c(1, 1) = 0$ (both arguments odd).
- **Case $d = 4q$ ($q \in \mathcal{S}$):**
  - $c(8q, 4q) = c(4q, 2q) = c(2q, q) = 1$ by $(A)_q$.
  - $c(8q+1, 4q) = c(4q, 2q) + c(4q+1, 2q) = c(2q, q) + \bigl(c(2q, q) + c(2q+1, q)\bigr) = c(2q+1, q) = 0$ by $(B)_q$.
  - $c(8q-1, 4q) = c(4q-1, 2q) + c(4q, 2q) = \bigl(c(2q-1, q) + c(2q, q)\bigr) + c(2q, q) = c(2q-1, q) = 0$ by $(C)_q$.
- **Case $d = 4q + 1$ ($q \in \mathcal{S}$):**
  - $c(8q+2, 4q+1) = c(4q+1, 2q) + c(4q+1, 2q+1) = \bigl(c(2q, q) + c(2q+1, q)\bigr) + 0 = 1 + 0 = 1$ by $(A)_q, (B)_q$.
  - $c(8q+3, 4q+1) = 0$ and $c(8q+1, 4q+1) = 0$ (both arguments odd).
- **Case $d = 4q - 1$ ($q \in \mathcal{S}$):**
  - $c(8q-2, 4q-1) = c(4q-1, 2q-1) + c(4q-1, 2q) = 0 + \bigl(c(2q-1, q) + c(2q, q)\bigr) = 0 + 1 = 1$ by $(A)_q, (C)_q$.
  - $c(8q-1, 4q-1) = 0$ and $c(8q-3, 4q-1) = 0$ (both arguments odd). $\square$

**Proof of Theorem 1.**
For $Z_0$, $v = (0, 1)^{\mathsf{T}}$, so $M_\tau v = (1, L)^{\mathsf{T}}$, giving
$$
\langle Z_0,\; T^r \tau_{\pi/4}^t(Z_0) \rangle_{\mathrm{symp}} = [u^{-r}] f_t(u + u^{-1}) = c(t, r) \pmod 2.
$$
For any two distinct subsets $A, B \subseteq \{1, 2, \dots, K\}$, let $m_A = \sum_{a \in A} 4^a$ and $m_B = \sum_{a \in B} 4^a$. Both $m_A$ and $m_B$ are even, so $Q_A = T^{-m_A}\tau_{\pi/4}^{2m_A}(Z_0)$ lies in the $(T^2, \tau_{\pi/4}^2)$-orbit of $Z_0$. Furthermore, $d := |m_B - m_A| = |\sum_{a=1}^K (\mathbf{1}_{a \in B} - \mathbf{1}_{a \in A}) 4^a|$ belongs to $\mathcal{S}$. By $(T, \tau_{\pi/4})$-invariance of the symplectic form and Proposition 1(A),
$$
\langle Q_A, Q_B \rangle_{\mathrm{symp}} = c(2d, d) = 1.
$$
Thus $\{Q_A : A \subseteq \{1, \dots, K\}\}$ is a family of $N = 2^K$ pairwise anticommuting Hermitian involutions. For any state $\varphi_0$ and any real coefficients $x_A \in \mathbb{R}$, positivity gives
$$
0 \le \varphi_0\!\left(\Bigl(\sum_A x_A Q_A\Bigr)^2\right) = \sum_A x_A^2
\implies \sum_A \varphi_0(Q_A)^2 \le 1
$$
(taking $x_A = \varphi_0(Q_A)$ and applying Cauchy–Schwarz: $\bigl(\sum_A \varphi_0(Q_A)^2\bigr)^2 = \varphi_0(\sum_A x_A Q_A)^2 \le \varphi_0((\sum_A x_A Q_A)^2) = \sum_A \varphi_0(Q_A)^2$). Since $\varphi_0$ is $(T^2, \tau_{\pi/4}^2)$-invariant, $\varphi_0(Q_A) = \varphi_0(Z_0)$ for all $A$, giving $2^K \varphi_0(Z_0)^2 \le 1$ for every $K \ge 1$, hence $\varphi_0(Z_0) = 0$.

For $Y_0 = -\tau_{\pi/4}^{-1}(Z_0)$, applying $\tau_{\pi/4}^{-1}$ to the same clique gives $2^K$ pairwise anticommuting operators in the $(T^2, \tau_{\pi/4}^2)$-orbit of $Y_0$, so $\varphi_0(Y_0) = 0$.

For $X_0$, $v = (1, 0)^{\mathsf{T}}$ gives $A_{X_0}(u) = 1 + L = 1 + u + u^{-1}$ and $B_{X_0}(u) = 0$, so for every $t \ge 1$, $\langle X_0, T^t \tau_{\pi/4}^t(X_0) \rangle_{\mathrm{symp}} = c(t, t-1) + c(t, t) + c(t, t+1) = 1 + 0 + 0 = 1$ (since $f_t(L)$ is monic of degree $t - 1$ in $L = u + u^{-1}$, so $[u^{t-1}]f_t = 1$ and $[u^t]f_t = [u^{t+1}]f_t = 0$). Hence $\{(T\tau_{\pi/4})^{2k}(X_0) : k \ge 0\}$ is an infinite pairwise-anticommuting sequence in the $(T^2, \tau_{\pi/4}^2)$-orbit of $X_0$, proving $\varphi_0(X_0) = 0$. $\square$

---

## 3. Proof of Theorem 2 (Universal Finite-Check Infinite-Clique Criteria)

For a general Pauli string $P$ with symplectic vector $v = (a(u), b(u))^{\mathsf{T}}$ of width $w$, writing $M_\tau^t = f_t(L) M_\tau + f_{t-1}(L) I$ yields, for all $t \ge 1$ and $r \in \mathbb{Z}$,
$$
\langle P,\; T^r \tau_{\pi/4}^t(P) \rangle_{\mathrm{symp}}
= [u^{-r}]\bigl( f_t(u + u^{-1}) A_P(u) + f_{t-1}(u + u^{-1}) B_P(u) \bigr)
= \sum_{e \in \operatorname{supp}(A_P)} c(t, -r - e) + \sum_{e \in \operatorname{supp}(B_P)} c(t - 1, -r - e) \pmod 2,
$$
where
$$
A_P(u) := a(u^{-1})\bigl((1+L)a(u) + L b(u)\bigr) + b(u^{-1})\bigl(a(u) + b(u)\bigr), \qquad
B_P(u) := a(u^{-1}) b(u) + b(u^{-1}) a(u),
$$
and every exponent $e \in \operatorname{supp}(A_P) \cup \operatorname{supp}(B_P)$ satisfies $|e| \le w + 1$.

### Proof of Part (1) (Light-Cone Criterion)
Fix $M \ge 2$ with $2^{M-1} > w + 1$, so $|e| < 2^{M-1} < 2^M$ for every $e \in \operatorname{supp}(A_P) \cup \operatorname{supp}(B_P)$. By Lemma 1(2),
$$
f_{2^M d}(u + u^{-1}) = f_d(u^{2^M} + u^{-2^M})\, f_{2^M}(u + u^{-1}), \qquad
f_{2^M d - 1}(u + u^{-1}) = f_d(u^{2^M} + u^{-2^M})\, f_{2^M - 1}(u + u^{-1}) + f_{d-1}(u^{2^M} + u^{-2^M}).
$$
Because $f_d(L)$ is monic of degree $d - 1$, $f_d(u^{2^M} + u^{-2^M})$ has leading term $u^{2^M(d - 1)}$ and all remaining terms of degree $\le 2^M(d - 2)$, while $f_{d-1}(u^{2^M} + u^{-2^M})$ has degree $\le 2^M(d - 2)$. Meanwhile $\deg_u f_{2^M} = 2^M - 1$ and $\deg_u f_{2^M - 1} = 2^M - 2$. Therefore, for every $d \ge 1$ and every $|e| < 2^M$,
$$
c(2^M d,\; 2^M d + e) = c(2^M,\; 2^M + e), \qquad
c(2^M d - 1,\; 2^M d + e) = c(2^M - 1,\; 2^M + e).
$$
Summing over $e \in \operatorname{supp}(A_P)$ and $\operatorname{supp}(B_P)$ (using $c(t, -r) = c(t, r)$) shows that $\langle P, T^{\sigma 2^M d} \tau_{\pi/4}^{2^M d}(P) \rangle_{\mathrm{symp}} = \chi_\sigma(P)$ for all $d \ge 1$. If $\chi_\sigma(P) = 1$, then $\{(T^\sigma \tau_{\pi/4})^{2^M k}(P) : k \ge 0\}$ is an infinite pairwise-anticommuting sequence in the $(T^2, \tau_{\pi/4}^2)$-orbit of $P$, forcing $\varphi_0(P) = 0$.

### Proof of Part (2) (Quaternary Fractal Criterion)
First establish the period-$2$ stability in $M$ of the half-light-cone kernels
$$
a_M(e) := c(2^M,\; 2^{M-1} + e), \qquad b_M(e) := c(2^M - 1,\; 2^{M-1} + e) \qquad (|e| < 2^{M-1}).
$$
- **Closed form of $a_M(e)$:** Since $f_{2^M}(u + u^{-1}) = (1 + u + u^{-1})^{2^M - 1} = u^{-(2^M - 1)} (1 + u + u^2)^{2^M - 1}$ and $(1 + u + u^2)^{2^M - 1} = (1 + u^{2^M} + u^{2 \cdot 2^M})/(1 + u + u^2) = (1 + u)(1 + u^3 + u^6 + \dots) \pmod{u^{2^M}}$, for every $0 \le r < 2^M$ we have $c(2^M, r) = 1 \iff (2^M - 1 - r) \not\equiv 2 \pmod 3$. Setting $r = 2^{M-1} + e$ (which lies in $(0, 2^M)$ for $|e| < 2^{M-1}$) gives
  $$
  a_M(e) = 1 \iff e \not\equiv \begin{cases} -1 \pmod 3 & (M \text{ even}), \\ +1 \pmod 3 & (M \text{ odd}), \end{cases}
  $$
  so $a_{M+2}(e) = a_M(e)$ for all $|e| < 2^{M-1}$.
- **Period-$2$ stability of $b_M(e)$:** If $e$ is odd, then $2^{M-1} + e$ and $2^M - 1$ are both odd (for $M \ge 2$), so $b_M(e) = 0$ by Lemma 2. If $e = 2k$ is even (so $|k| < 2^{M-2}$), Lemma 2 gives
  $$
  b_M(2k) = c(2^M - 1,\; 2^{M-1} + 2k) = b_{M-1}(k) + a_{M-1}(k).
  $$
  At $e = 0$, $a_{M-1}(0) = 1$ for all $M \ge 2$ and $b_1(0) = c(1, 1) = 0$, so $b_M(0) = (M - 1) \bmod 2$. By strong induction on $|e|$ (since $|k| = |e|/2 < |e|$ for $e \ne 0$) and period-$2$ stability of $a_{M-1}(k)$, we obtain $b_{M+2}(e) = b_M(e)$ for all $|e| < 2^{M-1}$.

Now let $M' := M + 2v$ ($v \ge 0$) and let $d \in \mathcal{S}$ be odd. Write $d = 2j + 1$, so $2^{M'-1} d = 2^{M'} j + 2^{M'-1}$. For any $|e| < 2^{M'-1}$, the exponent $2^{M'-1} d + e$ is strictly between $2^{M'} j$ and $2^{M'}(j + 1)$:
1. $f_{d-1}(u^{2^{M'}} + u^{-2^{M'}})$ is supported strictly on multiples of $2^{M'}$, so it contributes $0$ to $[u^{2^{M'-1} d + e}] f_{2^{M'} d - 1}$.
2. Because $\deg_u f_{2^{M'}} = 2^{M'} - 1$ and $\deg_u f_{2^{M'} - 1} = 2^{M'} - 2$, only the two nearest multiples $u^{2^{M'} j}$ and $u^{2^{M'}(j+1)}$ in $f_d(u^{2^{M'}} + u^{-2^{M'}})$ can contribute to $[u^{2^{M'-1} d + e}]$:
   $$
   c(2^{M'} d,\; 2^{M'-1} d + e) = c(d, j)\, a_{M'}(e) + c(d, j + 1)\, a_{M'}(-e),
   $$
   $$
   c(2^{M'} d - 1,\; 2^{M'-1} d + e) = c(d, j)\, b_{M'}(e) + c(d, j + 1)\, b_{M'}(-e).
   $$
3. Since $d \in \mathcal{S}$ is odd, either $d = 4q + 1$ or $d = 4q - 1$ ($q \in \mathcal{S} \cup \{0\}$):
   - If $d = 4q + 1$, then $j = 2q$ is even and $j + 1 = 2q + 1$ is odd; by Lemma 2 and Proposition 1, $c(d, j + 1) = 0$ and $c(d, j) = c(2q, q) + c(2q + 1, q) = 1$ (including $q = 0$: $c(1, 0) = 1$).
   - If $d = 4q - 1$ ($q \in \mathcal{S}$), then $j = 2q - 1$ is odd and $j + 1 = 2q$ is even; by Lemma 2 and Proposition 1, $c(d, j) = 0$ and $c(d, j + 1) = c(2q - 1, q) + c(2q, q) = 1$.

Combining (1)–(3) with $a_{M'}(\pm e) = a_M(\pm e)$ and $b_{M'}(\pm e) = b_M(\pm e)$ yields the exact two-case reduction of Theorem 2(2): every $d \equiv 1 \pmod 4$ reduces to $d = 1, v = 0$, and every $d \equiv 3 \pmod 4$ reduces to $d = 3, v = 0$. Finally, for any distinct $A, B \subseteq \{0, \dots, K-1\}$, writing $|\sum_{a \in B} 4^a - \sum_{a \in A} 4^a| = 4^v d$ with $v \ge 0$ and odd $d \in \mathcal{S}$ shows that every pair in the size-$2^K$ family anticommutes whenever $\kappa_\sigma^{(M,1)}(P) = \kappa_\sigma^{(M,3)}(P) = 1$, forcing $\varphi_0(P) = 0$. $\square$

---

## 4. Exact Width $w \le 4$ Census (Verified by `code/verify_pi4_quaternary_fractal_cliques.py`)

For canonical width-$w$ Pauli strings (length $w$ with non-identity endpoints):

| Width $w$ | Total | Killed by Thm 2(1) (LC) | Killed by Thm 2(2) only (Q) | Total Killed ($\varphi_0(P)=0$) | $(T^2, \tau_{\pi/4}^2)$-Abelian | Non-Abelian Survivors |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 1 | 2 | **3 / 3** | 0 | 0 |
| 2 | 9 | 2 | 0 | **2 / 9** | 7 (`XX,XY,XZ,YX,YZ,ZX,ZY`) | 0 |
| 3 | 36 | 21 | 14 | **35 / 36** | 0 | 1 (`XIX`) |
| 4 | 144 | 68 | 24 | **92 / 144** | 26 | 26 |

At width $1$ and width $2$, Theorem 2 achieves a **100% sharp dichotomy**: every non-abelian Pauli string vanishes identically on every $(T^2, \tau_{\pi/4}^2)$-invariant state, while all 7 surviving width-$2$ strings have strictly commuting $(T^2, \tau_{\pi/4}^2)$-orbits (the 6 dimer-scar stabilizers `XY, XZ, YX, YZ, ZX, ZY` plus `XX`, whose polynomial $A_{XX}(u) f_{2m}(L) = (u+u^{-1})(1+u^2+u^{-2})f_m(u^2+u^{-2})$ is supported strictly on odd powers of $u$). At width $3$, 35 of 36 strings vanish unconditionally, with `XIX` the sole survivor (whose $A(u) = (u^2+u^{-2})(1+u+u^{-1})$ is divisible by $1+u+u^2$).

---

## Verification

Run `python3 code/verify_pi4_quaternary_fractal_cliques.py`, which checks:
1. Exact agreement between direct Pauli evolution $\tau_{\pi/4}$ and the $\mathbb{F}_2[u, u^{-1}]$ symplectic formula for $t \le 14$.
2. All four recurrences for $c(t, r)$ against direct polynomial expansion for $t < 80$.
3. Proposition 1 for all $2186$ elements $d \in \mathcal{S}$ with $d < 4^7$, plus explicit pairwise anticommutation of the size-$256$ $(T^2, \tau_{\pi/4}^2)$-clique for $Z_0$ and $Y_0$, and the light-cone sequence for $X_0$.
4. Exact closed form of $a_M(e)$ and period-$2$ stability of $b_M(e)$ for $5 \le M \le 12$.
5. Complete census of Theorem 2 across all $192$ canonical Pauli strings of width $w \le 4$.
