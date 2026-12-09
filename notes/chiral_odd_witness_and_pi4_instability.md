# Chiral Odd-Parity Witness Theorem and Exact $O(\varepsilon^2)$ Secular Drift of the $h = \pi/4$ Clifford Scar

## 1. Setup and Notation

Let $\mathcal{A} = \overline{\bigotimes_{j \in \mathbb{Z}} M_2(\mathbb{C})}^{C^*}$ be the one-dimensional spin-$1/2$ chain with Pauli operators $X_j, Y_j, Z_j$, right spatial shift $T(A_j) = A_{j+1}$, spatial reflection $R(A_j) = A_{-j}$, and self-dual kicked Ising Floquet automorphism $\tau_h$ ($h \in \mathbb{R}$):
$$\tau_h(X_j) = -Z_{j-1}\bigl(\cos(2h)\,X_j - \sin(2h)\,Y_j\bigr)Z_{j+1}, \qquad \tau_h(Y_j) = -Z_j,$$
$$\tau_h(Z_j) = -Z_{j-1}\bigl(\sin(2h)\,X_j + \cos(2h)\,Y_j\bigr)Z_{j+1}.$$
On a periodic ring of length $L$, $\tau_h(A) = U_h^\dagger A U_h$ with
$$U_h = \exp\!\left(-i\frac{\pi}{4}\sum_{j=0}^{L-1} X_j\right)\exp\!\left(-i\frac{\pi}{4}\sum_{j=0}^{L-1} Z_j Z_{j+1} - i h \sum_{j=0}^{L-1} Z_j\right).$$
Let $\Phi := T^{-1}\tau_h$. By the exact index-$4$ chiral wedge factorization (`notes/chiral_factorization_and_subquarter_bound.tex`, Theorem 2.1),
$$\Phi(\mathcal{A}_{[1,\infty)}) = \mathcal{C}_0 \otimes \mathcal{A}_{[1,\infty)}, \qquad \mathcal{C}_0 := \mathrm{Alg}(\tilde{X}_0, \tilde{Y}_0, \tilde{Z}_0) \cong M_2(\mathbb{C}),$$
where
$$\tilde{X}_0 := Z_{-1} X_0, \qquad \tilde{Y}_0 := Z_{-1} Y_0, \qquad \tilde{Z}_0 := Z_0,$$
and the shifted chiral qubit factors $\mathcal{C}_k := \Phi^k(\mathcal{C}_0)$ ($k \in \mathbb{Z}$) pairwise commute and generate the wedge algebra
$$\mathcal{B}_+ := \overline{\bigcup_{n=0}^\infty \Phi^n(\mathcal{A}_{[1,\infty)})}^{\|\cdot\|} = \left(\bigotimes_{k=0}^\infty \mathcal{C}_k\right) \otimes \mathcal{A}_{[1,\infty)}.$$
For each $k \ge 0$, write $\tilde{A}_k := \Phi^k(\tilde{A}_0)$ for $A \in \{I, X, Y, Z\}$.

---

## 2. Chiral Odd-$(\tilde{X}, \tilde{Z})$ Anticommutation Law and Nearest-Neighbour Collapse

### Theorem 1 (Full Chiral Odd-$(\tilde{X}, \tilde{Z})$ Witness Theorem)

Fix any $h \in \mathbb{R}$, any integer $m \ge 1$, and any finite chiral Pauli string
$$P = \bigotimes_{k=0}^{m-1} \tilde{\sigma}^{(k)}_k \in \bigotimes_{k=0}^{m-1} \mathcal{C}_k, \qquad \tilde{\sigma}^{(k)} \in \{I, \tilde{X}, \tilde{Y}, \tilde{Z}\}.$$
Let $n_{XZ}(P) := \#\{0 \le k < m : \tilde{\sigma}^{(k)} \in \{\tilde{X}, \tilde{Z}\}\}$. Then:

1. **Exact all-$h$ chiral parity law.** For every integer $t \ge 1$,
   $$\Phi^t(P)\,X_0 = (-1)^{n_{XZ}(P)} X_0\,\Phi^t(P), \qquad \Phi^t(P)\,Y_0 = (-1)^{n_{XZ}(P)} Y_0\,\Phi^t(P).$$
   In particular, $\{\Phi^t(P), X_0\} = \{\Phi^t(P), Y_0\} = 0$ for all $t \ge 1$ whenever $n_{XZ}(P)$ is odd, and $[\Phi^t(P), X_0] = [\Phi^t(P), Y_0] = 0$ for all $t \ge 1$ whenever $n_{XZ}(P)$ is even.

2. **Half-line GNS glider anticommutation.** Let $\omega$ be any $(T, \tau_h)$-invariant state on $\mathcal{A}$ with GNS representation $(\pi_\omega, \mathcal{H}_\omega, \Omega_\omega)$, and let $Q_P \in \pi_\omega(\mathcal{A})''$ be any weak-operator-topology (WOT) limit point of the Cesàro averages $\frac{1}{N}\sum_{t=1}^N \pi_\omega(\Phi^t(P))$. Then $Q_P$ is a self-adjoint contraction with $\langle \Omega_\omega, Q_P \Omega_\omega \rangle = \omega(P)$, $\Phi(Q_P) = Q_P$,
   $$Q_P \in \mathcal{T}_+ := \bigcap_{t=0}^\infty \pi_\omega\!\left(\Phi^t(\mathcal{A}_{(-\infty, 0]})\right)'', \qquad Q_P \in \pi_\omega(\mathcal{B}_+)',$$
   and whenever $n_{XZ}(P)$ is odd,
   $$\{Q_P, \pi_\omega(X_0)\} = \{Q_P, \pi_\omega(Y_0)\} = 0, \qquad \{Q_P, \pi_\omega(\Phi^k(Z_{-1}))\} = 0 \quad \forall k \ge 0.$$
   Consequently, $\{Q_P, T^{-1}(Q_{Z_0})\} = \{T(Q_P), Q_{Z_0}\} = 0$ for any WOT Cesàro limit point $Q_{Z_0}$ of $\frac{1}{N}\sum_{t=1}^N \pi_\omega(\Phi^t(Z_0))$, while $[Q_{P_1}, Q_{P_2}] = 0$ for any two chiral strings $P_1, P_2 \in \bigotimes_{k \ge 0} \mathcal{C}_k$.

3. **Explicit $h$-dependent 2-shift identity.** The odd-$n_{XZ}$ chiral operator $\tilde{X}_1 = \Phi(\tilde{X}_0)$ satisfies
   $$T^2(\tilde{X}_1) = -Z_{-1}\bigl(\cos(2h)\,X_0 - \sin(2h)\,Y_0\bigr)\bigl(\sin(2h)\,X_1 + \cos(2h)\,Y_1\bigr)Z_2.$$

### Proof

**Step 1 ($Y_0$-parity on $\mathcal{C}_k$ for all $k \ge 0$).** We show by induction on $k \ge 0$ that
$$[Y_0, \tilde{Y}_k] = 0, \qquad \{Y_0, \tilde{X}_k\} = \{Y_0, \tilde{Z}_k\} = 0 \qquad \forall k \ge 0.$$
For $k = 0$, $\tilde{X}_0 = Z_{-1} X_0$, $\tilde{Y}_0 = Z_{-1} Y_0$, and $\tilde{Z}_0 = Z_0$ directly satisfy $[Y_0, \tilde{Y}_0] = 0$ and $\{Y_0, \tilde{X}_0\} = \{Y_0, \tilde{Z}_0\} = 0$.
For $k = 1$, direct evaluation of $\Phi = T^{-1}\tau_h$ yields
$$\tilde{Y}_1 = Z_{-3}\bigl(\sin(2h)\,X_{-2} + \cos(2h)\,Y_{-2}\bigr) \in \mathcal{A}_{(-\infty, -1]},$$
$$\tilde{Z}_1 = -Z_{-2}\bigl(\sin(2h)\,X_{-1} + \cos(2h)\,Y_{-1}\bigr)Z_0 \in \mathcal{A}_{(-\infty, -1]} \otimes Z_0.$$
Since $\tau_h(\mathcal{A}_{(-\infty, -1]}) \subset \mathcal{A}_{(-\infty, 0]}$, applying $T^{-1}$ gives $\Phi(\mathcal{A}_{(-\infty, -1]}) \subset \mathcal{A}_{(-\infty, -1]}$. By induction on $k \ge 1$:
- $\tilde{Y}_k = \Phi^{k-1}(\tilde{Y}_1) \in \mathcal{A}_{(-\infty, -1]}$, hence $[Y_0, \tilde{Y}_k] = 0$;
- if $\tilde{Z}_k = A_k \otimes Z_0$ with $A_k \in \mathcal{A}_{(-\infty, -1]}$, then $\tilde{Z}_{k+1} = \Phi(A_k)\,\tilde{Z}_1 \in \mathcal{A}_{(-\infty, -1]} \otimes Z_0$, hence $\{Y_0, \tilde{Z}_k\} = 0$ for all $k \ge 1$;
- $\tilde{X}_k = -i \tilde{Y}_k \tilde{Z}_k \in \mathcal{A}_{(-\infty, -1]} \otimes Z_0$ for all $k \ge 1$, hence $\{Y_0, \tilde{X}_k\} = 0$.

Therefore, for every finite chiral Pauli string $P = \bigotimes_{k=0}^{m-1} \tilde{\sigma}^{(k)}_k$,
$$P\,Y_0 = (-1)^{n_{XZ}(P)} Y_0\,P.$$

**Step 2 (Proof of Part 1).** By Theorem 3.1 of `notes/chiral_factorization_and_subquarter_bound.tex`, for every $t \ge 1$ there exist unitaries $W_t, \widetilde{W}_t \in \mathcal{A}_{[1,\infty)}$ such that
$$\Phi^{-t}(X_0) = Y_0 \otimes W_t, \qquad \Phi^{-t}(Y_0) = Y_0 \otimes \widetilde{W}_t.$$
For every $k \ge 0$, $\mathcal{C}_k \subset \mathcal{A}_{(-\infty, 0]}$ commutes with $\mathcal{A}_{[1,\infty)}$, so $P$ commutes with both $W_t$ and $\widetilde{W}_t$. Combining this with Step 1 gives
$$P\,\Phi^{-t}(X_0) = (-1)^{n_{XZ}(P)} \Phi^{-t}(X_0)\,P, \qquad P\,\Phi^{-t}(Y_0) = (-1)^{n_{XZ}(P)} \Phi^{-t}(Y_0)\,P.$$
Applying the $*$-automorphism $\Phi^t$ yields Part 1.

**Step 3 (Proof of Part 2).** Since $\mathcal{C}_k \subset \mathcal{A}_{(-\infty, 0]}$ for all $k \ge 0$, we have $P \in \mathcal{A}_{(-\infty, 0]}$ and $\Phi^s(P) \in \Phi^s(\mathcal{A}_{(-\infty, 0]}) \subset \Phi^t(\mathcal{A}_{(-\infty, 0]})$ for all $s \ge t$. Passing to any WOT limit point $Q_P$ along a subsequence $N_j \to \infty$ gives $Q_P \in \mathcal{T}_+$, $\Phi(Q_P) = Q_P$, and $\langle \Omega_\omega, Q_P \Omega_\omega \rangle = \omega(P)$. Moreover, $P$ commutes with $\mathcal{A}_{[1,\infty)}$, so $\Phi^s(P)$ commutes with $\Phi^s(\mathcal{A}_{[1,\infty)}) \supset \Phi^n(\mathcal{A}_{[1,\infty)})$ for all $s \ge n$, whence $Q_P \in \pi_\omega(\mathcal{B}_+)'$. Since $\Phi^s(P_2) \in \mathcal{B}_+$ for all $s \ge 0$, $Q_{P_1} \in \pi_\omega(\mathcal{B}_+)'$ commutes with $\pi_\omega(\Phi^s(P_2))$ and hence with $Q_{P_2}$ in the WOT limit.

When $n_{XZ}(P)$ is odd, Part 1 gives $\{\pi_\omega(\Phi^t(P)), \pi_\omega(X_0)\} = \{\pi_\omega(\Phi^t(P)), \pi_\omega(Y_0)\} = 0$ for all $t \ge 1$, which passes to the WOT limit $\{Q_P, \pi_\omega(X_0)\} = \{Q_P, \pi_\omega(Y_0)\} = 0$. Writing $X_0 = \Phi^n(Y_0)\,\Phi^n(W_n)$ ($n \ge 1$) and using $[Q_P, \pi_\omega(\Phi^n(W_n))] = 0$ (as $\Phi^n(W_n) \in \mathcal{B}_+$) gives
$$0 = \{Q_P, \pi_\omega(X_0)\} = \{Q_P, \pi_\omega(\Phi^n(Y_0))\}\,\pi_\omega(\Phi^n(W_n)).$$
Multiplying on the right by the unitary $\pi_\omega(\Phi^n(W_n))^*$ and substituting $\Phi(Y_0) = -Z_{-1}$ ($n = k+1$) yields $\{Q_P, \pi_\omega(\Phi^k(Z_{-1}))\} = 0$ for all $k \ge 0$. Taking the WOT limit along the Cesàro subsequence defining $Q_{Z_0}$ gives $\{Q_P, T^{-1}(Q_{Z_0})\} = 0$, and applying $T$ yields $\{T(Q_P), Q_{Z_0}\} = 0$.

**Step 4 (Proof of Part 3).** Direct multiplication of $\tau_h(Z_{-1})$ and $\tau_h(X_0)$ gives
$$\tau_h(Z_{-1} X_0) = \bigl(-Z_{-2}(\sin 2h\,X_{-1} + \cos 2h\,Y_{-1})Z_0\bigr)\bigl(-Z_{-1}(\cos 2h\,X_0 - \sin 2h\,Y_0)Z_1\bigr).$$
Using $(\sin 2h\,X_{-1} + \cos 2h\,Y_{-1})Z_{-1} = i(\cos 2h\,X_{-1} - \sin 2h\,Y_{-1})$ and $Z_0(\cos 2h\,X_0 - \sin 2h\,Y_0) = i(\sin 2h\,X_0 + \cos 2h\,Y_0)$ with $i^2 = -1$ yields
$$\tau_h(Z_{-1} X_0) = -Z_{-2}\bigl(\cos 2h\,X_{-1} - \sin 2h\,Y_{-1}\bigr)\bigl(\sin 2h\,X_0 + \cos 2h\,Y_0\bigr)Z_1.$$
Applying $T^2 \circ T^{-1} = T$ produces Part 3. $\square$

### Corollary 1 (Collapse of Odd-Parity Chiral Strings and the Nearest-Neighbour Sector under Central Tails)

Let $\omega$ be a $(T, \tau_h)$-invariant state on $\mathcal{A}$.
1. If the right-moving light-cone tail $\mathcal{T}_+ = \bigcap_{t \ge 0} \pi_\omega(\Phi^t(\mathcal{A}_{(-\infty, 0]}))''$ is contained in the center of $\pi_\omega(\mathcal{A})''$, then $\omega(P) = 0$ for every finite chiral Pauli string $P \in \bigotimes_{k \ge 0} \mathcal{C}_k$ with $n_{XZ}(P)$ odd. In particular, $\omega(Z_0) = 0$ and $\omega(Z_0 X_1) = 0$; for $h \notin (\pi/2)\mathbb{Z}$, the nearest-neighbour reduction (`notes/norm_ergodic_route.md`) then forces $a := \omega(X_0 Y_1) = -\omega(Z_0 X_1) = 0$ and $\omega(Z_0 Y_1) = -a \cot h = 0$.
2. If in addition the reflection-conjugate left-moving tail $\mathcal{T}_- := \bigcap_{t \ge 0} \pi_\omega((T\tau_h)^t(\mathcal{A}_{[0,\infty)}))''$ is central in $\pi_\omega(\mathcal{A})''$, then for $h \notin (\pi/2)\mathbb{Z}$ also $\omega(X_0 Z_1) = 0$, $b := \omega(Y_0 X_1) = 0$, and $\omega(Y_0 Z_1) = 0$. Combined with the unconditional all-$h$ identities $\omega(Z_0 Z_1) = \omega(Y_0 Y_1) = 0$, 8 of the 9 nearest-neighbour two-site Pauli expectations vanish (leaving only $\omega(X_0 X_1)$ outside this parity sector).

*Proof.* If $\mathcal{T}_+$ is central, then for every odd-$n_{XZ}$ chiral string $P$, $Q_P \in \mathcal{T}_+$ commutes with $\pi_\omega(X_0)$, while Theorem 1(2) gives $\{Q_P, \pi_\omega(X_0)\} = 0$. Hence $2 Q_P \pi_\omega(X_0) = 0$, and multiplying by the unitary $\pi_\omega(X_0)$ gives $Q_P = 0$, so $\omega(P) = \langle \Omega_\omega, Q_P \Omega_\omega \rangle = 0$. Choosing $P = \tilde{Z}_0 = Z_0$ gives $\omega(Z_0) = 0$; choosing $P = \tilde{X}_0 = Z_{-1} X_0$ and using $T$-invariance gives $\omega(Z_0 X_1) = 0$. Applying the same argument to $\omega \circ R$ yields (2). $\square$

---

## 3. Exact $O(\varepsilon^2)$ Secular Drift of the $h = \pi/4$ Clifford Scar

At $h = \pi/4$, the stabilizer group $\mathcal{S} = \langle a_m, b_m : m \in \mathbb{Z} \rangle$ generated by
$$a_m := -X_{2m} X_{2m+1}, \qquad b_m := \tau_{\pi/4}^2(a_m) = -Z_{2m-2} Y_{2m-1} Y_{2m} Y_{2m+1} Y_{2m+2} Z_{2m+3}$$
is abelian, $T^2$-invariant, and $\tau_{\pi/4}^2$-invariant (`notes/lightcone_strong_eth.tex`, Theorem 5.1). Let $\omega_{00}$ be the unique stabilizer state with $\omega_{00}(g) = 1$ for all $g \in \mathcal{S}$ and $\omega_{00}(P) = 0$ for every Pauli string $P \notin \pm \mathcal{S}$, and let $\omega_* = \frac{1}{4}(\omega_{00} + \omega_{00}\circ T + \omega_{00}\circ \tau_{\pi/4} + \omega_{00}\circ T\circ \tau_{\pi/4})$ be its $(T, \tau_{\pi/4})$-invariant $4$-coset average.

### Theorem 2 (Exact $\mathcal{S}$-Coset Sum-of-Squares Formula for the $O(\varepsilon^2)$ Drift)

Perturb the longitudinal field to $h = \pi/4 + \varepsilon$. For every even integer $T \ge 2$, let $g_T := \tau_{\pi/4}^T(a_0) \in \mathcal{S}$, let $P_{k,j} := \tau_{\pi/4}^k(Z_j)$ (a single Hermitian Pauli string on $\mathbb{Z}$), and let
$$\mathcal{N}_T := \bigl\{(k, j) \in \{0, 1, \dots, T-1\} \times \mathbb{Z} : \{P_{k,j}, g_T\} = 0\bigr\}.$$
Then as $\varepsilon \to 0$,
$$\omega_{00}\!\left(\tau_{\pi/4+\varepsilon}^T(a_0)\right) = 1 - c_2(T)\,\varepsilon^2 + O(\varepsilon^3),$$
where the exact $O(\varepsilon^2)$ drift coefficient is the non-negative even integer
$$c_2(T) = 2 \sum_{[R] \in \mathcal{P}/\pm\mathcal{S}} \left(\sum_{\substack{(k,j) \in \mathcal{N}_T \\ P_{k,j} = \eta_{k,j} g_{k,j} R}} \eta_{k,j}\right)^2,$$
with the outer sum ranging over $\mathcal{S}$-cosets $[R]$ of Hermitian Pauli strings (picking one fixed representative $R$ per coset, so every $P_{k,j} \in [R]$ has a unique sign $\eta_{k,j} \in \{+1, -1\}$ and $g_{k,j} \in \mathcal{S}$ with $P_{k,j} = \eta_{k,j} g_{k,j} R$).

On the infinite chain $\mathbb{Z}$, the exact values for $T = 2, 4, 6, 8, 10, 12$ are:

| $T$ | $|\mathcal{N}_T|$ | $2|\mathcal{N}_T|$ | Distinct $\mathcal{S}$-cosets | Exact $c_2(T)$ |
|---:|---:|---:|---:|---:|
| 2 | 6 | 12 | 6 | 12 |
| 4 | 14 | 28 | 14 | 28 |
| 6 | 28 | 56 | 24 | 40 |
| 8 | 46 | 92 | 36 | 52 |
| 10 | 66 | 132 | 46 | 52 |
| 12 | 92 | 184 | 60 | 56 |

In particular, $c_2(2) = 12 > 0$, so $\omega_{00}$ is not $\tau_{\pi/4+\varepsilon}^2$-invariant for any sufficiently small $\varepsilon \neq 0$.

### Proof

Write $\tau_{\pi/4+\varepsilon} = D_\varepsilon \circ \tau_{\pi/4}$ where $D_\varepsilon(A) = \mathrm{Ad}(\exp(i\varepsilon \sum_j Z_j))(A)$. By induction on $T \ge 1$,
$$\tau_{\pi/4+\varepsilon}^T(a_0) = \mathrm{Ad}\bigl(e^{i\varepsilon H_Z^{(0)}}\bigr)\,\mathrm{Ad}\bigl(e^{i\varepsilon H_Z^{(1)}}\bigr)\cdots \mathrm{Ad}\bigl(e^{i\varepsilon H_Z^{(T-1)}}\bigr)(g_T),$$
where $H_Z^{(k)} := \sum_{j \in \mathbb{Z}} P_{k,j}$ defines a local derivation $D_k(B) := i[H_Z^{(k)}, B] = \sum_{j} D_{k,j}(B)$ with $D_{k,j}(B) := i[P_{k,j}, B]$. Since $g_T$ is finitely supported, only finitely many sites $j$ have non-vanishing commutators with $g_T$ or with $D_\ell(g_T)$, and Taylor expansion in $\varepsilon$ gives
$$\tau_{\pi/4+\varepsilon}^T(a_0) = g_T + \varepsilon \sum_{k=0}^{T-1} D_k(g_T) + \varepsilon^2 \left(\frac{1}{2}\sum_{k=0}^{T-1} D_k^2(g_T) + \sum_{0 \le k < \ell \le T-1} D_k D_\ell(g_T)\right) + O(\varepsilon^3).$$

**First order $O(\varepsilon)$.** For each $(k,j)$, either $[P_{k,j}, g_T] = 0$ (so $D_{k,j}(g_T) = 0$) or $\{P_{k,j}, g_T\} = 0$ (so $D_{k,j}(g_T) = 2i P_{k,j} g_T$). In the latter case $P_{k,j}$ anticommutes with $g_T \in \mathcal{S}$, so $P_{k,j} \notin \pm\mathcal{S}$ and therefore $P_{k,j} g_T \notin \pm\mathcal{S}$, giving $\omega_{00}(D_{k,j}(g_T)) = 0$.

**Second order $O(\varepsilon^2)$.** Since $D_{\ell, j'}(g_T) = 0$ for $(\ell, j') \notin \mathcal{N}_T$, every non-zero term has $(\ell, j') \in \mathcal{N}_T$ and $D_{\ell, j'}(g_T) = 2i P_{\ell, j'} g_T$, so
$$D_{k,j} D_{\ell, j'}(g_T) = -2\bigl[P_{k,j},\, P_{\ell, j'} g_T\bigr].$$
Since $P_{k,j} P_{\ell, j'} g_T$ is a single signed Pauli string, its $\omega_{00}$-expectation vanishes unless $P_{k,j} P_{\ell, j'} g_T \in \pm\mathcal{S}$, i.e. unless $P_{k,j} P_{\ell, j'} = \eta g$ for some $\eta \in \{+1, -1\}$ and $g \in \mathcal{S}$. Whenever this holds:
1. $P_{k,j}$ and $P_{\ell, j'}$ have identical commutation with every element of $\mathcal{S}$, so $(k,j) \in \mathcal{N}_T$ as well;
2. $P_{k,j} P_{\ell, j'} = \eta g$ is Hermitian, so $[P_{k,j}, P_{\ell, j'}] = 0$;
3. since $\{P_{k,j}, g_T\} = 0$ and $[P_{k,j}, P_{\ell, j'}] = 0$, we have $\{P_{k,j}, P_{\ell, j'} g_T\} = 0$, whence
   $$D_{k,j} D_{\ell, j'}(g_T) = -4 P_{k,j} P_{\ell, j'} g_T = -4 \eta g g_T, \qquad \omega_{00}\!\left(D_{k,j} D_{\ell, j'}(g_T)\right) = -4\eta.$$

In particular, each diagonal term $(k,j) = (\ell, j') \in \mathcal{N}_T$ has $\eta = +1$ and contributes $\frac{1}{2}(-4) = -2$. Each unordered pair $\{(k,j), (\ell, j')\} \subset \mathcal{N}_T$ in the same $\mathcal{S}$-coset contributes $-4\eta_{k,j}\eta_{\ell, j'}$ (either via $k < \ell$ with prefactor $1$, or via $k = \ell, j \neq j'$ summing both orderings with prefactor $\frac{1}{2}$). Summing over all $\mathcal{S}$-cosets $[R]$ gives
$$\left[\varepsilon^2\right]\omega_{00}\!\left(\tau_{\pi/4+\varepsilon}^T(a_0)\right) = -2 \sum_{[R] \in \mathcal{P}/\pm\mathcal{S}} \left(\sum_{\substack{(k,j) \in \mathcal{N}_T \\ P_{k,j} = \eta_{k,j} g_{k,j} R}} \eta_{k,j}\right)^2 = -c_2(T).$$
Evaluating the finite $\mathbb{F}_2$-linear coset partition over $\mathcal{S}$ gives the table above. $\square$

### Remark (4-Coset TI Scar $\omega_*$ at $T = 2$)

Direct statevector verification on $L = 12$ at $\varepsilon = 10^{-3}$ gives the $O(\varepsilon^2)$ drift coefficients on the four cosets $(\omega_{00}, \omega_{00}\circ T, \omega_{00}\circ\tau_{\pi/4}, \omega_{00}\circ T\circ\tau_{\pi/4})$ at $T = 2$ as $(12, 0, 0, 4)$ (numerically `11.999936, 0.0, 0.0, 3.999963`), yielding
$$\omega_*\!\left(\tau_{\pi/4+\varepsilon}^2(a_0)\right) = \frac{1}{4} - 4\varepsilon^2 + O(\varepsilon^4).$$

---

## 4. Verification and Scope

All identities and numerical values above are verified by `code/verify_chiral_odd_witness_and_pi4_instability.py`:
- **Theorem 1:** Checked on $L = 10$ at $h = 1.1$ across all 16 chiral Pauli strings in $\mathcal{C}_0 \otimes \mathcal{C}_1$ for $t = 1, 2$ (max anticommutator error $4.28 \times 10^{-15}$ for odd $n_{XZ}$; max commutator error $3.55 \times 10^{-15}$ for even $n_{XZ}$) and for the 2-shift identity $T^2(\tilde{X}_1)$ (error $4.46 \times 10^{-15}$).
- **Theorem 2:** Exact infinite-chain $\mathbb{F}_2$ coset computation matches direct many-body unitary statevector evolution of $|\psi_{00}\rangle$ on $L = 16$ at $\varepsilon = 10^{-3}$ for $T = 2, 4, 6, 8$ (`11.999936`, `27.999627`, `39.999179`, `51.998491` vs. exact `12, 28, 40, 52`; relative errors $5.3 \times 10^{-6}$ to $2.9 \times 10^{-5}$).

**Scope and limitations.**
- Theorem 1 and Corollary 1 do not prove centrality of the weak light-cone tail $\mathcal{T}_+$ at generic $h$; they extend the conditional 0–1 law criterion from $Z_0$ alone to all odd-$n_{XZ}$ chiral strings and 8 of the 9 nearest-neighbour Pauli operators.
- Theorem 2 proves exact $O(\varepsilon^2)$ instability of the *unperturbed* $h = \pi/4$ stabilizer state $\omega_{00}$ (and $\omega_*$) under $\tau_{\pi/4+\varepsilon}^T$. It does not by itself exclude the existence of a perturbed invariant state $\omega_\varepsilon = \omega_* + \varepsilon\,\delta\omega_1 + \cdots$ or non-perturbative scars at $h = \pi/4 + \varepsilon$.
