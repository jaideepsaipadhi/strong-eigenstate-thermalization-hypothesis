# Infinite Tower of Area-Law Stabilizer Scars and Infinite-Dimensionality of the $(T, \tau_{\pi/4})$-Invariant State Space at $h = \pi/4$

## Main Results

While every $b$-site block-product ($\chi = 1$) $\tau_h^2$-invariant state is restricted to $\{\omega_\infty, \psi_h, \psi_h^{\mathrm{refl}}\}$ for all $h \notin (\frac{\pi}{2})\mathbb{Z}$ (proved in `notes/mixed_block_product_rigidity.md`), moving to bond dimension $\chi \ge 2$ at the Clifford point $h = \pi/4$ reveals an **infinite tower of genuinely entangled, area-law $(T^2, U_{\pi/4}^2)$-invariant stabilizer scars**, beginning with a bond-dimension $\chi = 2$ logical-dimer 1D cluster-state scar $|\psi_{-XX}\rangle$ that closes the $h = \pi/4$ zero of the dimer scar's $X_0 X_1$ expectation value.

**Theorem 1 (Universal 5-Term Cayley–Hamilton Stabilizer Construction at $h = \pi/4$).**
*For any Pauli string $P$ on $\mathbb{Z}$, the 5-term product*
$$
\mathcal{R}(P) := P \cdot T^{-2}\tau_{\pi/4}^2(P) \cdot \tau_{\pi/4}^2(P) \cdot T^2 \tau_{\pi/4}^2(P) \cdot \tau_{\pi/4}^4(P)
$$
*is a scalar multiple of the identity, with single-site values*
$$
\mathcal{R}(X_0) = -iI, \qquad \mathcal{R}(Y_0) = -iI, \qquad \mathcal{R}(Z_0) = +iI,
$$
*each having all five factors supported within $[-4, 4]$. If $P$ is $(T^2, \tau_{\pi/4}^2)$-abelian (i.e., $P$ commutes with $T^{2r}\tau_{\pi/4}^{2t}(P)$ for all $t, r \in \mathbb{Z}$), then $\mathcal{R}(P) = \sigma(P)I$ for a unique sign $\sigma(P) \in \{+1, -1\}$, and setting $\widetilde{P} := \sigma(P) P$ yields $\mathcal{R}(\widetilde{P}) = +I$. Consequently, the abelian Pauli subgroup*
$$
\mathcal{G}_P := \bigl\langle g_m^{(1)} := T^{2m}(\widetilde{P}),\; g_m^{(2)} := T^{2m}(\tau_{\pi/4}^2(\widetilde{P})) : m \in \mathbb{Z} \bigr\rangle
$$
*is strictly $(T^2, \tau_{\pi/4}^2)$-invariant, with $\tau_{\pi/4}^2$ acting as an exact automorphism of $\mathcal{G}_P$:*
$$
\tau_{\pi/4}^2(g_m^{(1)}) = g_m^{(2)}, \qquad
\tau_{\pi/4}^2(g_m^{(2)}) = g_m^{(1)} g_{m-1}^{(2)} g_m^{(2)} g_{m+1}^{(2)}, \qquad
\tau_{\pi/4}^{-2}(g_m^{(1)}) = g_{m-1}^{(1)} g_m^{(1)} g_{m+1}^{(1)} g_m^{(2)}.
$$
*Moreover, if $\det(v_P, M_\tau v_P) \ne 0$ in $\mathbb{F}_2[u, u^{-1}]$, then $\{g_m^{(1)}, g_m^{(2)} : m \in \mathbb{Z}\}$ is linearly independent over $\mathbb{F}_2$ on $\mathbb{Z}$, so $-I \notin \mathcal{G}_P$ unconditionally, and*
$$
\omega_P(A) := \begin{cases} \varepsilon & \text{if } A = \varepsilon g \text{ for some } g \in \mathcal{G}_P,\; \varepsilon \in \{\pm 1\}, \\ 0 & \text{otherwise} \end{cases}
$$
*defines an exact $(T^2, \tau_{\pi/4}^2)$-invariant state on the infinite-chain C*-algebra $\mathcal{A}_\mathbb{Z}$, whose 4-fold average*
$$
\bar{\omega}_P := \tfrac{1}{4}\bigl(\omega_P + \omega_P \circ T + \omega_P \circ \tau_{\pi/4} + \omega_P \circ T\tau_{\pi/4}\bigr)
$$
*is an exact $(T, \tau_{\pi/4})$-invariant state.*

**Theorem 2 (The Bond-Dimension $\chi = 2$ Logical-Dimer Cluster-State Scar $|\psi_{-XX}\rangle$).**
*Taking $P = X_0 X_1$ ($\sigma(X_0 X_1) = -1$, $\widetilde{P} = -X_0 X_1$) yields a unique pure, genuinely entangled, $(T^2, U_{\pi/4}^2)$-invariant stabilizer scar $|\psi_{-XX}\rangle$ on every even periodic ring $L \ge 4$ (and on $\mathbb{Z}$), stabilized by*
$$
g_m^{(1)} = -X_{2m} X_{2m+1}, \qquad
K_m := g_m^{(1)} g_m^{(2)} = -Z_{2m-2} Y_{2m-1} Z_{2m} Z_{2m+1} Y_{2m+2} Z_{2m+3}.
$$
*Inside the dimer-parity subspace $X_{2m} X_{2m+1} = -1$ (logical qubit per dimer with $X_{L,m} = X_{2m}$, $Z_{L,m} = Z_{2m} Z_{2m+1}$, $Y_{L,m} = Y_{2m} Z_{2m+1} = -Z_{2m} Y_{2m+1}$), $|\psi_{-XX}\rangle$ is the 1D logical cluster state $K_m = Y_{L, m-1} Z_{L, m} Y_{L, m+1} = +1$. It satisfies:*
1. *Exact area-law entanglement $S(L/2) = 2$ bits ($\chi = 2$ MPS on PBC) for all $L \equiv 0 \pmod 4$, $L \ge 8$.*
2. *Exact Floquet eigenstate $U_{\pi/4}^2 |\psi_{-XX}\rangle = (-1)^{L/2} |\psi_{-XX}\rangle$ (verified for $L = 4, 6, 8, 10$).*
3. *$\langle \psi_{-XX} | X_0 X_1 | \psi_{-XX} \rangle = -1$, while every other width-$1$ and width-$2$ Pauli (including all six dimer-scar stabilizers `XY, XZ, YX, YZ, ZX, ZY`) has expectation $0$.*
4. *Its 4-fold average $\bar{\omega}_{-XX}$ is a $(T, \tau_{\pi/4})$-invariant state with $\bar{\omega}_{-XX}(X_0 X_1) = -\frac{1}{4}$ and $\bar{\omega}_{-XX}(Q) = 0$ for all other width-$1$ and width-$2$ Paulis $Q$. In particular, $\bar{\omega}_{-XX} \notin \operatorname{conv}\{\omega_\infty, \omega_{\pi/4}, \omega_{\pi/4}^{\mathrm{refl}}\}$ (where $\omega_{\pi/4}(X_0 X_1) = 0$), and on every even ring $L \ge 8$ the 4-state orbit produces a joint $(T, U_{\pi/4})$ eigenstate with $|\langle X_0 X_1 \rangle| \ge \frac{1}{4}$ and constant area-law entanglement.*

**Theorem 3 (Infinite Tower of Scars and Infinite-Dimensionality of $(T, \tau_{\pi/4})$-Invariant States).**
*For every integer $k \ge 0$, the three odd-range operators*
$$
P_k := -X_0 X_{2k+1}, \qquad Q_k := +Y_0 Z_{2k+1}, \qquad Q_k^{\mathrm{refl}} := +Z_0 Y_{2k+1}
$$
*are all $(T^2, \tau_{\pi/4}^2)$-abelian, satisfy $\mathcal{R}(P_k) = \mathcal{R}(Q_k) = \mathcal{R}(Q_k^{\mathrm{refl}}) = +I$, and satisfy $\det(v, M_\tau v) \ne 0$ in $\mathbb{F}_2[u, u^{-1}]$. Consequently, Theorem 1 yields infinite families $\{\bar{\omega}_k^{(XX)}\}_{k \ge 0}$, $\{\bar{\omega}_k^{(YZ)}\}_{k \ge 0}$, and $\{\bar{\omega}_k^{(ZY)}\}_{k \ge 0}$ of $(T, \tau_{\pi/4})$-invariant states on $\mathcal{A}_\mathbb{Z}$. Moreover, the family $\{\bar{\omega}_k^{(XX)}\}_{k \ge 0}$ satisfies the exact infinite upper-triangular expectation matrix*
$$
\bar{\omega}_k^{(XX)}(X_0 X_{2j+1}) = \begin{cases} -\tfrac{1}{4} & (j = k), \\ 0 & (0 \le j < k). \end{cases}
$$
*Hence $\{\bar{\omega}_k^{(XX)}\}_{k \ge 0}$ is linearly independent, and the convex set of $(T, \tau_{\pi/4})$-invariant states (and of $(T^2, \tau_{\pi/4}^2)$-invariant states) on $\mathcal{A}_\mathbb{Z}$ is infinite-dimensional.*

---

## 1. Proof of Theorem 1

In the $\mathbb{F}_2[u, u^{-1}]$ symplectic representation of $\tau_{\pi/4}$ ($M_\tau = \begin{pmatrix} 1 & 1 \\ 1+L & L \end{pmatrix}$, $L = u + u^{-1}$, $\det M_\tau = 1$, $\operatorname{tr} M_\tau = 1 + L$), the square $M_\tau^2$ has $\det(M_\tau^2) = 1$ and $\operatorname{tr}(M_\tau^2) = (1 + L)^2 = 1 + L^2 = 1 + u^2 + u^{-2} \pmod 2$. By Cayley–Hamilton over $\mathbb{F}_2[u, u^{-1}]$,
$$
M_\tau^4 + (u^{-2} + 1 + u^2) M_\tau^2 + I = 0 \pmod 2.
$$
Hence for every Pauli string $P$, the symplectic vector of $\mathcal{R}(P) = P \cdot T^{-2}\tau_{\pi/4}^2(P) \cdot \tau_{\pi/4}^2(P) \cdot T^2 \tau_{\pi/4}^2(P) \cdot \tau_{\pi/4}^4(P)$ vanishes identically, so $\mathcal{R}(P)$ is a scalar multiple of $I$. Direct single-site Pauli evaluation (verified in `code/verify_pi4_infinite_stabilizer_scar_tower.py`) gives $\mathcal{R}(X_0) = -iI$, $\mathcal{R}(Y_0) = -iI$, $\mathcal{R}(Z_0) = +iI$, with all five factors supported inside $[-4, 4]$.

If $P$ is $(T^2, \tau_{\pi/4}^2)$-abelian, the five factors of $\mathcal{R}(P)$ are pairwise commuting Hermitian involutions, so their product is Hermitian and squares to $+I$, hence $\mathcal{R}(P) = \sigma(P)I$ with $\sigma(P) \in \{+1, -1\}$. Setting $\widetilde{P} = \sigma(P) P$ gives $\mathcal{R}(\widetilde{P}) = \sigma(P)^5 \mathcal{R}(P) = \sigma(P)^6 I = +I$. The action of $\tau_{\pi/4}^2$ on $g_m^{(1)} = T^{2m}(\widetilde{P})$ and $g_m^{(2)} = T^{2m}(\tau_{\pi/4}^2(\widetilde{P}))$ follows immediately from $\mathcal{R}(\widetilde{P}) = +I$ (multiplying by $g_m^{(1)} g_{m-1}^{(2)} g_m^{(2)} g_{m+1}^{(2)}$ gives $\tau_{\pi/4}^2(g_m^{(2)}) = g_m^{(1)} g_{m-1}^{(2)} g_m^{(2)} g_{m+1}^{(2)}$), and the inverse $\tau_{\pi/4}^{-2}$ maps $g_m^{(2)} \mapsto g_m^{(1)}$ and $g_m^{(1)} \mapsto g_{m-1}^{(1)} g_m^{(1)} g_{m+1}^{(1)} g_m^{(2)}$, so $\tau_{\pi/4}^2(\mathcal{G}_P) = \mathcal{G}_P$.

For linear independence over $\mathbb{F}_2$ on $\mathbb{Z}$, any finite product of $\{g_m^{(1)}, g_m^{(2)}\}$ has symplectic vector $p_1(u^2) v_P + p_2(u^2) M_\tau^2 v_P$ for Laurent polynomials $p_1, p_2 \in \mathbb{F}_2[u^2, u^{-2}]$. If this vanishes with $(p_1, p_2) \ne (0, 0)$, then $v_P$ and $M_\tau^2 v_P$ are linearly dependent over the fraction field $\mathbb{F}_2(u)$, forcing $0 = \det(v_P, M_\tau^2 v_P) = (1 + L) \det(v_P, M_\tau v_P)$ (since $M_\tau^2 = (1+L) M_\tau + I$). Because $\mathbb{F}_2[u, u^{-1}]$ is an integral domain and $1 + L \ne 0$, the condition $\det(v_P, M_\tau v_P) \ne 0$ guarantees that no nontrivial finite product of $\{g_m^{(1)}, g_m^{(2)}\}$ can equal $\pm I$, hence $-I \notin \mathcal{G}_P$. Therefore $\omega_P$ is a well-defined $(T^2, \tau_{\pi/4}^2)$-invariant stabilizer state on $\mathcal{A}_\mathbb{Z}$, and $\bar{\omega}_P$ is $(T, \tau_{\pi/4})$-invariant. $\square$

---

## 2. Proof of Theorem 2 and Theorem 3

### $(T^2, \tau_{\pi/4}^2)$-Abelianness for All $k \ge 0$
Using $M_\tau^{2m} = f_{2m}(L) M_\tau + f_{2m-1}(L) I$ with $f_{2m}(L) = (1+L) f_m(L)^2$ and $f_{2m-1}(L) = (f_m + f_{m-1})^2$:
- For $P_k = X_0 X_{2k+1}$, $v_{P_k} = (1 + u^{2k+1}, 0)^{\mathsf{T}}$, so $B_{P_k}(u) = 0$ and $A_{P_k}(u) = (u^{2k+1} + u^{-(2k+1)})(1 + L)$. Multiplying by $f_{2m}(L) = (1+L)f_m(L)^2$ gives
  $$
  A_{P_k}(u) f_{2m}(L) = (u^{2k+1} + u^{-(2k+1)})\cdot (1 + L)^2 f_m(L)^2,
  $$
  which is supported strictly on odd powers of $u$ (since $(1+L)^2 f_m(L)^2$ is a square in $\mathbb{F}_2[u, u^{-1}]$). Hence $[u^{2r}](A_{P_k} f_{2m}) = 0$ for all $m, r \in \mathbb{Z}$, proving $P_k$ is $(T^2, \tau_{\pi/4}^2)$-abelian.
- For $Q_k = Y_0 Z_{2k+1}$, $v_{Q_k} = (1, 1 + u^{2k+1})^{\mathsf{T}}$, so $B_{Q_k}(u) = u^{2k+1} + u^{-(2k+1)}$ and $A_{Q_k}(u) = u^{2k+1}(1 + L)$. Both $A_{Q_k}(u) f_{2m}(L) = u^{2k+1}(1+L)^2 f_m(L)^2$ and $B_{Q_k}(u) f_{2m-1}(L) = (u^{2k+1} + u^{-(2k+1)})(f_m + f_{m-1})^2$ are supported strictly on odd powers of $u$, proving $Q_k$ (and by spatial reflection $Q_k^{\mathrm{refl}} = Z_0 Y_{2k+1}$) is $(T^2, \tau_{\pi/4}^2)$-abelian.

### Exact Sign Determination for All $k \ge 0$
Because $\tau_{\pi/4}$ is an algebra automorphism, $\mathcal{R}(A B) = \mathcal{R}(A) \mathcal{R}(B)$ whenever all five factors of $\mathcal{R}(A)$ commute with all five factors of $\mathcal{R}(B)$. Since the five factors of $\mathcal{R}(X_0)$, $\mathcal{R}(Y_0)$, and $\mathcal{R}(Z_0)$ are supported within $[-4, 4]$, for every $2k + 1 \ge 9$ ($k \ge 4$) the supports around $0$ and $2k + 1$ are disjoint, giving unconditionally
$$
\mathcal{R}(X_0 X_{2k+1}) = (-i)(-i)I = -I, \qquad
\mathcal{R}(Y_0 Z_{2k+1}) = (-i)(+i)I = +I, \qquad
\mathcal{R}(Z_0 Y_{2k+1}) = (+i)(-i)I = +I.
$$
Direct evaluation verifies the exact same signs for $k \in \{0, 1, 2, 3\}$. Thus $P_k = -X_0 X_{2k+1}$, $Q_k = +Y_0 Z_{2k+1}$, and $Q_k^{\mathrm{refl}} = +Z_0 Y_{2k+1}$ satisfy $\mathcal{R} = +I$ for all $k \ge 0$.

### Non-Vanishing Determinant
- $\det(v_{P_k}, M_\tau v_{P_k}) = (1 + L)(1 + u^{2k+1})^2 \ne 0$.
- $\det(v_{Q_k}, M_\tau v_{Q_k}) = 1 + u^{2k} + u^{2k+1} + u^{2k+2} + u^{4k+2} \ne 0$.

### Upper-Triangular Expectation Matrix and Infinite-Dimensionality
For $P_k = -X_0 X_{2k+1}$, both generators $v_{P_k} = (1 + u^{2k+1})(1, 0)^{\mathsf{T}}$ and $M_\tau^2 v_{P_k} = (1 + u^{2k+1})(L, (1+L)^2)^{\mathsf{T}}$ are divisible by $(1 + u^{2k+1})$ in $\mathbb{F}_2[u, u^{-1}]^2$. Hence every element of $\mathcal{G}_{P_k}$ is divisible by $(1 + u^{2k+1})$.
1. For any $0 \le j < k$, the vector $(1 + u^{2j+1}, 0)^{\mathsf{T}}$ of $X_0 X_{2j+1}$ has degree $2j + 1 < 2k + 1$, so it is not divisible by $(1 + u^{2k+1})$. Since multiplication by $u$ and by $M_\tau$ (which has $\det M_\tau = 1$) preserve divisibility by $(1 + u^{2k+1})$, none of $X_0 X_{2j+1}$, $T(X_0 X_{2j+1})$, $\tau_{\pi/4}(X_0 X_{2j+1})$, or $T\tau_{\pi/4}(X_0 X_{2j+1})$ lies in $\mathcal{G}_{P_k}$, giving $\bar{\omega}_k^{(XX)}(X_0 X_{2j+1}) = 0$.
2. For $j = k$, $-X_0 X_{2k+1} \in \mathcal{G}_{P_k}$ gives $\omega_k^{(XX)}(X_0 X_{2k+1}) = -1$. For the remaining three orbit elements, cancelling the common factor $(1 + u^{2k+1})$ asks whether $(u, 0)^{\mathsf{T}}$, $(1, 1+L)^{\mathsf{T}}$, or $(u, u(1+L))^{\mathsf{T}}$ lies in $\mathbb{F}_2[u^2, u^{-2}](1, 0)^{\mathsf{T}} + \mathbb{F}_2[u^2, u^{-2}](L, (1+L)^2)^{\mathsf{T}}$. Comparing the second component forces $p_2(u^2) = 0$ for $(u, 0)^{\mathsf{T}}$ (contradicting $p_1(u^2) = u$), and $p_2(u^2)(1+L)^2 \in \{1+L, u(1+L)\}$ for the other two (contradicting $1 + L \nmid 1$ in $\mathbb{F}_2[u, u^{-1}]$). Thus all three evaluate to $0$, giving $\bar{\omega}_k^{(XX)}(X_0 X_{2k+1}) = -\frac{1}{4}$.

Since the infinite matrix $\bigl[\bar{\omega}_k^{(XX)}(X_0 X_{2j+1})\bigr]_{k, j \ge 0}$ is upper-triangular with $-\frac{1}{4}$ on the entire diagonal, the states $\{\bar{\omega}_k^{(XX)}\}_{k \ge 0}$ are linearly independent.

### Logical-Dimer Cluster-State Structure of $|\psi_{-XX}\rangle$ ($k = 0$)
For $k = 0$, $g_m^{(1)} = -X_{2m} X_{2m+1}$ and $g_m^{(2)} = \tau_{\pi/4}^2(g_m^{(1)}) = -Z_{2m-2} Y_{2m-1} Y_{2m} Y_{2m+1} Y_{2m+2} Z_{2m+3}$. Multiplying gives $K_m := g_m^{(1)} g_m^{(2)} = -Z_{2m-2} Y_{2m-1} Z_{2m} Z_{2m+1} Y_{2m+2} Z_{2m+3}$. On the dimer subspace $X_{2m} X_{2m+1} = -1$, $Z_{2m} Z_{2m+1} = Z_{L, m}$, $Y_{2m} Z_{2m+1} = Y_{L, m}$, and $Z_{2m} Y_{2m+1} = (Y_{2m} Z_{2m+1})(X_{2m} X_{2m+1}) = -Y_{L, m}$, so
$$
K_m = -(-Y_{L, m-1})(Z_{L, m})(Y_{L, m+1}) = +Y_{L, m-1} Z_{L, m} Y_{L, m+1},
$$
which is the standard 1D cluster state on the logical dimer chain (bond dimension $\chi = 2$, constant half-chain entanglement $S(L/2) = 2$ bits on periodic rings $L \equiv 0 \pmod 4$, $L \ge 8$). Note that on finite rings $L$ with $\gcd(2k+1, L) = 1$, $(1 + u^{2k+1})$ is invertible modulo $(u^L - 1)/(u - 1)$ so $\mathcal{G}_{P_k}$ wraps around into $\mathcal{G}_{P_0}$, whereas $Q_k = +Y_0 Z_{2k+1}$ has coprime components $(1, 1 + u^{2k+1})$ and generates **genuinely distinct pure area-law eigenstates** even on finite rings (e.g., on $L = 32$, $Q_0, \dots, Q_4$ have $S(16) = 0, 4, 6, 8, 10$ bits and exact diagonal expectation matrix $\bar{\omega}_k^{(YZ)}(Y_0 Z_{2j+1}) = \frac{1}{4}\delta_{j,k}$). $\square$

---

## Verification

Run `python3 code/verify_pi4_infinite_stabilizer_scar_tower.py`, which verifies:
1. $\mathcal{R}(X_0) = -iI$, $\mathcal{R}(Y_0) = -iI$, $\mathcal{R}(Z_0) = +iI$ with support in $[-4, 4]$.
2. Exact signs of $\mathcal{R}$ for $P_k, Q_k, Q_k^{\mathrm{refl}}$ ($0 \le k \le 8$).
3. Exact infinite-chain commutation and $\tau_{\pi/4}^2$-automorphism of $\mathcal{G}_{-XX}$.
4. Exact finite-ring eigenstates $U_{\pi/4}^2 |\psi_{-XX}\rangle = (-1)^{L/2} |\psi_{-XX}\rangle$ ($L = 4, 6, 8, 10$), exact 4-fold average $\bar{\omega}_{-XX}(X_0 X_1) = -\frac{1}{4}$ with zero on all other width-1 and width-2 Paulis ($L = 8, 10$), and constant area-law entanglement $S(L/2) = 2$ bits ($L = 8, 12, 16, 20, 24$).
5. Pure area-law scar tower $Q_0, \dots, Q_4$ on $L = 32$ ($S(16) = 0, 4, 6, 8, 10$ bits, exact diagonal matrix $\frac{1}{4}\delta_{j,k}$) and upper-triangular $P_0, P_1, P_2$ on $L = 30$.
