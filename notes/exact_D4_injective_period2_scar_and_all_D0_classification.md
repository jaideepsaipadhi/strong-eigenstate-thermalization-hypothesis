# Exact Strictly Injective $D_0 = 4$ Period-2 Class D Floquet Scar and Universal All-$D_0$ Classification in the Self-Dual Kicked Ising Model

## 1. Summary of Results

We report an exact, closed-form, strictly injective bond-dimension $D_0 = 4$ (odd-cut bond dimension $8$) period-2 Class D matrix product state (MPS) Floquet quantum many-body scar $|\Psi_4(h)\rangle$ in the 1D self-dual kicked Ising model (SD-KIM)
$$U_h = \Big(\prod_{j=0}^{L-1} e^{-i\frac{\pi}{4} X_j} e^{-ih Z_j}\Big)\Big(\prod_{j=0}^{L-1} e^{-i\frac{\pi}{4} Z_j Z_{j+1}}\Big)$$
valid for **all** $h \in \mathbb{R}$ and **all** even system sizes $L \ge 2$, together with a universal all-$D_0$ Class D spectral-shift theory and no-go classification.

1. **Exact Closed-Form $D_0 = 4$ Period-2 Scar (Theorem 1):** We construct explicit $4 \times 4$ unitary matrices $(u_L(h), u_R(h), Q_0(h))$ and an explicit $4 \times 4$ gauge unitary $V(h) = Q_0(h) M(h)$ such that the dimer MPS tensor
   $$K_0^{(a,b)}(h) = \frac{1}{2}\, i^{a\oplus b}\, u_L(h)^a\, Q_0(h)\, u_R(h)^b \qquad (a,b \in \{0,1\})$$
   satisfies the exact symbolic two-step gauge identity
   $$V(h)^\dagger K_2^{(a,b)}(h) V(h) = -K_0^{(a,b)}(h) \qquad \forall\, a,b \in \{0,1\},\; \forall\, h \in \mathbb{R}.$$
   Consequently, for every even $L = 2n \ge 2$ and every $h \in \mathbb{R}$,
   $$U_h^2 |\Psi_4(h)\rangle = (-1)^{L/2} |\Psi_4(h)\rangle = (-i)^L |\Psi_4(h)\rangle,$$
   and the linear combinations $|\Psi_4^\pm(h)\rangle = |\Psi_4(h)\rangle \pm (-i)^{L/2} U_h |\Psi_4(h)\rangle$ are exact eigenstates of $U_h$ with eigenvalues $\pm i^{L/2}$.

2. **Unconditional Strict Injectivity and Higher Entanglement (Theorem 2):** We prove analytically via the Kraus-algebra commutant and peripheral-eigenvalue criterion that the transfer matrix $E(h)(X) = \sum_{a,b} K_0^{(a,b)}(h) X K_0^{(a,b)}(h)^\dagger$ is strictly primitive (unique eigenvalue $1$ of multiplicity $1$, all other $|\lambda| < 1$) for **every** $h \in \mathbb{R}$ with $\sin(2h) \neq 0$. At the Clifford point $h = \pi/4$, $E(\pi/4)^2(X) = \frac{\mathrm{Tr}(X)}{4} I_4$ (exact zero correlation length). For generic $h$, $|\Psi_4(h)\rangle$ is linearly independent of the $D_0 = 2$ scar orbit and achieves strictly higher bipartite entanglement (at $L=8, h=1.1$: even-cut Schmidt rank $16$, $S_{\mathrm{even}} = 1.812792 > 2\log 2$, $S_{\mathrm{odd}} = 2.008846$).

3. **Exact Thermodynamic-Limit Observables and Strong ETH Violation (Theorem 3):** In the thermodynamic limit $L \to \infty$ (for all $\sin(2h) \neq 0$), $|\Psi_4(h)\rangle$ is tracial on all 1-site Paulis and all inter-dimer 2-site Paulis, while on intra-dimer bonds $(0,1)$ its exact nontrivial 2-site expectations are:
   $$\langle Y_0 Z_1 \rangle = \cos^2(2h), \quad \langle Z_0 Y_1 \rangle = \cos^3(2h), \quad \langle Z_0 X_1 \rangle = -\langle X_0 Y_1 \rangle = \cos^2(2h)\sin(2h), \quad \langle X_0 X_1 \rangle = \cos(2h)\cos(4h).$$
   Because $|\Psi_4(h)\rangle$ and $U_h|\Psi_4(h)\rangle$ are distinct strictly injective MPSs, their overlap and all local cross-matrix elements decay exponentially in $L$. Therefore **both** exact $U_h$-eigenstates $|\Psi_4^\pm(h)\rangle$ violate Strong ETH in the thermodynamic limit, with translation-averaged nearest-neighbor expectations
   $$\overline{\langle X_j X_{j+1} \rangle} = \frac{1}{2}\cos(2h)\cos(4h), \qquad \overline{\langle Y_j Z_{j+1} \rangle} = \overline{\langle Z_j Y_{j+1} \rangle} = \frac{1}{4}\cos^2(2h)\big(1+\cos(2h)\big).$$

4. **Universal All-$D_0$ Class D Spectral-Shift and No-Go Theorems (Theorems A–E):** We establish the exact 1-step Class D block decomposition (Type A and Types B1–B4) for arbitrary $D_0 \ge 1$, prove that pure Type A (`P_A <-> P_A`) is obstructed for all $D_0 \ge 1$ by a determinant shift $\det(\tilde r_1) = e^{2i D_0 h}$, prove that pure Type B (`P_B <-> P_B`) has zero injective solutions for all $D_0 \ge 2$, and prove that `P_B <-> P_A` is forced reducible to $m$ copies of the $D_0 = 2$ scar for all even $D_0 = 2m \ge 4$. At $D_0 = 4$, the mixed case `(A, B2, B2) <-> (A, B4, B4)` is the unique strictly injective period-2 Class D family.

---

## 2. Exact 1-Step Class D Dimer MPS Map

Consider a translation-invariant (period-2) dimer MPS on an even ring $L = 2n$ with bond dimension $D_0$:
$$|\Psi\rangle = \sum_{a_0, b_0, \dots, a_{n-1}, b_{n-1} \in \{0,1\}} \mathrm{Tr}\!\left(\prod_{d=0}^{n-1} K^{(a_d, b_d)}\right) |a_0 b_0 \dots a_{n-1} b_{n-1}\rangle,$$
where the tensor is in **Class D** form:
$$K^{(a,b)} = \frac{1}{2}\, i^{a\oplus b}\, u_L^a\, Q_0\, u_R^b, \qquad u_L, u_R, Q_0 \in U(D_0).$$

**Proposition 1 (Exact 1-Step Shifted Dimer Map).** *Applying $U_h$ to a Class D dimer MPS $|\Psi\rangle$ yields the exact 1-site-shifted dimer MPS on dimers $(2d+1, 2d+2)$ with bond dimension $D_0$ and tensor $K_1^{(c,d)} = \frac{1}{2} N_{cd}$, where*
$$N_{cd} = (-i) \sum_{b, a \in \{0,1\}} M_{1, cb}\, M_{1, da}\, i^{b\oplus a}\, (-1)^{b+a}\, Q_0\, u_R^b\, u_L^a, \qquad M_1 = \frac{1}{\sqrt{2}}\begin{pmatrix} e^{-ih} & -i e^{ih} \\ -i e^{-ih} & e^{ih} \end{pmatrix}.$$

*Proof.* On a basis configuration $|a_0 b_0 \dots\rangle$, the Ising layer $\prod_j e^{-i\frac{\pi}{4} Z_j Z_{j+1}}$ multiplies each bond $(j, j+1)$ by $e^{-i\frac{\pi}{4}} i^{s_j \oplus s_{j+1}}$. Combining the intra-dimer factor $e^{-i\frac{\pi}{4}} i^{a_d \oplus b_d}$ with the existing $i^{a_d \oplus b_d}$ in $K^{(a_d, b_d)}$ produces $e^{-i\frac{\pi}{4}} (-1)^{a_d \oplus b_d} = e^{-i\frac{\pi}{4}} (-1)^{a_d} (-1)^{b_d}$, which completely factorizes across the intra-dimer bond. Combining the two $e^{-i\frac{\pi}{4}}$ phases per dimer gives $e^{-i\frac{\pi}{2}} = -i$. Shifting the cyclic trace grouping to $\mathrm{Tr}\!\big(\prod_d Q_0 u_R^{b_d} u_L^{a_{d+1}}\big)$ and applying $M_1$ to $(b_d, a_{d+1})$ yields $K_1^{(c,d)} = \frac{1}{2} N_{cd}$. $\square$

The evolved tensor $K_1^{(c,d)}$ remains in Class D, i.e., $K_1^{(c,d)} = \frac{1}{2} i^{c\oplus d} u_{L,1}^c Q_1 u_{R,1}^d$ with $u_{L,1}, u_{R,1}, Q_1 \in U(D_0)$, if and only if $Q_1 = N_{00}$ is unitary, $u_{L,1} = -i N_{10} Q_1^\dagger$ and $u_{R,1} = -i Q_1^\dagger N_{01}$ are unitary, and the 4-matrix factorization identity
$$N_{11} = u_{L,1} Q_1 u_{R,1} = -N_{10} N_{00}^{-1} N_{01}$$
holds.

---

## 3. Theorem 1: Exact Closed-Form $D_0 = 4$ Period-2 Scar

For every $h \in \mathbb{R}$, define $z = e^{ih}$ and the $4 \times 4$ matrices:
$$u_R(h) = e^{-2ih}\begin{pmatrix} e^{4ih} & 0 & 0 & 0 \\ 0 & e^{-4ih} & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \end{pmatrix}, \qquad u_L(h) = e^{-2ih}\begin{pmatrix} \cos(2h) & i\sin(2h) & 0 & 0 \\ i\sin(2h) & \cos(2h) & 0 & 0 \\ 0 & 0 & e^{2ih} & 0 \\ 0 & 0 & 0 & e^{6ih} \end{pmatrix},$$
$$Q_0(h) = \frac{1}{2}\begin{pmatrix}
1 & -e^{2ih} & -i\sqrt{2}\sin(h)\,e^{3ih} & \sqrt{2}\cos(h)\,e^{-3ih} \\
-1 & -e^{2ih} & \sqrt{2}\cos(h)\,e^{3ih} & -i\sqrt{2}\sin(h)\,e^{-3ih} \\
0 & \sqrt{2} & 1 & e^{-6ih} \\
\sqrt{2} & 0 & e^{4ih} & -e^{-2ih}
\end{pmatrix}.$$
Define also the $4 \times 4$ matrix
$$M(h) = \frac{1}{2}\begin{pmatrix}
1 & -e^{2ih} & i\sqrt{2}\sin(h)\,e^{3ih} & \sqrt{2}\cos(h)\,e^{-3ih} \\
-e^{-4ih} & -e^{-2ih} & \sqrt{2}\cos(h)\,e^{-ih} & i\sqrt{2}\sin(h)\,e^{-7ih} \\
0 & \sqrt{2}\,e^{-2ih} & 1 & e^{-6ih} \\
\sqrt{2}\,e^{6ih} & 0 & e^{8ih} & -e^{2ih}
\end{pmatrix}, \qquad V(h) = Q_0(h) M(h).$$

**Theorem 1 (Exact Period-2 Floquet Eigenstate for All $h$ and All Even $L$).**
*For every $h \in \mathbb{R}$:*
1. *$u_R(h), u_L(h), Q_0(h), V(h) \in U(4)$.*
2. *Applying the 1-step map (Proposition 1) twice preserves Class D exactly at both steps, yielding unitary triples $(u_{L,1}, u_{R,1}, Q_1)$ and $(u_{L,2}, u_{R,2}, Q_2)$.*
3. *The unitary $V(h)$ satisfies the exact gauge-equivalence identities*
   $$V(h)^\dagger u_{L,2}(h) V(h) = u_L(h), \qquad V(h)^\dagger u_{R,2}(h) V(h) = u_R(h), \qquad V(h)^\dagger Q_2(h) V(h) = -Q_0(h),$$
   *and hence $V(h)^\dagger K_2^{(a,b)}(h) V(h) = -K_0^{(a,b)}(h)$ for all $a, b \in \{0,1\}$.*
4. *Consequently, on every periodic ring of even length $L = 2n \ge 2$,*
   $$U_h^2 |\Psi_4(h)\rangle = (-1)^{L/2} |\Psi_4(h)\rangle = (-i)^L |\Psi_4(h)\rangle.$$
   *In particular, $|\Psi_4^\pm(h)\rangle = |\Psi_4(h)\rangle \pm (-i)^{L/2} U_h |\Psi_4(h)\rangle$ are exact eigenstates of $U_h$ with eigenvalues $\pm i^{L/2}$.*

*Proof.* Substituting $z = e^{ih}$, every entry of $u_R, u_L, Q_0, M, V, N^{(1)}_{cd}, N^{(2)}_{cd}$ is an exact Laurent polynomial in $z$ over $\mathbb{Q}(i, \sqrt{2})$. Direct symbolic evaluation in `code/verify_exact_D4_injective_period2_scar_and_all_D0_classification.py` verifies $u_R^\dagger u_R = u_L^\dagger u_L = Q_0^\dagger Q_0 = V^\dagger V = I_4$, exact 4-matrix factorization $N_{11} = u_L Q u_R$ at steps 1 and 2, and $V^\dagger u_{L,2} V = u_L$, $V^\dagger u_{R,2} V = u_R$, $V^\dagger Q_2 V = -Q_0$ identically in $z$. Since two applications of Proposition 1 shift the dimer lattice by $2$ sites (one full dimer), the cyclic trace satisfies
$$\mathrm{Tr}\!\left(\prod_{d=0}^{n-1} K_2^{(a_{d+1}, b_{d+1})}\right) = \mathrm{Tr}\!\left(\prod_{d=0}^{n-1} (-1)\, V K_0^{(a_{d+1}, b_{d+1})} V^\dagger\right) = (-1)^n \mathrm{Tr}\!\left(\prod_{d=0}^{n-1} K_0^{(a_d, b_d)}\right).$$
Hence $U_h^2 |\Psi_4(h)\rangle = (-1)^{L/2} |\Psi_4(h)\rangle$. $\square$

---

## 4. Theorem 2: Unconditional Strict Injectivity for All $\sin(2h) \neq 0$

Let $E(h)(X) = \sum_{a,b \in \{0,1\}} K_0^{(a,b)}(h)\, X\, K_0^{(a,b)}(h)^\dagger$ be the $16 \times 16$ dimer transfer matrix. Because $u_L, u_R, Q_0$ are unitary, $E(h)$ is a unital, trace-preserving completely positive map ($E(h)(I_4) = I_4$ and $E(h)^*(I_4) = I_4$).

**Theorem 2 (Strict Primitivity / Injectivity).** *For every $h \in \mathbb{R}$ with $\sin(2h) \neq 0$, the transfer matrix $E(h)$ is strictly primitive: $\lambda = 1$ is a simple eigenvalue with unique fixed point $I_4$, and every other eigenvalue satisfies $|\lambda| < 1$. At $h = \pi/4 + \frac{\pi}{2}\mathbb{Z}$, all 15 nontrivial eigenvalues vanish identically and $E(\pi/4)^2(X) = \frac{\mathrm{Tr}(X)}{4} I_4$.*

*Proof.*
- **Case 1: $\cos(2h) = 0$ ($h \in \frac{\pi}{4} + \frac{\pi}{2}\mathbb{Z}$).** Direct symbolic calculation verifies $E(\pi/4)^2 = \frac{1}{4}|I_4\rangle\langle I_4|$ (and the same for $h = \frac{\pi}{4} + k\frac{\pi}{2}$ since $K_0^{(a,b)}(h+\pi/2)$ differs only by diagonal phase factors), so all 15 nontrivial eigenvalues are identically $0$.
- **Case 2: $\sin(2h) \neq 0$ and $\cos(2h) \neq 0$ (i.e., $\sin(4h) \neq 0$).** Suppose $E(h)(X) = e^{i\theta} X$ with $X \neq 0$ and $\theta \in \mathbb{R}$. Since $E(h)$ is unital and trace-preserving, the identity
  $$\sum_{a,b} \big\|K_0^{(a,b)} X - e^{i\theta} X K_0^{(a,b)}\big\|_2^2 = 2\|X\|_2^2 - 2\operatorname{Re}\!\big(e^{-i\theta}\langle X, E(h)(X)\rangle\big) = 0$$
  forces $K_0^{(a,b)} X = e^{i\theta} X K_0^{(a,b)}$ for all $a,b \in \{0,1\}$. Consequently, $X$ commutes with $(K_0^{(0,0)})^\dagger K_0^{(0,1)} = \frac{i}{4} u_R(h)$ and $K_0^{(1,0)} (K_0^{(0,0)})^\dagger = \frac{i}{4} u_L(h)$.
  - Since $\sin(4h) \neq 0$, the eigenvalues of $u_R(h) = e^{-2ih}\mathrm{diag}(e^{4ih}, e^{-4ih}, 1, 1)$ have three distinct eigenspaces $\mathrm{span}\{e_0\}$, $\mathrm{span}\{e_1\}$, and $\mathrm{span}\{e_2, e_3\}$. Thus $[X, u_R] = 0$ forces $X = \mathrm{diag}(c_0, c_1) \oplus X_{23}$.
  - On $\mathrm{span}\{e_0, e_1\}$, $u_L(h)$ acts as $e^{-2ih}(\cos(2h) I_2 + i\sin(2h) \sigma_x)$; since $\sin(2h) \neq 0$, $[X, u_L] = 0$ forces $c_0 = c_1$.
  - On $\mathrm{span}\{e_2, e_3\}$, $u_L(h)$ acts as $\mathrm{diag}(1, e^{4ih})$; since $\sin(2h) \neq 0$ and $\cos(2h) \neq 0$, $e^{4ih} \neq 1$, so $[X, u_L] = 0$ forces $X_{23} = \mathrm{diag}(c_2, c_3)$.
  Thus $X = \mathrm{diag}(c_0, c_0, c_2, c_3)$. Finally, $K_0^{(0,0)} X = e^{i\theta} X K_0^{(0,0)}$ gives $Q_0 X = e^{i\theta} X Q_0$. Examining the diagonal entries $(Q_0)_{0,0} = \frac{1}{2}$, $(Q_0)_{2,2} = \frac{1}{2}$, $(Q_0)_{3,3} = -\frac{1}{2}e^{-2ih}$ (all nonzero), we get $(1 - e^{i\theta})c_k = 0$ for $k \in \{0,2,3\}$. Hence $e^{i\theta} = 1$ is forced (no other peripheral eigenvalues). Setting $e^{i\theta} = 1$, the nonzero off-diagonal entries $(Q_0)_{2,1} = \frac{\sqrt{2}}{2} \neq 0$ and $(Q_0)_{3,0} = \frac{\sqrt{2}}{2} \neq 0$ yield $c_2 = c_0$ and $c_3 = c_0$, so $X = c_0 I_4$. $\square$

---

## 5. Theorem 3: Exact Thermodynamic-Limit Observables and Strong ETH Violation

**Theorem 3 (Thermodynamic-Limit Observables and Strong ETH Violation).**
*For every $h \in \mathbb{R}$ with $\sin(2h) \neq 0$:*
1. *In the thermodynamic limit $L \to \infty$, $|\Psi_4(h)\rangle$ is tracial on all 1-site Paulis ($\langle X_j \rangle = \langle Y_j \rangle = \langle Z_j \rangle = 0$) and on all 2-site inter-dimer Paulis ($\langle P_{2d+1} Q_{2d+2} \rangle = 0$ for all $P, Q \in \{X, Y, Z\}$).*
2. *On intra-dimer bonds $(2d, 2d+1)$, the exact nontrivial 2-site Pauli expectations of $|\Psi_4(h)\rangle$ are*
   $$\langle Y_0 Z_1 \rangle = \cos^2(2h), \quad \langle Z_0 Y_1 \rangle = \cos^3(2h), \quad \langle Z_0 X_1 \rangle = \cos^2(2h)\sin(2h),$$
   $$\langle X_0 Y_1 \rangle = -\cos^2(2h)\sin(2h), \quad \langle X_0 X_1 \rangle = \cos(2h)\cos(4h),$$
   *with all other 2-site intra-dimer Paulis vanishing identically.*
3. *For the 1-step evolved state $|\Psi_4^{(1)}(h)\rangle = U_h |\Psi_4(h)\rangle$, all inter-dimer bonds $(2d, 2d+1)$ vanish identically, while on shifted dimers $(2d+1, 2d+2)$:*
   $$\langle Z_1 Y_2 \rangle = \cos^2(2h), \quad \langle Y_1 Z_2 \rangle = \cos^3(2h), \quad \langle X_1 Z_2 \rangle = \cos^2(2h)\sin(2h),$$
   $$\langle Y_1 X_2 \rangle = -\cos^2(2h)\sin(2h), \quad \langle X_1 X_2 \rangle = \cos(2h)\cos(4h).$$
4. *For every $h$ with $\sin(4h) \neq 0$, both exact $U_h$-eigenstates $|\Psi_4^\pm(h)\rangle = |\Psi_4(h)\rangle \pm (-i)^{L/2} U_h |\Psi_4(h)\rangle$ have well-defined non-thermal thermodynamic limits (all cross-terms $\langle \Psi_4 | O U_h | \Psi_4 \rangle$ decay exponentially in $L$) with translation-averaged nearest-neighbor expectations*
   $$\overline{\langle X_j X_{j+1} \rangle} = \frac{1}{2}\cos(2h)\cos(4h), \qquad \overline{\langle Y_j Z_{j+1} \rangle} = \overline{\langle Z_j Y_{j+1} \rangle} = \frac{1}{4}\cos^2(2h)\big(1+\cos(2h)\big),$$
   $$\overline{\langle Z_j X_{j+1} \rangle} = \overline{\langle X_j Z_{j+1} \rangle} = \frac{1}{4}\cos^2(2h)\sin(2h), \qquad \overline{\langle X_j Y_{j+1} \rangle} = \overline{\langle Y_j X_{j+1} \rangle} = -\frac{1}{4}\cos^2(2h)\sin(2h),$$
   *which are simultaneously nonzero for every $h \notin \frac{\pi}{4}\mathbb{Z}$, violating Strong ETH.*

*Proof.* By Theorem 2, $E(h)$ is strictly primitive with unique left and right fixed point $I_4$, so the thermodynamic-limit expectation of any intra-dimer operator $O$ is $\frac{1}{4}\sum_{a,b,a',b'} O_{(a',b'),(a,b)} \mathrm{Tr}(K_0^{(a',b')\dagger} K_0^{(a,b)})$. Exact symbolic evaluation in Laurent polynomials in $z = e^{ih}$ proves parts (1)–(3). For part (4), whenever $\cos(2h) \neq 0$, $|\Psi_4(h)\rangle$ and $U_h|\Psi_4(h)\rangle$ are strictly injective MPSs with distinct 2-site reduced density matrices ($\langle Y_0 Z_1 \rangle = \cos^2(2h) \neq 0$ vs. $0$). By the fundamental theorem of injective MPSs, the mixed transfer matrix between them has spectral radius strictly less than $1$, so all overlaps and local cross-matrix elements vanish exponentially as $L \to \infty$, yielding $\lim_{L\to\infty} \langle \Psi_4^\pm | O | \Psi_4^\pm \rangle / \|\Psi_4^\pm\|^2 = \frac{1}{2}(\omega_4(O) + \omega_4(U_h^\dagger O U_h))$. $\square$

---

## 6. Universal All-$D_0$ Class D Spectral-Shift and No-Go Theorems

Set $\tilde r = e^{2ih} u_R$ and $\tilde \ell = e^{2ih} u_L$. In Proposition 1, the Class D closure condition $N_{11} = -N_{10} N_{00}^{-1} N_{01}$ depends only on the pair $(\tilde r, \tilde \ell)$ up to unitary conjugation.

**Theorem A (Universal All-$D_0$ Block Spectral-Shift Law).**
*Any direct sum of the following elementary blocks automatically satisfies exact Class D closure ($N_{11} = u_{L,1} Q_1 u_{R,1}$ with unitary $Q_1, u_{L,1}, u_{R,1}$) under Proposition 1, with exact 1-step spectral rules:*
- **Type A ($2 \times 2$ block):** $\tilde r = \mathrm{diag}(e^{i\alpha}, e^{-i\alpha})$, $\tilde \ell = e^{i\beta \sigma_x}$ ($\alpha, \beta \in \mathbb{R}$) $\implies \mathrm{spec}(u_{R,1}) = \{e^{\pm i\alpha}\}$, $\mathrm{spec}(u_{L,1}) = \{e^{\pm i\beta}\}$. Moreover, in the eigenbases $(v_R, v_L)$ of $(u_{R,1}, u_{L,1})$, the transition amplitudes satisfy $|v_L^\dagger Q_1 v_R|_{jk} = \frac{1}{\sqrt{2}}$ identically (independent of $h, \alpha, \beta$).
- **Type B1 ($1 \times 1$ block):** $\tilde r = -1 \implies (u_{R,1}, u_{L,1}) = (-1, \tilde \ell)$.
- **Type B2 ($1 \times 1$ block):** $\tilde r = +1 \implies (u_{R,1}, u_{L,1}) = (+1, \overline{\tilde \ell})$.
- **Type B3 ($1 \times 1$ block):** $\tilde \ell = -1 \implies (u_{R,1}, u_{L,1}) = (\tilde r, -1)$.
- **Type B4 ($1 \times 1$ block):** $\tilde \ell = +1 \implies (u_{R,1}, u_{L,1}) = (\overline{\tilde r}, +1)$.

**Theorem B (All-$D_0$ Pure-Type-A Determinant No-Go).**
*For every even $D_0 \ge 2$ and every $h$ with $D_0 h \notin \pi\mathbb{Z}$, no two consecutive Class D steps can both be pure Type A.*

*Proof.* Every Type A block satisfies $\det(\tilde r) = 1$, so a pure Type A step has $\det(\tilde r_0) = 1$. By Theorem A, each Type A block maps to $\mathrm{spec}(u_{R,1}) = \{e^{\pm i\alpha}\}$, hence $\det(u_{R,1}) = 1$. Therefore $\det(\tilde r_1) = \det(e^{2ih} u_{R,1}) = e^{2i D_0 h} \neq 1$, obstructing pure Type A at step 1. $\square$

**Theorem C (All-$D_0$ Pure-Type-B Non-Injectivity).**
*For every $D_0 \ge 2$ and every $h$ with $4h \notin \pi\mathbb{Z}$, no period-2 Class D orbit of pure Type B blocks yields an injective MPS.*

*Proof.* Types B1/B3 preserve the eigenvalue $-1$ without conjugation and cannot close a period-2 spectral shift by $e^{2ih}$ for $4h \notin \pi\mathbb{Z}$. Pure B2/B4 steps force $u_R \propto I_{D_0}$ or $u_L \propto I_{D_0}$ on each B2/B4 sector, decoupling $Q_0$ into rank-1 invariant subspaces (bond-dimension-1 product states). $\square$

**Theorem D (All-Even-$D_0$ `P_B <-> P_A` Reducibility).**
*For every even $D_0 = 2m \ge 4$ and $4h \notin \pi\mathbb{Z}$, every period-2 Class D orbit alternating between pure Type B (`P_B`) and pure Type A (`P_A`) reduces to a direct sum of $m$ copies of the $D_0 = 2$ scar (zero injective solutions).*

*Proof.* At the `P_B` step, matching the $m$ conjugate pairs of `P_A` forces $m$ blocks of Type B2 ($\tilde r = +1$) and $m$ blocks of Type B4 ($\tilde \ell = +1$). Closure to `P_A` at step 1 forces the $m \times m$ off-diagonal blocks $(A, B)$ of $Q_0$ connecting the B2 and B4 sectors to satisfy $A B^\dagger \propto I_m$, which simultaneously diagonalizes the bond space into $m$ decoupled $2 \times 2$ blocks, each isomorphic to the $D_0 = 2$ scar. $\square$

**Theorem E ($D_0 = 4$ Period-2 Classification Summary).**
*Among the six partition pairs of $D_0 = 4$ (`P_A <-> P_A`, `P_B <-> P_B`, `P_B <-> P_A`, `P_M <-> P_A`, `P_M <-> P_B`, `P_M <-> P_M`):*
- `P_A <-> P_A`, `P_B <-> P_B`, and `P_B <-> P_A` are ruled out by Theorems B, C, and D.
- `P_M <-> P_A` has a unique spectral cycle (exponents $(-2, 0, 2, 4) \leftrightarrow (-3, -1, 1, 3)$ in units of $2h$), obstructed by the parameter-independent $\frac{1}{\sqrt{2}}$ eigenbasis overlap invariant of Theorem A.
- `P_M <-> P_B` forces decoupling into reducible components.
- In `P_M <-> P_M`, **Case 5a: `(A, B2, B2) <-> (A, B4, B4)`** yields the exact strictly injective $D_0 = 4$ scar of Theorem 1.

---

## 7. Verification

All symbolic identities (unitarity, exact 1-step and 2-step Class D factorization, exact gauge equivalence $V^\dagger K_2^{(a,b)} V = -K_0^{(a,b)}$, all 15 nontrivial dimer observables for $K_0$ and $K_1$, and $E(\pi/4)^2 = |I_4\rangle\langle I_4|/4$) and numerical checks (finite rings $L = 4, 6, 8, 10, 12$, entanglement entropy $S_{\mathrm{even}} = 1.812792 > 2\log 2$, strict primitivity sweep across $h \in (0, \pi/2)$, linear independence from the $D_0 = 2$ scar orbit, inter-dimer vanishing, convergence of both $U_h$-eigenstates $|\Psi_4^\pm(h)\rangle$ to the non-thermal thermodynamic limit, and Theorems A–E) are verified in `code/verify_exact_D4_injective_period2_scar_and_all_D0_classification.py`.
