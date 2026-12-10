# Complete Classification of Block-Product $U_h^2$-Scars and Mixed Dressed-Frame Product States

## Summary

We extend the dressed-frame uniqueness proposition (R2.55) and resolve the numerical block-product searches of R2.59–R2.60 for $p \in \{1, 2\}$ into unconditional all-$b$, all-$h$ theorems:

1. **Theorem 1 (Arbitrary Pure $b$-Site Block-Product $U_h^2$-Scars).** For every $h \notin (\pi/2)\mathbb{Z}$ and every integer block size $b \ge 1$ (even or odd), let $\Psi = \bigotimes_{m \in \mathbb{Z}} |a\rangle_{[bm, bm+b-1]}$ be a translation-periodic product state of arbitrary (possibly entangled) $b$-qubit blocks $|a\rangle \in (\mathbb{C}^2)^{\otimes b}$ on the infinite chain (or on an even ring $L = Nb$ with $N \ge 2$ when $b$ is even, or $N \ge 2$ even when $b$ is odd). If $U_h^2 \Psi = c \Psi$ ($|c| = 1$), then **$b$ must be even** and $\Psi$ is forced to be a complete single-site product state in the dressed frame, hence $\Psi \in \{\Psi_h, T U_h \Psi_h\}$ up to phase (or $\{T\Psi_h, U_h\Psi_h\}$ for blocks shifted by one site). In particular, no $U_h$-invariant block-product state exists for any $b \ge 1$, and no $U_h^2$-invariant odd-block product state exists for any odd $b \ge 1$.
2. **Theorem 2 (Mixed Dressed-Frame Product States).** For every $h \notin (\pi/2)\mathbb{Z}$, if a (possibly mixed, possibly non-translation-invariant) dressed-frame product state $\varphi_0 = \mathcal{D}_e^\dagger (\bigotimes_{j \in \mathbb{Z}} \sigma_j) \mathcal{D}_e$ remains a dressed-frame product state for four consecutive steps of $U_h$, then $\varphi_0$ is either the tracial state $\omega_\infty$ or one of the pure dimer-scar states in the $\{\Psi_h, T\Psi_h, U_h\Psi_h, T U_h\Psi_h\}$ orbit.
3. **Analytical Spectrum of $\Pi_P + \Pi_Q$ (R2.58–R2.59).** We record the short exact derivation that the four eigenvalues of $\Pi_P + \Pi_Q$ are $\{0,\, 1 - |\cos 2h|,\, 1 + |\cos 2h|,\, 2\}$, establishing the stability constant $\delta(h) = 1 - |\cos 2h|$ analytically for all $h \in \mathbb{R}$.

All statements and algebraic identities are independently verified in `code/verify_block_product_and_mixed_rigidity.py`.

---

## 1. Dual-Unitary Rank-1 Disentangling Lemma

Recall from R2.55 that with $k = e^{-i\frac{\pi}{4}X}$, $F = e^{-ihZ}$, $D = e^{-i\frac{\pi}{4} Z\otimes Z}$, $\mathcal{D}_e = \prod_m D_{2m,2m+1}$, $\mathcal{D}_o = \prod_m D_{2m+1,2m+2}$, and the two-qubit brickwork gate
$$G := \mathrm{SWAP} \cdot e^{i\frac{\pi}{4} X\otimes X} \cdot (kF \otimes kF),$$
one Floquet step satisfies $U_h \mathcal{D}_e^\dagger \chi = \theta\, \mathcal{D}_o^\dagger (\prod_m G_{2m+1,2m+2}) \chi$ and $U_h \mathcal{D}_o^\dagger \chi = \theta'\, \mathcal{D}_e^\dagger (\prod_m G_{2m,2m+1}) \chi$ ($|\theta| = |\theta'| = 1$).

**Lemma 1 (Dual-Unitary Rank-1 Disentangling).** *Let $\mathcal{H}_L, \mathcal{H}_R$ be finite-dimensional auxiliary Hilbert spaces and let $|\psi_L\rangle \in \mathcal{H}_L \otimes \mathbb{C}^2$ (sites $L, q_1$) and $|\psi_R\rangle \in \mathbb{C}^2 \otimes \mathcal{H}_R$ (sites $q_2, R$) be unit vectors. Then $G_{q_1, q_2}(|\psi_L\rangle \otimes |\psi_R\rangle)$ has Schmidt rank $1$ across the bipartition $(L, q_1 \mid q_2, R)$ if and only if:*
1. *$q_1$ is disentangled from $L$ in $|\psi_L\rangle$ and $q_2$ is disentangled from $R$ in $|\psi_R\rangle$ (i.e. $|\psi_L\rangle = |u\rangle_L \otimes |\alpha\rangle_{q_1}$ and $|\psi_R\rangle = |\beta\rangle_{q_2} \otimes |v\rangle_R$), and*
2. *at least one of $|\alpha\rangle, |\beta\rangle$ lies in $\{F^*|+\rangle, F^*|-\rangle\}$ (up to phase).*

*Proof.* Expand $(I_L \otimes kF)|\psi_L\rangle = |u_+\rangle_L |+\rangle_{q_1} + |u_-\rangle_L |-\rangle_{q_1}$ and $(kF \otimes I_R)|\psi_R\rangle = |+\rangle_{q_2} |v_+\rangle_R + |-\rangle_{q_2} |v_-\rangle_R$. Since $\mathrm{SWAP} \cdot e^{i\frac{\pi}{4} X\otimes X}(|s_1\rangle |s_2\rangle) = e^{i\frac{\pi}{4} s_1 s_2} |s_2\rangle |s_1\rangle$ for $s_1, s_2 \in \{+, -\}$,
$$G_{q_1, q_2}(|\psi_L\rangle \otimes |\psi_R\rangle) = \sum_{s_1, s_2 \in \{+,-\}} e^{i\frac{\pi}{4} s_1 s_2} \big(|u_{s_1}\rangle_L \otimes |s_2\rangle_{q_1}\big) \otimes \big(|s_1\rangle_{q_2} \otimes |v_{s_2}\rangle_R\big).$$
Because $\{|+\rangle_{q_1}, |-\rangle_{q_1}\}$ and $\{|+\rangle_{q_2}, |-\rangle_{q_2}\}$ are orthonormal bases, the bipartite matrix across $(L, q_1 \mid q_2, R)$ has the $2 \times 2$ block form (rows indexed by $s_2 \in \{+,-\}$, columns by $s_1 \in \{+,-\}$):
$$M = \begin{pmatrix} e^{i\pi/4} |u_+\rangle \langle v_+^*| & e^{-i\pi/4} |u_-\rangle \langle v_+^*| \\ e^{-i\pi/4} |u_+\rangle \langle v_-^*| & e^{i\pi/4} |u_-\rangle \langle v_-^*| \end{pmatrix}.$$
- **Case 1:** If all four vectors $u_\pm, v_\pm$ are nonzero, then $\mathrm{rank}(M) \ge 2$: if $u_+, u_-$ are linearly independent the first block-row has rank $2$; if $v_+, v_-$ are linearly independent the first block-column has rank $2$; and if $u_- = \lambda u_+$, $v_- = \mu v_+$ ($\lambda\mu \neq 0$), then $M = \begin{pmatrix} e^{i\pi/4} & \lambda e^{-i\pi/4} \\ \mu e^{-i\pi/4} & \lambda\mu e^{i\pi/4} \end{pmatrix} \otimes |u_+\rangle \langle v_+^*|$, whose $2 \times 2$ factor has determinant $2i\lambda\mu \neq 0$, so $\mathrm{rank}(M) = 2$.
- **Case 2:** Therefore $\mathrm{rank}(M) = 1$ forces at least one of $u_+, u_-, v_+, v_-$ to vanish. Suppose $u_- = 0$ (the other three cases are symmetric). Then $q_1$ is disentangled from $L$ in the state $F^*|+\rangle$, and $M$ reduces to its left block-column $\begin{pmatrix} e^{i\pi/4} |u_+\rangle \langle v_+^*| \\ e^{-i\pi/4} |u_+\rangle \langle v_-^*| \end{pmatrix}$, which has rank $1$ if and only if $|v_+\rangle$ and $|v_-\rangle$ are linearly dependent—equivalently, $q_2$ is disentangled from $R$. Conversely, conditions (1)–(2) make $M$ rank $1$ directly. $\square$

---

## 2. Proof of Theorem 1 (All Pure $b$-Site Block-Product $U_h^2$-Scars)

Let $h \notin (\pi/2)\mathbb{Z}$ and suppose $\Psi = \bigotimes_m |a\rangle_{[bm, bm+b-1]}$ satisfies $U_h^2 \Psi = c\Psi$.

**Reduction to even $b = 2k$.** If $b$ is odd, grouping pairs of adjacent $b$-site blocks expresses $\Psi = \bigotimes_m |a \otimes a\rangle_{[2bm, 2bm+2b-1]}$ as a $2b$-site even-block product state. Once we prove that every even-block $U_h^2$-scar lies in $\{\Psi_h, TU_h\Psi_h\}$ (which has strict spatial period $2$, since $\langle X_0 X_1 \rangle = \cos 2h$ and $\langle X_0 Y_1 \rangle = -\sin 2h$ on even bonds while both vanish on odd bonds), no odd-block product can be $T^b$-invariant, ruling out all odd $b \ge 1$. Likewise, since $U_h \Psi = c\Psi \implies U_h^2 \Psi = c^2 \Psi$ and $\Psi_h, TU_h\Psi_h$ have period $2$ under $U_h$, no $U_h$-invariant block-product state exists for any $b \ge 1$.

**Inward boundary peeling for $b = 2k$.** Because $2k$ is even, $\mathcal{D}_e$ acts strictly inside each $2k$-site block, so $\Psi = \mathcal{D}_e^\dagger \Psi^{(0)}$ where $\Psi^{(0)} = \bigotimes_m |\tilde{a}\rangle_{[2km, 2km+2k-1]}$ with $|\tilde{a}\rangle = (\prod_{r=0}^{k-1} D_{2r, 2r+1})|a\rangle$. Define $\Psi^{(1)} := (\prod_m G_{2m+1, 2m+2}) \Psi^{(0)}$. The eigenvalue equation $U_h^2 \Psi = c\Psi$ is equivalent to $(\prod_m G_{2m, 2m+1}) \Psi^{(1)} = c' \Psi^{(0)}$, hence
$$\Psi^{(1)} = c' \left(\prod_m G_{2m, 2m+1}^*\right) \Psi^{(0)} = \bigotimes_m |\tilde{b}\rangle_{[2km, 2km+2k-1]},$$
where $|\tilde{b}\rangle := c'(\prod_{r=0}^{k-1} G_{2r,2r+1}^*)|\tilde{a}\rangle$ is also a $2k$-site block product (since every even bond lies strictly inside a single $2k$-site block).

We prove by induction on $d = 0, 1, \dots, k-1$ that the outermost $d+1$ qubits at both ends of $|\tilde{a}\rangle$ and $|\tilde{b}\rangle$ are completely disentangled as single-site products:
- **Base case ($d = 0$):** Across the inter-block cut $(2k-1 \mid 2k)$, both $\Psi^{(0)}$ and $\Psi^{(1)}$ have Schmidt rank $1$. In $\Psi^{(1)} = (\prod_m G_{2m+1,2m+2})\Psi^{(0)}$, every odd gate with $m \neq k-1$ is local on one side of $(2k-1 \mid 2k)$, so $G_{2k-1,2k}(|\tilde{a}\rangle_{[0..2k-1]} \otimes |\tilde{a}\rangle_{[2k..4k-1]})$ has Schmidt rank $1$ across $([0..2k-1] \mid [2k..4k-1])$. By Lemma 1, sites $0$ and $2k-1$ are disentangled in $|\tilde{a}\rangle$, and since $G_{2k-1,2k}$ acts on two disentangled qubits with one control, they remain disentangled in $|\tilde{b}\rangle$.
- **Inductive step ($d \to d+1$ for $0 \le d \le k-2$):** Suppose sites $\{0,\dots,d\}$ and $\{2k-1-d,\dots,2k-1\}$ are disentangled in both $|\tilde{a}\rangle$ and $|\tilde{b}\rangle$.
  - If $d$ is even, apply Lemma 1 to the even-bond layer $\Psi^{(0)} = \overline{c'}(\prod G_{\text{even}})\Psi^{(1)}$ across the cuts $(d \mid d+1)$ (crossed only by $G_{d,d+1}$) and $(2k-2-d \mid 2k-1-d)$ (crossed only by $G_{2k-2-d, 2k-1-d}$). Since $\Psi^{(0)}$ has Schmidt rank $1$ across both cuts, Lemma 1 forces sites $d+1$ and $2k-2-d$ to be disentangled in $|\tilde{b}\rangle$ and hence also in $|\tilde{a}\rangle$.
  - If $d$ is odd, apply the identical argument to the odd-bond layer $\Psi^{(1)} = (\prod G_{\text{odd}})\Psi^{(0)}$ across the same cuts $(d \mid d+1)$ and $(2k-2-d \mid 2k-1-d)$.

At $d = k-1$, all $2k$ qubits of $|\tilde{a}\rangle$ are disentangled, so $\Psi = \mathcal{D}_e^\dagger \Psi^{(0)}$ is a complete dressed-frame single-site product state. By the dressed-frame uniqueness proposition (R2.55, valid for $\sin 2h \neq 0$), $\Psi \in \{\Psi_h, TU_h\Psi_h\}$. (On a finite even ring of $N \ge 2$ blocks of size $2k$, the bipartition separating one block $[0..2k-1]$ from its complement has two boundary cuts, so its Schmidt rank is the product of the two cut ranks; rank $1$ forces each cut to have rank $1$, and the same induction applies verbatim.) $\square$

---

## 3. Proof of Theorem 2 (Mixed Dressed-Frame Product States)

Let $\rho_A = \frac{1}{2}(I + \vec{a}\cdot\vec{\sigma})$ and $\rho_B = \frac{1}{2}(I + \vec{b}\cdot\vec{\sigma})$ be arbitrary single-qubit density matrices, and set $\rho_{\text{out}} := e^{i\frac{\pi}{4} X\otimes X}(\rho_A \otimes \rho_B)e^{-i\frac{\pi}{4} X\otimes X}$. Using the exact Pauli conjugation table of $e^{i\frac{\pi}{4} X\otimes X}$ ($Y\otimes I \mapsto -Z\otimes X$, $Z\otimes I \mapsto Y\otimes X$, $Y\otimes X \mapsto -Z\otimes I$, $Z\otimes X \mapsto Y\otimes I$, and symmetrically for the second qubit), the reduced Bloch vectors of $\rho_{\text{out}}$ are
$$\vec{u} = (a_x,\, a_z b_x,\, -a_y b_x), \qquad \vec{v} = (b_x,\, b_z a_x,\, -b_y a_x),$$
while the connected two-site correlators satisfy
$$\begin{aligned}
\mathrm{Tr}((Z\otimes X)\rho_{\text{out}}) - u_z v_x &= -a_y(1 - b_x^2), &
\mathrm{Tr}((Y\otimes X)\rho_{\text{out}}) - u_y v_x &= a_z(1 - b_x^2), \\
\mathrm{Tr}((X\otimes Z)\rho_{\text{out}}) - u_x v_z &= -b_y(1 - a_x^2), &
\mathrm{Tr}((X\otimes Y)\rho_{\text{out}}) - u_x v_y &= b_z(1 - a_x^2).
\end{aligned}$$
Hence $\rho_{\text{out}}$ is a product state **if and only if** one of three conditions holds:
1. $a_x = \pm 1$ (so $\rho_A = |\pm\rangle\langle\pm|$ is a pure $X$-control),
2. $b_x = \pm 1$ (so $\rho_B = |\pm\rangle\langle\pm|$ is a pure $X$-control), or
3. $a_y = a_z = b_y = b_z = 0$ (both $\rho_A, \rho_B$ are $X$-diagonal).

Now suppose a dressed-frame product state $\varphi_0 = \mathcal{D}_e^\dagger (\bigotimes_j \sigma_j) \mathcal{D}_e$ stays a dressed-frame product state for 4 consecutive steps of $U_h$ with $\sin 2h \neq 0$.
- If any qubit $\sigma_j$ is a pure control ($F^*|\pm\rangle\langle\pm|F$) at step $t$, then after the crossing it leaves as $|\pm\rangle\langle\pm|$; after $kF$ at step $t+1$, its Bloch vector has nonzero $(y, z)$-component ($\pm\sin 2h \neq 0$). By conditions (1)–(3), its partner at step $t+1$ **must** be a pure control ($|b_x| = 1$)—a mixed $X$-diagonal partner with $|b_x| < 1$ strictly creates correlation proportional to $|\sin 2h|(1 - b_x^2) > 0$. Propagating this along the chain forces every qubit on alternating sublattices to be a pure control, reducing to the pure case of R2.55 (yielding only the dimer-scar orbit).
- Conversely, if no qubit is ever a pure control, then at every crossing both inputs must satisfy condition (3): $(kF)\sigma_j(kF)^*$ is $X$-diagonal, so $\sigma_j = F^*\frac{I + \lambda_j X}{2}F$ with $|\lambda_j| < 1$. After the crossing, the outputs are $\frac{I + \lambda_j X}{2}$ (swapped). At the next step, $kF(\frac{I + \lambda_j X}{2})F^*k^*$ has $(y, z)$-component of norm $|\lambda_j \sin 2h|$, which vanishes (as required by condition (3)) if and only if $\lambda_j = 0$ for all $j$, i.e., $\varphi_0 = \omega_\infty$. $\square$

---

## 4. Analytical Eigenvalues of $\Pi_P + \Pi_Q$ (R2.58–R2.59)

In R2.58–R2.59, $P = Z \otimes B(h)$ and $Q = (\cos 2h\, Z - \sin 2h\, X) \otimes Y$ are two-qubit self-adjoint unitaries with $\Pi_P = (I-P)/2$, $\Pi_Q = (I-Q)/2$, and $PQ = e^{-2ihY} \otimes e^{2ihZ}$. Since $PQ$ is unitary with eigenvalues $\{1, 1, e^{4ih}, e^{-4ih}\}$, the operator $(P+Q)^2 = 2I + PQ + (PQ)^*$ has eigenvalues $4$ (multiplicity $2$) and $2 + 2\cos 4h = 4\cos^2 2h$ (multiplicity $2$). Since $P$ and $Q$ are traceless and anticommuting partners flip each $2$-dimensional eigenspace of $(P+Q)^2$, the eigenvalues of $P+Q$ are $\{\pm 2,\, \pm 2|\cos 2h|\}$, and hence the exact eigenvalues of $\Pi_P + \Pi_Q = I - \frac{1}{2}(P+Q)$ are
$$\mathrm{spec}(\Pi_P + \Pi_Q) = \big\{0,\; 1 - |\cos 2h|,\; 1 + |\cos 2h|,\; 2\big\},$$
confirming the stability gap $\delta(h) = 1 - |\cos 2h|$ analytically for every $h \notin (\pi/2)\mathbb{Z}$.
