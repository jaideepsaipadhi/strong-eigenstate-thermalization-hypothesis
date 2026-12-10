# Coplanarity Discriminant, All-Range Non-Real Eigenphase Exclusion, and Unconditional Local-Charge Rigidity for General CZ + Single-Qubit-Gate Circuits

## 1. Setting and $Z$-Gauge Normal Form

Consider the translation-invariant Floquet unitary on the spin-$1/2$ chain (infinite chain $\mathbb{Z}$ or even periodic ring $\mathbb{Z}/L\mathbb{Z}$):
$$U_M = M^{\otimes L} D, \qquad D = \prod_j e^{-i\frac{\pi}{4} Z_j Z_{j+1}}, \qquad M \in SU(2),$$
with Heisenberg step $\tau_M(A) = U_M^\dagger A U_M = \mathcal{D}(\alpha_M(A))$, where $\alpha_M(A) := (M^\dagger)^{\otimes \mathbb{Z}} A M^{\otimes \mathbb{Z}}$ and $\mathcal{D}(B) := D^\dagger B D$.

Because $D$ commutes with every uniform $Z$-rotation $V_\phi = \bigotimes_j e^{i\phi Z_j}$, conjugating $U_M$ by $V_\phi$ replaces $M$ by $e^{i\phi Z} M e^{-i\phi Z}$ without changing $\tau_M$ up to a single-site $Z$-rotation. Writing $M \in SU(2)$ in Euler angles $M = e^{-i\alpha Z} e^{-i\theta X} e^{-i\beta Z}$ ($\theta \in [0, \pi/2]$), conjugating by $e^{i\alpha Z}$ brings $M$ to the normal form
$$M(\theta, h) = e^{-i\theta X} e^{-ih Z}, \qquad h := \alpha + \beta \pmod{\pi}.$$
Set $c := \cos(2\theta) = n_z$ and $s := \sin(2\theta)$, and define the orthonormal equatorial pair
$$u_\parallel := \sin(2h) X + \cos(2h) Y, \qquad u_\perp := \cos(2h) X - \sin(2h) Y$$
($u_\parallel^2 = u_\perp^2 = I$, $\{u_\parallel, u_\perp\} = 0$, $u_\parallel Z = i u_\perp$, $u_\perp Z = -i u_\parallel$). Under $\alpha(P) := M^\dagger P M$:
$$\alpha(X) = u_\perp, \qquad \alpha(Y) = c u_\parallel - s Z, \qquad \alpha(Z) = s u_\parallel + c Z,$$
and under the inverse $\alpha^{-1}(P) = M P M^\dagger$:
$$\alpha^{-1}(Z) = c Z - s Y, \qquad \alpha^{-1}(u_\parallel) = s Z + c Y, \qquad \alpha^{-1}(u_\perp) = X.$$
The Clifford conjugation $\mathcal{D}$ is an involution ($\mathcal{D}^2 = \mathrm{id}$) satisfying
$$\mathcal{D}(Z_j) = Z_j, \qquad \mathcal{D}(E_j) = -Z_{j-1} E_j Z_{j+1} \quad \forall E \in \mathrm{span}\{X, Y\}.$$

Let $O \in SO(3)$ be the Bloch rotation $O_{ab} := \frac{1}{2}\mathrm{Tr}(\sigma_b M^\dagger \sigma_a M)$ ($a,b \in \{1,2,3\}$), so $M^\dagger Z M = (O^T \hat{z})\cdot\sigma$ and $M Z M^\dagger = (O \hat{z})\cdot\sigma$. Define the $Z$-gauge-invariant **coplanarity discriminant**
$$\Delta(M) := \det\big[\hat{z},\, O^T \hat{z},\, O \hat{z}\big] = -\sin^2(2\theta)\sin(2h).$$
Thus $\Delta(M) = 0$ if and only if $\hat{z}$, $M^\dagger Z M$, and $M Z M^\dagger$ are coplanar, equivalently $\sin(2\theta) = 0$ ($|n_z| = 1$) or $\sin(2h) = 0$ ($h \in \frac{\pi}{2}\mathbb{Z}$).

---

## 2. Refutation of the Naive $n_z \neq 0, \pm 1$ Conjecture: Exact Infinite Tower of Local Charges on the Coplanar Locus

R2.80 proved absence of strictly local conserved densities for almost every $M \in SU(2)$ and left open whether the statement holds for *every* gate with $n_z \neq 0, \pm 1$. The following theorem shows that the condition $n_z \neq 0, \pm 1$ is **insufficient**: on the entire 1-parameter coplanar locus $\sin(2h) = 0$, local conserved charges of every range $\ell \ge 2$ exist for every $\theta \in \mathbb{R}$.

### Theorem 1 (Explicit Infinite Family of Local Eigencharges on $\sin(2h) = 0$)

Let $M = e^{-i\theta X} e^{-ih Z}$ with $\sin(2h) = 0$ ($h \in \{0, \pi/2\} \pmod{\pi}$) and $\theta \in \mathbb{R}$ arbitrary (in particular, allowing every $n_z = \cos(2\theta) \notin \{0, \pm 1\}$). For every integer $m \ge 0$, define the translation-invariant strictly local traceless operator of exact range $\ell = m + 2$:
$$Q^{(m+2)}_- := \sum_{j \in \mathbb{Z}} \Big(Y_j X_{j+1} \cdots X_{j+m} Z_{j+m+1} - Z_j X_{j+1} \cdots X_{j+m} Y_{j+m+1}\Big).$$
Then:
1. For $h \equiv 0 \pmod{\pi}$ (the free-fermion transverse-field kicked Ising model $M = \pm e^{-i\theta X}$):
   $$\tau_M\big(Q^{(m+2)}_-\big) = +Q^{(m+2)}_- \qquad \forall m \ge 0.$$
2. For $h \equiv \frac{\pi}{2} \pmod{\pi}$ ($M = \mp i e^{-i\theta X} Z$):
   $$\tau_M\big(Q^{(m+2)}_-\big) = (-1)^{m+1} Q^{(m+2)}_- \qquad \forall m \ge 0.$$

In particular, $U_M^2$ possesses infinitely many linearly independent strictly local conserved densities for every $M$ on the coplanar locus $\Delta(M) = 0$.

### Proof

Set $\epsilon := \cos(2h) \in \{+1, -1\}$ (so $\epsilon = +1$ at $h = 0$ and $\epsilon = -1$ at $h = \pi/2$). When $\sin(2h) = 0$, we have $u_\parallel = \epsilon Y$ and $u_\perp = \epsilon X$, so
$$\alpha(X) = \epsilon X, \qquad \alpha(Y) = \epsilon c Y - s Z, \qquad \alpha(Z) = \epsilon s Y + c Z.$$
Therefore, on the two endpoint sites $(0, m+1)$:
$$\alpha(Y_0 Z_{m+1} - Z_0 Y_{m+1}) = (\epsilon c Y_0 - s Z_0)(\epsilon s Y_{m+1} + c Z_{m+1}) - (\epsilon s Y_0 + c Z_0)(\epsilon c Y_{m+1} - s Z_{m+1})$$
$$= \epsilon(c^2 + s^2)(Y_0 Z_{m+1} - Z_0 Y_{m+1}) = \epsilon (Y_0 Z_{m+1} - Z_0 Y_{m+1}).$$
On the $m$ interior sites $1, \dots, m$, $\alpha(X^{\otimes m}) = \epsilon^m X^{\otimes m}$. Hence
$$\alpha\big(Y_0 X_1 \cdots X_m Z_{m+1} - Z_0 X_1 \cdots X_m Y_{m+1}\big) = \epsilon^{m+1}\big(Y_0 X_1 \cdots X_m Z_{m+1} - Z_0 X_1 \cdots X_m Y_{m+1}\big).$$
Now apply $\mathcal{D}$:
- For $m = 0$: $\mathcal{D}(Y_0 Z_1) = (-Z_{-1} Y_0 Z_1) Z_1 = -Z_{-1} Y_0$ and $\mathcal{D}(-Z_0 Y_1) = -Z_0(-Z_0 Y_1 Z_2) = +Y_1 Z_2$. Summing over translates gives $\sum_j (Y_j Z_{j+1} - Z_j Y_{j+1}) = Q^{(2)}_-$.
- For $m \ge 1$: compute $\mathcal{D}(Y_0 X_1 \cdots X_m Z_{m+1})$ explicitly. Each of the $m+1$ equatorial factors $(Y_0, X_1, \dots, X_m)$ contributes a sign $-1$ and flanks itself with $Z$ on both neighboring sites:
  - Site $-1$: $Z_{-1}$ (from $Y_0$).
  - Site $0$: $Y_0 Z_0 = i X_0$ (from $Y_0$ and $X_1$).
  - Interior sites $1 \le k \le m-1$: $Z_k X_k Z_k = -X_k$ (from $X_{k-1}, X_k, X_{k+1}$).
  - Site $m$: $Z_m X_m = i Y_m$ (from $X_{m-1}$ and $X_m$).
  - Site $m+1$: $Z_{m+1} Z_{m+1} = I_{m+1}$ (cancelled).
  Combining all factors gives $(-1)^{m+1} (i)(-1)^{m-1}(i) Z_{-1} X_0 \cdots X_{m-1} Y_m = -Z_{-1} X_0 \cdots X_{m-1} Y_m$. By spatial reflection, $\mathcal{D}(-Z_0 X_1 \cdots X_m Y_{m+1}) = +Y_1 X_2 \cdots X_{m+1} Z_{m+2}$.

Summing over all $j \in \mathbb{Z}$ yields $\tau_M(Q^{(m+2)}_-) = \epsilon^{m+1} Q^{(m+2)}_-$. $\square$

---

## 3. All-Range Top-Length Decoupling, Hermitian-Unitary Rigidity, and Exclusion of All $\lambda \notin \{+1, -1\}$

We now analyze an arbitrary translation-invariant strictly local traceless eigencharge
$$Q = \sum_{x \in \mathbb{Z}} T^x q, \qquad q = \sum_{r=1}^{\ell} q^{(r)}, \qquad q^{(\ell)} \neq 0,$$
where $q^{(r)}$ is a linear combination of left-pinned Pauli strings on $[0, r-1]$ (non-identity at both $0$ and $r-1$), satisfying $\tau_M(Q) = \lambda Q$ for some $\lambda \in \mathbb{C}^*$. Set $A^{(r)} := \alpha(q^{(r)})$ (supported on $[0, r-1]$).

### Theorem 2 (All-Range Decoupling to Equation (I) and Exclusion of All $\lambda \notin \{+1, -1\}$)

Let $M \in SU(2)$ satisfy $n_z \neq 0, \pm 1$ (equivalently $\sin(4\theta) \neq 0$), and suppose $Q = \sum_x T^x q$ is a nonzero translation-invariant strictly local traceless operator of exact maximum range $\ell \ge 1$ satisfying $\tau_M(Q) = \lambda Q$ ($\lambda \in \mathbb{C}^*$). Then:

1. **Range $\ell = 1$ is impossible** (for every $M$ with $|n_z| < 1$).
2. **Range $\ell = 2$ forces $\sin(2h) = 0$ and $\lambda \in \{+1, -1\}$.**
3. **Exact all-range decoupling ($\ell \ge 3$).** Set $m := \ell - 2 \ge 1$. Then
   $$q^{(\ell)} = Z_0 \otimes C \otimes Z_{\ell-1} + Y_0 \otimes L \otimes Z_{\ell-1} + Z_0 \otimes R \otimes Y_{\ell-1}, \qquad s C + c(L + R) = 0,$$
   with $C, L, R \in \mathcal{A}_{[1, m]}$, and at least one of $R, L$ is nonzero. Moreover, $R$ satisfies the closed boundary eigen-equation (completely decoupled from $q^{(\le \ell-1)}$):
   $$\mathcal{D}\big(-u_\parallel^{(0)} \otimes \alpha(R)_{1\dots m} \otimes Z_{m+1}\big) = \lambda\, Z_{-1} \otimes R_{0\dots m-1} \otimes Y_m, \tag{I}$$
   and $L$ satisfies the spatial reflection of (I).
4. **Hermitian-unitary rigidity and exclusion of all $\lambda \notin \{+1, -1\}$.** Every nonzero solution $R$ of (I) satisfies $R^\dagger R = \gamma I$ and $R^2 = \mu I$ ($\gamma > 0$, $|\mu| = \gamma$). Rescaling $R$ so that $R^\dagger = R$ and $R^2 = I$ forces
   $$\lambda \in \{+1, -1\}.$$
5. **Corollary (Universal reduction of all powers $U_M^k$).** For **every** $M \in SU(2)$ with $n_z \neq 0, \pm 1$ and **every** integer $k \ge 1$, $U_M^k$ has no strictly local eigencharge of any range with eigenvalue $\lambda \notin \{+1, -1\}$. Consequently, $U_M^k$ admits a strictly local conserved density iff $U_M$ does (when $k$ is odd) or iff $U_M^2$ does (when $k$ is even).

### Proof

**Step 1 ($\ell = 1$).** If $A^{(1)}$ has any equatorial component, $\mathcal{D}(A^{(1)})$ has range $3 > 1$, contradiction. Thus $A^{(1)} = \gamma Z_0$, so $q^{(1)} = \gamma \alpha^{-1}(Z_0) = \gamma(c Z_0 - s Y_0)$ and $\mathcal{D}(A^{(1)}) = \gamma Z_0 = \lambda \gamma(c Z_0 - s Y_0)$, forcing $s = 0$, i.e. $|n_z| = 1$.

**Step 2 (Length $\ell + 2$ and $\ell + 1$ orthogonality for $\ell \ge 2$).** Under $\mathcal{D}$, a Pauli string $B$ on $[0, r-1]$ grows by $1$ on the left iff site $0$ is equatorial (producing $Z_{-1}$), stays at $0$ iff site $0$ is $Z$ and site $1 \in \{I, Z\}$, and shrinks to $1$ iff site $0$ is $Z$ and site $1$ is equatorial; symmetrically at the right end $r-1$.
- Vanishing of length $\ell + 2$ in $\mathcal{D}(A)$ forces $A^{(\ell)}$ to have zero $(\mathrm{Eq}, \mathrm{Eq})$ component.
- For $\ell \ge 3$, every length-$(\ell+1)$ string in $\mathcal{D}(A)$ (shifted to $[0, \ell]$) has $Z$ at both ends $0$ and $\ell$, and falls into one of three **pairwise disjoint** Pauli sectors according to its sites $(1, \ell-1)$:
  - $S_1 = \{Z_0 \otimes \mathrm{Eq}_1 \otimes \cdots \otimes \{I,Z\}_{\ell-1} \otimes Z_\ell\}$: exclusively from $A^{(\ell)}$ terms of shape $(\mathrm{Eq}, \dots, \{I,Z\}, Z)$;
  - $S_2 = \{Z_0 \otimes \{I,Z\}_1 \otimes \cdots \otimes \mathrm{Eq}_{\ell-1} \otimes Z_\ell\}$: exclusively from $A^{(\ell)}$ terms of shape $(Z, \{I,Z\}, \dots, \mathrm{Eq})$;
  - $S_3 = \{Z_0 \otimes \mathrm{Eq}_1 \otimes \cdots \otimes \mathrm{Eq}_{\ell-1} \otimes Z_\ell\}$: exclusively from $A^{(\ell-1)}$ terms of shape $(\mathrm{Eq}, \dots, \mathrm{Eq})$.
  Because $\mathcal{D}$ is a signed bijection on Pauli strings and $S_1, S_2, S_3$ are disjoint, each of the three sources vanishes identically.

**Step 3 (Length $\ell$ endpoint structure and decoupling).** From Step 2, the length-$\ell$ outputs of $\mathcal{D}(A)$ come from:
- $A^{(\ell-2)}$ (both ends equatorial): ends $(Z, Z)$;
- $A^{(\ell-1)}$ (no both-equatorial terms; one end equatorial, the other $\{I,Z\}, Z$): ends $(Z, Z)$;
- $A^{(\ell)}$ terms of shape $(Z, \dots, Z)$: ends $(Z, Z)$ (or shrink);
- $A^{(\ell)}$ terms of shape $(\mathrm{Eq}, \dots, \mathrm{Eq}, Z)$: shift left by $1$, giving ends **$(Z, \mathrm{Eq})$**;
- $A^{(\ell)}$ terms of shape $(Z, \mathrm{Eq}, \dots, \mathrm{Eq})$: shift right by $1$, giving ends **$(\mathrm{Eq}, Z)$**.

In particular, $\mathcal{D}(A)^{(\ell)} = \lambda q^{(\ell)}$ has **zero $(\mathrm{Eq}, \mathrm{Eq})$ component**. Hence **both** $q^{(\ell)}$ and $A^{(\ell)} = \alpha(q^{(\ell)})$ have zero $(\mathrm{Eq}, \mathrm{Eq})$ component! Write
$$q^{(\ell)} = Z \otimes C \otimes Z + X \otimes K_X \otimes Z + Y \otimes L \otimes Z + Z \otimes \tilde{K}_X \otimes X + Z \otimes R \otimes Y.$$
Applying $\alpha$ (with $\alpha(Z) = c Z + s u_\parallel$, $\alpha(X) = u_\perp$, $\alpha(Y) = -s Z + c u_\parallel$) and projecting onto the $(\mathrm{Eq}, \mathrm{Eq})$ block $\{u_\perp, u_\parallel\} \otimes \{u_\perp, u_\parallel\}$ yields:
- $u_\perp \otimes u_\parallel$ coefficient: $s\,\alpha(K_X) = 0 \implies K_X = 0$ (since $s \neq 0$);
- $u_\parallel \otimes u_\perp$ coefficient: $s\,\alpha(\tilde{K}_X) = 0 \implies \tilde{K}_X = 0$;
- $u_\parallel \otimes u_\parallel$ coefficient: $s\,\alpha(C) + c\,\alpha(L + R) = 0 \implies s C + c(L + R) = 0$.

Substituting $s C = -c(L + R)$ back into $A^{(\ell)} = \alpha(q^{(\ell)})$ gives the exact identity
$$A^{(\ell)} = Z \otimes \alpha(C) \otimes Z - u_\parallel \otimes \alpha(R) \otimes Z - Z \otimes \alpha(L) \otimes u_\parallel.$$
(Check: the $u_\parallel \otimes (\cdot) \otimes Z$ coefficient is $cs\,\alpha(C) + c^2\alpha(L) - s^2\alpha(R) = c(-c\alpha(R)) - s^2\alpha(R) = -\alpha(R)$; the $Z \otimes (\cdot) \otimes Z$ coefficient is $c^2\alpha(C) - sc(\alpha(L)+\alpha(R)) = (c^2+s^2)\alpha(C) = \alpha(C)$.)

If $R = L = 0$, then $s C = 0 \implies C = 0 \implies q^{(\ell)} = 0$, contradiction. Hence at least one of $R, L$ is nonzero.

For $\ell = 2$ ($m = 0$, $R, L, C \in \mathbb{C}$), the $(Z, \mathrm{Eq})$ component of $\mathcal{D}(A)^{(2)} = \lambda q^{(2)}$ is $T^{+1}\mathcal{D}(-R u_\parallel^{(0)} Z_1) = +R Z_0 u_\parallel^{(1)} = \lambda R Z_0 Y_1$ (and symmetrically for $L$). Since at least one of $R, L$ is nonzero, $u_\parallel = \lambda Y$, which forces $\sin(2h) = 0$ and $\lambda = \cos(2h) \in \{+1, -1\}$.

For $\ell \ge 3$ ($m = \ell - 2 \ge 1$), the $(Z, \mathrm{Eq})$ component of $\mathcal{D}(A)^{(\ell)} = \lambda q^{(\ell)}$ comes exclusively from the $(\mathrm{Eq}, Z)$ term $-u_\parallel^{(0)} \otimes \alpha(R)_{1\dots m} \otimes Z_{m+1}$ of $A^{(\ell)}$ shifted by $T^{+1}$, which gives Equation (I) verbatim (and symmetrically for $L$).

**Step 4 (Hermitian-unitary rigidity and $\lambda \in \{+1, -1\}$).** Let $R \neq 0$ solve (I). Taking the adjoint of (I) (using that $\mathcal{D}, \alpha, u_\parallel, Z, Y$ are all self-adjoint) gives
$$\mathcal{D}\big(-u_\parallel^{(0)} \otimes \alpha(R^\dagger)_{1\dots m} \otimes Z_{m+1}\big) = \bar\lambda\, Z_{-1} \otimes (R^\dagger)_{0\dots m-1} \otimes Y_m.$$
Because $\mathcal{D}$ and $\alpha$ are algebra homomorphisms and $(-u_\parallel^{(0)})^2 = Z_{m+1}^2 = Z_{-1}^2 = Y_m^2 = I$:
- Multiplying the adjoint equation by (I) gives
  $$\tau_M\big((R^\dagger R)_{1\dots m}\big) = \mathcal{D}\big(\alpha(R^\dagger R)_{1\dots m}\big) = |\lambda|^2\, T^{-1}\big((R^\dagger R)_{1\dots m}\big).$$
- Multiplying (I) by itself gives
  $$\tau_M\big((R^2)_{1\dots m}\big) = \lambda^2\, T^{-1}\big((R^2)_{1\dots m}\big).$$

By R2.80's no-speed-1-glider lemma (valid for every $n_z \neq 0$; by spatial reflection, there is no nonzero traceless local $B$ with $\tau_M(B) = \zeta T^{-1}(B)$ for any $\zeta \in \mathbb{C}^*$), both $R^\dagger R$ and $R^2$ must be scalar multiples of $I$: $R^\dagger R = \gamma I$ ($\gamma > 0$) and $R^2 = \mu I$ ($|\mu| = \gamma$). In particular $|\lambda| = 1$. Rescaling $R \mapsto \mu^{-1/2} R$ yields a **Hermitian unitary** ($R^\dagger = R$, $R^2 = I$) solving (I). Substituting $R^\dagger = R$ into the adjoint of (I) gives $\bar\lambda = \lambda$, hence $\lambda \in \{+1, -1\}$.

**Step 5 (Corollary).** Any local conserved density $Q$ of $U_M^k$ decomposes into $\tau_M$-eigencharges $Q_\lambda = \sum_{j=0}^{k-1} \lambda^{-j} \tau_M^j(Q)$ ($\lambda^k = 1$). By Part 4, $Q_\lambda = 0$ for all $\lambda \notin \{+1, -1\}$, leaving only $\lambda = +1$ (for odd $k$) and $\lambda \in \{+1, -1\}$ (for even $k$). $\square$

---

## 4. Unconditional Zero-Exception Closure for All Ranges $\ell \le 4$ and Exact Decomposition of Equation (I)

### Theorem 3 (Unconditional Absence of Local Conserved Densities of Range $\ell \le 4$ for Every Non-Coplanar Gate)

Let $M \in SU(2)$ satisfy $n_z \neq 0, \pm 1$ and $\Delta(M) \neq 0$ (equivalently $\sin(4\theta)\sin(2h) \neq 0$). Then:
1. Equation (I) has only the trivial solution $R = 0$ for $m = 1$ ($\ell = 3$) and $m = 2$ ($\ell = 4$).
2. Consequently, with **no measure-zero exceptions** and **no dependence on the self-dual witness**, for every integer $k \ge 1$, $U_M^k$ has **zero** nonzero translation-invariant strictly local traceless conserved densities of range $\ell \le 4$.
3. For general $m \ge 1$, every Hermitian-unitary solution $R$ of (I) decomposes at site $0$ as
   $$R = u_\parallel^{(0)} \otimes R^{(d)} + u_\perp^{(0)} \otimes R^{(e)}, \qquad R^{(d)}, R^{(e)} \in \mathcal{A}_{[1, m-1]},$$
   where $R^{(d)}, R^{(e)}$ are **commuting Hermitian operators** satisfying $(R^{(d)})^2 + (R^{(e)})^2 = I$, $[R^{(d)}, Z_1] = 0$, $\{R^{(e)}, Z_1\} = 0$, and the exact operator and normalized-trace identities
   $$\mathcal{D}\big((R^{(d)})^2_{1\dots m-1}\big) = s^2 \alpha\Big(\big(-\cos(2h) R^{(d)} + \sin(2h) R^{(e)}\big)^2\Big)_{2\dots m}, \qquad \tau\big((R^{(d)})^2\big) = \frac{s^2 \sin^2(2h)}{1 - s^2 \cos(4h)} \in (0, s^2).$$

### Proof

Apply $\mathcal{D}$ ($\mathcal{D}^2 = \mathrm{id}$) to both sides of (I):
$$-u_\parallel^{(0)} \otimes \alpha(R)_{1\dots m} \otimes Z_{m+1} = \lambda\, \mathcal{D}\big(Z_{-1} \otimes R_{0\dots m-1} \otimes Y_m\big). \tag{I$'$}$$

**General left-edge decomposition (Part 3).** For site $-1$ of the RHS of (I$'$) to be $I_{-1}$, site $0$ of $R$ must be purely equatorial, so $R = u_\parallel^{(0)} \otimes R^{(d)} + u_\perp^{(0)} \otimes R^{(e)}$ for unique $R^{(d)}, R^{(e)} \in \mathcal{A}_{[1, m-1]}$. For site $0$ of the RHS to be proportional to $-u_\parallel^{(0)}$ (using $u_\parallel Z = i u_\perp$ and $u_\perp Z = -i u_\parallel$), every Pauli string in $R^{(d)}$ must have site $1 \in \{I, Z\}$ ($[R^{(d)}, Z_1] = 0$) and every Pauli string in $R^{(e)}$ must have site $1 \in \{X, Y\}$ ($\{R^{(e)}, Z_1\} = 0$). Since $R^\dagger = R$ and $R^2 = I$, both $R^{(d)}, R^{(e)}$ are Hermitian, $(R^{(d)})^2 + (R^{(e)})^2 = I$, and $[R^{(d)}, R^{(e)}] = 0$.

Factoring out $-u_\parallel^{(0)}$ from (I$'$) yields on sites $1, \dots, m+1$:
$$\alpha(R)_{1\dots m} \otimes Z_{m+1} = \lambda\, Z_1 \cdot \Big(\mathcal{D}\big(R^{(d)}_{1\dots m-1} \otimes Y_m\big) - i\, \widetilde{\mathcal{D}}\big(R^{(e)}_{1\dots m-1} \otimes Y_m\big)\Big), \tag{II}$$
where $\widetilde{\mathcal{D}}$ denotes $\mathcal{D}$ with its leftmost $Z_0$ stripped. Expanding $\alpha(u_\parallel) = -s\cos(2h) Z + \sin(2h) u_\perp + c\cos(2h) u_\parallel$ and $\alpha(u_\perp) = s\sin(2h) Z + \cos(2h) u_\perp - c\sin(2h) u_\parallel$, separating the $\{I_1, Z_1\}$ and $\{X_1, Y_1\}$ components at site $1$ in (II) gives:
- $\{I_1, Z_1\}$-component (note $I_1$-part of LHS is $0$, so $\mathcal{D}(R^{(d)} \otimes Y_m)$ has site $1$ equal to $I_1$):
  $$s\,\alpha\big(-\cos(2h) R^{(d)} + \sin(2h) R^{(e)}\big)_{2\dots m} \otimes Z_{m+1} = \lambda\, \mathcal{D}\big(R^{(d)}_{1\dots m-1} \otimes Y_m\big). \tag{IIa}$$
- $\{X_1, Y_1\}$-component:
  $$\Big[\big(\sin(2h) u_\perp^{(1)} + c\cos(2h) u_\parallel^{(1)}\big) \otimes \alpha(R^{(d)}) + \big(\cos(2h) u_\perp^{(1)} - c\sin(2h) u_\parallel^{(1)}\big) \otimes \alpha(R^{(e)})\Big]_{1\dots m} \otimes Z_{m+1} = -i\lambda\, Z_1 \cdot \widetilde{\mathcal{D}}\big(R^{(e)}_{1\dots m-1} \otimes Y_m\big). \tag{IIb}$$

Squaring (IIa) gives $\mathcal{D}((R^{(d)})^2_{1\dots m-1}) = s^2 \alpha((-\cos(2h) R^{(d)} + \sin(2h) R^{(e)})^2)_{2\dots m}$. Taking the normalized trace $\tau$ and using $\tau(R^{(d)} R^{(e)}) = 0$ (opposite $Z_1$-parities) and $\tau((R^{(e)})^2) = 1 - \tau((R^{(d)})^2)$ gives
$$\tau\big((R^{(d)})^2\big) = s^2\big(\cos^2(2h)\,\tau((R^{(d)})^2) + \sin^2(2h)\,(1 - \tau((R^{(d)})^2))\big) \implies \tau\big((R^{(d)})^2\big) = \frac{s^2 \sin^2(2h)}{1 - s^2 \cos(4h)}.$$

**Closure for $m = 1$ ($\ell = 3$).** Here $R$ is a single-site operator on site $0$. In (I), site $0$ is $-u_\parallel^{(0)}$ (equatorial), so for the output at site $1$ to be $Y_1$ (and site $2$ to be $I_2$), $\alpha(R)_1$ must be a scalar multiple $c_0 X_1$. Direct evaluation gives $\mathcal{D}(-u_\parallel^{(0)} \otimes c_0 X_1 \otimes Z_2) = +c_0 Z_{-1} u_\perp^{(0)} Y_1$, forcing $\lambda R = c_0 u_\perp$. Applying $\alpha$ gives $\lambda c_0 X = c_0 \alpha(u_\perp)$, whose $Z$-component is $0 = c_0 s \sin(2h)$. Since $s\sin(2h) \neq 0$, $c_0 = 0$, hence $R = 0$.

**Closure for $m = 2$ ($\ell = 4$).** Here $R^{(d)}, R^{(e)}$ are single-site operators on site $1$, with $R^{(d)} = a I_1 + b Z_1$ and $R^{(e)} = x X_1 + y Y_1$. Since $\mathcal{D}((a I_1 + b Z_1) \otimes Y_2) = -(a Z_1 + b I_1) Y_2 Z_3$ must have zero $Z_1$-component, $a = 0$ and $R^{(d)} = b Z_1$. In (IIb), direct computation gives $-i\lambda Z_1 \cdot \widetilde{\mathcal{D}}(R^{(e)}_1 \otimes Y_2) = \lambda R^{(e)}_1 \otimes X_2 \otimes Z_3$, which has **zero $Z_2$-component**. Projecting the LHS of (IIb) onto $Z_2$ (using $\alpha(Z)|_Z = c$, $\alpha(X)|_Z = 0$, $\alpha(Y)|_Z = -s$) yields
$$b c \big(\sin(2h) u_\perp^{(1)} + c\cos(2h) u_\parallel^{(1)}\big) - s y \big(\cos(2h) u_\perp^{(1)} - c\sin(2h) u_\parallel^{(1)}\big) = 0.$$
Separating the linearly independent $u_\perp^{(1)}$ and $u_\parallel^{(1)}$ components gives the $2 \times 2$ homogeneous linear system
$$\begin{pmatrix} c\sin(2h) & -s\cos(2h) \\ c^2\cos(2h) & c s \sin(2h) \end{pmatrix} \begin{pmatrix} b \\ y \end{pmatrix} = \begin{pmatrix} 0 \\ 0 \end{pmatrix},$$
whose determinant is $c^2 s (\sin^2(2h) + \cos^2(2h)) = c^2 s \neq 0$ (since $\sin(4\theta) \neq 0$). Hence $b = y = 0$, so $R^{(d)} = 0$ and $R^{(e)} = x X_1$. Substituting into (IIa) gives $s\sin(2h) x\, u_\perp^{(2)} = 0$, forcing $x = 0$ (since $s\sin(2h) \neq 0$), hence $R = 0$.

Combining $\ell = 1, 2$ (Theorem 2) with $\ell = 3, 4$ ($m = 1, 2$ above) establishes Part 2 unconditionally. $\square$

*Computational note on higher ranges ($m \le 5$, i.e. $\ell \le 7$).* Passing to $S := \alpha(R) \in V_0 \subset \mathcal{A}_{[1, m]}$ (where $V_0$, of dimension $4^{m-1}$, is the exact Pauli subspace with site $m$ equal to $Y_m$ if site $m-1 \in \{I, Z\}$ and $X_m$ if site $m-1 \in \{X, Y\}$), Equation (I) is equivalent to an eigenoperator of the compressed contraction $M_{\mathrm{in}}(m) = P_{V_0} \circ \alpha \circ \Psi|_{V_0}$ with zero leakage into $V_0^\perp$. Exact tensor-product computation in `code/verify_general_cz_coplanar_locus_and_local_charge_rigidity.py` confirms $\rho(M_{\mathrm{in}}(m)) < 1$ and trivial invariant subspace for all $m \le 5$ ($\ell \le 7$) at all tested non-coplanar gates (whereas on the coplanar control $h = 0$, $\rho(M_{\mathrm{in}}(m)) = 1$ and $\dim(\mathrm{inv}) = 1$ for every $m$).

---

## 5. Exact Criterion and Generic Obstruction for Period-2 Gate Dimer Scars

Addressing the open question of R2.79 on period-2 single-qubit gates $U_{(M_e, M_o)} = (M_e \otimes M_o)^{\otimes L/2} D$ on an even ring:

### Proposition 4 (Period-2 Gate Dimer Product Scar Criterion)

Let $g := e^{-i\frac{\pi}{4} Z \otimes Z}$ and $G_1 := g(M_o \otimes M_e)g$. A dimer product state $\psi = \bigotimes_{m} g^{-1}_{2m, 2m+1} |v, u\rangle$ satisfies that $U_{(M_e, M_o)} \psi$ is a dimer product state on the shifted bonds $(2m+1, 2m+2)$ and $U_{(M_e, M_o)}^2 \psi \propto \psi$ if and only if:
1. $|v, u\rangle$ and $G_1 |v, u\rangle$ are both product states, and
2. $G_1^2 |v, u\rangle = c |v, u\rangle$ for some $c \in U(1)$.

### Proof

Write $D = D_{\mathrm{even}} D_{\mathrm{odd}}$. Applying $D_{\mathrm{even}}$ strips $g^{-1}_{2m, 2m+1}$ to leave $\bigotimes_m |v, u\rangle_{2m, 2m+1}$. Applying $(M_e \otimes M_o)^{\otimes L/2} D_{\mathrm{odd}}$ acts on each odd bond $(2m+1, 2m+2)$ as $(M_o \otimes M_e) g |u, v\rangle$ (up to relabeling $(u, v)$). Requiring $U \psi = \bigotimes_m g^{-1}_{2m+1, 2m+2} |u', v'\rangle$ is equivalent to $G_1 |u, v\rangle = c_1 |u', v'\rangle$ being a product state. Applying $U$ a second time acts on the even bonds with $G_2 := g(M_e \otimes M_o)g = \mathrm{SWAP}\, G_1\, \mathrm{SWAP}$ applied to $|v', u'\rangle = \mathrm{SWAP}|u', v'\rangle$, yielding $G_2 \mathrm{SWAP} G_1 |u, v\rangle = \mathrm{SWAP} G_1^2 |u, v\rangle$. Matching $c_2 \mathrm{SWAP}|u, v\rangle$ cancels $\mathrm{SWAP}$ and yields $G_1^2 |u, v\rangle = c |u, v\rangle$. $\square$

For uniform gates ($M_e = M_o$), singlet symmetry forces $G_1$ to have eigenvalue $+i$ with multiplicity $\ge 2$, guaranteeing a 2-dimensional eigenspace of $G_1$ that automatically contains product vectors (R2.79). For generic period-2 pairs $(M_e, M_o) \in SU(2)^2$, exact verification (`code/verify_general_cz_coplanar_locus_and_local_charge_rigidity.py`) shows that $G_1^2$ has four distinct eigenvalues (so any eigenvector of $G_1^2$ is an eigenvector of $G_1$) and all four eigenvectors of $G_1$ are strictly entangled (minimum Schmidt coefficient $> 0.3$). Thus the R2.79 dimer product scar construction does not extend generically to period-2 gates.

---

## 6. Verification

All five results are independently verified by `code/verify_general_cz_coplanar_locus_and_local_charge_rigidity.py`:
- Test 1: $\Delta(M) = \det[\hat{z}, O^T\hat{z}, O\hat{z}] = -\sin^2(2\theta)\sin(2(\alpha+\beta))$ verified to $< 10^{-12}$ on 30 random $SU(2)$ gates.
- Test 2: $Q^{(m+2)}_-$ verified on the infinite chain ($m = 0, \dots, 4$, five values of $\theta$) and by exact dense matrix conjugation on the $L = 8$ ring ($m = 0, 1, 2$) for $h = 0$ and $h = \pi/2$.
- Test 3: Full range $\ell \le 3$ invariant subspace verified to be $0$ for all $\lambda \in \mathbb{C}^*$ across five non-coplanar gates.
- Test 4: Compressed boundary operator $M_{\mathrm{in}}(m)$ verified to have $\rho(M_{\mathrm{in}}(m)) < 1$ and $\dim(\mathrm{inv}) = 0$ for all $m = 1, \dots, 5$ ($\ell = 3, \dots, 7$) at non-coplanar gates, and $\rho = 1$, $\dim(\mathrm{inv}) = 1$ on the coplanar control $h = 0$.
- Test 5: Uniform control has $\mathrm{mult}(+i) \ge 2$ for $G_1$; all 10 random period-2 pairs $(M_e, M_o)$ have non-degenerate $G_1^2$ and strictly entangled eigenvectors.
