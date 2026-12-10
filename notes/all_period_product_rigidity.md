# Exact Light-Cone Factorization and All-Period Single-Site Product Rigidity in the Self-Dual Kicked Ising Model

## Main Results

We prove an exact operator-level light-cone factorization for arbitrary powers $\tau_h^{\pm n}$ of the 1D self-dual kicked Ising Floquet automorphism $\tau_h(A) = U_h^\dagger A U_h$, and use it to establish complete, unconditional rigidity of mixed, possibly spatially inhomogeneous (non-translation-invariant) single-site product states $\rho = \bigotimes_{j \in \mathbb{Z}} \rho_j$ under **all** higher periods $\tau_h^p$ ($p \ge 1$):

1. **Theorem 1 (Exact Light-Cone Factorization for All $n \ge 1$ and All $h \in \mathbb{R}$):**
   For every integer $n \ge 1$, every site $j \in \mathbb{Z}$, and every $h \in \mathbb{R}$,
   $$\tau_h^n(Z_j) = Z_{j-n} \otimes \widetilde{O}_{j,n}^{(Z)} \otimes Z_{j+n}, \qquad \tau_h^n(X_j) = Z_{j-n} \otimes \widetilde{O}_{j,n}^{(X)} \otimes Z_{j+n},$$
   $$\tau_h^{-n}(Y_j) = Y_{j-n} \otimes \widetilde{O}_{j,n}^{(Y)} \otimes Y_{j+n}, \qquad \tau_h^{-n}(X_j) = Y_{j-n} \otimes \widetilde{O}_{j,n}^{(X,-)} \otimes Y_{j+n},$$
   where each middle operator $\widetilde{O}_{j,n}^{(\cdot)}$ is a **unitary** operator supported on the strictly interior interval $[j - n + 1,\, j + n - 1]$ (in particular $\|\widetilde{O}_{j,n}^{(\cdot)}\| = 1$).

2. **Theorem 2 (Unconditional All-Odd-Period Product Rigidity for All $h \in \mathbb{R}$):**
   For **every odd integer** $p = 2m + 1 \ge 1$ and **every** $h \in \mathbb{R}$ (with no parameter exclusions—including the Clifford points $h = 0, \pi/4, \pi/2$), the **unique** $\tau_h^p$-invariant single-site product state $\rho = \bigotimes_{j \in \mathbb{Z}} \rho_j$ on $\mathcal{A}_{\mathbb{Z}}$ (pure or mixed, translation-invariant or inhomogeneous) is the maximally mixed state $\omega_\infty$. Thus the model admits no period-$p$ single-site product discrete time crystals for any odd $p \ge 1$.

3. **Theorem 3 (Complete Classification for All Even Periods $p = 2m \ge 2$ and Full Rigidity for $p = 2, 4$):**
   For **every even integer** $p = 2m \ge 2$ and **every** $h \in \mathbb{R}$, every nontrivial ($\rho \ne \omega_\infty$) $\tau_h^{2m}$-invariant single-site product state $\rho = \bigotimes_{j \in \mathbb{Z}} \rho_j$ on $\mathcal{A}_{\mathbb{Z}}$ must be a **pure staggered $Z$-$Y$ eigenstate**:
   $$|z_{2k}| = 1, \quad |y_{2k+1}| = 1 \qquad (\forall k \in \mathbb{Z}),$$
   or its $1$-site translate ($|y_{2k}| = 1$, $|z_{2k+1}| = 1$).
   - This classification is **sharp** at $h \in (\frac{\pi}{2})\mathbb{Z}$, where every pure staggered $Z$-$Y$ eigenstate is indeed $\tau_h^2$-invariant (hence $\tau_h^{2m}$-invariant for all $m \ge 1$).
   - For $p = 2$ and $p = 4$, no staggered $Z$-$Y$ eigenstate is $\tau_h^p$-invariant when $h \notin (\frac{\pi}{2})\mathbb{Z}$; hence for all $h \notin (\frac{\pi}{2})\mathbb{Z}$, $\omega_\infty$ is the **unique** $\tau_h^2$-invariant and $\tau_h^4$-invariant single-site product state on $\mathcal{A}_{\mathbb{Z}}$.

All identities and dense-matrix checks are independently verified in `code/verify_all_period_product_rigidity.py`.

---

## 1. Proof of Theorem 1: Exact Light-Cone Factorization

With $s := \sin(2h)$ and $c := \cos(2h)$, the one-step forward and backward Heisenberg actions on single-site Paulis are:
$$\tau_h(Y_j) = -Z_j, \qquad \tau_h(Z_j) = Z_{j-1} \otimes \big(-(s X_j + c Y_j)\big) \otimes Z_{j+1}, \qquad \tau_h(X_j) = Z_{j-1} \otimes \big(-(c X_j - s Y_j)\big) \otimes Z_{j+1},$$
$$\tau_h^{-1}(Z_j) = -Y_j, \qquad \tau_h^{-1}(Y_j) = Y_{j-1} \otimes \big(-(c Z_j - s X_j)\big) \otimes Y_{j+1}, \qquad \tau_h^{-1}(X_j) = Y_{j-1} \otimes \big(-(s Z_j + c X_j)\big) \otimes Y_{j+1}.$$

**Proof by induction on $n \ge 1$.**
- **Base case ($n = 1$):** Immediate from the formulas above, since $-(s X_j + c Y_j)$, $-(c X_j - s Y_j)$, $-(c Z_j - s X_j)$, and $-(s Z_j + c X_j)$ are all Hermitian unitaries on site $\{j\}$.
- **Inductive step ($n \to n + 1$):** Suppose $\tau_h^n(A) = Z_{j-n} \otimes W \otimes Z_{j+n}$ where $W$ is unitary on $[j - n + 1, j + n - 1]$ (for $A \in \{Z_j, X_j\}$). Since $\tau_h$ is a $*$-automorphism expanding support by at most $1$ site on each side, $\tau_h(W)$ is unitary and supported on $[j - n, j + n]$. Writing
  $$\tau_h(Z_{j-n}) = Z_{j-n-1} \otimes U_L, \qquad \tau_h(Z_{j+n}) = U_R \otimes Z_{j+n+1},$$
  where $U_L := -(s X_{j-n} + c Y_{j-n}) Z_{j-n+1}$ is unitary on $[j - n, j - n + 1]$ and $U_R := -Z_{j+n-1}(s X_{j+n} + c Y_{j+n})$ is unitary on $[j + n - 1, j + n]$, the outermost operators $Z_{j-n-1}$ and $Z_{j+n+1}$ act on sites strictly outside $[j - n, j + n]$. Hence
  $$\tau_h^{n+1}(A) = Z_{j-(n+1)} \otimes \big(U_L\, \tau_h(W)\, U_R\big) \otimes Z_{j+(n+1)},$$
  where $U_L\, \tau_h(W)\, U_R$ is unitary on $[j - n, j + n]$. The proof for $\tau_h^{-n}(Y_j)$ and $\tau_h^{-n}(X_j)$ is identical with $Z$ replaced by $Y$. $\square$

---

## 2. Proof of Theorem 2 and Theorem 3: Non-Amplifying Threshold Propagation

Let $\rho = \bigotimes_{j \in \mathbb{Z}} \rho_j$ be any single-site product state with Bloch vectors $\mathbf{r}_j = (x_j, y_j, z_j) \in \mathbb{R}^3$, $x_j^2 + y_j^2 + z_j^2 \le 1$, satisfying $\rho \circ \tau_h^p = \rho$ for an integer $p \ge 1$. Set $M_y := \sup_{j \in \mathbb{Z}} |y_j| \le 1$ and $M_z := \sup_{j \in \mathbb{Z}} |z_j| \le 1$.

### Step 1: Four Universal Product-State Inequalities
Because $\rho$ factorizes across sites and every middle factor $\widetilde{O}_{j,n}^{(\cdot)}$ in Theorem 1 has operator norm $1$ (so $|\rho(\widetilde{O}_{j,n}^{(\cdot)})| \le 1$):
- **(I1)** $|z_j| = |\rho(\tau_h^p(Z_j))| = |z_{j-p}|\,|z_{j+p}|\,|\rho(\widetilde{O}_{j,p}^{(Z)})| \le |z_{j-p}|\,|z_{j+p}|$ for all $j \in \mathbb{Z}$.
- **(I2)** $|y_j| = |\rho(\tau_h^{-p}(Y_j))| = |y_{j-p}|\,|y_{j+p}|\,|\rho(\widetilde{O}_{j,p}^{(Y)})| \le |y_{j-p}|\,|y_{j+p}|$ for all $j \in \mathbb{Z}$.
- **(I3)** For $p \ge 2$, using $\tau_h^p(Y_j) = -\tau_h^{p-1}(Z_j)$ and $\tau_h^{-p}(Z_j) = -\tau_h^{-(p-1)}(Y_j)$,
  $$|y_j| \le |z_{j-(p-1)}|\,|z_{j+(p-1)}|, \qquad |z_j| \le |y_{j-(p-1)}|\,|y_{j+(p-1)}| \qquad (\forall j \in \mathbb{Z}).$$
  (For $p = 1$, $\tau_h(Y_j) = -Z_j$ gives $y_j = -z_j$ directly.)
- **(I4)** $|x_j| = |\rho(\tau_h^p(X_j))| \le |z_{j-p}|\,|z_{j+p}|$ for all $j \in \mathbb{Z}$.

Taking suprema in (I1) and (I2) yields $M_z \le M_z^2$ and $M_y \le M_y^2$, so $M_z, M_y \in \{0, 1\}$. If $M_z = 0$, then (I3) gives $M_y = 0$ and (I4) gives $x_j = 0$ for all $j$, so $\rho = \omega_\infty$.

### Step 2: Non-Amplifying Threshold Sets (Closing All Odd $p$ and Classifying All Even $p$)
Suppose $\rho \ne \omega_\infty$, so $M_z = 1$. Fix any $\theta \in (1/\sqrt{2}, 1)$ (for instance $\theta = 3/4$), and define
$$S_Z(\theta) := \{k \in \mathbb{Z} : |z_k| > \theta\}, \qquad S_Y(\theta) := \{k \in \mathbb{Z} : |y_k| > \theta\}.$$
Since $y_k^2 + z_k^2 \le 1 < 2\theta^2$, the sets $S_Z(\theta)$ and $S_Y(\theta)$ are **disjoint**: $S_Z(\theta) \cap S_Y(\theta) = \emptyset$.
Because $M_z = 1$, there exists $j_0 \in S_Z(\theta)$. For any $a, b \in [0, 1]$, $ab > \theta$ implies both $a > \theta$ and $b > \theta$ (the threshold $\theta$ **never decays**!). Therefore, (I1)–(I3) yield the exact closure rules:
- $k \in S_Z(\theta) \implies k \pm p \in S_Z(\theta)$,
- $k \in S_Y(\theta) \implies k \pm p \in S_Y(\theta)$,
- (for $p \ge 2$) $k \in S_Z(\theta) \implies k \pm (p - 1) \in S_Y(\theta)$ and $k \in S_Y(\theta) \implies k \pm (p - 1) \in S_Z(\theta)$.

Now distinguish the parity of $p$:
- **Case A ($p = 2m + 1$ odd):**
  - If $p = 1$, $y_{j_0} = -z_{j_0}$ implies $j_0 \in S_Z(\theta) \cap S_Y(\theta) = \emptyset$, contradiction.
  - If $p = 2m + 1 \ge 3$, composing the steps $S_Z \xrightarrow{+(p-1)} S_Y \xrightarrow{-p} S_Y$ and $S_Y \xrightarrow{+(p-1)} S_Z \xrightarrow{-p} S_Z$ shifts any element of $S_Z(\theta)$ by $-2$ inside $S_Z(\theta)$. Repeating $m$ times from $j_0 \in S_Z(\theta)$ yields $j_0 - 2m = j_0 - (p - 1) \in S_Z(\theta)$. On the other hand, applying (I3) directly to $j_0 \in S_Z(\theta)$ yields $j_0 - (p - 1) \in S_Y(\theta)$. Hence $j_0 - (p - 1) \in S_Z(\theta) \cap S_Y(\theta) = \emptyset$, contradiction! This proves **Theorem 2**.

- **Case B ($p = 2m$ even, $m \ge 1$):**
  The same $-2$ and $+2$ shifts ($k \mapsto k \pm 2$ preserving $S_Z(\theta)$ and $S_Y(\theta)$) together with $j_0 - 1 = j_0 + (p - 1) - p \in S_Y(\theta)$ imply
  $$j_0 + 2\mathbb{Z} \subseteq S_Z(\theta), \qquad j_0 + 1 + 2\mathbb{Z} \subseteq S_Y(\theta).$$
  Since this holds for **every** $\theta \in (1/\sqrt{2}, 1)$, letting $\theta \uparrow 1$ forces $|z_k| = 1$ (hence $x_k = y_k = 0$) for all $k \equiv j_0 \pmod 2$ and $|y_k| = 1$ (hence $x_k = z_k = 0$) for all $k \equiv j_0 + 1 \pmod 2$. This proves the first part of **Theorem 3**.

### Step 3: Exact Elimination of Staggered $Z$-$Y$ States for $p = 2, 4$ when $h \notin (\frac{\pi}{2})\mathbb{Z}$
For any single-site product state $\rho$, expanding $\tau_h^2(Z_0)$ and $\tau_h^{-2}(Z_0)$ directly gives the exact non-TI identities
$$\rho(\tau_h^2(Z_0)) = z_{-2} z_2 \big(s\, u_{-1} u_0 u_1 + c\, z_0\, v_{-1} v_1\big), \qquad \rho(\tau_h^{-2}(Z_0)) = y_{-1} y_1 (c z_0 - s x_0),$$
where $u_j := s y_j - c x_j$ and $v_j := c y_j + s x_j$. Evaluating on a staggered $Z$-$Y$ eigenstate ($z_{2k} = \sigma_{2k} \in \{\pm 1\}$, $y_{2k+1} = \eta_{2k+1} \in \{\pm 1\}$, all other components $0$) yields $u_{2k} = v_{2k} = 0$, $v_{2k+1} = c\,\eta_{2k+1}$, and therefore
$$\rho(\tau_h^2(Z_0)) = c^3\, \sigma_{-2} \sigma_0 \sigma_2 \eta_{-1} \eta_1, \qquad \rho(\tau_h^{-2}(Z_0)) = c\, \sigma_0 \eta_{-1} \eta_1.$$
- For $p = 2$: $\rho(\tau_h^2(Z_0)) = \rho(Z_0) = \sigma_0$ gives $|c|^3 = 1$, impossible for $h \notin (\frac{\pi}{2})\mathbb{Z}$ (where $|c| = |\cos(2h)| < 1$).
- For $p = 4$: $\rho(\tau_h^2(Z_0)) = \rho(\tau_h^{-2}(Z_0))$ gives $c (c^2 \sigma_{-2} \sigma_2 - 1) = 0$. Since $|c| < 1$, this forces $c = 0$, i.e. $h \in \frac{\pi}{4} + \frac{\pi}{2}\mathbb{Z}$. At $h = \pi/4$, $\tau_{\pi/4}^4(Z_0)$ is the single Pauli string $\pm Z_{-4} Y_{-3} X_{-2} I_{-1} X_0 I_1 X_2 Y_3 Z_4$, whose expectation in every staggered $Z$-$Y$ eigenstate is $0 \ne \sigma_0$ (since $x_{-2} = x_0 = x_2 = 0$). By symmetry ($\tau_{h + \pi} = \tau_h$, $\tau_{-h} = \operatorname{Ad}_{\Gamma_X} \circ \tau_h \circ \operatorname{Ad}_{\Gamma_X}$), the same holds for all $h \in \frac{\pi}{4} + \frac{\pi}{2}\mathbb{Z}$. $\square$
