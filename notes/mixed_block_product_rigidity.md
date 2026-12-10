# Complete Classification of All Mixed $b$-Site Block-Product $\tau_h^2$-Invariant States

This note generalizes Theorem 1 of `notes/block_product_and_mixed_scar_rigidity.md` from pure states to **arbitrary mixed, possibly non-translation-invariant** $b$-site block-product states on the infinite 1D spin-$1/2$ chain $\mathbb{Z}$, for **all** block sizes $b \ge 1$ and **all** $h \notin (\tfrac{\pi}{2})\mathbb{Z}$.

---

## Main Theorem

Recall the Floquet unitary $U_h = K D F$ of the self-dual kicked Ising model (`notes/dimer_scar_disproof.tex`), where
$$K = \bigotimes_{j \in \mathbb{Z}} k_j, \quad k = e^{-i\frac{\pi}{4}X}, \qquad D = \prod_{j \in \mathbb{Z}} D_{j,j+1}, \quad D_{j,j+1} = e^{-i\frac{\pi}{4}Z_j Z_{j+1}}, \qquad F = \bigotimes_{j \in \mathbb{Z}} F_j, \quad F_j = e^{-ih Z_j}.$$
Let $A_h := D^\dagger(|-\rangle \otimes F^\dagger|-\rangle)$ and $A_h^{\mathrm{refl}} := D^\dagger(F^\dagger|-\rangle \otimes |-\rangle)$ denote the two reflected pure 2-site dimer scar vectors on $[0, 1]$, and let $\psi_h = \bigotimes_{m \in \mathbb{Z}} |A_h\rangle\langle A_h|^{[2m, 2m+1]}$ and $\psi_h^{\mathrm{refl}} = \bigotimes_{m \in \mathbb{Z}} |A_h^{\mathrm{refl}}\rangle\langle A_h^{\mathrm{refl}}|^{[2m, 2m+1]}$ denote the two pure even-bond dimer scar states.

**Theorem 1 (Complete Mixed $b$-Site Block-Product Classification).**
*Let $h \notin (\tfrac{\pi}{2})\mathbb{Z}$ and let $b \ge 1$ be any integer. Let $\omega = \bigotimes_{m \in \mathbb{Z}} \rho_m^{[bm, bm+b-1]}$ be any (possibly mixed, possibly non-translation-invariant) $b$-site block-product state on the 1D chain $\mathbb{Z}$ satisfying $\omega \circ \tau_h^2 = \omega$. Then:*
1. *If $b$ is **odd**, then $\omega = \omega_\infty$ (the unique tracial state).*
2. *If $b$ is **even**, then $\omega \in \{\omega_\infty,\; \psi_h,\; \psi_h^{\mathrm{refl}}\}$.*

*In particular, **no** non-tracial mixed $b$-site block-product state (including convex dimer-product mixtures $\bigotimes_m (p|A_h\rangle\langle A_h| + (1-p)\frac{I}{4})$ for $0 < p < 1$, inhomogeneous scar/tracial block products, and domain walls between $A_h$ and $A_h^{\mathrm{refl}}$) is $\tau_h^2$-invariant.*

*(Remark: Any $1$-site product state is a special case of a $2$-site block-product state; since neither $\psi_h$ nor $\psi_h^{\mathrm{refl}}$ is a $1$-site product, $b = 1$ immediately reduces to $\omega = \omega_\infty$. Thus we assume $b \ge 2$ throughout the proof.)*

---

## Proof

### Step 1: Exact Cut Factorization of $U_h^2$ ($b \ge 2$)

Split the commuting Ising layer $D = D_{\mathrm{intra}} D_{\mathrm{cut}} = D_{\mathrm{cut}} D_{\mathrm{intra}}$, where
$$D_{\mathrm{cut}} := \prod_{m \in \mathbb{Z}} D_{mb-1, mb}, \qquad D_{\mathrm{intra}} := \prod_{j \not\equiv -1 \pmod b} D_{j, j+1}.$$
Because $b \ge 2$, the 2-site cut gates $D_{mb-1, mb}$ in $D_{\mathrm{cut}}$ are strictly disjoint, while $D_{\mathrm{intra}}$ acts strictly inside each $b$-site block $B_m = [mb, mb+b-1]$. Expanding $U_h^2 = (K D F)(K D F)$ yields the exact factorization
$$U_h^2 = (K D_{\mathrm{intra}})\,(D_{\mathrm{cut}} F K D_{\mathrm{cut}})\,(D_{\mathrm{intra}} F).$$
Define the intra-block-transformed block-product states
$$\eta := (D_{\mathrm{intra}} F)\,\omega\,(D_{\mathrm{intra}} F)^\dagger = \bigotimes_{m \in \mathbb{Z}} \eta_m, \qquad \widetilde{\omega} := (K D_{\mathrm{intra}})^\dagger\,\omega\,(K D_{\mathrm{intra}}) = \bigotimes_{m \in \mathbb{Z}} \widetilde{\rho}_m.$$
Then $\omega \circ \tau_h^2 = \omega$ is equivalent to
$$(D_{\mathrm{cut}} F K D_{\mathrm{cut}})\,\eta\,(D_{\mathrm{cut}} F K D_{\mathrm{cut}})^\dagger = \widetilde{\omega}. \tag{1}$$
Across each cut $(c-1 \mid c)$ ($c = mb$), the middle layer applies the isolated 2-site gate
$$W := D (Fk \otimes Fk) D = e^{-i\frac{\pi}{4}}(F \otimes F)\,\mathrm{SWAP}\,E\,(k \otimes k), \qquad E := e^{i\frac{\pi}{4} X \otimes X},$$
and on every interior site $j \notin \{mb-1, mb\}$ it applies the single-site unitary $F_j k_j$.

### Step 2: Swapped-Cut Mixed Multi-Qubit Disentangling Lemma

**Lemma 1.** *Let $\hat{\eta}_L$ be a density matrix on $\mathcal{H}_{L'} \otimes \mathbb{C}^2_{c-1}$ and $\hat{\eta}_R$ a density matrix on $\mathbb{C}^2_c \otimes \mathcal{H}_{R'}$. If $\mathrm{SWAP}_{c-1,c}\, E_{c-1,c} (\hat{\eta}_L \otimes \hat{\eta}_R) E_{c-1,c}^\dagger \mathrm{SWAP}_{c-1,c}$ is a product state across $(L' \cup \{c-1\} \mid \{c\} \cup R')$, then:*
1. *Both boundary qubits completely disentangle from their interiors: $\hat{\eta}_L = A_0 \otimes \hat{\sigma}_{c-1}$ and $\hat{\eta}_R = \hat{\sigma}_c \otimes B_0$.*
2. *The 2-qubit state $E(\hat{\sigma}_{c-1} \otimes \hat{\sigma}_c) E^\dagger$ is a product state, so one of the following holds:*
   - *(a) Both $\hat{\sigma}_{c-1}$ and $\hat{\sigma}_c$ have Bloch vectors strictly along the $X$-axis ($\hat{\sigma}_{c-1} = \frac{1}{2}(I + \alpha_x X)$, $\hat{\sigma}_c = \frac{1}{2}(I + \beta_x X)$);*
   - *(b) $\hat{\sigma}_{c-1} = |\pm\rangle\langle\pm|$ is a pure $X$-eigenstate (and $\hat{\sigma}_c$ is arbitrary);*
   - *(c) $\hat{\sigma}_c = |\pm\rangle\langle\pm|$ is a pure $X$-eigenstate (and $\hat{\sigma}_{c-1}$ is arbitrary).*
3. *In all three cases, $W = e^{-i\frac{\pi}{4}}(F\otimes F)\mathrm{SWAP}\,E\,(k\otimes k)$ maps $\sigma_{c-1} \otimes \sigma_c$ to $\tau_{c-1} \otimes \tau_c$ with exact Bloch-length swap $\|\vec{b}_{c-1}\| = \|\vec{a}_c\|$ and $\|\vec{b}_c\| = \|\vec{a}_{c-1}\|$.*

*Proof.* Write $\hat{\eta}_L = \frac{1}{2}(A_0 \otimes I + A_x \otimes X + A_y \otimes Y + A_z \otimes Z)$ with $\mathrm{tr}(A_0) = 1$, and set $\alpha_x := \mathrm{tr}(A_x)$, $\beta_x := \mathrm{tr}(X_c \hat{\eta}_R)$. The hypothesis states that $\rho' := E(\hat{\eta}_L \otimes \hat{\eta}_R)E^\dagger$ is a product across the swapped bipartition $(L' \cup \{c\} \mid \{c-1\} \cup R')$. For any observable $O_{L'}$ on $\mathcal{H}_{L'}$:
- Using $E^\dagger(O_{L'} \otimes X_{c-1})E = O_{L'} \otimes X_{c-1}$ (which separates across the swapped cut), factorization in $\rho'$ yields $\mathrm{tr}(O_{L'} A_x) = \mathrm{tr}(O_{L'} A_0)\,\alpha_x$, hence $A_x = \alpha_x A_0$.
- Using $E^\dagger((O_{L'} \otimes X_c) \otimes Y_{c-1}) E = O_{L'} \otimes Z_{c-1} \otimes I_c$ and $E^\dagger Y_{c-1} E = Z_{c-1} \otimes X_c$, factorization across $(L' \cup \{c\} \mid \{c-1\} \cup R')$ yields
  $$\mathrm{tr}(O_{L'} A_z) = \bigl(\mathrm{tr}(O_{L'} A_0)\,\beta_x\bigr)\bigl(\mathrm{tr}(A_z)\,\beta_x\bigr) = \beta_x^2 \mathrm{tr}(A_z)\,\mathrm{tr}(O_{L'} A_0),$$
  hence $A_z = (\beta_x^2 \mathrm{tr}(A_z)) A_0$.
- Symmetrically, using $E^\dagger((O_{L'} \otimes X_c) \otimes Z_{c-1}) E = -O_{L'} \otimes Y_{c-1} \otimes I_c$, we obtain $A_y = (\beta_x^2 \mathrm{tr}(A_y)) A_0$.

Thus $A_x, A_y, A_z$ are all scalar multiples of $A_0$, so $\hat{\eta}_L = A_0 \otimes \hat{\sigma}_{c-1}$, and by left-right symmetry $\hat{\eta}_R = \hat{\sigma}_c \otimes B_0$. Part 2 follows immediately from comparing $E(\hat{\sigma}_{c-1} \otimes \hat{\sigma}_c) E^\dagger$ with the product of its 1-qubit marginals (in the $\parallel/\perp$ decomposition with respect to $X$), and Part 3 follows because in each case (a)–(c), $E$ acts as a product of single-qubit unitaries on $\hat{\sigma}_{c-1} \otimes \hat{\sigma}_c$, followed by $\mathrm{SWAP}$ and $F \otimes F$. $\square$

### Step 3: Boundary Disentangling and Intra-Block Peeling

Applying Lemma 1 to equation (1) at both cuts $c = mb$ and $c' = (m+1)b$ of every block $B_m = [mb, mb+b-1]$ gives
$$\eta_m = \sigma_{mb} \otimes \eta_m^{\mathrm{int}} \otimes \sigma_{mb+b-1}, \qquad \widetilde{\rho}_m = \tau_{mb} \otimes \widetilde{\rho}_m^{\mathrm{int}} \otimes \tau_{mb+b-1}$$
(with empty interior for $b = 2$), satisfying:
- **Cut relation:** $W(\sigma_{mb-1} \otimes \sigma_{mb}) W^\dagger = \tau_{mb-1} \otimes \tau_{mb}$,
- **Interior relation:** $\widetilde{\rho}_m^{\mathrm{int}} = (Fk)^{\otimes(b-2)} \eta_m^{\mathrm{int}} (Fk)^{\dagger\otimes(b-2)}$,
- **Intra-block consistency:** $W_{\mathrm{intra}} \widetilde{\rho}_m W_{\mathrm{intra}}^\dagger = \eta_m$, where $W_{\mathrm{intra}} := D_{\mathrm{intra}} (FK)_{B_m} D_{\mathrm{intra}}$.

Fix block $B_m = [0, b-1]$ (shifting indices by $mb$). Factor $D_{\mathrm{intra}} = D_{0,1} D_{[1,b-1]}$ where $D_{[1,b-1]}$ acts only on $[1, b-1]$. Peeling $D_{[1,b-1]}$ from the left and right of $W_{\mathrm{intra}} \widetilde{\rho}_m W_{\mathrm{intra}}^\dagger = \eta_m$ gives
$$W_{0,1}\bigl(\tau_0 \otimes \Phi_1\bigr) W_{0,1}^\dagger = \sigma_0 \otimes \Psi_1, \tag{2}$$
where $\Phi_1 := D_{[1,b-1]}(\widetilde{\rho}_m^{\mathrm{int}} \otimes \tau_{b-1}) D_{[1,b-1]}^\dagger$ and $\Psi_1 := (Fk)_{[2,b-1]}^\dagger D_{[1,b-1]}^\dagger (\eta_m^{\mathrm{int}} \otimes \sigma_{b-1}) D_{[1,b-1]} (Fk)_{[2,b-1]}$.
Applying Lemma 1 to (2) across $(0 \mid [1, b-1])$ disentangles site $1$ from $[2, b-1]$ in both $\Phi_1$ and $\Psi_1$:
$$\Phi_1 = \gamma_1 \otimes \Phi_2, \qquad \Psi_1 = \delta_1 \otimes \Phi_2, \qquad W_{0,1}(\tau_0 \otimes \gamma_1) W_{0,1}^\dagger = \sigma_0 \otimes \delta_1. \tag{3}$$

### Step 4: Boundary Dichotomy (Maximally Mixed vs. Pure Dimer Orientation)

Compare the two coupled 2-qubit equations at site $0$:
$$W(\sigma_{-1} \otimes \sigma_0) W^\dagger = \tau_{-1} \otimes \tau_0, \qquad W(\tau_0 \otimes \gamma_1) W^\dagger = \sigma_0 \otimes \delta_1. \tag{4}$$
Recall that $k(c X + s Y)k^\dagger = c X + s Z$ ($c = \cos 2h$, $s = \sin 2h \neq 0$), so for any $\alpha \neq 0$ the rotated Bloch vector $\alpha(c, s, 0)$ is **never** sent onto the $X$-axis by $k$.
- Suppose $\|\sigma_0\| < 1$ and $\|\tau_0\| < 1$. In the first equation of (4), Case (c) is ruled out (since $\sigma_0$ is mixed) and Case (b) is ruled out (since $\|\tau_0\| = \|\sigma_{-1}\| < 1$), so Case (a) holds and $\tau_0 = \frac{1}{2}(I + \alpha(c X + s Y))$ with $|\alpha| = \|\tau_0\|$. In the second equation of (4), Case (b) is ruled out ($\tau_0$ is mixed) and Case (c) is ruled out ($\|\sigma_0\| = \|\gamma_1\| < 1$), so Case (a) holds and $k\tau_0 k^\dagger$ must lie on the $X$-axis. Since $s \neq 0$, this forces $\alpha = 0$, i.e., $\tau_0 = I/2$. Symmetrically, Case (a) on the second equation gives $\sigma_0 = \frac{1}{2}(I + \beta(c X + s Y))$, and Case (a) on the first equation forces $\beta = 0$, i.e., $\sigma_0 = I/2$. By Bloch-length swap, $\sigma_{-1} = \tau_{-1} = \gamma_1 = \delta_1 = I/2$ as well.
- Suppose $\|\tau_0\| = 1$ and $\|\sigma_0\| < 1$. In the first equation of (4), Case (c) is impossible, so $\tau_0 = \frac{1}{2}(I \pm (c X + s Y))$, whose $k$-image $\pm(c, 0, s)$ is off the $X$-axis. Thus neither Case (a) nor Case (b) can hold in the second equation of (4), forcing Case (c), which makes $\gamma_1$ pure and hence $\|\sigma_0\| = \|\gamma_1\| = 1$, a contradiction. Symmetrically, $\|\sigma_0\| = 1$ and $\|\tau_0\| < 1$ is impossible.

Hence at every block boundary $c = mb$, **either**:
- **Case I (Maximally mixed boundary):** $\sigma_{mb-1} = \tau_{mb-1} = \sigma_{mb} = \tau_{mb} = I/2$, or
- **Case II (Pure boundary):** $\sigma_{mb-1}, \tau_{mb-1}, \sigma_{mb}, \tau_{mb}$ (and $\gamma_1, \delta_1$) are all pure.

### Step 5: Propagation Across Blocks and Complete Classification

- **In Case I:** We have $\sigma_0 = \tau_0 = \gamma_1 = \delta_1 = I/2$. From $\Phi_1 = D_{[1,b-1]}(\widetilde{\rho}_m^{\mathrm{int}} \otimes \tau_{b-1}) D_{[1,b-1]}^\dagger = \frac{I}{2}_1 \otimes \Phi_2$, the gate $D_{1,2} = e^{-i\frac{\pi}{4}Z_1 Z_2}$ commutes with $\frac{I}{2}_1 \otimes \Phi_2$, so $D_{[2,b-1]}(\widetilde{\rho}_m^{\mathrm{int}} \otimes \tau_{b-1}) D_{[2,b-1]}^\dagger = \frac{I}{2}_1 \otimes \Phi_2$. Thus site $1$ is already maximally mixed $\frac{I}{2}$ in $\widetilde{\rho}_m^{\mathrm{int}}$ and $\eta_m^{\mathrm{int}}$. Repeating this peeling step across sites $2, \dots, b-1$ forces $\rho_m = I/2^b$ and $\sigma_{b-1} = \tau_{b-1} = I/2$, which forces Case I at the next cut $(b-1 \mid b)$ and by induction across all $m \in \mathbb{Z}$, giving $\omega = \omega_\infty$.

- **In Case II:** Unwinding $\eta_m = D_{\mathrm{intra}} F \rho_m F^\dagger D_{\mathrm{intra}}^\dagger$ using $D_{[1,b-1]}^\dagger(\eta_m^{\mathrm{int}} \otimes \sigma_{b-1}) D_{[1,b-1]} = (Fk)_{[2,b-1]} (\delta_1 \otimes \Phi_2)(Fk)_{[2,b-1]}^\dagger$ gives
  $$\rho_m = \Bigl((F_0^\dagger \otimes F_1^\dagger) D_{0,1}^\dagger (\sigma_0 \otimes \delta_1) D_{0,1} (F_0 \otimes F_1)\Bigr) \otimes \Bigl(F_{[2,b-1]}^\dagger (Fk)_{[2,b-1]} \Phi_2 (Fk)_{[2,b-1]}^\dagger F_{[2,b-1]}\Bigr).$$
  Thus the first two sites $[0, 1]$ of block $B_m$ **completely disentangle** from $[2, b-1]$ as a **pure** 2-site state $\rho_m^{[0,1]}$, creating a new product cut at $(1 \mid 2)$!
  - Repeating this 2-site peeling $k = \lfloor b/2 \rfloor$ times:
    - If $b = 2k + 1$ is **odd**, we are left with a single pure qubit at site $2k$, so every block $\rho_m$ is pure, reducing to Theorem 1 of `notes/block_product_and_mixed_scar_rigidity.md` (no pure odd-block $U_h^2$-scar exists for $h \notin (\tfrac{\pi}{2})\mathbb{Z}$).
    - If $b = 2k$ is **even**, every block $\rho_m$ factorizes into $k$ pure 2-site dimers on $[2r, 2r+1]$ with pure boundary states $(\sigma_{2r}, \sigma_{2r+1})$ and $(\tau_{2r}, \tau_{2r+1})$ satisfying $W(\sigma_{2r-1} \otimes \sigma_{2r})W^\dagger = \tau_{2r-1} \otimes \tau_{2r}$ and $W(\tau_{2r} \otimes \tau_{2r+1})W^\dagger = \sigma_{2r} \otimes \sigma_{2r+1}$.
  - Direct evaluation of $W$ on pure $X$-eigenstates $|s\rangle$ ($s \in \{+, -\}$) shows that on each dimer $[2r, 2r+1]$ only the two reflected orientations $A_h$ (having $\sigma_{2r} = \tau_{2r} = F|-\rangle$, $\sigma_{2r+1} = \tau_{2r+1} = |-\rangle$) and $A_h^{\mathrm{refl}}$ (having $\sigma_{2r} = \tau_{2r} = |-\rangle$, $\sigma_{2r+1} = \tau_{2r+1} = F|-\rangle$) solve the intra-dimer fixed-point equations.
  - Across the cut $(2r-1 \mid 2r)$ between consecutive dimers:
    - $(A_h \mid A_h)$: $W(|-\rangle \otimes F|-\rangle) \propto |-\rangle \otimes F|-\rangle$ (exact match).
    - $(A_h^{\mathrm{refl}} \mid A_h^{\mathrm{refl}})$: $W(F|-\rangle \otimes |-\rangle) \propto F|-\rangle \otimes |-\rangle$ (exact match).
    - $(A_h \mid A_h^{\mathrm{refl}})$: $W(|-\rangle \otimes |-\rangle) \propto F|-\rangle \otimes F|-\rangle \neq |-\rangle \otimes |-\rangle$ for $\sin 2h \neq 0$ (fails).
    - $(A_h^{\mathrm{refl}} \mid A_h)$: $W(F|-\rangle \otimes F|-\rangle)$ is entangled for $\sin 2h \neq 0$ (fails).
  - Hence the orientation is rigidly locked across all $r \in \mathbb{Z}$, forcing either $\omega = \psi_h$ or $\omega = \psi_h^{\mathrm{refl}}$. $\square$

---

## Verification

All steps are independently verified by `code/verify_mixed_block_product_rigidity.py`.
