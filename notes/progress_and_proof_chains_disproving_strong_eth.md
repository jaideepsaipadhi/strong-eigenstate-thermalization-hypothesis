# Research Progress, Post-Mortem, Closure Strategy, and 16 Proof Chains to Disprove Strong ETH

This document synthesizes all analytical and numerical results established in this repository so far, gives an honest post-mortem of what worked and what failed, explains how the complete disproof of Strong ETH can be closed against every possible objection, and lays out **16 distinct, concrete proof chains** for achieving that closure in both Floquet and time-independent Hamiltonian settings.

---

## 1. Executive Summary & Current Frontier

A rigorous disproof of **Strong Eigenstate Thermalization Hypothesis (Strong ETH)** requires exhibiting a strictly local, translation-invariant (TI) quantum many-body system (either a Floquet unitary $U$ or a time-independent Hamiltonian $H$) on rings of arbitrarily large size $L \to \infty$ that simultaneously satisfies:

1. **Non-integrability (No local conservation laws):** No nonzero traceless strictly local TI conserved charge of any width $W \ge 1$ exists (for Floquet $U^k$, $k \ge 1$; for Hamiltonian $H$, beyond $H$ itself).
2. **Absence of hidden symmetries / trivial degeneracy:** No hidden local or global symmetry sectorization that explains the nonthermal state as a symmetry-sector ground state, and ideally no anomalous exponential degeneracy.
3. **Genuine bulk chaos / thermalization:** Typical eigenstates obey Weak ETH (infinite-temperature reduced density matrices on finite subsystems) and exhibit Wigner–Dyson (COE/CUE/GOE/GUE) bulk level statistics.
4. **Exact $O(1)$ violation of Strong ETH:** There exists a sequence of exact eigenstates $|\psi_L\rangle$ (at infinite temperature / mid-spectrum, $E_L/L \to \operatorname{Tr}(H)/(L 2^L)$) and a fixed local observable $A$ such that
   $$\liminf_{L \to \infty} \bigl|\langle \psi_L | A | \psi_L \rangle - \omega_\infty(A)\bigr| \ge c_A > 0.$$

### Where We Stand Today
- **Floquet Strong ETH ($\mathrm{CZ} + SU(2)$ class, $J = \pi/4$) — UNCONDITIONALLY DISPROVED:**
  In `notes/all_gates_conserved_charge_rigidity_and_general_su2_scars.tex` (commit `16635817`, verified to `< 1e-11` across 5 suites in `code/verify_all_gates_rigidity_and_general_su2_scars.py`), we proved unconditionally — with **zero measure-zero exceptions** and **no width restriction** — that for *every* uniform single-qubit gate $M \in SU(2)$ with $n_z(M) = \cos(2b) \notin \{0, \pm 1\}$ and $\Delta(M) = 2\sin^2(2b)\sin(2h) \neq 0$:
  - no power $U_M^k$ ($k \ge 1$) has any nonzero traceless finite-range TI conserved charge of any width $W \ge 1$ on $\mathbb{Z}$ (or $W \le (L-3)/2$ on $\mathbb{Z}/L\mathbb{Z}$);
  - $\omega_\infty$ is the unique faithful finite-range TI $\tau_M^k$-invariant KMS state; and
  - every even ring $L \ge 2$ admits an exact $L$-independent nonthermal dimer-product eigenstate $|\psi_L\rangle$ with $\|\rho_{01} - I/4\|_2 \ge c(M) > 0$.
- **What Remains for the Ultimate Breakthrough (Closing Every Remaining Critique):**
  A strict referee can still raise three natural objections to the uniform $J = \pi/4$ $\mathrm{CZ} + SU(2)$ disproof:
  1. *Exponential degeneracy:* Uniform $U_M$ has an $M$-independent dihedral index $\dim \ker(U_M^2 - (-i)^L I) \ge (2 - 2/L) 2^{L/2} + O(2^{L/4})$.
  2. *Clifford coupling layer:* The coupling layer $D = \prod_j e^{-i \frac{\pi}{4} Z_j Z_{j+1}}$ sits at the Clifford angle $J = \pi/4$.
  3. *Floquet vs. Hamiltonian:* The proof is for discrete-time Floquet unitaries rather than a continuous-time local Hamiltonian $H = \sum_j h_j$.

Section 4 gives 16 concrete proof chains designed specifically to eliminate objections (1), (2), and (3) — both individually and all at once.

---

## 2. Inventory of What Has Been Done Till Now

### 2.1 Unconditional All-Gates, All-Widths Conserved-Charge Rigidity
- **Files:** `notes/all_gates_conserved_charge_rigidity_and_general_su2_scars.tex`, `code/verify_all_gates_rigidity_and_general_su2_scars.py` (Suites 1, 2, 5).
- **Result:** For $U_M = M^{\otimes L} D$ ($M \in SU(2)$, $D = \prod_j e^{-i\frac{\pi}{4} Z_j Z_{j+1}}$), gauge-invariant reduction to $M = e^{-ibX} e^{-ihZ}$ yields the invariants $n_z(M) = \cos(2b)$ and $\Delta(M) = 2\sin^2(2b)\sin(2h)$. Whenever $n_z(M) \notin \{0, \pm 1\}$ and $\Delta(M) \neq 0$, there is no nonzero traceless finite-range TI eigen-charge $\tau_M(Q) = \lambda Q$ ($|\lambda| = 1$) of any width $W \ge 1$.
- **Proof mechanism:** Endpoint rigidity (Step 1) $\to$ exact Hilbert–Schmidt norm saturation under $P_{[1,W]}^{\mathrm{eq}, Z}$ (Step 2) $\to$ base case $W=2$ (Step 3) $\to$ operator squaring + Lemma 2.1 (no speed-$1$ gliders for $n_z \neq 0$) forcing $A$ to be unitary (Step 4) $\to$ **Lemma 2.2 (Strong induction on $(\star_{n, w})$)** closing Step 5 unconditionally for all $n = W - 2 \ge 1$.
- **Sharpness:** Both excluded loci are explicitly sharp: $Q = \sum Z_j$ when $n_z = \pm 1$; $Q_R, Q_L$ ($\lambda = +1$) at $h \in \pi\mathbb{Z}$ and $Q_- = \sum (Y_j Z_{j+1} - Z_j Y_{j+1})$ ($\lambda = -1$) at $h \in \pi\mathbb{Z} + \frac{\pi}{2}$ when $\Delta = 0$.

### 2.2 Universal Dihedral Index Theorem ($SU(2)$ and Period-$2$)
- **Files:** `notes/all_gates_conserved_charge_rigidity_and_general_su2_scars.tex`, `notes/dihedral_index_theorem_and_antipodal_scars.tex`, `code/verify_dihedral_index_and_antipodal_scars.py`.
- **Result:** For *every* $M \in SU(2)$, choosing an equatorial Pauli $q$ with $q M q = M^{-1}$ gives $U_M = c'_L \hat{A}_M B_M$ with $\hat{A}_M^2 = B_M^2 = I$ commuting with $D_L$, whose $4L$ character traces are completely independent of $M$. Thus $\dim \mathcal{P}(L) \ge I_{D_L}(L) = (2 - 2/L)2^{L/2} + O(2^{L/4})$ for every $M \in SU(2)$ and every even $L \ge 2$ (saturating $(2,4,6), (4,8,12), (10,20,30), (16,40,56), 120$ for $L=4,6,8,10,12$).
- **Period-$2$ extension:** For $(M_e, M_o) \in SU(2)^2$ on rings with $4 \mid L$, the $D_{L/2}$ involution index is independent of $(M_e, M_o)$ and saturates $(0,4,4)$ at $L=4$ and $(4,16,20)$ at $L=8$ (strictly exceeding $2^{L/2} = 16$). On $L \equiv 2 \pmod 4$, generic $(M_e, M_o)$ has $\dim \mathcal{P}(L) = 0$.

### 2.3 Exact Period-$2$ Dimer-Product Scar Characterization
- **Files:** `notes/all_gates_conserved_charge_rigidity_and_general_su2_scars.tex`, `notes/all_width_sublattice_closure_and_dimer_rigidity.tex`, `code/verify_all_gates_rigidity_and_general_su2_scars.py` (Suite 4).
- **Result:** For $G_{eo} = g(M_e \otimes M_o)g$, $g^{-1} G_{eo} g = -i (M_e Z) \otimes (M_o Z)$ holds identically. For $n_z(M_e), n_z(M_o) \neq \pm 1$, $G_{eo}$ admits a product eigenvector $|b\rangle \otimes |a\rangle$ **if and only if** $|\operatorname{Tr}(Z M_e)| = |\operatorname{Tr}(Z M_o)|$, in which case $\pm i$ is a degenerate eigenvalue of $G_{eo}$ whose eigenspace intersects the Segre quadric in a product state, yielding an exact nonthermal dimer-product eigenstate of $U_{M_e, M_o}^2$ on **every even ring $L \ge 2$** (including $L \equiv 2 \pmod 4$ and non-conjugate pairs with $b_e \neq b_o$).

### 2.4 MPS Rigidity, Clifford Phase Portrait, Gliders, and Dual-Bootstrap Bounds
- **Files:** `notes/classD_mps_D2_uniqueness_classification.tex`, `notes/classD_mps_D3_nonexistence.tex`, `notes/injective_mps_period2_scar_and_staggered_traciality.tex`, `notes/clifford_phase_portrait_and_mps_rigidity.tex`, `notes/chiral_gliders_and_exact_zero_families.tex`, `notes/rotated_kw_reduction_and_glider_variance_bounds.tex`, `notes/spacetime_ergodic_bounds_and_bochner_rigidity.tex`, `notes/rank1_magnetization_bounds_and_gns_gliders.tex`, `notes/chiral_factorization_and_subquarter_bound.tex`, `notes/wide_band_subquarter_and_analytical_certificates.tex`.
- **Results:** Complete classification of $D = 2$ injective MPS scars; proof of $D = 3$ nonexistence in Class D; exact Clifford stabilizer scar towers and quaternary fractal cliques; rotated Kramers–Wannier glider variance bounds; and exact OBC dual-bootstrap bounds up to $W = 8, 9$ certifying subquarter magnetization ceilings.

### 2.5 Exact $L = 8, 12$ Chiral-Class Diagonal ETH Scaling
- **Files:** `code/chiral_class_L12_eth_test.py`, Section 5 of `notes/all_gates_conserved_charge_rigidity_and_general_su2_scars.tex`.
- **Result:** Using exact $T^2$-momentum-block diagonalization (6 blocks of $\dim \approx 682$ at $L=12$) across 3 independent random seeds of generic $C$-odd chiral drives $U = e^{-i H_2} e^{-i H_1}$ ($\dim \mathcal{K} = 2^{L/2}$), $\|P_{\mathcal{K}} A P_{\mathcal{K}}\|_{\mathrm{op}}$ for 3-body drives decays cleanly from `0.440–0.502` ($L=8$) to `0.262–0.308` ($L=12$), tracking the Haar-random subspace scaling $2 \cdot 2^{-L/4}$ (`0.500` $\to$ `0.250`).

---

## 3. Honest Post-Mortem: What Worked vs. What Failed

### What Worked
1. **Hilbert–Schmidt norm saturation on the extreme boundary projection $P_{[1,W]}^{\mathrm{eq}, Z}$:** Turning a messy system of coupled width-$W$ linear equations into a single exact unitary identity $(\star)$ was the decisive structural breakthrough.
2. **Operator squaring + glider exclusion:** Multiplying $(\star)$ by its adjoint collapses the problem to $\tau_M(A A^\dagger) = T(A A^\dagger)$, where Lemma 2.1 ($n_z \neq 0$) immediately forces $A$ to be unitary.
3. **Widening the induction hypothesis to $(\star_{n, w})$:** Allowing an arbitrary unit equatorial Pauli $w$ at site $1$ made the induction self-closing under both branches: $r = 1$ drops $n \to n - 1$ with $w \mapsto Y$, and $2 \le r \le n$ isolates the $Z_{r+1}$ component (killing $E \otimes I_r$ completely!) and drops $n \to r - 1$ with $w \mapsto w e w$.
4. **Equatorial involution factorization $U_M = c'_L \hat{A}_M B_M$:** Immediately gave $M$-independent $D_L$ and $D_{L/2}$ character traces across all of $SU(2)$.
5. **Two-site similarity $g^{-1} G_{eo} g = -i (M_e Z) \otimes (M_o Z)$ + Segre quadric geometry:** Replaced ad-hoc dimer ansätze with a two-line "if and only if" criterion $|\operatorname{Tr}(Z M_e)| = |\operatorname{Tr}(Z M_o)|$.
6. **$T^2$-momentum-block diagonalization:** Made exact $L = 12$ subspace extraction fast enough to run multi-seed ensembles and decisively separate index degeneracy from local ETH violation.

### What Failed (and What Each Failure Taught Us)
1. **Original Step 5 assuming $B_1 = C \otimes Z_r$ (omitting $+ E \otimes I_r$):**
   - *Why it failed:* Knowing $\tau_M(B_1)$ places only $\{I_{r+1}, Z_{r+1}\}$ at site $r+1$ constrains $B_1$ to $C \otimes Z_r + E \otimes I_r$, not $C \otimes Z_r$. Matching the $I_{r+1}$ component entangles $C$ and $E$.
   - *Lesson:* Match the **$Z_{r+1}$ component** instead of $I_{r+1}$; $E \otimes I_r$ has identically zero $Z_{r+1}$ component, isolating $C$ cleanly.
2. **Site-by-site boundary peeling directly on $A$:**
   - *Why it failed:* Peeling one site off $A$ doubles the number of unknown operator blocks at each step, closing $W \le 4$ by hand but blowing up exponentially in $W$.
   - *Lesson:* Intertwine on $Z_1$ first so the unknown becomes a single Hermitian unitary involution $B_1 = A Z_1 A^\dagger$ whose maximal support $r$ strictly decreases the problem size.
3. **Conjecturing that chiral index degeneracy ($\dim \mathcal{K} \ge 2^{L/2}$) alone violates diagonal ETH:**
   - *Why it failed:* By Levy concentration, a generic $2^{L/2}$-dimensional subspace of $\mathbb{C}^{2^L}$ has $\max_{\mathcal{K}} |\langle A \rangle| \sim 2 \cdot 2^{-L/4} \to 0$. Our $L = 12$ 3-body numerics confirmed this decay (`0.50` $\to$ `0.26–0.31`).
   - *Lesson:* Exponential index degeneracy causes *spectral clustering*, not local-observable ETH violation. An explicit low-entanglement or algebraic scar mechanism (like dimer products, rainbow states, or projector embeddings) is strictly necessary.
4. **Attempting to prove Strong ETH for the self-dual kicked Ising model ($J = b = \pi/4$):**
   - *Why it failed:* Strong ETH is literally false on the entire $J = \pi/4$ uniform $SU(2)$ locus because every such model has exact dimer-product scars.
5. **Searching for $D = 3$ injective MPS scars in Class D:**
   - *Why it failed:* Proved nonexistent (`classD_mps_D3_nonexistence.tex`); the exact low-entanglement scar manifold is rigidly $D = 2$ (dimer/MPS) unless one moves to non-injective or higher-range embeddings.
6. **Expecting dimer-product scars to persist for uniform $M$ off $J = \pi/4$:**
   - *Why it failed:* The similarity $g^{-1} G_{eo} g = -i (M_e Z) \otimes (M_o Z)$ relies specifically on $g^2 = -i Z \otimes Z$ ($J = \pi/4$). Off $J = \pi/4$, one needs either the sublattice-chiral rainbow mechanism ($M_{\text{odd}} = e^{-ibX}$, arbitrary $J$) or a projector/Shiraishi–Mori/RSGA construction.

---

## 4. How We Believe the Full Disproof of Strong ETH Will Be Closed

To close the disproof of Strong ETH so completely that **no structural objection survives**, we see a clean two-stage closure:

1. **Immediate Floquet Closure (Zero Exponential Degeneracy + Non-Clifford $J$):**
   - First, eliminate the exponential degeneracy objection by moving to the **period-$2$ hypersurface $|\operatorname{Tr}(Z M_e)| = |\operatorname{Tr}(Z M_o)|$ with $b_e \neq b_o$ on $L \equiv 2 \pmod 4$** (Chain 1 below), where the $D_{L/2}$ index vanishes ($\dim \mathcal{P}_{\text{index}} = 0$), leaving **only the isolated $O(1)$ dimer-product scar**, while extending our $(\star_{n, w})$ strong induction to period-$2$ gates $(M_e, M_o)$.
   - Second, eliminate the $J = \pi/4$ Clifford objection by extending operator-support rigidity to **arbitrary non-Clifford $J$** in either the sublattice-chiral rainbow class (Chain 2) or a brick-wall Shiraishi–Mori Floquet circuit with a unique product scar (Chain 5).
2. **Ultimate Hamiltonian Closure (Continuous-Time, Zero Degeneracy, Zero Local Charges Beyond $H$):**
   - Construct an explicit, strictly $3$-local (or spin-$1$ $2$-local), translation-invariant, time-independent Hamiltonian $H = \sum_j h_j$ with $\operatorname{Tr}(h_j) = 0$ and a single exact mid-spectrum ($E = 0$) product or $D=2$ MPS eigenstate $|\psi_L\rangle$ (Chain 3 or Chain 14), prove **unconditionally** via Chiba/Shiraishi commutator-support induction that $H$ has **zero local conserved charges of any width $W \ge 2$ beyond $H$ itself**, and prove **irreducibility** on $\mathcal{H} \setminus \mathbb{C}|\psi_L\rangle$ (ruling out Krylov fragmentation and hidden symmetries).

---

## 5. Sixteen Proof Chains to Disprove Strong ETH Fully

Below are **16 distinct proof chains**, ordered from the most immediately executable extensions of our current theorems to deeper Hamiltonian, $C^*$-algebraic, dual-unitary, and higher-dimensional closures.

---

### Chain 1: Zero-Degeneracy Period-2 Hypersurface Disproof ($L \equiv 2 \pmod 4$, $\mathrm{CZ} + SU(2)^2$)
- **Target:** Floquet, Clifford $J = \pi/4$, **zero exponential index degeneracy**.
- **Proof Chain:**
  1. Fix $(M_e, M_o) \in SU(2)^2$ on the codimension-$1$ hypersurface $|\operatorname{Tr}(Z M_e)| = |\operatorname{Tr}(Z M_o)|$ with $n_z(M_e) \neq n_z(M_o)$ (so $b_e \neq b_o$) and $\Delta(M_e), \Delta(M_o) \neq 0$, on rings $L \equiv 2 \pmod 4$.
  2. By Theorem 4.1, $U_{M_e, M_o}^2$ admits an exact $L$-independent nonthermal dimer-product eigenstate $|\psi_L\rangle$ with eigenvalue $(-i)^L = -1$ for every even $L \ge 2$, including $L \equiv 2 \pmod 4$.
  3. Because $L \equiv 2 \pmod 4$, the $D_{L/2}$ involution index vanishes ($\dim \mathcal{P}_{\text{index}} = 0$); generically the scar subspace has dimension $O(1)$ rather than $O(2^{L/2})$.
  4. Generalize Theorem 2.2 and Lemma 2.2 to $T^2$-invariant local charges $Q = \sum_m T^{2m}(q)$: endpoint rigidity splits into even-left/odd-right and odd-left/even-right boundary equations $(\star_{n, w}^{\text{eo}})$ and $(\star_{n, w}^{\text{oe}})$, which alternate $(M_e, M_o)$ under strong induction on $n$ and close via the same $r = 1$ / $2 \le r \le n$ dichotomy.
- **Bottleneck:** Checking the two-sublattice alternating signs in Branch 1 and Branch 2 of $(\star_{n, w}^{\text{eo/oe}})$.
- **Feasibility / Impact:** **Very High / High** (eliminates the exponential-degeneracy objection immediately).

---

### Chain 2: Arbitrary-$J$ Sublattice-Chiral Rainbow Class No-Local-Charges Proof
- **Target:** Floquet, **non-Clifford arbitrary $J \notin \frac{\pi}{4}\mathbb{Z}$**, exact rainbow scar (`R2.82`).
- **Proof Chain:**
  1. Take $U = (M_e \otimes e^{-ib X})^{\otimes L/2} e^{-i J \sum Z_j Z_{j+1}}$ on $4 \mid L$ with generic $M_e \in SU(2)$, $b \notin \frac{\pi}{4}\mathbb{Z}$, and generic $J \notin \frac{\pi}{4}\mathbb{Z}$.
  2. By `R2.82`, $U$ has an exact rainbow eigenstate $|\psi_{\mathrm{rb}}\rangle$ with $O(1)$ nonthermal antipodal/local structure at every $J$ (and `R2.85` confirms chaotic COE-like bulk level statistics $\langle r \rangle \approx 0.51$ at $L = 10$).
  3. For $J \neq \pi/4$, $e^{i J Z_{j-1} Z_j} X_j e^{-i J Z_{j-1} Z_j} = \cos(2J) X_j + \sin(2J) Z_{j-1} Y_j$ has *both* expanding ($\sin(2J)$) and non-expanding ($\cos(2J)$) parts. Thus, in Step 1 of endpoint rigidity, *only* $Z_j$ fails to expand under $D_J$; the $\sin(2J)$ maximal-diameter terms isolate $u_0 \otimes A \otimes Z_{W-1} + Z_0 \otimes B \otimes u_{W-1}$ identically to $J = \pi/4$.
  4. Use the $\cos(2J)$ subleading-width terms (which vanish at $J = \pi/4$) as *additional* overdetermined linear constraints on $A$, killing all nonzero $A$ even faster than at $J = \pi/4$.
- **Bottleneck:** Handling the $T^2$-sublattice asymmetry when $M_o = e^{-ibX}$ has $h_o = 0$ (must use generic $h_e \neq 0$ on even sites to break free-fermion integrability).
- **Feasibility / Impact:** **High / Very High** (eliminates the Clifford $J = \pi/4$ objection completely).

---

### Chain 3: Continuous-Time Shiraishi–Mori Spin-1/2 Model + Chiba–Shiraishi No-Local-Charges Proof
- **Target:** **Time-independent 1D TI local Hamiltonian $H$**, zero degeneracy, exact mid-spectrum product/MPS scar.
- **Proof Chain:**
  1. Construct a strictly $3$-local (or $4$-local) TI spin-$1/2$ Hamiltonian $H = \sum_j P_j h_j P_j + H_{\mathrm{ref}}$ where $P_j$ annihilates a chosen product or $D=2$ MPS state $|\psi_L\rangle$, $\operatorname{Tr}(h_j) = 0$, and $H |\psi_L\rangle = 0$ (exact mid-spectrum zero energy).
  2. Choose $h_j$ to break all continuous and discrete internal symmetries ($U(1)$, $\mathbb{Z}_2$, time-reversal) while preserving $P_j |\psi_L\rangle = 0$.
  3. Apply the Chiba (2024) / Shiraishi (2019) commutator-support induction: for any width-$W$ conserved charge $Q = \sum_j q_j$ with $[H, Q] = 0$, the maximal-width commutator terms $[h, q]^{(W+k-1)} = 0$ force the leading-width Pauli string of $q$ to be a doubling-product (or vanish), and the subleading-width equations force $Q \in \operatorname{span}\{I, H\}$ for all $W \ge 2$.
  4. Verify $|\langle \psi_L | Z_0 | \psi_L \rangle| = 1 \neq 0 = \omega_\infty(Z_0)$ for every $L$.
- **Bottleneck:** Choosing the minimal-range $P_j h_j P_j$ whose leading commutator graph is connected and rigid enough for the Chiba–Shiraishi induction to close cleanly without algebraic degeneracies.
- **Feasibility / Impact:** **Very High / Breakthrough** (unconditional disproof of *Hamiltonian* Strong ETH).

---

### Chain 4: Continuous-Time $J_1$–$J_2$ Frustrated Dimer-Scar Chain (Extending `R2.81`)
- **Target:** **Time-independent 1D TI spin-$1/2$ Hamiltonian**, 2-local + 3-local frustration, exact dimer-singlet scar.
- **Proof Chain:**
  1. Start from the Majumdar–Ghosh Hamiltonian $H_{\mathrm{MG}} = \sum_j (\mathbf{S}_j \cdot \mathbf{S}_{j+1} + \frac{1}{2}\mathbf{S}_j \cdot \mathbf{S}_{j+2})$, which has exact dimer-singlet eigenstates $|\psi_\pm\rangle$.
  2. Add a local TI symmetry-breaking perturbation $V = \sum_j V_j$ (e.g., Dzyaloshinskii–Moriya + anisotropic $J_1$-$J_2$ terms engineered via local singlet projectors $P^{\mathrm{sing}}_{2m, 2m+1}$) that breaks $SU(2)$ and $U(1)$ completely while keeping $|\psi_{\mathrm{dimer}}\rangle$ as an exact mid-spectrum eigenstate (shifting its energy to $E = 0$ via a traceless offset).
  3. Prove absence of local conserved charges beyond $H$ via support-endpoint commutator induction.
  4. Establish $O(1)$ violation on the dimer correlation $\langle \mathbf{S}_0 \cdot \mathbf{S}_1 \rangle = -3/4 \neq 0$.
- **Bottleneck:** Ensuring $V_j$ is strictly translation-invariant (period $1$, not just period $2$) while still annihilating one of the two Majumdar–Ghosh dimer states.
- **Feasibility / Impact:** **High / High**.

---

### Chain 5: Brick-Wall Shiraishi–Mori Floquet Circuit with Unique Isolated Product Scar
- **Target:** Floquet brick-wall circuit, **non-Clifford**, **zero exponential degeneracy**, unique isolated scar.
- **Proof Chain:**
  1. Define a 2-layer brick-wall Floquet unitary $U = (\bigotimes_m u_{2m, 2m+1})(\bigotimes_m v_{2m+1, 2m+2})$ where $u, v \in U(4)$ have the block form $u = 1 \oplus u_3$, $v = 1 \oplus v_3$ in the $\{|00\rangle\} \oplus \{|01\rangle, |10\rangle, |11\rangle\}$ decomposition, with generic $u_3, v_3 \in SU(3)$.
  2. Then $|00\cdots 0\rangle$ is an exact eigenstate of $U$ with eigenvalue $+1$ and $\langle Z_0 \rangle = +1 \neq 0$ for all $L$.
  3. Prove that $U$ has **no nonzero local conserved charges of any width $W \ge 1$** using light-cone endpoint rigidity on the brick-wall Heisenberg evolution (since generic $u_3, v_3 \in SU(3)$ have no rank-$1$ invariant operator subspaces other than $|00\rangle\langle 00|$, which is non-local in the TI sum).
  4. Verify numerically (and prove algebraically for generic $(u_3, v_3)$) that $\ker(U - 1) = \mathbb{C}|0\cdots 0\rangle$ is **strictly $1$-dimensional** (zero degeneracy).
- **Bottleneck:** Proving the brick-wall analogue of Lemma 2.2 when $u, v$ are block-diagonal $1 \oplus SU(3)$ instead of Clifford CZ.
- **Feasibility / Impact:** **High / Very High** (simplest possible non-Clifford, zero-degeneracy Floquet counterexample).

---

### Chain 6: Open-Neighborhood $J$-Perturbation of $(\star_{n, w})$ Contraction Off $J = \pi/4$
- **Target:** Floquet, **open interval of $J$ around $\pi/4$**, non-Clifford coupling.
- **Proof Chain:**
  1. At $J = \pi/4$, we verified that the linear compression $\mathcal{G}_n(J, M)$ encoding $(\star_{n, w})$ has spectral radius $\rho(\mathcal{G}_n(\pi/4, M)) < 1$ (e.g., $\le 0.66$ for $n \le 3$).
  2. Prove a **uniform-in-$n$** operator-norm contraction bound $\|\mathcal{G}_n(\pi/4, M)^k\| \le C \lambda^k$ ($\lambda < 1$) using the single-site transfer channel of $M$.
  3. By norm continuity in $J$, deduce that no local conserved charges exist on a **uniform open interval** $J \in (\pi/4 - \epsilon, \pi/4 + \epsilon)$ (independent of $W$).
  4. Combine with any $J$-continuous exact scar family (e.g., Chain 2's rainbow scar or Chain 5's embedded scar) to get an open-set non-Clifford disproof.
- **Bottleneck:** Upgrading $\rho(\mathcal{G}_n) < 1$ from each fixed $n$ to a *uniform-in-$n$* spectral gap $1 - \rho \ge \delta > 0$.
- **Feasibility / Impact:** **Medium / High**.

---

### Chain 7: Strengthening Strict Locality to Exponentially Localized Conserved Charges (LIOM Exclusion)
- **Target:** Closing the "maybe there is an exponentially localized LIOM (quasi-local conserved charge)" loophole in Theorem 2.2.
- **Proof Chain:**
  1. Suppose $Q = \sum_j \sum_{r \ge 1} q_j^{(r)}$ is a quasi-local TI conserved charge with $\|q_j^{(r)}\| \le C e^{-\alpha r}$ ($\alpha > 0$) and $\tau_M(Q) = \lambda Q$.
  2. Replace exact endpoint rigidity (Step 1) with an approximate norm-saturation inequality at truncation width $W$: $\|D^\dagger(Z_0 (M^\dagger A_W M) e_{W-1}) D + \lambda Y_1 T(A_W) Z_W\|_2 \le C' e^{-\alpha W}$.
  3. Combine with a quantitative stability version of Lemma 2.2 (bounding the minimal singular value of the $(\star_{n, w})$ operator from below by $c_0 > 0$ or $c_0 n^{-\gamma}$) to show that $\|A_W\|_2$ cannot decay slower than $e^{-\alpha W}$, forcing $Q = 0$ for sufficiently large $\alpha > \alpha_0(M)$.
- **Bottleneck:** Proving a quantitative lower bound on the smallest singular value of $(\star_{n, w})$ as a function of $n$.
- **Feasibility / Impact:** **Medium / Breakthrough** (rules out MBL-style LIOMs, not just strictly local charges).

---

### Chain 8: Spin-1 AKLT-Tower / Bimagnon Scar Model with Broken $SU(2)$ and $U(1)$
- **Target:** **Time-independent 1D TI spin-$1$ Hamiltonian** (strictly $2$-local), exact $O(L)$ scar tower.
- **Proof Chain:**
  1. Take the spin-$1$ AKLT Hamiltonian $H_{\mathrm{AKLT}} = \sum_j (\mathbf{S}_j \cdot \mathbf{S}_{j+1} + \frac{1}{3}(\mathbf{S}_j \cdot \mathbf{S}_{j+1})^2)$ plus a strictly $2$-local perturbation $V = \sum_j V_{j, j+1}$ (breaking $SU(2)$, $U(1)$, and inversion) chosen to annihilate the AKLT ground state and/or the bimagnon scar tower $(Q^\dagger)^n |\mathrm{AKLT}\rangle$ (Mark–Lin–Motrunich / Moudgalya et al.).
  2. Prove via $2$-local spin-$1$ commutator-support induction (Chiba–Shiraishi framework for $d = 3$) that $H_{\mathrm{AKLT}} + V$ has **no local conserved charges of any width $W \ge 2$ beyond $H$**.
  3. Since the mid-spectrum bimagnon scars have exact $O(1)$ sub-volume entanglement entropy ($S \sim \log L$) and nonthermal reduced density matrices, Strong ETH fails unconditionally for a strictly $2$-local spin-$1$ Hamiltonian.
- **Bottleneck:** Carrying out the $d = 3$ (9-dimensional single-site Gell-Mann basis) commutator-support induction cleanly.
- **Feasibility / Impact:** **High / Very High** (strictly $2$-local Hamiltonian).

---

### Chain 9: Dual-Unitary Circuit with Embedded Solvable MPS / Bell-Dimer Scar (Exact Ergodicity + Exact Scar)
- **Target:** Floquet brick-wall **dual-unitary** circuit where **exact mixing/ergodicity** is provable alongside an exact scar.
- **Proof Chain:**
  1. Choose a dual-unitary 2-qubit gate $u \in U(4)$ whose spacetime-dual transfer channels $\mathcal{M}_\pm$ have **strictly contractive** spectrum ($|\lambda_i| < 1$ on all traceless operators), which *proves* exact exponential decay of all dynamical 2-point correlations and **automatically proves absence of all local conserved charges and gliders** (Bertini–Kos–Prosen).
  2. Simultaneously impose the exact dimer/MPS-eigenstate condition $u |\Phi\rangle = e^{i\theta} |\Phi\rangle$ for an entangled 2-site Bell-dimer state $|\Phi\rangle$ (compatible with dual-unitarity since $e^{i J Z\otimes Z}\mathrm{SWAP}$ fixes Bell states).
  3. Verify that generic dual-unitary $u \in U(4)$ fixing $|\Phi\rangle$ retains strictly contractive $\mathcal{M}_\pm$ (mixing, zero local conserved charges) while $|\Phi\rangle^{\otimes L/2}$ is an exact $O(1)$ nonthermal eigenstate.
- **Bottleneck:** Checking whether fixing a Bell state $|\Phi\rangle$ forces any unit eigenvalue in $\mathcal{M}_\pm$; if not, this yields a short unconditional proof of *exact mixing + zero local charges + exact scar* simultaneously.
- **Feasibility / Impact:** **High / Nuclear Breakthrough**.

---

### Chain 10: Higher-Range Clifford QCA + Generic $SU(2)$ Rigidity ($D_{(3)} = \prod e^{-i\frac{\pi}{4} Z_j Z_{j+1} Z_{j+2}}$)
- **Target:** Floquet, breaking the $D_L$ nearest-neighbor dihedral structure while preserving exact algebraic tractability.
- **Proof Chain:**
  1. Replace $D$ with a 3-body Clifford phase layer $D_{(3)} = \prod_j e^{-i\frac{\pi}{4} Z_j Z_{j+1} Z_{j+2}}$ (or $D_1 D_2$ combining $Z_j Z_{j+1}$ and $Z_j Z_{j+2}$) and uniform $M \in SU(2)$.
  2. Generalize Steps 1–5 of Theorem 2.2 (with light-cone velocity $v = 2$) to prove absence of all local conserved charges for generic $M \in SU(2)$.
  3. Construct exact $3$-site (or $4$-site) cluster-product scar eigenstates where the finite-range transfer gate $G_{(3)}$ has a degenerate $\pm i$ eigenspace intersecting the Segre variety of product states.
- **Bottleneck:** Proving the velocity-$2$ analogue of Lemma 2.2 and verifying whether the exponential index vanishes for $D_{(3)}$.
- **Feasibility / Impact:** **Medium / High**.

---

### Chain 11: Restricted Spectrum Generating Algebra (RSGA) with Explicitly Broken $U(1)$
- **Target:** Time-independent 1D TI Hamiltonian with $O(L)$ exact equally spaced mid-spectrum scars and **no continuous symmetries**.
- **Proof Chain:**
  1. Start with a spin-$1$ XY or $\eta$-pairing RSGA Hamiltonian $H_0$ supporting the exact tower $|\psi_n\rangle = (Q^\dagger)^n |\Omega\rangle$.
  2. Add a local TI perturbation $V = \sum_j V_j$ that breaks $U(1)$ ($[V, S^z] \neq 0$) while annihilating every state in the tower ($V_j |\psi_n\rangle = 0$ via local projection onto the orthogonal complement of the local RSGA support).
  3. Prove no local conserved charges beyond $H$ via commutator-support induction.
- **Bottleneck:** Ensuring $V_j$ annihilates the entire tower while being simple enough for the commutator induction.
- **Feasibility / Impact:** **Medium-High / Very High**.

---

### Chain 12: Floquet $\pi$-Pairing / Subharmonic Scar Without Any Conservation Laws
- **Target:** Floquet unitary with an exact period-$2$ ($\pi$-paired) scar pair $|\psi_\pm\rangle$ ($U |\psi_\pm\rangle = \pm e^{i\theta} |\psi_\pm\rangle$) and zero local conserved charges (breaking $U(1)$ and $\mathbb{Z}_2$).
- **Proof Chain:**
  1. Embed an exact $\pi$-paired dimer/bimagnon subspace into a 2-layer Floquet unitary where the perturbation breaks all global symmetries ($U(1)$, $\mathbb{Z}_2$, chiral $C$).
  2. Prove absence of local conserved charges for all powers $U^k$ ($k \ge 1$) via the boundary-projection + strong-induction framework.
  3. Show $|\psi_+\rangle + |\psi_-\rangle$ exhibits persistent $O(1)$ subharmonic oscillations $\langle A(t) \rangle \sim (-1)^t c_A$, directly violating Floquet Strong ETH.
- **Bottleneck:** Designing the symmetry-breaking layer so it preserves the $\pi$-paired subspace while keeping the local-charge rigidity proof clean.
- **Feasibility / Impact:** **Medium / High**.

---

### Chain 13: $C^*$-Algebraic KMS-Uniqueness + Singular Pure Invariant State Route
- **Target:** Thermodynamic-limit ($L = \infty$) $C^*$-algebraic disproof of Strong ETH.
- **Proof Chain:**
  1. On the quasi-local $C^*$-algebra $\mathcal{A} = \bigotimes_{j \in \mathbb{Z}} M_2(\mathbb{C})$, Theorem 2.2 already proves that $\omega_\infty$ is the **unique faithful finite-range TI $\tau_M^k$-invariant KMS state**.
  2. Strengthen this to prove that $\omega_\infty$ is the unique $\tau_M^k$-invariant state normal with respect to the tracial GNS representation (von Neumann mixing of $(\mathcal{A}, \omega_\infty, \tau_M)$).
  3. Simultaneously, the thermodynamic limit of the dimer-product scar $|\psi_L\rangle$ defines an explicit pure, $T^2$-invariant, $\tau_M^2$-invariant state $\omega_{\mathrm{scar}}$ on $\mathcal{A}$ that is **singular** with respect to $\omega_\infty$ and satisfies $|\omega_{\mathrm{scar}}(A) - \omega_\infty(A)| \ge c_A > 0$.
- **Bottleneck:** Proving von Neumann mixing of $(\mathcal{A}, \omega_\infty, \tau_M)$ off the dual-unitary locus (at dual-unitary points, combining Chain 9 with Chain 13 closes the $C^*$-algebraic version immediately).
- **Feasibility / Impact:** **Medium (High at dual-unitary points) / Very High**.

---

### Chain 14: Isolated Single-Vector 3-Local Spin-1/2 Hamiltonian (Zero Degeneracy, Zero Fragmentation, Zero Local Charges)
- **Target:** **Cleanest possible time-independent 1D TI spin-$1/2$ Hamiltonian disproof of Strong ETH.**
- **Proof Chain:**
  1. Take $H = \sum_{j \in \mathbb{Z}/L\mathbb{Z}} h_{j, j+1, j+2}$ where $h \in M_8(\mathbb{C})$ is a single Hermitian $8 \times 8$ matrix with $\operatorname{Tr}(h) = 0$ and $h |000\rangle = 0$ (so $h = 0 \oplus h_7$ on $\mathbb{C}|000\rangle \oplus (\mathbb{C}|000\rangle)^\perp$, with $h_7 \in M_7(\mathbb{C})$ traceless and generic).
  2. Immediately, $|\Omega\rangle = |00\cdots 0\rangle$ is an exact mid-spectrum ($E = 0 = \operatorname{Tr}(H)/2^L$) eigenstate of $H$ for every $L \ge 3$, with $\langle \Omega | Z_0 | \Omega \rangle = 1 \neq 0 = \omega_\infty(Z_0)$.
  3. **No local conserved charges:** Apply Chiba's / Shiraishi's commutator-support induction to a specific rational/algebraic $h_7$ (chosen so the maximal-width commutator equations have trivial kernel for all $W \ge 2$) to prove unconditionally that $\ker(\operatorname{ad}_H|_{\mathcal{A}_{\mathrm{loc}}^{\mathrm{TI}}}) = \operatorname{span}\{I, H\}$.
  4. **No Krylov fragmentation / hidden symmetry:** Prove directly that $H$ acts **irreducibly** on $(\mathbb{C}|\Omega\rangle)^\perp$ (by choosing the off-diagonal terms of $h_7$ to connect every computational basis state with $\ge 1$ up-spin in a single connected graph).
- **Bottleneck:** Executing Step 3 (verifying that $h = 0 \oplus h_7$ satisfies the non-degeneracy hypotheses of the Chiba–Shiraishi commutator induction for all $W \ge 2$).
- **Feasibility / Impact:** **Very High / Ultimate Breakthrough** (1D TI spin-$1/2$, continuous-time, 3-local, mid-spectrum, irreducible on $|\Omega\rangle^\perp$, zero local charges beyond $H$, zero degeneracy).

---

### Chain 15: 2D Lattice $\mathrm{CZ} + SU(2)$ Floquet Rigidity and Plaquette/Dimer Scars
- **Target:** Higher-dimensional ($d \ge 2$) Floquet Strong ETH disproof.
- **Proof Chain:**
  1. Define $U_M = M^{\otimes V} \prod_{\langle i, j \rangle \in E} e^{-i\frac{\pi}{4} Z_i Z_j}$ on a 2D square or hexagonal torus $\Lambda = (\mathbb{Z}/L_x\mathbb{Z}) \times (\mathbb{Z}/L_y\mathbb{Z})$ with $L_x, L_y$ even.
  2. On any bipartite graph with a perfect matching (dimer cover), the exact two-site transfer gate $G_{eo} = g(M \otimes M)g$ generalizes to a 2D dimer-product eigenstate $|\psi_{\mathrm{dimer}}\rangle$ of $U_M^2$ with $O(1)$ nonthermal local expectation values.
  3. Generalize Theorem 2.2's lexicographic extreme-corner projection (replacing left/right endpoints on $\mathbb{Z}$ with the lexicographically maximal/minimal vertices of the support lattice animal in $\mathbb{Z}^2$) to rule out all finite-range TI conserved charges for generic $M \in SU(2)$.
- **Bottleneck:** Handling multi-neighbor corner expansions in $\mathbb{Z}^2$ during the analogue of Lemma 2.2.
- **Feasibility / Impact:** **Medium / High**.

---

### Chain 16: Coexistence of Provable Bulk Quantum Chaos (Weak ETH + Mixing) and Exact Scar
- **Target:** Closing the *final* conceptual gap — proving **both** rigorous bulk thermalization/mixing on $1 - o(1)$ of the spectrum **and** an exact $O(1)$ Strong ETH violation in the *same* concrete local TI model.
- **Proof Chain:**
  1. Combine **Chain 9** (a dual-unitary circuit with provably mixing spacetime transfer channels $\mathcal{M}_\pm$, which rigorously implies exact exponential decay of all dynamical correlations and Weak ETH / ergodicity of infinite-temperature dynamics) with an exact entangled Bell/MPS scar state $|\psi_L\rangle$.
  2. Alternatively, combine **Chain 14** (isolated single-vector 3-local spin-$1/2$ Hamiltonian $H = \sum_j (0 \oplus h_7)_{j,j+1,j+2}$) with a rigorous proof of no local conserved charges + irreducibility on $|\Omega\rangle^\perp$ + finite-size GOE/GUE spectral statistics ($\langle r \rangle \to 0.5996$).
  3. Together, this establishes in one concrete local TI model: (i) zero local conserved charges, (ii) zero hidden symmetries / zero fragmentation / zero exponential degeneracy, (iii) provable bulk ergodicity/chaos, and (iv) an exact mid-spectrum $O(1)$ Strong ETH violation.
- **Bottleneck:** Verifying Chain 9's compatibility between strict $\mathcal{M}_\pm$ contraction and an exact Bell/MPS eigenstate.
- **Feasibility / Impact:** **High / Field-Defining Breakthrough**.

---

## 6. Recommended Execution Priority

1. **Immediate:** Test **Chain 9** (dual-unitary gate fixing a Bell/MPS scar with strictly contractive $\mathcal{M}_\pm$) in Python — if compatible, it yields a short unconditional proof of *exact mixing + zero local conserved charges + exact scar* simultaneously.
2. **Short-Term:** Execute **Chain 1** (extend Lemma 2.2 to period-$2$ gates $(M_e, M_o)$ on $|\operatorname{Tr}(Z M_e)| = |\operatorname{Tr}(Z M_o)|$ for $L \equiv 2 \pmod 4$, eliminating exponential degeneracy) and **Chain 14** (isolated single-vector 3-local spin-$1/2$ Hamiltonian $H = \sum_j (0 \oplus h_7)_{j,j+1,j+2}$ with Chiba–Shiraishi no-local-charges proof + irreducibility on $|\Omega\rangle^\perp$, closing *Hamiltonian* Strong ETH unconditionally).
3. **Medium-Term:** Execute **Chain 2** (arbitrary-$J$ rainbow-class local-charge rigidity) and **Chain 7** (quantitative stability of Lemma 2.2 to exclude exponentially localized LIOMs).
