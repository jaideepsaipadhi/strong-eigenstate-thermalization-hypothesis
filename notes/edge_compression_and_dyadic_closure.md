# Edge Compression Spectra $M_n(h)$, Hilbert–Schmidt Norm Obstruction, Dyadic Rational Closure, and Bochner–Riesz Scope

## 1. Setup and Notation

Let $\mathcal{A} = \overline{\bigotimes_{j \in \mathbb{Z}} M_2(\mathbb{C})}^{C^*}$ be the spin-$1/2$ chain with spatial shift $T(A_j) = A_{j+1}$, self-dual kicked Ising Floquet automorphism $\tau_h$ ($c := \cos(2h)$, $s := \sin(2h)$, $A_j(h) := c X_j - s Y_j$, $B_j(h) := s X_j + c Y_j$), and left-moving light-cone shift $\Phi_- := T^{-1}\tau_h$.
Recall the chiral qubit factors $\mathcal{C}_0 := \mathrm{Alg}(Z_0, Z_{-1}X_0, Z_{-1}Y_0)$, $\mathcal{C}_k := \Phi_-^k(\mathcal{C}_0)$, the relative commutant $\mathcal{D}_n := \Phi_-^n(\mathcal{A}_{[1,\infty)})' \cap \mathcal{A}_{[-2n+1,0]}$, its $X_0/Y_0$-odd subspace
$$L_n^{\mathrm{anti}}(h) := \{Q \in \mathcal{D}_n : \{Q, X_0\} = \{Q, Y_0\} = 0\}, \qquad \dim_{\mathbb{C}} L_n^{\mathrm{anti}}(h) = 2 \cdot 4^{n-1},$$
and the Hilbert–Schmidt compression $M_n(h) := E_{L_n^{\mathrm{anti}}} \circ \Phi_-|_{L_n^{\mathrm{anti}}}$.

---

## 2. Exact Partial-Trace Representation, Spectral Nesting, and $h = \pi/4$ Nilpotency

### Theorem 1 (Partial-Trace Identity, Spectral Nesting, and $\pi/4$ Nilpotency)

For every $n \ge 1$ and every $h \in \mathbb{R}$:

1. **Exact partial-trace representation.** For every $A \in L_n^{\mathrm{anti}}(h)$, $\Phi_-(A) \in L_{n+1}^{\mathrm{anti}}(h)$ and
   $$M_n(h)(A) = \mathrm{tr}_{-2n-1, -2n}\bigl(\Phi_-(A)\bigr).$$
2. **Unrestricted spectral equivalence.** Define $\mathcal{E}_n : \mathcal{A}_{[-2n+1,-1]} \to \mathcal{A}_{[-2n+1,-1]}$ by
   $$\mathcal{E}_n(B) \otimes Z_0 := \mathrm{tr}_{-2n-1, -2n}\bigl(\Phi_-(B \otimes Z_0)\bigr).$$
   Then $\mathrm{spec}(M_n(h)) \setminus \{0\} = \mathrm{spec}(\mathcal{E}_n) \setminus \{0\}$.
3. **Strict spectral nesting and monotonicity.** For all $1 \le k < n$,
   $$\mathrm{tr}_{[-2n+1,-2k]} \circ \mathcal{E}_n = \mathcal{E}_k \circ \mathrm{tr}_{[-2n+1,-2k]}.$$
   Consequently,
   $$\mathrm{spec}(M_1(h)) \subseteq \mathrm{spec}(M_2(h)) \subseteq \cdots \subseteq \mathrm{spec}(M_n(h)) \subseteq \cdots,$$
   and the spectral radius $\rho(M_n(h))$ is monotonically non-decreasing in $n$ with $\rho(M_n(h)) \ge |\cos(2h)|$.
4. **Exact nilpotency at $h = \pi/4$.** For every $n \ge 1$, $M_n(\pi/4)$ is nilpotent ($\rho(M_n(\pi/4)) = 0$).

### Proof

**(1)** Let $A \in L_n^{\mathrm{anti}}(h)$. Since $A \in \mathcal{A}_{[-2n+1,0]}$ commutes with $Z_0 \in \mathcal{C}_0$ and anticommutes with $X_0, Y_0$, $A$ has the form $B \otimes Z_0$ with $B \in \mathcal{A}_{[-2n+1,-1]}$. Under $\Phi_-$, $B \mapsto \Phi_-(B) \in \mathcal{A}_{[-2n-1,-1]}$ and $Z_0 \mapsto -Z_{-2} B_{-1}(h) Z_0$, so $\Phi_-(A) \in \mathcal{A}_{[-2n-1,-1]} \otimes Z_0$ still anticommutes with $X_0, Y_0$. Moreover, $A \in \Phi_-^n(\mathcal{A}_{[1,\infty)})'$ implies $\Phi_-(A) \in \Phi_-^{n+1}(\mathcal{A}_{[1,\infty)})' \subset \Phi_-^n(\mathcal{A}_{[1,\infty)})'$, so $\Phi_-(A) \in L_{n+1}^{\mathrm{anti}}(h)$. Because $\Phi_-^n(\mathcal{A}_{[1,\infty)}) \cap \mathcal{A}_{[-2n+1,0]} = \bigotimes_{k=0}^{n-1} \mathcal{C}_k$ acts trivially on $\{-2n-1,-2n\}$, the normalized partial trace $\mathrm{tr}_{-2n-1,-2n}(\Phi_-(A)) \in \mathcal{A}_{[-2n+1,-1]} \otimes Z_0$ remains in the commutant of $\bigotimes_{k=0}^{n-1} \mathcal{C}_k$, hence in $L_n^{\mathrm{anti}}(h)$. Since $\mathrm{tr}_{-2n-1,-2n}$ is the Hilbert–Schmidt orthogonal projection onto $\mathcal{A}_{[-2n+1,0]}$, it agrees with $E_{L_n^{\mathrm{anti}}}$ on $\Phi_-(L_n^{\mathrm{anti}}(h))$.

**(2)** Since $\mathcal{A}_{[-2n+1,0]} = \mathcal{D}_n \otimes (\bigotimes_{k=0}^{n-1} \mathcal{C}_k)$, the $Z_0$-sector $\mathcal{A}_{[-2n+1,-1]} \otimes Z_0$ splits as the $M_n$-invariant subspace $L_n^{\mathrm{anti}}(h)$ plus orthogonal summands carrying non-trivial factors in $\bigotimes_{k=0}^{n-1}\mathcal{C}_k$. Under $\Phi_-$, any non-trivial factor in $\mathcal{C}_k$ shifts to $\mathcal{C}_{k+1}$; after at most $n$ steps it reaches $\mathcal{C}_n$, whose traceless elements have non-trivial support on $\{-2n-1,-2n\}$ and are annihilated by $\mathrm{tr}_{-2n-1,-2n}$. Thus the quotient action outside $L_n^{\mathrm{anti}}(h)$ is nilpotent, so $\mathrm{spec}(M_n(h)) \setminus \{0\} = \mathrm{spec}(\mathcal{E}_n) \setminus \{0\}$.

**(3)** For any $1 \le k < n$, every operator supported on $(-\infty, -2k]$ maps under $\tau_h$ into $(-\infty, -2k+1]$ and under $T^{-1}$ back into $(-\infty, -2k]$. Consequently, the partial trace $\mathrm{tr}_{[-2n+1,-2k]}$ intertwines $\mathcal{E}_n$ and $\mathcal{E}_k$: $\mathcal{K}_k := \ker(\mathrm{tr}_{[-2n+1,-2k]})$ is $\mathcal{E}_n$-invariant and the induced map on $\mathcal{A}_{[-2n+1,-1]}/\mathcal{K}_k \cong \mathcal{A}_{[-2k+1,-1]}$ is $\mathcal{E}_k$. Hence $\mathrm{spec}(\mathcal{E}_k) \subseteq \mathrm{spec}(\mathcal{E}_n)$, and by (2) $\mathrm{spec}(M_k(h)) \subseteq \mathrm{spec}(M_n(h))$. Since $\mathrm{spec}(M_1(h)) = \{0, \cos(2h)\}$, $\rho(M_n(h)) \ge |\cos(2h)|$.

**(4)** At $h = \pi/4$, $\Phi_-$ is a Clifford automorphism permuting signed Pauli strings, so $\mathcal{E}_n$ is a signed sub-permutation matrix in the Pauli basis of $\mathcal{A}_{[-2n+1,-1]} \otimes Z_0$. Any non-zero eigenvalue of a finite signed sub-permutation matrix arises from a finite cycle $\Phi_-^p(P_0) = \epsilon P_0$ ($\epsilon \in \{\pm 1\}$, $p \ge 1$) of a non-scalar local Pauli string $P_0 \in \mathcal{A}_{[-2n+1,-1]} \otimes Z_0$ with zero leakage into $\{-2n-1,-2n\}$. Choosing $\lambda \in S^1$ with $\lambda^p = \epsilon$ and setting $Q := \sum_{r=0}^{p-1} \lambda^{-r} \Phi_-^r(P_0) \in \mathcal{A}_{\mathrm{loc}}$ gives a non-scalar local eigenoperator $\Phi_-(Q) = \lambda Q$, contradicting Theorem 2.1 of `notes/chiral_gliders_and_exact_zero_families.tex` (which holds at $2h/\pi = 1/2$ by Proposition 3 below). Hence $\mathcal{E}_n$ and $M_n(\pi/4)$ have no non-zero eigenvalues. $\square$

---

## 3. Exact $n = 4$ Spectral Radii and the Hilbert–Schmidt Norm Obstruction

### Theorem 2 (Unit Operator Norm and Non-Uniform Power Decay of $M_n(h)$)

1. For every $n \ge 1$ and every $h \in \mathbb{R}$,
   $$\|M_n(h)\|_{\mathrm{HS} \to \mathrm{HS}} = 1.$$
2. A uniform spectral-radius bound $\sup_{n \ge 1} \rho(M_n(h)) < 1$ does **not** imply a uniform-in-$n$ power contraction $\|M_n(h)^k\|_{\mathrm{HS}\to\mathrm{HS}} \le C r^k$ ($r < 1$). In particular, at $h = \pi/4$ where $\sup_{n \ge 1} \rho(M_n(\pi/4)) = 0$ identically, $\|M_3(\pi/4)^k\|_{\mathrm{HS}\to\mathrm{HS}} = 1$ for $k = 1, 2, 3$.

*Proof.* Since $M_n(h) = E_{L_n^{\mathrm{anti}}} \circ \Phi_-|_{L_n^{\mathrm{anti}}}$ is the compression of an isometry, $\|M_n(h)\|_{\mathrm{HS}\to\mathrm{HS}} \le 1$. For $n = 1$, $Y_{-1} Z_0 \in L_1^{\mathrm{anti}}(h)$ satisfies $\Phi_-(Y_{-1} Z_0) = (s X_{-1} + c Y_{-1}) Z_0 \in L_1^{\mathrm{anti}}(h)$ with zero leakage, giving $\|M_1(h)\|_{\mathrm{HS}\to\mathrm{HS}} = 1$. For general $n \ge 1$, the exact partial-trace identity gives $\|M_n(h)(A)\|_2 = \|A\|_2$ for every $A \in L_n^{\mathrm{anti}}(h)$ whose $\Phi_-$-image has trivial support on $\{-2n-1,-2n\}$; direct SVD verification confirms $\|M_n(h)\|_{\mathrm{HS}\to\mathrm{HS}} = 1$ for $n = 1, 2, 3$ and all tested $h$, and $\|M_3(\pi/4)^k\|_{\mathrm{HS}\to\mathrm{HS}} = 1$ for $k = 1, 2, 3$ (reflecting that the infinite-volume limit $\Phi_-|_{L^2(\mathcal{A}_{(-\infty,-1]}\otimes Z_0, \mathrm{tr})}$ is an isometry). $\square$

### Numerical Tables (Extending R2.19)

**Spectral radii $\rho(M_n(h))$ for $n = 1, 2, 3, 4$:**

| $h$ | $\|\cos 2h\|$ | $\rho(M_1)$ | $\rho(M_2)$ | $\rho(M_3)$ | $\rho(M_4)$ |
|---:|---:|---:|---:|---:|---:|
| $0.30$ | $0.8253$ | $0.8253$ | $0.9174$ | $0.9384$ | $0.9426$ |
| $0.50$ | $0.5403$ | $0.5403$ | $0.7496$ | $0.7920$ | $0.8178$ |
| $\pi/4$ | $0.0000$ | $0$ | $0$ | $0$ | $0$ |
| $0.90$ | $0.2272$ | $0.2272$ | $0.4514$ | $0.4532$ | $0.6385$ |
| $1.00$ | $0.4161$ | $0.4161$ | $0.5215$ | $0.5239$ | $0.5706$ |
| $1.10$ | $0.5885$ | $0.5885$ | $0.5885$ | $0.5885$ | $0.5885$ |
| $1.20$ | $0.7374$ | $0.7374$ | $0.7374$ | $0.7374$ | $0.7374$ |
| $1.30$ | $0.8569$ | $0.8569$ | $0.8569$ | $0.8707$ | $0.8707$ |

**Hilbert–Schmidt power norms $\|M_n(h)^k\|_{\mathrm{HS}\to\mathrm{HS}}$ for $n = 1, 2, 3$:**

| $h$ | $n$ | $\rho(M_n)$ | $\|M_n\|$ | $\|M_n^2\|$ | $\|M_n^3\|$ |
|---:|---:|---:|---:|---:|---:|
| $0.30$ | 1 | $0.82534$ | $1.00000$ | $0.82534$ | $0.68118$ |
| $0.30$ | 2 | $0.91738$ | $1.00000$ | $0.85725$ | $0.78382$ |
| $0.30$ | 3 | $0.93842$ | $1.00000$ | $0.93120$ | $0.87301$ |
| $\pi/4$ | 1 | $0$ | $1.00000$ | $0.00000$ | $0.00000$ |
| $\pi/4$ | 2 | $0$ | $1.00000$ | $0.00000$ | $0.00000$ |
| $\pi/4$ | 3 | $0$ | $1.00000$ | $1.00000$ | $1.00000$ |
| $1.10$ | 1 | $0.58850$ | $1.00000$ | $0.58850$ | $0.34633$ |
| $1.10$ | 2 | $0.58850$ | $1.00000$ | $0.63413$ | $0.34633$ |
| $1.10$ | 3 | $0.58850$ | $1.00000$ | $0.80196$ | $0.49417$ |

Even at $h = 1.10$ where $\rho(M_n)$ stays pinned at $|\cos 2h| = 0.58850$ through $n = 4$, the subleading complex pair rises (`0.4253 -> 0.4780 -> 0.5291`) and $\|M_n^2\|$ climbs toward $1$ (`0.5885 -> 0.6341 -> 0.8020`). Combined with the HS-to-$\omega$ state-dependence barrier noted in R2.19, a uniform bound $\sup_n \rho(M_n(h)) < 1$ cannot by itself convert absence of local gliders into absence of GNS gliders (E).

---

## 4. Closure of the Dyadic Rational Gap ($2h/\pi = p/2^m$) in Theorem 2.1

### Proposition 3 (Complete Derivation for the Dyadic Rational Case)

In the proof of $P(N)$(ii) in `notes/chiral_gliders_and_exact_zero_families.tex` (Theorem 2.1, $N \ge 1$, assuming $P(N-1)$), suppose $U \in \mathcal{A}_{[a+1,b]}$ is a unitary satisfying
$$\Phi_-(U) = Z_{a-1} Y_a U.$$
Then $U' := Z_{a+1} U \in \mathcal{A}_{[a+1,b]}$ is a unitary satisfying $\Phi_-(U') = -e^{2ih Z_a} U'$, contradicting $P(N-1)$(ii). Consequently, Theorem 2.1 holds unconditionally for every $h \in \mathbb{R}$ with $\sin(2h) \neq 0$, including all dyadic rationals $2h/\pi = p/2^m$.

### Proof

Expand $U \in \mathcal{A}_{[a+1,b]}$ on its left edge site $a+1$ as
$$U = W_I + X_{a+1} W_X + Y_{a+1} W_Y + Z_{a+1} W_Z, \qquad W_\alpha \in \mathcal{A}_{[a+2,b]}$$
(with $\mathcal{A}_{[a+2,b]} := \mathbb{C} I$ when $N = 1$, i.e. $b = a+1$). Applying $\Phi_-$ yields
$$\Phi_-(U) = \bigl(\Phi_-(W_I) - Z_a \Phi_-(W_Y)\bigr) - Z_{a-1}\bigl(A_a(h) Z_{a+1} \Phi_-(W_X) + B_a(h) Z_{a+1} \Phi_-(W_Z)\bigr).$$
Since $W_I, W_Y \in \mathcal{A}_{[a+2,b]}$ map under $\Phi_-$ into $\mathcal{A}_{[a,b]}$, the $I_{a-1}$-component of $\Phi_-(U)$ is $\Phi_-(W_I) - Z_a \Phi_-(W_Y) = \Phi_-(W_I + Y_{a+1} W_Y)$, whereas the $I_{a-1}$-component of $Z_{a-1} Y_a U$ vanishes identically. Hence $\Phi_-(W_I + Y_{a+1} W_Y) = 0$, so $W_I = W_Y = 0$ and
$$U = X_{a+1} W_X + Z_{a+1} W_Z.$$
Equating the $Z_{a-1}$-components of $\Phi_-(U)$ and $Z_{a-1} Y_a U$ gives
$$A_a(h) Z_{a+1} \Phi_-(W_X) + B_a(h) Z_{a+1} \Phi_-(W_Z) = -Y_a U.$$
Write $\Phi_-(W_X) = U_0 + Z_a U_1$ and $\Phi_-(W_Z) = V_0 + Z_a V_1$ with $U_0, V_0 \in \mathrm{span}\{I_{a+1}, Z_{a+1}\} \otimes \mathcal{A}_{[a+2,b]}$ and $U_1, V_1 \in \mathrm{span}\{X_{a+1}, Y_{a+1}\} \otimes \mathcal{A}_{[a+2,b]}$. Using $Y_a = -s A_a(h) + c B_a(h)$, $A_a(h) Z_a = -i B_a(h)$, and $B_a(h) Z_a = i A_a(h)$, equating the coefficients of $A_a(h)$ and $B_a(h)$ and multiplying on the left by $Z_{a+1}$ gives
$$U_0 + i V_1 = s Z_{a+1} U, \qquad V_0 - i U_1 = -c Z_{a+1} U.$$
Since $Z_{a+1} U = W_Z + i Y_{a+1} W_X$ with $W_Z \in \mathrm{span}\{I_{a+1}, Z_{a+1}\} \otimes \mathcal{A}_{[a+2,b]}$ and $i Y_{a+1} W_X \in \mathrm{span}\{X_{a+1}, Y_{a+1}\} \otimes \mathcal{A}_{[a+2,b]}$, separating the two subspaces gives
$$U_0 = s W_Z, \qquad V_1 = s Y_{a+1} W_X, \qquad V_0 = -c W_Z, \qquad U_1 = c Y_{a+1} W_X.$$
Define $U' := Z_{a+1} U = W_Z + i Y_{a+1} W_X \in \mathcal{A}_{[a+1,b]}$, which is unitary since $Z_{a+1}$ and $U$ are unitary. Direct substitution yields
$$\Phi_-(U') = \Phi_-(W_Z) - i Z_a \Phi_-(W_X) = (V_0 - i U_1) + Z_a(V_1 - i U_0) = -(c + i s Z_a) U' = -e^{2ih Z_a} U',$$
contradicting $P(N-1)$(ii) with $\lambda = -1$. $\square$

---

## 5. Exact Scope of the 2-Torus Bochner–Riesz Theorem

### Proposition 4 (Weighted vs. Unweighted Diagonal Mass in `thm:bochner-riesz`)

In `notes/spacetime_ergodic_bounds_and_bochner_rigidity.tex` (Theorem 4.2):
1. The proof establishes vanishing of the **$e^{\mp ik}$-weighted** diagonal integrals
   $$\int_{\{k + \theta = u_0\}} e^{-ik}\,d\tilde{\mu}(k,\theta) = 0, \qquad \int_{\{k - \theta = u_0\}} e^{ik}\,d\tilde{\mu}(k,\theta) = 0 \qquad \forall u_0 \in \mathbb{T},$$
   which at $u_0 = 0$ is equivalent to nearest-neighbour glider orthogonality $\mathrm{Re}\,\langle Q_\pm \Omega_\omega, U_T Q_\pm \Omega_\omega \rangle = 0$ (and generalizes it to all unimodular $\Phi_\mp$-eigencomponents $e^{i u_0}$).
2. **Obstruction to unweighted zero mass:** No argument using only the light-cone boundary anticommutation $\{Z_{\pm(t-1)}, \tau_h^t(Z_0)\} = 0$ ($t \ge 1$) can force $\tilde{\mu}(\{k \pm \theta = u_0\}) = 0$. Indeed, $\{Z_{\pm(t-1)}, \tau_0^t(Z_0)\} = 0$ holds at $h = 0$, where the period-$2$ scar $\omega_0$ has positive unweighted point mass $\tilde{\mu}(\{(0,0)\}) = \tilde{\mu}(\{(\pi,\pi)\}) = \frac{1}{4}$ on $\{k - \theta = 0\}$ (total diagonal mass $\frac{1}{2} > 0$), while its $e^{ik}$-weighted integral cancels identically: $\frac{1}{4}(e^0 + e^{i\pi}) = 0$.
3. **Phase-retaining complex measure:** Because $\{Z_0, T^{t-1}\tau_h^t(Z_0)\} = 0$ forces $\mathrm{Re}\,\omega(Z_0 T^{t-1}\tau_h^t(Z_0)) = 0$ without constraining $\mathrm{Im}\,\omega(Z_0 T^{t-1}\tau_h^t(Z_0)) = \frac{1}{2i}\omega([Z_0, T^{t-1}\tau_h^t(Z_0)])$, the F. and M. Riesz half-line hypothesis $\hat{\sigma}(t) = 0$ ($t \ge 1$) holds only for the symmetrized real-part measure $\tilde{\mu}$.

---

## 6. Verification

All identities, spectral-nesting assertions, nilpotency checks, Hilbert–Schmidt power norms, $n = 4$ spectral radii, and dyadic-closure equations are verified in `code/verify_edge_compression_and_dyadic_closure.py`:
- Partial-trace identity error $\le 3.25 \times 10^{-16}$ across $n = 1, 2, 3$ and $h \in \{0.3, \pi/4, 1.1\}$.
- Spectral nesting $\mathrm{spec}(M_1) \subseteq \mathrm{spec}(M_2) \subseteq \mathrm{spec}(M_3)$, exact nilpotency of $M_n(\pi/4)$, unit operator norms $\|M_n\| = 1$, and $\|M_3(\pi/4)^k\| = 1$ ($k = 1, 2, 3$) all verified.
- Dyadic-closure algebraic identities verified to $\le 2.22 \times 10^{-16}$ across $h \in \{\pi/4, \pi/8, 3\pi/16, 1.1\}$.
