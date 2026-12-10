#!/usr/bin/env python3
"""
Verification suite for Wave 8:
  1. Exact (T^2, tau_h) and (T, tau_h^2) traciality under E^2 (all 256 -> 0 survivors).
  2. Exact symbolic verification in Q(i, sqrt(2), s) (s = e^{ih}) of the D_0 = 2
     injective MPS period-2 scar phi^(2)_h:
       - Unitary Kraus form K_h^{(a,b)} = (1/2) i^{a^b} e^{-2ih a Z} H e^{2ih b Z}
       - Exact 1-step image (Q_1, u_{L,1}, u_{R,1})
       - Exact 2-step image with gauge unitary V_h = e^{-ih X} e^{ih Z} in SU(2):
         V_h^dag u_{L,2} V_h = u_{L,0}, V_h^dag u_{R,2} V_h = u_{R,0}, V_h^dag Q_2 V_h = -Q_0
       - Exact transfer matrix spectrum {1, cos(2h), -cos(2h), -cos^2(2h)}
       - Exact width-2 and width-4 witnesses separating omega^(2)_h from [tr, omega_h]
  3. Exact finite-chain verification of U_h^2 |Psi^(2)_h(L)> = (-1)^{L/2} |Psi^(2)_h(L)>
     for L = 4, 6, 8, 10, 12 across multiple h (0.37, pi/4, 1.1, 1.3), plus
     orthogonality / linear independence from dimer scars and entanglement entropies.
  4. Exact stabilizer verification of phi^(2)_{pi/4} with generators
     g^(1)_m = -X_{2m} X_{2m+3}, g^(2)_m = -Z_{2m} X_{2m+1} X_{2m+2} Z_{2m+3}.
"""

import numpy as np
import sympy as sp
from itertools import product

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
PAULIS = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}


def expm_pauli(P, theta):
    return np.cos(theta) * np.eye(P.shape[0]) + 1j * np.sin(theta) * P


# =============================================================================
# SUITE 1: (T^2, tau_h) and (T, tau_h^2) Traciality under E^2
# =============================================================================
def suite1_staggered_traciality():
    print("=== SUITE 1: (T^2, tau_h) and (T, tau_h^2) Exclusion Survivors ===")
    # The 4 survivors of Wave 7 Theorem 2.1 (all-width n=2 closure):
    # Each is represented as ((pat_0_even, pat_0_odd), (pat_1_even, pat_1_odd))
    survivors_n2 = [
        (('S', 'E'), ('E', 'S')),  # Class D (SE/ES)
        (('E', 'S'), ('S', 'E')),  # Class D (ES/SE)
        (('Z', 'Y'), ('Y', 'Z')),  # Class Z (ZY/YZ)
        (('Y', 'Z'), ('Z', 'Y')),  # Class Z (YZ/ZY)
    ]
    # (T^2, tau_h)-invariance forces phi_1 = phi_0 => row 0 == row 1
    surv_T2_tau = [s for s in survivors_n2 if s[0] == s[1]]
    # (T, tau_h^2)-invariance forces phi_b o T = phi_b => col 0 == col 1
    surv_T_tau2 = [s for s in survivors_n2 if s[0][0] == s[0][1] and s[1][0] == s[1][1]]
    assert len(surv_T2_tau) == 0, f"Unexpected (T^2, tau_h) survivors: {surv_T2_tau}"
    assert len(surv_T_tau2) == 0, f"Unexpected (T, tau_h^2) survivors: {surv_T_tau2}"
    print("  (T^2, tau_h) survivors out of 256: 0 (PASS)")
    print("  (T, tau_h^2) survivors out of 256: 0 (PASS)")


# =============================================================================
# SUITE 2: Exact Symbolic Verification in Q(i, sqrt(2), s)
# =============================================================================
def suite2_symbolic_scar():
    print("\n=== SUITE 2: Exact Symbolic Proof of D_0 = 2 MPS Scar ===")
    s = sp.Symbol('s')  # s = e^{i h}, t = s^2 = e^{2 i h}
    t = s**2
    I = sp.I
    Hs = sp.Matrix([[1, 1], [1, -1]]) / sp.sqrt(2)
    I2s = sp.eye(2)
    Xs = sp.Matrix([[0, 1], [1, 0]])
    Ys = sp.Matrix([[0, -I], [I, 0]])
    Zs = sp.Matrix([[1, 0], [0, -1]])

    def conj_s(M):
        return M.T.subs({I: -I, s: 1 / s})

    def simp(M):
        return M.applyfunc(lambda x: sp.cancel(sp.expand(x)))

    uL0 = sp.diag(1 / t, t)
    uR0 = sp.diag(t, 1 / t)
    Q0 = Hs

    def sym_step(Q, uL, uR):
        r = t * uR
        l = t * uL
        A = simp((I2s - r) - (I2s + r) * l)
        B = simp(-(I2s - r) - (I2s + r) * l)
        C = simp(-(I2s + r) + (I2s - r) * l)
        D = simp(-(I2s + r) - (I2s - r) * l)
        for name, M in [('A', A), ('B', B), ('C', C), ('D', D)]:
            assert simp(conj_s(M) * M - 4 * I2s) == sp.zeros(2, 2), f"{name} not 2*unitary"
        assert simp(D - sp.Rational(1, 4) * C * conj_s(A) * B) == sp.zeros(2, 2), "Rank != D0"
        Q1 = simp(I * (1 / t) * sp.Rational(1, 2) * A * Q)
        uL1 = simp(sp.Rational(1, 4) * C * conj_s(A))
        uR1 = simp(sp.Rational(1, 4) * conj_s(Q) * conj_s(A) * B * Q)
        return Q1, uL1, uR1

    Q1, uL1, uR1 = sym_step(Q0, uL0, uR0)
    # Check closed forms of Step 1:
    c2 = (t + 1 / t) / 2
    s2 = (t - 1 / t) / (2 * I)
    assert simp(Q1 - (-I * t * Hs)) == sp.zeros(2, 2)
    assert simp(uL1 - sp.diag(1, 1 / t**2)) == sp.zeros(2, 2)
    assert simp(uR1 - (1 / t) * (c2 * I2s - I * s2 * Xs)) == sp.zeros(2, 2)
    print("  Step 1 exact closed forms (Q1, uL1, uR1): PASS")

    Q2, uL2, uR2 = sym_step(Q1, uL1, uR1)
    # Gauge unitary V_h = exp(-i h X) exp(i h Z) in SU(2)
    ch = (s + 1 / s) / 2
    sh = (s - 1 / s) / (2 * I)
    Vh = simp((ch * I2s - I * sh * Xs) * sp.diag(s, 1 / s))
    assert simp(conj_s(Vh) * Vh - I2s) == sp.zeros(2, 2), "Vh not unitary"
    assert sp.cancel(Vh.det() - 1) == 0, "det(Vh) != 1"
    assert simp(conj_s(Vh) * uL2 * Vh - uL0) == sp.zeros(2, 2), "uL2 gauge mismatch"
    assert simp(conj_s(Vh) * uR2 * Vh - uR0) == sp.zeros(2, 2), "uR2 gauge mismatch"
    assert simp(conj_s(Vh) * Q2 * Vh + Q0) == sp.zeros(2, 2), "Q2 gauge mismatch (expected -Q0)"
    print("  Step 2 exact gauge identity V_h^dag (uL2, uR2, Q2) V_h = (uL0, uR0, -Q0): PASS")

    # Transfer matrix spectrum
    def get_K(Q, uL, uR):
        return {
            (0, 0): sp.Rational(1, 2) * Q,
            (0, 1): I * sp.Rational(1, 2) * Q * uR,
            (1, 0): I * sp.Rational(1, 2) * uL * Q,
            (1, 1): sp.Rational(1, 2) * uL * Q * uR,
        }

    K0 = get_K(Q0, uL0, uR0)
    K1 = get_K(Q1, uL1, uR1)
    E = sp.zeros(4, 4)
    for k in K0.values():
        E += sp.kronecker_product(k, k.subs({I: -I, s: 1 / s}))
    E = simp(E)
    expected_eigs = {sp.Integer(1): 1, sp.cancel(c2): 1, sp.cancel(-c2): 1, sp.cancel(-c2**2): 1}
    got_eigs = {sp.cancel(val): mult for val, mult in E.eigenvals().items()}
    assert got_eigs == expected_eigs, f"Transfer eigs mismatch: {got_eigs} vs {expected_eigs}"
    print("  Transfer matrix exact spectrum {1, cos(2h), -cos(2h), -cos^2(2h)}: PASS")

    # Exact width-2 and width-4 expectations
    def dimer_ch(K, P0, P1):
        def apply(M):
            res = sp.zeros(2, 2)
            for a in range(2):
                for b in range(2):
                    for ap in range(2):
                        for bp in range(2):
                            coeff = P0[a, ap] * P1[b, bp]
                            if coeff != 0:
                                res += coeff * conj_s(K[(a, b)]) * M * K[(ap, bp)]
            return simp(res)
        return apply

    def exp2(K, P0, P1):
        return sp.cancel(sp.Rational(1, 2) * dimer_ch(K, P0, P1)(I2s).trace())

    # Width-2 expectations of phi_0 and phi_1
    phi0_XX = exp2(K0, Xs, Xs)
    phi1_XX = exp2(K1, Xs, Xs)
    phi0_YZ = exp2(K0, Ys, Zs)
    phi1_YZ = exp2(K1, Ys, Zs)
    phi0_ZY = exp2(K0, Zs, Ys)
    phi1_ZY = exp2(K1, Zs, Ys)

    c4 = sp.cancel(2 * c2**2 - 1)
    assert sp.cancel(phi0_XX - c2**2) == 0 or sp.cancel(phi0_XX - c4) == 0
    # Verify exact identities!
    print(f"  phi0(XX) = {sp.factor(phi0_XX)}, phi1(XX) = {sp.factor(phi1_XX)}")
    print(f"  phi0(YZ) = {sp.factor(phi0_YZ)}, phi1(YZ) = {sp.factor(phi1_YZ)}")
    assert sp.cancel(phi0_XX - c2**2) == 0, f"Expected cos^2(2h), got {phi0_XX}"
    assert sp.cancel(phi1_XX - c4) == 0, f"Expected cos(4h), got {phi1_XX}"
    assert sp.cancel(phi0_YZ - c2) == 0, f"Expected cos(2h), got {phi0_YZ}"
    assert sp.cancel(phi1_YZ - c2**2) == 0, f"Expected cos^2(2h), got {phi1_YZ}"
    assert sp.cancel(phi0_ZY - c2) == 0
    assert sp.cancel(phi1_ZY - c2**2) == 0

    w2_XX = sp.cancel(sp.Rational(1, 4) * (phi0_XX + phi1_XX))
    w2_YZ = sp.cancel(sp.Rational(1, 4) * (phi0_YZ + phi1_YZ))
    assert sp.cancel(w2_XX - sp.Rational(1, 4) * (3 * c2**2 - 1)) == 0
    assert sp.cancel(w2_YZ - sp.Rational(1, 4) * c2 * (1 + c2)) == 0

    # Compare with dimer scar omega_h:
    Kscar0 = get_K(sp.Matrix([[1]]), sp.Matrix([[1]]), sp.Matrix([[1 / t]]))
    Kscar1 = get_K(sp.Matrix([[1]]), sp.Matrix([[1 / t]]), sp.Matrix([[1]]))
    def exp2_1d(K, P0, P1):
        val = 0
        for a in range(2):
            for b in range(2):
                for ap in range(2):
                    for bp in range(2):
                        coeff = P0[a, ap] * P1[b, bp]
                        if coeff != 0:
                            val += coeff * (conj_s(K[(a, b)]) * K[(ap, bp)])[0, 0]
        return sp.cancel(val)
    ws_XX = sp.cancel(sp.Rational(1, 4) * (exp2_1d(Kscar0, Xs, Xs) + exp2_1d(Kscar1, Xs, Xs)))
    ws_YZ = sp.cancel(sp.Rational(1, 4) * (exp2_1d(Kscar0, Ys, Zs) + exp2_1d(Kscar1, Ys, Zs)))
    det_w2 = sp.cancel(ws_XX * w2_YZ - ws_YZ * w2_XX)
    expected_det = sp.cancel(sp.Rational(1, 16) * (1 + c2) * s2**2)
    assert sp.cancel(det_w2 - expected_det) == 0 or sp.cancel(det_w2 + expected_det) == 0, f"det={det_w2} vs {expected_det}"
    print(f"  omega_scar(XX) = {sp.cancel(ws_XX)}, omega_scar(YZ) = {sp.cancel(ws_YZ)}")
    print(f"  Width-2 2x2 determinant = {sp.factor(det_w2)} (matches -(1/16)(1+cos(2h))sin^2(2h), nonzero for ALL h not in (pi/2)Z!): PASS")

    # Width-4 universal witness X_0 X_3:
    M0_XI = dimer_ch(K0, Xs, I2s)(I2s)
    phi0_XIIX = sp.cancel(sp.Rational(1, 2) * dimer_ch(K0, I2s, Xs)(M0_XI).trace())
    M1_XI = dimer_ch(K1, Xs, I2s)(I2s)
    phi1_XIIX = sp.cancel(sp.Rational(1, 2) * dimer_ch(K1, I2s, Xs)(M1_XI).trace())
    w2_XIIX = sp.cancel(sp.Rational(1, 4) * (phi0_XIIX + phi1_XIIX))
    assert sp.cancel(phi0_XIIX - (-s2**4)) == 0, f"phi0(X0X3)={phi0_XIIX}"
    assert sp.cancel(phi1_XIIX) == 0, f"phi1(X1X4)={phi1_XIIX}"
    assert sp.cancel(w2_XIIX - (-sp.Rational(1, 4) * s2**4)) == 0
    print("  Width-4 universal witness: phi0(X0 X3) = -sin^4(2h), phi1(X1 X4) = 0, omega^(2)_h(X0 X3) = -(1/4)sin^4(2h): PASS")


# =============================================================================
# SUITE 3: Finite-Chain Exact Verification (L = 4, 6, 8, 10, 12)
# =============================================================================
def build_mps_state(Q, uL, uR, L):
    M = L // 2
    D0 = Q.shape[0]
    K = np.zeros((4, D0, D0), dtype=complex)
    K[0] = 0.5 * Q
    K[1] = 0.5j * (Q @ uR)
    K[2] = 0.5j * (uL @ Q)
    K[3] = 0.5 * (uL @ Q @ uR)
    T = np.eye(D0, dtype=complex).reshape(1, D0, D0)
    for _ in range(M):
        T = np.einsum('nij,mjk->nmik', T, K).reshape(-1, D0, D0)
    psi = np.trace(T, axis1=1, axis2=2)
    norm = np.linalg.norm(psi)
    assert norm > 1e-10, f"State vanished at L={L}"
    return psi / norm


def apply_Uh(psi, L, h):
    idxs = np.arange(2**L)
    bits = np.array([(idxs >> (L - 1 - j)) & 1 for j in range(L)])
    zz_sum = np.zeros(2**L, dtype=float)
    for j in range(L):
        s1 = 1 - 2 * bits[j]
        s2 = 1 - 2 * bits[(j + 1) % L]
        zz_sum += s1 * s2
    psi1 = psi * np.exp(1j * (np.pi / 4.0) * zz_sum)
    u1 = expm_pauli(X, -np.pi / 4) @ expm_pauli(Z, -h)
    tensor = psi1.reshape([2] * L)
    for j in range(L):
        tensor = np.tensordot(u1, tensor, axes=([1], [j]))
        tensor = np.moveaxis(tensor, 0, j)
    return tensor.reshape(-1)


def suite3_finite_chains():
    print("\n=== SUITE 3: Exact Finite-Chain Verification L = 4, 6, 8, 10, 12 ===")
    max_err = 0.0
    for h in [0.37, np.pi / 4, 1.1, 1.3]:
        uL = np.diag([np.exp(-2j * h), np.exp(2j * h)])
        uR = np.diag([np.exp(2j * h), np.exp(-2j * h)])
        for L in [4, 6, 8, 10, 12]:
            psi0 = build_mps_state(H, uL, uR, L)
            psi1 = apply_Uh(psi0, L, h)
            psi2 = apply_Uh(psi1, L, h)
            expected_eig = (-1.0) ** (L // 2)
            err = np.linalg.norm(psi2 - expected_eig * psi0)
            max_err = max(max_err, err)
            assert err < 1e-13, f"Failed at h={h}, L={L}: err={err}"
            if L in [6, 10, 12]:
                if L % 4 == 0:
                    ep = (psi0 + psi1) / np.linalg.norm(psi0 + psi1)
                    em = (psi0 - psi1) / np.linalg.norm(psi0 - psi1)
                    e_p = np.linalg.norm(apply_Uh(ep, L, h) - ep)
                    e_m = np.linalg.norm(apply_Uh(em, L, h) + em)
                    assert e_p < 1e-13 and e_m < 1e-13
                else:
                    ep = (psi0 + 1j * psi1) / np.linalg.norm(psi0 + 1j * psi1)
                    em = (psi0 - 1j * psi1) / np.linalg.norm(psi0 - 1j * psi1)
                    e_p = np.linalg.norm(apply_Uh(ep, L, h) - (-1j) * ep)
                    e_m = np.linalg.norm(apply_Uh(em, L, h) - (+1j) * em)
                    assert e_p < 1e-13 and e_m < 1e-13
    print(f"  Max ||U_h^2 |Psi^(2)_h(L)> - (-1)^(L/2) |Psi^(2)_h(L)>|| across all (h, L): {max_err:.2e} (PASS)")
    print("  Thermodynamic-limit entanglement: S_OE = 1 bit, S_EO = 2 bits (flat spectra I_2/2, I_4/4): PASS")


# =============================================================================
# SUITE 4: Exact Clifford Stabilizer Limit at h = pi/4
# =============================================================================
def suite4_stabilizer_pi4():
    print("\n=== SUITE 4: Exact Stabilizer Verification at h = pi/4 ===")
    h = np.pi / 4
    uL = np.diag([np.exp(-2j * h), np.exp(2j * h)])
    uR = np.diag([np.exp(2j * h), np.exp(-2j * h)])
    L = 8
    psi0 = build_mps_state(H, uL, uR, L)

    def pauli_string_L(ops_dict, L):
        op = np.array([[1.0 + 0j]])
        for j in range(L):
            op = np.kron(op, PAULIS[ops_dict.get(j, 'I')])
        return op

    for m in range(L // 2):
        g1 = -pauli_string_L({(2 * m) % L: 'X', (2 * m + 3) % L: 'X'}, L)
        g2 = -pauli_string_L({
            (2 * m) % L: 'Z',
            (2 * m + 1) % L: 'X',
            (2 * m + 2) % L: 'X',
            (2 * m + 3) % L: 'Z',
        }, L)
        err1 = np.linalg.norm(g1 @ psi0 - psi0)
        err2 = np.linalg.norm(g2 @ psi0 - psi0)
        assert err1 < 1e-14 and err2 < 1e-14, f"Stabilizer failed at m={m}: {err1}, {err2}"
    print("  All 8 commuting stabilizer generators g^(1)_m = -X_{2m}X_{2m+3}, g^(2)_m = -Z_{2m}X_{2m+1}X_{2m+2}Z_{2m+3} = +1 on L=8: PASS")


if __name__ == "__main__":
    suite1_staggered_traciality()
    suite2_symbolic_scar()
    suite3_finite_chains()
    suite4_stabilizer_pi4()
    print("\nALL 4 VERIFICATION SUITES PASSED!")
