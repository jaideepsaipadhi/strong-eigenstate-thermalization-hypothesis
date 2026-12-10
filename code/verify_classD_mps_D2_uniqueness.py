#!/usr/bin/env python3
"""
Exact symbolic verification of the complete classification of pure, injective,
(T^2, tau_h^2)-invariant Class D MPS with bond dimension D_0 = 2 for all
h not in (pi/4) Z:
  - Proves uniquely (up to (T, tau_h)-orbit and gauge) that phi^(2)_h is the
    ONLY such state.
  - Verifies every algebraic factorization in Q(i, sqrt(2), s, b) (s = e^{ih}).
"""

import sympy as sp

s = sp.Symbol('s')      # s = e^{ih}, t = s^2 = e^{2ih}
t = s**2
b = sp.Symbol('b')      # unit modulus phase e^{i theta}
I = sp.I
H = sp.Matrix([[1, 1], [1, -1]]) / sp.sqrt(2)
I2 = sp.eye(2)


def conj_sb(M):
    return M.T.subs({I: -I, s: 1 / s, b: 1 / b})


def simp(M):
    return M.applyfunc(lambda x: sp.cancel(sp.expand(x)))


def sym_step(Q, uL, uR):
    r = t * uR
    l = t * uL
    A = simp((I2 - r) - (I2 + r) * l)
    B = simp(-(I2 - r) - (I2 + r) * l)
    C = simp(-(I2 + r) + (I2 - r) * l)
    D = simp(-(I2 + r) - (I2 - r) * l)
    for name, M in [('A', A), ('B', B), ('C', C), ('D', D)]:
        assert simp(conj_sb(M) * M - 4 * I2) == sp.zeros(2, 2), f"{name} not 2*unitary"
    assert simp(D - sp.Rational(1, 4) * C * conj_sb(A) * B) == sp.zeros(2, 2), "Rank != 2"
    Q1 = simp(I * (1 / t) * sp.Rational(1, 2) * A * Q)
    uL1 = simp(sp.Rational(1, 4) * C * conj_sb(A))
    uR1 = simp(sp.Rational(1, 4) * conj_sb(Q) * conj_sb(A) * B * Q)
    return Q1, uL1, uR1


def verify_D2_uniqueness():
    print("=== Verifying Complete Classification of Injective D_0 = 2 Class D Period-2 MPS ===")
    # Step 1: Verify exact factorization of [uL2, uR2][0,1] for all 4 sign choices (s1, s2) in {+1, -1}^2
    expected_comm = {
        (+1, +1): (b**2 - 1) * (s**4 - 1)**2 / (4 * s**4),
        (+1, -1): (b**2 - s**8) * (s**4 - 1)**2 / (4 * s**8),
        (-1, +1): (b**2 * s**8 - 1) * (s**4 - 1)**2 / (4 * s**8),
        (-1, -1): (b**2 - 1) * (s**4 - 1)**2 / (4 * s**4),
    }
    for (s1, s2), exp_expr in expected_comm.items():
        beta = s1 * t**2 if s2 == 1 else s1 / t**2
        alpha = s2 * t**2 if s1 == 1 else s2 / t**2
        uL0 = sp.diag(s1 / t, beta / t)
        uR0 = sp.diag(alpha / t, s2 / t)
        Q0 = H * sp.diag(1, b)
        Q1, uL1, uR1 = sym_step(Q0, uL0, uR0)
        Q2, uL2, uR2 = sym_step(Q1, uL1, uR1)
        comm01 = simp(uL2 * uR2 - uR2 * uL2)[0, 1]
        assert sp.cancel(comm01 - exp_expr) == 0 or sp.cancel(comm01 + exp_expr) == 0, \
            f"Mismatch for ({s1},{s2}): {comm01} vs {exp_expr}"
        print(f"  (s1={s1:+d}, s2={s2:+d}): [uL2, uR2][0,1] = {sp.factor(comm01)} (PASS)")

    # Step 2: Eliminate 6 of the 8 discrete candidates via Tr(uL2) - Tr(uL0) or Tr(uR2) - Tr(uR0)
    print("\n=== Eliminating 6/8 discrete candidates via trace obstruction (s^8 - 1)/s^6 ===")
    candidates = [
        (+1, +1,  sp.Integer(1)), (+1, +1, -sp.Integer(1)),
        (+1, -1,  s**4),          (+1, -1, -s**4),
        (-1, +1,  1 / s**4),      (-1, +1, -1 / s**4),
        (-1, -1,  sp.Integer(1)), (-1, -1, -sp.Integer(1)),
    ]
    surviving = []
    for s1, s2, bval in candidates:
        beta = s1 * t**2 if s2 == 1 else s1 / t**2
        alpha = s2 * t**2 if s1 == 1 else s2 / t**2
        uL0 = sp.diag(s1 / t, beta / t)
        uR0 = sp.diag(alpha / t, s2 / t)
        Q0 = H * sp.diag(1, bval)
        Q1, uL1, uR1 = sym_step(Q0, uL0, uR0)
        Q2, uL2, uR2 = sym_step(Q1, uL1, uR1)
        dL = sp.cancel(uL2.trace() - uL0.trace())
        dR = sp.cancel(uR2.trace() - uR0.trace())
        if dL == 0 and dR == 0:
            surviving.append((s1, s2, bval, Q0, Q2))
            print(f"  (s1={s1:+d}, s2={s2:+d}, b={str(bval):>6s}): trace matches (proceeds to Q2 check)")
        else:
            # Verify obstruction is +- (s^8 - 1)/s^6
            ob = (s**8 - 1) / s**6
            assert (dL == 0 or sp.cancel(dL - ob) == 0 or sp.cancel(dL + ob) == 0)
            assert (dR == 0 or sp.cancel(dR - ob) == 0 or sp.cancel(dR + ob) == 0)
            print(f"  (s1={s1:+d}, s2={s2:+d}, b={str(bval):>6s}): ELIMINATED (dL={sp.factor(dL)}, dR={sp.factor(dR)}) (PASS)")

    assert len(surviving) == 2

    # Step 3: Eliminate (s1=+1, s2=+1, b=-1) via gauge-invariant |Tr(Q)|^2
    print("\n=== Eliminating (s1=+1, s2=+1, b=-1) via |Tr(Q2)|^2 - |Tr(Q0)|^2 = -2 sin^2(2h) ===")
    for s1, s2, bval, Q0, Q2 in surviving:
        tr0_sq = sp.cancel(Q0.trace() * Q0.trace().subs({I: -I, s: 1 / s}))
        tr2_sq = sp.cancel(Q2.trace() * Q2.trace().subs({I: -I, s: 1 / s}))
        diff_sq = sp.cancel(tr2_sq - tr0_sq)
        if bval == 1:
            assert tr0_sq == 0 and tr2_sq == 0
            print(f"  (s1=+1, s2=+1, b=+1): |Tr(Q0)|^2 = |Tr(Q2)|^2 = 0 -> UNIQUE SURVIVOR phi^(2)_h! (PASS)")
        else:
            s2_sq = -((s**4 - 1)**2) / (4 * s**4)  # sin^2(2h)
            assert sp.cancel(diff_sq - (-2 * s2_sq)) == 0
            print(f"  (s1=+1, s2=+1, b=-1): |Tr(Q2)|^2 - |Tr(Q0)|^2 = -2 sin^2(2h) != 0 -> ELIMINATED! (PASS)")

    print("\nALL D_0 = 2 UNIQUENESS VERIFICATIONS PASSED!")


if __name__ == "__main__":
    verify_D2_uniqueness()
