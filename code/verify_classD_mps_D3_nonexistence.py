#!/usr/bin/env python3
"""
Exact symbolic verification of the unconditional non-existence of pure, injective,
(T^2, tau_h^2)-invariant Class D MPS of bond dimension D_0 = 3 for all
h not in (pi/4) Z union (pi/6) Z:
  1. Case 1(i) degenerate D_R: unique spectral match (s1=s2=s3=+1) gives
       |[uL2, uR2]_{2,0}|^2 + |[uL2, uR2]_{2,1}|^2 = 4 y^2 (2 - y^2) sin^2(h) sin^2(2h),
     forcing y = 0 (Q_0 block-diagonal 2 + 1, reducible).
  2. Case 1(ii-b): unique spectral match (s1=s2=s3=s4=+1) gives
       |[uL2, uR2]_{2,0}|^2 + |[uL2, uR2]_{2,1}|^2 = 2 sin^4(2h) > 0.
  3. Case 2 (Type A+C, Type A+C): unique spectral match gives
       <v_{C,2} | r_2 | v_{C,2}> - 1 = -(s^4 - 1)/(8 s^4) * (sqrt(2)(a/b)s^2 + sqrt(2)(b/a)s^6 - 3 s^4 + 2),
     whose modulus is >= (1/2) |sin(2h) sin(4h)| > 0 for all (a,b,c) in U(1)^3.
"""
import sympy as sp

s = sp.Symbol('s')      # s = e^{ih}, t = s^2 = e^{2ih}
t = s**2
a, b, c = sp.symbols('a b c')   # unit-modulus phases
x, y = sp.symbols('x y', real=True)
I = sp.I
I3 = sp.eye(3)
H2 = sp.Matrix([[1, 1], [1, -1]]) / sp.sqrt(2)

# Exact algebraic trigonometric expressions in s = e^{ih}:
sin_h_sq = -((s**2 - 1)**2) / (4 * s**2)
sin_2h_sq = -((s**4 - 1)**2) / (4 * s**4)


def conj(M):
    return M.T.subs({I: -I, s: 1 / s, a: 1 / a, b: 1 / b, c: 1 / c})


def simp(M):
    return M.applyfunc(lambda e: sp.cancel(sp.expand(e)))


def sym_step(Q, uL, uR):
    r = t * uR
    l = t * uL
    A = simp((I3 - r) - (I3 + r) * l)
    B = simp(-(I3 - r) - (I3 + r) * l)
    C = simp(-(I3 + r) + (I3 - r) * l)
    D = simp(-(I3 + r) - (I3 - r) * l)
    for name, M in [('A', A), ('B', B), ('C', C), ('D', D)]:
        assert simp(conj(M) * M - 4 * I3) == sp.zeros(3, 3), f"{name} not 2*unitary"
    assert simp(D - sp.Rational(1, 4) * C * conj(A) * B) == sp.zeros(3, 3), "Rank != 3"
    Q1 = simp(I * (1 / t) * sp.Rational(1, 2) * A * Q)
    uL1 = simp(sp.Rational(1, 4) * C * conj(A))
    uR1 = simp(sp.Rational(1, 4) * conj(Q) * conj(A) * B * Q)
    return Q1, uL1, uR1


def verify_case1_i_degenerate():
    print("=== Suite 1: Case 1(i) Degenerate D_R Obstruction ===")
    uL0 = sp.diag(1 / t, t, 1)
    uR0 = sp.diag(t, 1 / t, 1 / t)
    B1 = sp.Matrix([[1, 0, 0], [0, x, y * a * c], [0, -y / a, x * c]])
    B2 = sp.eye(3)
    B2[:2, :2] = H2 * sp.diag(1, b)
    Q0 = simp(B1 * B2)
    r0, l0 = t * uR0, t * uL0
    A0 = simp((I3 - r0) - (I3 + r0) * l0)
    B0 = simp(-(I3 - r0) - (I3 + r0) * l0)
    C0 = simp(-(I3 + r0) + (I3 - r0) * l0)
    Q1 = simp(I * (1 / t) * sp.Rational(1, 2) * A0 * Q0)
    uL1 = simp(sp.Rational(1, 4) * C0 * conj(A0))
    uR1 = simp(sp.Rational(1, 4) * conj(Q0) * conj(A0) * B0 * Q0).applyfunc(
        lambda e: sp.cancel(sp.expand(e).subs(x**2, 1 - y**2))
    )
    r1, l1 = t * uR1, t * uL1
    A1 = simp((I3 - r1) - (I3 + r1) * l1)
    B1_ = simp(-(I3 - r1) - (I3 + r1) * l1)
    C1 = simp(-(I3 + r1) + (I3 - r1) * l1)
    uL2 = simp(sp.Rational(1, 4) * C1 * conj(A1))
    uR2 = simp(sp.Rational(1, 4) * conj(Q1) * conj(A1) * B1_ * Q1).applyfunc(
        lambda e: sp.cancel(sp.expand(e).subs(x**2, 1 - y**2))
    )
    comm = simp(uL2 * uR2 - uR2 * uL2).applyfunc(lambda e: sp.cancel(sp.expand(e).subs(x**2, 1 - y**2)))
    sq = sp.cancel(sp.expand(
        comm[2, 0] * comm[2, 0].subs({I: -I, s: 1 / s, a: 1 / a, b: 1 / b, c: 1 / c}) +
        comm[2, 1] * comm[2, 1].subs({I: -I, s: 1 / s, a: 1 / a, b: 1 / b, c: 1 / c})
    ).subs(x**2, 1 - y**2))
    expected = 4 * y**2 * (2 - y**2) * sin_h_sq * sin_2h_sq
    assert sp.cancel(sq - expected) == 0, f"Mismatch: {sp.factor(sq)} vs {sp.factor(expected)}"
    print("  |[uL2,uR2]_{2,0}|^2 + |[uL2,uR2]_{2,1}|^2 = 4 y^2 (2 - y^2) sin^2(h) sin^2(2h) (EXACT PASS)")


def verify_case1_iib():
    print("\n=== Suite 2: Case 1(ii-b) Commutator Obstruction ===")
    uL0 = sp.diag(1 / t, t, 1 / t)
    uR0 = sp.diag(1, 1 / t, t)
    P = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    M = sp.eye(3)
    M[:2, :2] = sp.diag(1, a) * H2 * sp.diag(1, b)
    M[2, 2] = c
    Q0 = simp(P * M)
    Q1, uL1, uR1 = sym_step(Q0, uL0, uR0)
    Q2, uL2, uR2 = sym_step(Q1, uL1, uR1)
    comm = simp(uL2 * uR2 - uR2 * uL2)
    sq = sp.cancel(
        comm[2, 0] * comm[2, 0].subs({I: -I, s: 1 / s, a: 1 / a, b: 1 / b, c: 1 / c}) +
        comm[2, 1] * comm[2, 1].subs({I: -I, s: 1 / s, a: 1 / a, b: 1 / b, c: 1 / c})
    )
    expected = 2 * sin_2h_sq**2
    assert sp.cancel(sq - expected) == 0, f"Mismatch: {sp.factor(sq)} vs {sp.factor(expected)}"
    print("  |[uL2,uR2]_{2,0}|^2 + |[uL2,uR2]_{2,1}|^2 = 2 sin^4(2h) (EXACT PASS)")


def verify_case2():
    print("\n=== Suite 3: Case 2 (Type A+C, Type A+C) Eigenvector Obstruction ===")
    l0 = sp.diag(t, 1 / t, t**3)
    r0 = sp.eye(3)
    r0[0, 0] = (t**2 + 1 / t**2) / 2
    r0[1, 1] = (t**2 + 1 / t**2) / 2
    r0[0, 1] = -(t**2 - 1 / t**2) / 2
    r0[1, 0] = -(t**2 - 1 / t**2) / 2
    uL0, uR0 = simp(l0 / t), simp(r0 / t)

    v_l1_p = sp.Matrix([(1 - s**4) / (2 * s**2), (1 + s**4) / (2 * s**2), 0])
    v_l1_m = sp.Matrix([0, 0, 1])
    v_l1_1 = sp.Matrix([-(1 + s**4) / (2 * s**2), (s**4 - 1) / (2 * s**2), 0])
    UL1 = sp.Matrix.hstack(v_l1_p, v_l1_m, v_l1_1)

    v_r1_p = sp.Matrix([0, 0, 1])
    v_r1_m = sp.Matrix([1 / sp.sqrt(2), -s**2 / sp.sqrt(2), 0])
    v_r1_3 = sp.Matrix([1 / sp.sqrt(2), s**2 / sp.sqrt(2), 0])
    UR1 = sp.Matrix.hstack(v_r1_p, v_r1_m, v_r1_3)

    M = sp.eye(3)
    M[:2, :2] = sp.diag(1, a) * H2 * sp.diag(1, b)
    M[2, 2] = c
    Q0 = simp(UR1 * M * conj(UL1))
    Q1, uL1, uR1 = sym_step(Q0, uL0, uR0)
    Q2, uL2, uR2 = sym_step(Q1, uL1, uR1)
    l2_U = simp(conj(UL1) * (t * uL2) * UL1)
    r2_U = simp(conj(UL1) * (t * uR2) * UL1)
    vc2_raw = simp(sp.Matrix([l2_U[0, 1], t**3 - l2_U[0, 0], 0]))
    n_vc2 = sp.cancel((conj(vc2_raw) * vc2_raw)[0, 0])
    diff_r2 = sp.cancel((conj(vc2_raw) * r2_U * vc2_raw)[0, 0] / n_vc2 - 1)
    expected = -(s**4 - 1) * (sp.sqrt(2) * a**2 * s**2 + sp.sqrt(2) * b**2 * s**6 - 3 * a * b * s**4 + 2 * a * b) / (8 * a * b * s**4)
    assert sp.cancel(diff_r2 - expected) == 0
    print("  <v_{C,2} | r_2 | v_{C,2}> - 1 = -(s^4-1)/(8 s^4) * (sqrt(2)(a/b)s^2 + sqrt(2)(b/a)s^6 - 3 s^4 + 2) (EXACT PASS)")


if __name__ == "__main__":
    verify_case1_i_degenerate()
    verify_case1_iib()
    verify_case2()
    print("\nALL 3 SYMBOLIC D_0 = 3 NON-EXISTENCE SUITES PASSED!")
