# Exact symbolic check of the bond-dimension-two scar (paper 4, Theorem phi2).
import sympy as sp
h=sp.symbols('h',real=True); I=sp.I; e=lambda t: sp.exp(I*t)
Hd=sp.Matrix([[1,1],[1,-1]])/sp.sqrt(2)
eZ=lambda t: sp.diag(e(-t),e(t)); eX=lambda t: sp.Matrix([[sp.cos(t),-I*sp.sin(t)],[-I*sp.sin(t),sp.cos(t)]])
M1=sp.Matrix([[e(-h),-I*e(h)],[-I*e(-h),e(h)]])/sp.sqrt(2)   # = e^{-i pi/4 X} e^{-ihZ}
def N(uL,uR,Q): return {(c,d):sum(((-I*M1[c,b]*M1[d,a]*I**(b^a)*(-1)**(b+a))*Q*uR**b*uL**a for b in (0,1) for a in (0,1)),sp.zeros(2)) for c in (0,1) for d in (0,1)}
z=lambda A: all(sp.simplify(sp.expand(x.rewrite(sp.exp)))==0 for x in A)
uL,uR,Q=eZ(2*h),eZ(-2*h),Hd
K0={(a,b):sp.Rational(1,2)*I**(a^b)*uL**a*Q*uR**b for a in (0,1) for b in (0,1)}
uL1=e(-2*h)*eX(-2*h); uR1=e(-2*h)*eZ(2*h); Q1=I*e(2*h)*Hd
N1=N(uL,uR,Q); K1={(a,b):sp.Rational(1,2)*I**(a^b)*uL1**a*Q1*uR1**b for a in (0,1) for b in (0,1)}
print("first step closed form:",all(z(sp.Rational(1,2)*N1[k]-K1[k]) for k in K1))
N2=N(uL1,uR1,Q1); V=eX(h)*eZ(-h)
print("second step K2 = -V K0 V^{-1}:",all(z(sp.Rational(1,2)*N2[k]*V+V*K0[k]) for k in K0))
