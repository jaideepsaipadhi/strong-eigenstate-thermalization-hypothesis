import sympy as sp
z,w=sp.symbols('z w')  # z=e^{ih}, w=e^{i theta}; conj(z)=1/z, conj(w)=1/w
I=sp.I; r2=sp.sqrt(2)
def cj(e): return sp.conjugate(e).subs({sp.conjugate(z):1/z,sp.conjugate(w):1/w})
X=sp.Matrix([[0,1],[1,0]]); I2=sp.eye(2)
F=sp.diag(1/z,z); K=(I2-I*X)/r2; G=K*F
D=sp.diag(*[sp.exp(-I*sp.pi/4*s) for s in (1,-1,-1,1)])
def kron(*ms):
  out=ms[0]
  for m in ms[1:]: out=sp.kronecker_product(out,m)
  return out
Iin=kron(D,I2)*kron(I2,D)
e={1:sp.Matrix([1,1])/r2,-1:sp.Matrix([1,-1])/r2}
al=sp.Matrix([1,w])/r2
Fd=sp.diag(z,1/z)
res={}
for E in (1,-1):
  for Ep in (1,-1):
    R=(I2+I*E*X)/r2*K
    mu=Fd*e[Ep]; be=Fd*e[E]
    lhs=Iin*kron(e[E],G*mu,R*F*al)
    rhs=kron(G,G,G)*Iin.H*kron(al,mu,be)
    rhs=rhs.applyfunc(lambda x: x.subs({sp.conjugate(z):1/z,sp.conjugate(w):1/w}))
    ov=sp.simplify(sum(cj(rhs[i])*lhs[i] for i in range(8)))
    m2=sp.simplify(sp.expand(ov*cj(ov)))
    print('eps',E,'eps_p',Ep,' |overlap|^2 =',sp.factor(m2))
