import sympy as sp
y,t,u=sp.symbols('y t u')
c3=y**2+y+1+y**-2;c2=y**3+y**-3;c1=y**2+1+y**-1+y**-2
chiN=sp.expand((t+1)**4+c3*(t+1)**3+c2*(t+1)**2+c1*(t+1)+1)
for k in range(4):
  a=sp.expand(chiN.coeff(t,k)*y**3)
  P=sp.Poly(sp.expand(a.subs(y,u+1)),u,modulus=2)
  print('a%d * y^3 in u:'%k,P.as_expr())
