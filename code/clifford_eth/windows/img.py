import pickle,sympy as sp
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
y=sp.symbols('y')
A=sp.Matrix(4,4,lambda r,c: sum(y**e for e in M[r][c]))
def vec(p):
  v=[0]*4
  for i,ch in enumerate(p):
    cell,q=divmod(i,2)
    if ch in 'XY': v[q]+=y**cell
    if ch in 'ZY': v[2+q]+=y**cell
  return sp.Matrix(v)
def mod2(e):
  e=sp.together(e); n,d=sp.fraction(e)
  n=sp.Poly(sp.expand(n*y**60),y,modulus=2); d=sp.Poly(sp.expand(d*y**60),y,modulus=2)
  g=sp.gcd(n,d); return sp.div(n,g)[0], sp.div(d,g)[0]
for name,B in (('1+M',sp.eye(4)+A),('1+M^2',sp.eye(4)+A*A),('M+M^-1',A+A.inv())):
  Bi=B.adjugate(); dt=sp.expand(B.det())
  for s in ('IXIYYZY','IYXIYYZ','IXXZXIX','XIYYZY'):
    u=(Bi*vec(s)).applyfunc(lambda e: sp.expand(e))
    dens=[mod2(sp.expand(ui)/dt)[1] for ui in u]
    print(name,s,'u polynomial?',all(d.degree()==0 or d.is_monomial for d in dens))
