import pickle,sympy as sp
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
y,t=sp.symbols('y t')
A=sp.Matrix(4,4,lambda r,c: sum(y**e for e in M[r][c]))
def red(e):
  e=sp.expand(e*y**200); p=sp.Poly(e,y,t,modulus=2); return sp.expand(p.as_expr()/y**200)
ch=red((t*sp.eye(4)-A).det())
print('charpoly M:',sp.collect(ch,t))
