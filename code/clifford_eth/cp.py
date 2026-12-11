import pickle,sympy as sp
for nm in ('Z0Z1','X0','Z0'):
  order,tr,out=pickle.load(open(f'/tmp/th/aut_{nm}.pkl','rb'));Q=len(order)
  M=sp.zeros(Q,Q)
  for q in range(Q):
    for b in (0,1): M[q,tr[q][b]]+=1
  x=sp.symbols('x');print(nm,sp.factor(M.charpoly(x).as_expr()))
r=sp.nsolve(sp.Symbol('x')**3-sp.Symbol('x')**2-sp.Symbol('x')-0,0)  # placeholder
