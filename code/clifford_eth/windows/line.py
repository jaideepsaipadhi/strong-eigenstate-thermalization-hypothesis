exec(open('/tmp/cl/krylov.py').read().split('for p in ()')[0])
J=sp.Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
for p in ('IXIYYZY','IYXIYYZ'):
  v=vecp(p);cols=[v]
  for _ in range(2): cols.append((A*cols[-1]).applyfunc(sp.expand))
  Mt=sp.Matrix.hstack(*[J*c for c in cols]).T  # 3x4, rows (Jc)^T ; u with Mt u =0
  # kernel via 3x3 minors (generalized cross product)
  u=sp.Matrix([(-1)**i*Mt.extract([0,1,2],[j for j in range(4) if j!=i]).det() for i in range(4)])
  u=u.applyfunc(lambda e: P2(e).as_expr()/y**80)
  Mu=(A*u).applyfunc(sp.expand)
  # find lambda: ratio of first nonzero comps
  i=[k for k in range(4) if u[k]!=0][0]
  lam=sp.cancel(Mu[i]/u[i])
  ok=all(P2(sp.expand(sp.cancel(Mu[k]-lam*u[k])*sp.denom(sp.cancel(Mu[k]-lam*u[k])))).is_zero for k in range(4))
  print(p,'u=',list(u),'\n  lambda=',lam,'eigen ok',ok)
  Fy=lambda e: P2(sp.expand(e*y**20))
  for k in range(4):
    if u[k]!=0:
      a,b=Fy(Mu[k]),Fy(u[k]); q,r=sp.div(a,b); print('  comp',k,'Mu/u =',q.as_expr(),'rem0',r.is_zero)
