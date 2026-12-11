import numpy as np, sys
sys.argv=['x','1.1','1','1','4','0']; exec(open('probe.py').read().split('best=1')[0])
rng=np.random.default_rng(1); best=(1,None)
for r in range(3):
  res=minimize(cost,rng.normal(size=4*p*D*D),method='L-BFGS-B',options={'maxiter':400})
  if res.fun<best[0]: best=(res.fun,res.x)
x=best[1]
for it in range(4):
  res=minimize(cost,x,method='BFGS',options={'maxiter':600,'gtol':1e-12}); x=res.x; print(it,res.fun,flush=True)
np.save('xD4.npy',x)
