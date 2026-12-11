import sys,numpy as np
src=open('gD2.py').read(); exec(src.split("rng=np.random")[0])
rng=np.random.default_rng(1); hits=[]
for r in range(8):
  res=minimize(cost,rng.normal(size=8*Dd*Dd),method='L-BFGS-B',options={'maxiter':500})
  if res.fun<1e-6: hits.append(res.x)
x=hits[1]
for it in range(3):
  res=minimize(cost,x,method='BFGS',options={'gtol':1e-14,'maxiter':2000}); x=res.x; print('L=8 refined infid',res.fun)
np.save('hit2.npy',x)
N=build(x); Ne={(a,b):(1j)**(-(a^b))*N[(a,b)] for a in (0,1) for b in (0,1)}
print('ClassD fac err after refine',np.linalg.norm(Ne[1,1]-Ne[1,0]@np.linalg.inv(Ne[0,0])@Ne[0,1])/np.linalg.norm(Ne[1,1]))
