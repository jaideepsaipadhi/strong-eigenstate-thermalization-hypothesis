import numpy as np
from ring import U
from scipy.optimize import minimize
exec(open('mps.py').read().split('rng=')[0].split('def mps')[1].join(['def mps','']) if False else '')
from mps import mps
J,b,h=0.6,0.9,0.37;L=8
u=U(L,J,b,h);rng=np.random.default_rng(1)
f=lambda x: 1-abs(np.vdot(s:=mps(x,L,1,2),u@s))
best=None
for _ in range(10):
    r=minimize(f,rng.normal(size=16),method='L-BFGS-B')
    r=minimize(f,r.x,method='BFGS',options=dict(gtol=1e-14,maxiter=20000))
    if best is None or r.fun<best.fun: best=r
print("refined",f"{best.fun:.2e}")
s=mps(best.x,L,1,2)
for c in (1,2,3,4): print("cut",c,np.round(np.linalg.svd(s.reshape(2**c,-1),compute_uv=False)[:5],5))
np.save('mpsx.npy',best.x)
