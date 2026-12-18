import numpy as np
from ring import *
from scipy.optimize import minimize
L=8;b,h=0.3,0.37
u=U(L,np.pi/4,b,h);u2=u@u;rng=np.random.default_rng(3)
f=lambda p: 1-abs(np.vdot(d:=dimer(p[:4]+1j*p[4:],L),u2@d))
r=min((minimize(f,rng.normal(size=8),method='BFGS') for _ in range(20)),key=lambda r:r.fun)
psi=dimer(r.x[:4]+1j*r.x[4:],L); phi=u@psi
def schmidt(v,cut):  # cut after first `cut` kron-factors (top sites)
    return np.round(np.linalg.svd(v.reshape(2**cut,-1),compute_uv=False)[:5],4)
print(r.fun)
for c in range(1,5): print(c,"psi",schmidt(psi,c),"Upsi",schmidt(phi,c))
# is Upsi translate of a dimer state? check shift-by-1
