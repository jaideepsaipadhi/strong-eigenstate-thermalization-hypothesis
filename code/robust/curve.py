import numpy as np
from ring import U
from blocks import blk
from scipy.optimize import minimize
rng=np.random.default_rng(9); L=6
def F(p,b,h):
    J=p[8]; u=U(L,J,b,h); s=blk(p[:4]+1j*p[4:8],L,2); return 1-abs(np.vdot(s,u@(u@s)))
for b,h in [(0.9,0.37),(0.7,0.2),(1.2,0.5)]:
    best=None
    for J0 in np.linspace(0.1,1.5,8):
        r=minimize(F,np.r_[rng.normal(size=8),J0],args=(b,h),method='BFGS',options=dict(gtol=1e-13))
        if best is None or r.fun<best.fun: best=r
    print(b,h,"J*",round(best.x[8],6),f"{best.fun:.2e}",flush=True)
