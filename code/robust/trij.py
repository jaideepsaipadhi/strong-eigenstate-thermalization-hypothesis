import numpy as np
from ring import U
from blocks import blk
from scipy.optimize import minimize
rng=np.random.default_rng(12);L=6;b,h=0.9,0.37
for k,p in ((3,1),(3,2),(3,3),(2,1),(2,3)):
    d=2**k
    def F(x):
        u=np.linalg.matrix_power(U(L,x[-1],b,h),p); s=blk(x[:d]+1j*x[d:2*d],L,k); return 1-abs(np.vdot(s,u@s))
    best=min((minimize(F,np.r_[rng.normal(size=2*d),J0],method='L-BFGS-B') for J0 in np.linspace(0.15,1.45,7)),key=lambda r:r.fun)
    print("k",k,"p",p,"J*",round(best.x[-1]%np.pi,4),f"{best.fun:.1e}",flush=True)
