import numpy as np
from ring import U
from blocks import blk
from scipy.optimize import minimize
import sys
J,b,h=map(float,sys.argv[1:4])
rng=np.random.default_rng(7)
for L in (6,8,10):
    u=U(L,J,b,h); u2=u@u
    f=lambda p: 1-abs(np.vdot(s:=blk(p[:4]+1j*p[4:],L,2),u2@s))
    r=min((minimize(f,rng.normal(size=8),method='BFGS',options=dict(gtol=1e-12)) for _ in range(15)),key=lambda r:r.fun)
    print(L,f"{r.fun:.2e}",flush=True)
