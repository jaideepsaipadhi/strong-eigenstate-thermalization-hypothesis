# Weyl differencing check: |<0|U_h^t|0>|^2 <= 2^{-L} * Z_D(h),
# Z_D = sum over d subset of grid (L x (t-1), periodic in space) with every vertex OUTSIDE d having an even number of nbrs in d,
# weight |cos 2h|^{#in-d vertices with even #nbrs in d} * |sin 2h|^{#in-d vertices with odd #nbrs in d}
import numpy as np, sys, itertools
exec(open('echo.py').read().split("for h in")[0].replace('for _ in range(n):\n        v=ph*v','for _ in range(T):\n        v=ph*v').replace('def run(n,h,basis):','def run(n,h,basis,T):'))
def ZD(L,t,h):
    R=t-1; n=L*R
    nb=[[] for _ in range(n)]
    for r in range(R):
        for j in range(L):
            k=r*L+j
            nb[k]+= [r*L+(j+1)%L, r*L+(j-1)%L]
            if r>0: nb[k].append((r-1)*L+j)
            if r<R-1: nb[k].append((r+1)*L+j)
    c,s=abs(np.cos(2*h)),abs(np.sin(2*h)); tot=0.0; cnt=0
    for m in range(1<<n):
        ok=True; e=o=0
        for k in range(n):
            par=sum((m>>q)&1 for q in nb[k])&1
            if (m>>k)&1:
                if par: o+=1
                else: e+=1
            elif par: ok=False; break
        if ok: tot+=c**e*s**o; cnt+=1
    return tot,cnt
for L,t in [(3,3),(4,3),(4,4),(5,4),(4,5)]:
    for h in (0.0,0.3,0.7,np.pi/4,1.1):
        A=run(L,h,'Z',t); z,cnt=ZD(L,t,h)
        print(f'L={L} t={t} h={h:.3f} |A|^2={A**2:.4e} bound 2^-L*Z_D={z/2**L:.4e} ok={A**2<=z/2**L+1e-12} |D|={cnt}',flush=True)
