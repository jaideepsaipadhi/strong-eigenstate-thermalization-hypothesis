import numpy as np
from scipy.optimize import minimize
def bound(h):
    c,s=np.cos(2*h),np.sin(2*h)
    def f(w):
        p,q,r,k=w
        m=0
        for e in(1,-1):
            for t in(1,-1):
                v=np.array([-r*e*s-k*t*s,-q-k*t*c,p+r*e*c]);m=max(m,np.linalg.norm(v))
        return m/(p+q+r+k)
    best=min((minimize(f,np.random.rand(4)+.1,method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-12,'maxiter':4000}) for _ in range(20)),key=lambda r:r.fun)
    return best.fun,best.x/best.x.sum()
for h in [0.1,0.3,0.5,0.7,0.9,1.1,1.3,1.5]:
    b,w=bound(h);c=abs(np.cos(2*h));print(h,round(b,5),np.round(w,3),round(np.sqrt((1+c)/(3+c)),5))
