import numpy as np
from ring import *
from scipy.optimize import minimize
Yp=np.array([[0,-1j],[1j,0]])
D=expm(-1j*np.pi/4*np.kron(Z,Z))
def bloch(x):x=x/np.linalg.norm(x);return np.round([np.vdot(x,M@x).real for M in (X,Yp,Z)],3)
def sv(m):
    s=np.linalg.svd(m.reshape(2,2));return s
L=6
for b,h in [(0.3,0.37),(0.3,1.0),(0.6,0.37),(1.1,0.37),(np.pi/4,0.37)]:
    u=U(L,np.pi/4,b,h);u2=u@u;rng=np.random.default_rng(3)
    f=lambda p: 1-abs(np.vdot(d:=dimer(p[:4]+1j*p[4:],L),u2@d))
    sols=[]
    for _ in range(40):
        r=minimize(f,rng.normal(size=8),method='BFGS')
        if r.fun<1e-8:
            A=r.x[:4]+1j*r.x[4:];B=D@A;U_,s,Vh=np.linalg.svd(B.reshape(2,2))
            sols.append((round(s[1]/s[0],3),tuple(bloch(U_[:,0])),tuple(bloch(Vh[0].conj()))))
    print(b,h,sorted(set(sols))[:6])
