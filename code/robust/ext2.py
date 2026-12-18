import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
D=expm(-1j*np.pi/4*np.kron(Z,Z))
def bl(x):x=x/np.linalg.norm(x);return np.round([np.vdot(x,M@x).real for M in (X,Y,Z)],4)
def st(th,ph): return np.array([np.cos(th/2),np.exp(1j*ph)*np.sin(th/2)])
def C(x):x=x/np.linalg.norm(x);return abs(x@np.kron(Y,Y)@x)
for b,h in [(0.3,0.37),(0.3,1.0),(0.6,0.37)]:
    k=expm(-1j*b*X);F=expm(-1j*h*Z);W=D@np.kron(k,k)@D
    def f(p):
        u=st(*p); v=X@u; y=W@np.kron(F@v,F@u)
        U_,s,Vh=np.linalg.svd(y.reshape(2,2)); a,c=U_[:,0],Vh[0].conj()
        y2=W@np.kron(F@c,F@a); return C(y)+ (1-abs(np.vdot(np.kron(u,v),y2)))
    r=min((minimize(f,np.random.rand(2)*3,method='Nelder-Mead',options=dict(xatol=1e-12,fatol=1e-14)) for _ in range(30)),key=lambda r:r.fun)
    u=st(*r.x); y=W@np.kron(F@X@u,F@u);U_,s,Vh=np.linalg.svd(y.reshape(2,2))
    print(b,h,f"{r.fun:.1e}","u",bl(u),"Fu",bl(F@u),"a",bl(U_[:,0]),"c",bl(Vh[0].conj()))
