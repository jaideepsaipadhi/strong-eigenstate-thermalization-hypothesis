import numpy as np,sys
from scipy.linalg import null_space
from ring import U
L=int(sys.argv[1]);b,h=float(sys.argv[2]),float(sys.argv[3])
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
zz=sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L))/L
u0=U(L,np.pi/4,b,h)
lam=np.linalg.eigvals(u0);th=np.sort(np.angle(lam))
# find most degenerate eigenvalues robustly
vals,cnt=np.unique(np.round(th,6),return_counts=True)
best=0
for v in vals[cnt>2]:
    lv=lam[np.argmin(abs(np.angle(lam)-v))]
    Uu,sv,Vh=np.linalg.svd(u0-lv*np.eye(n));Q=Vh[sv<1e-6].conj().T
    if Q.shape[1]==0: continue
    C=Q.conj().T@(zz[:,None]*Q);e=np.linalg.eigvalsh((C+C.conj().T)/2)
    best=max(best,abs(e).max())
T=np.tan(np.pi/4-b);B=np.tan(h)*(1-T);d=((1+T)**2+4*T-B**2)/((1-T)**2+B**2)
print(f"b={b} h={h} T={T:.3f} beta={B:.3f} 4T-b^2={4*T-B**2:.3f} d/2={d/2:.3f} cos2h/2={np.cos(2*h)/2:.3f} extremeZZ={best:.4f}",flush=True)
