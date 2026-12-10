# Unconditional bound on phi(Z_0) for (T^2,tau^2)-invariant states: |z| <= min_w lambda_max(sum_i w_i Q_i), Q_i in the orbit of Z_0.
import numpy as np,sys,time
from scipy.optimize import minimize
h=float(sys.argv[1]);L=10;D=2**L;c0=L//2            # centre site
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
d=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));ux=(np.eye(2)-1j*X)/np.sqrt(2);K=np.array([[1.]],complex)
for j in range(L):K=np.kron(K,ux)
U=K*d[None,:];U2=U@U;U2d=U2.conj().T
Zc=np.diag(zs[:,c0].astype(complex))
def shift(M,r):       # T^{r}: site j -> j+r, as matrix conjugation by permutation
    perm=np.zeros(D,int)
    for i in range(D):
        b=bits[i];perm[i]=int(''.join(map(str,np.roll(b,r))),2)
    P=np.zeros((D,D));P[perm,idx]=1;return P@M@P.T
tau2=lambda M:U2d@M@U2; tau2i=lambda M:U2@M@U2d
ops={(0,0):Zc,(0,1):tau2(Zc),(0,-1):tau2i(Zc)}
for t in (0,1,-1):
    for r in (1,-1):ops[(r,t)]=shift(ops[(0,t)],2*r)
ops[(0,2)]=tau2(ops[(0,1)]);ops[(0,-2)]=tau2i(ops[(0,-1)])
keys=list(ops);Q=[ (ops[k]+ops[k].conj().T)/2 for k in keys]
def lam(w):
    M=sum(wi*Qi for wi,Qi in zip(w,Q));return np.linalg.eigvalsh(M)[-1]
def f(x):
    w=x/np.sum(x) if abs(np.sum(x))>1e-9 else x;return lam(w)
out=[]
for sub,name in (([0],'Z0 alone'),([0,1,2],'+ tau^{+-2}'),(list(range(9)),'+ T^{+-2} shifts (9 ops)'),(list(range(11)),'+ tau^{+-4} (11 ops)')):
    Qs=[Q[i] for i in sub];n=len(sub)
    uni=np.linalg.eigvalsh(sum(Qs)/n)[-1]
    best=uni
    out.append('%s: %.4f'%(name,uni))
print('h=%.4f  bound on |phi(Z_0)|:  '%h+' | '.join(out))
