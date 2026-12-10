import numpy as np
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
def spec(L,J,h=1.1,b=0.6):
    D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*(J*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));u=expm(-1j*b*X);K=np.array([[1.]],complex)
    for j in range(L):K=np.kron(K,u)
    return np.linalg.eigvals(K*d[None,:])
def big(mu,k):
    ang=np.sort(np.angle(mu**k*np.exp(0.3j)));run=1;bg=1
    for a_,b_ in zip(ang[:-1],ang[1:]):
        run=run+1 if b_-a_<1e-8 else 1;bg=max(bg,run)
    return bg
for nm,J in (('pi/4',np.pi/4),('pi/8',np.pi/8),('3pi/8',3*np.pi/8),('pi/6',np.pi/6),('pi/3',np.pi/3),('pi/12',np.pi/12),('pi/5',np.pi/5),('0.6',0.6)):
    out=[]
    for L in (8,10):
        mu=spec(L,J);out.append('L=%d: '%L+' '.join('%d'%big(mu,k) for k in range(1,9)))
    print('J=%-6s largest degeneracy of U^k, k=1..8 |  '%nm+'  |  '.join(out))
