import numpy as np, itertools
from scipy.optimize import minimize
h=1.1; w=2; n=2*w+3; Nn=2**n
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Zs=np.diag([1.,-1.])
P={'I':I2,'X':X,'Y':Y,'Z':Zs}
def op(s,off):  # string s placed starting at site off (0..n-1)
    lab=['I']*n
    for i,ch in enumerate(s): lab[off+i]=ch
    O=np.array([[1.]]); 
    for l in lab: O=np.kron(O,P[l])
    return O
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
K=np.array([[1]]); kick=(I2-1j*X)/np.sqrt(2)
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E)); c=w+1
fam=[ [('Y',c),('Z',c)], [('YXY',c-1),('ZXZ',c-1,-1)], [('ZYZ',c-1),('YZY',c-1)],
      [('ZXZYZ',c-2),('ZYZXZ',c-2),('YXYZY',c-2,-1),('YZYXY',c-2,-1)], [('YZZZY',c-2),('ZYYYZ',c-2)], [('ZXZXZ',c-2,-1),('YXYXY',c-2,-1)] ]
G=[sum((e[2] if len(e)>2 else 1)*op(e[0],e[1]) for e in f) for f in fam]
D=[U.conj().T@g@U-g for g in G]; Z0=op('Z',c)
for nf in (1,3,6):
    def f(x):
        M=Z0+sum(x[i]*D[i] for i in range(nf)); return np.linalg.eigvalsh(M)[-1]
    best=min((minimize(f,x0,method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-6,'fatol':1e-7}) for x0 in [np.zeros(nf)+.1,np.r_[.47,.27,.21,.1,.1,-.08][:nf]]),key=lambda r:r.fun)
    print('families %d: bound %.4f  coeffs %s'%(nf,best.fun,np.round(best.x,4)))
