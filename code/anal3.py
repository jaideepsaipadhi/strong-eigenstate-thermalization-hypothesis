import numpy as np, itertools
h=1.1; w=3; m=2*w+1; n=m+2; Nb=2**m; Nn=2**n
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Zs=np.diag([1.,-1.])
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
K=np.array([[1]]); kick=(I2-1j*X)/np.sqrt(2)
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E))
B=np.load('B_w3.npy'); Be=np.kron(np.kron(I2,B),I2)
M=np.diag(zd[:,w+1]).astype(complex)+U.conj().T@Be@U-Be
ev=np.linalg.eigvalsh(M); lm=ev[-1]
print('lam_max %.4f lam_min %.4f'%(lm,ev[0]))
print('fraction of eigenvalues with |e|>0.95*lam_max: %.3f'%((np.abs(ev)>.95*lm).mean()))
print('quantiles of |e|/lam_max:',np.round(np.quantile(np.abs(ev)/lm,[.05,.25,.5,.75,.95]),3))
M2=M@M; c=np.trace(M2).real/Nn
print('normalized HS^2 of M = %.4f ; ||M^2 - c||_op / c = %.3f'%(c,np.abs(np.linalg.eigvalsh(M2-c*np.eye(Nn))).max()/c))
# Pauli decomposition
P={'I':I2,'X':X,'Y':Y,'Z':Zs}; terms=[]
for lab in itertools.product('IXYZ',repeat=n):
    pass
