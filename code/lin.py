import numpy as np, sys
from scipy.optimize import minimize
h=float(sys.argv[1]); n=int(sys.argv[2]); Nn=2**n
I2=np.eye(2); X=np.array([[0,1],[1,0]])
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
K=np.array([[1]]); kick=(I2-1j*X)/np.sqrt(2)
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E)); Ud=U.conj().T
Zs=[np.diag(zd[:,j]).astype(complex) for j in range(n)]
# space-time family inside window: Z_r(0) all r; Z_r(1) for r in 1..n-2 ; Z_r(-1)=-Y_r all r
Y=np.array([[0,-1j],[1j,0]])
def site(op,j):
    O=np.array([[1.]])
    for k in range(n): O=np.kron(O,op if k==j else I2)
    return O
fam=[Zs[j] for j in range(n)]+[Ud@Zs[j]@U for j in range(1,n-1)]+[-site(Y,j) for j in range(n)]
F=np.array(fam)
def f(x,beta):
    wts=x/x.sum() if False else x
    M=np.tensordot(wts,F,1); ev,V=np.linalg.eigh(M); mx=ev[-1]; wt=np.exp(beta*(ev-mx)); Zp=wt.sum(); R=(V*wt)@V.conj().T/Zp
    g=np.real(np.einsum('kij,ji->k',F,R)); return mx+np.log(Zp)/beta, g
k=len(fam)
def g(y,beta):
    x=np.r_[y,1-y.sum()]; v,gr=f(x,beta); return v, gr[:-1]-gr[-1]
y=np.ones(k-1)/k
for beta in (30,300,3000): y=minimize(g,y,args=(beta,),jac=True,method='L-BFGS-B',options={'maxiter':2000}).x
x=np.r_[y,1-y.sum()]
print('h=%.3f n=%d linear space-time weights over %d ops: bound %.4f'%(h,n,k,np.linalg.eigvalsh(np.tensordot(x,F,1))[-1]))
print(np.round(x,3))
