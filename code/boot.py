import numpy as np, sys
from scipy.optimize import minimize
w=int(sys.argv[1]); h=float(sys.argv[2]); n=2*w+3; Nn=2**n; m=2*w+1; Nb=2**m
X=np.array([[0,1],[1,0]]); Zs=np.diag([1.,-1.]); I2=np.eye(2)
def site(op,j):
    out=np.array([[1.]]); 
    for k in range(n): out=np.kron(out, op if k==j else I2)
    return out
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
kick=(I2-1j*X)/np.sqrt(2); K=np.array([[1]])
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E))
sgn=float(sys.argv[3]); Z0=sgn*np.diag(zd[:,w+1]).astype(complex)
def emb(B): return np.kron(np.kron(I2,B),I2)   # B on middle 2w+1 sites
def ptr(M): # partial trace over first and last site -> Nb x Nb
    M=M.reshape(2,Nb,2,2,Nb,2); return np.einsum('aibajb->ij',M)
def unpack(p):
    A=p[:Nb*Nb].reshape(Nb,Nb); Bm=p[Nb*Nb:].reshape(Nb,Nb); H=A+A.T+1j*(Bm-Bm.T); return H/2
def f(p,beta):
    B=emb(unpack(p)); M=Z0+U.conj().T@B@U-B
    ev,V=np.linalg.eigh(M); mx=ev[-1]; wts=np.exp(beta*(ev-mx)); Zp=wts.sum()
    val=mx+np.log(Zp)/beta; R=(V*wts)@V.conj().T/Zp
    G=ptr(U@R@U.conj().T)-ptr(R)          # d val / dB (B Hermitian)
    gA=(G+G.T).real; gB=(1j*(G-G.T)).real   # chain rule for unpack (approx; both parts)
    gA=np.real(G+G.T)/2; gB=np.real(1j*(G.T-G))/2
    return val, np.concatenate([gA.ravel(),gB.ravel()])
p=np.zeros(2*Nb*Nb)

for beta in [30,300,3000]:
    r=minimize(f,p,args=(beta,),jac=True,method='L-BFGS-B',options={'maxiter':700})
    p=r.x
    B=emb(unpack(p)); M=Z0+U.conj().T@B@U-B; ev=np.linalg.eigvalsh(M)
    print(' beta',beta,ev[-1],flush=True)
print('w=%d sign=%+d  bound on sign*<Z>: %.4f'%(w,sgn,ev[-1]),flush=True)
