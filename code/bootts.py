import numpy as np, sys
from scipy.optimize import minimize
w=int(sys.argv[1]); h=float(sys.argv[2]); n=2*w+3; Nn=2**n; m=2*w+1; Nb=2**m; mc=2*w; Nc=2**mc
I2=np.eye(2); X=np.array([[0,1],[1,0]])
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
K=np.array([[1]]); kick=(I2-1j*X)/np.sqrt(2)
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E)); Ud=U.conj().T
Z0=np.diag(zd[:,w+1]).astype(complex)
def embB(B): return np.kron(np.kron(I2,B),I2)
def embC(C,off): return np.kron(np.kron(np.eye(2**off),C),np.eye(2**(n-mc-off)))  # C on mc sites starting at off
def ptrB(M): M=M.reshape(2,Nb,2,2,Nb,2); return np.einsum('aibajb->ij',M)
def ptrC(M,off):
    a=2**off; b=2**(n-mc-off); M=M.reshape(a,Nc,b,a,Nc,b); return np.einsum('aibajb->ij',M)
def herm(p,N): A=p[:N*N].reshape(N,N); B=p[N*N:].reshape(N,N); return (A+A.T+1j*(B-B.T))/2
nb=2*Nb*Nb; useC=int(sys.argv[3])
def f(p,beta):
    B=embB(herm(p[:nb],Nb)); M=Z0+Ud@B@U-B
    if useC:
        C=herm(p[nb:],Nc); M=M+embC(C,2)-embC(C,1)   # sigma C - C : C on sites [1..2w] and shifted to [2..2w+1]
    ev,V=np.linalg.eigh(M); mx=ev[-1]; wt=np.exp(beta*(ev-mx)); Zp=wt.sum(); R=(V*wt)@V.conj().T/Zp
    G=ptrB(U@R@Ud)-ptrB(R); g=[np.real(G+G.T).ravel()/2, np.real(1j*(G.T-G)).ravel()/2]
    if useC:
        Gc=ptrC(R,2)-ptrC(R,1); g+= [np.real(Gc+Gc.T).ravel()/2, np.real(1j*(Gc.T-Gc)).ravel()/2]
    return mx+np.log(Zp)/beta, np.concatenate(g)
p=np.zeros(nb+(2*Nc*Nc if useC else 0))
for beta in (30,300,3000): p=minimize(f,p,args=(beta,),jac=True,method='L-BFGS-B',options={'maxiter':1500}).x
B=embB(herm(p[:nb],Nb)); M=Z0+Ud@B@U-B
if useC: C=herm(p[nb:],Nc); M=M+embC(C,2)-embC(C,1)
print('w=%d h=%.3f %s: bound %.4f'%(w,h,'tau+sigma' if useC else 'tau only',np.linalg.eigvalsh(M)[-1]),flush=True)
import itertools
P={'I':np.eye(2),'X':np.array([[0,1],[1,0]]),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1.,-1.])}
def dec(Bm,k):
    out=[]
    for lab in itertools.product('IXYZ',repeat=k):
        O=np.array([[1.]])
        for l in lab: O=np.kron(O,P[l])
        cc=np.real(np.trace(O@Bm))/2**k
        if abs(cc)>2e-3: out.append((abs(cc),round(cc,4),''.join(lab)))
    return sorted(out,reverse=True)
print('B:',[(l,c) for a,c,l in dec(herm(p[:nb],Nb),m)][:14])
if useC: print('C:',[(l,c) for a,c,l in dec(herm(p[nb:],Nc),mc)][:14])
