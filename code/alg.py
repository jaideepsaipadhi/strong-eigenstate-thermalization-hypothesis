import numpy as np, sys, itertools
from scipy.optimize import minimize
h=float(sys.argv[2]); w=int(sys.argv[1]); L_=int(sys.argv[3]); n=2*w+3; Nn=2**n; c=w+1
I2=np.eye(2); X=np.array([[0,1],[1,0]])
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
K=np.array([[1]]); kick=(I2-1j*X)/np.sqrt(2)
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E)); Ud=U.conj().T
Z0=np.diag(zd[:,c]).astype(complex)
def supp(O,tol=1e-9):  # sites where O acts nontrivially
    T=O.reshape([2]*n*2); out=[]
    for k in range(n):
        A=np.moveaxis(T,[k,n+k],[0,1]); a=A[0,0]; ok=np.allclose(A[1,1],a,atol=tol) and np.allclose(A[0,1],0,atol=tol) and np.allclose(A[1,0],0,atol=tol)
        if not ok: out.append(k)
    return out
orb={0:Z0}; O=Z0
for t in range(1,w+1): O=Ud@O@U; orb[t]=O
O=Z0
for t in range(1,w+3):
    O=U@O@Ud
    s=supp(O)
    if s and min(s)>=c-w and max(s)<=c+w: orb[-t]=O
    else: break
ts=sorted(orb); print('orbit times in B-window:',[t for t in ts if (lambda s:(min(s)>=c-w and max(s)<=c+w))(supp(orb[t]))],flush=True)
inwin=[t for t in ts if (lambda s:(min(s)>=c-w and max(s)<=c+w))(supp(orb[t]))]
words=[]
for L in range(1,L_+1):
    for wd in itertools.product(inwin,repeat=L):
        if any(wd[i]==wd[i+1] for i in range(L-1)): continue
        W=np.eye(Nn,dtype=complex)
        for t in wd: W=W@orb[t]
        words.append((W+W.conj().T)/2); words.append(1j*(W-W.conj().T)/2)
# orthonormalize (drop dependent / zero)
V=np.array([x.ravel() for x in words]); 
q,r=np.linalg.qr(V.T); keep=np.abs(np.diag(r))>1e-6
basis=[q[:,i].reshape(Nn,Nn) for i in range(q.shape[1]) if keep[i]]
basis=[(b+b.conj().T)/2 for b in basis]
D=np.array([Ud@b@U-b for b in basis]); print('algebra words length<=%d: %d independent B-directions'%(L_,len(D)),flush=True)
def f(x,beta):
    M=Z0+np.tensordot(x,D,1); ev,Vv=np.linalg.eigh(M); mx=ev[-1]; wt=np.exp(beta*(ev-mx)); Zp=wt.sum()
    R=(Vv*wt)@Vv.conj().T/Zp; g=np.real(np.einsum('kij,ji->k',D,R)); return mx+np.log(Zp)/beta,g
x=np.zeros(len(D))
for beta in (20,200,2000): x=minimize(f,x,args=(beta,),jac=True,method='L-BFGS-B',options={'maxiter':1500}).x
print('w=%d h=%.2f: B in algebra(orbit, words<=%d): bound %.4f'%(w,h,L_,np.linalg.eigvalsh(Z0+np.tensordot(x,D,1))[-1]))
