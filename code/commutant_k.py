import numpy as np, scipy.linalg as sla, sys
from commutant import ring_ops
def sector_basis(T,L,N):
    out=[]
    for k in range(L):
        Pk=sum(np.exp(-2j*np.pi*k*m/L)*np.linalg.matrix_power(T,m) for m in range(L))/L
        w,v=sla.eigh((Pk+Pk.conj().T)/2); out.append(v[:,w>0.5])
    return out
def comm_null(mats,n):
    G=np.zeros((n*n,n*n),complex)
    for A in mats:
        M=np.kron(A,np.eye(n))-np.kron(np.eye(n),A.T); G+=M.conj().T@M
    w,v=sla.eigh(G); return v[:,w<1e-9*max(w.max(),1)]
if __name__=='__main__':
  for L in [int(a) for a in sys.argv[1:]]:
    U0,Zt,T=ring_ops(L); N=2**L
    idx=np.arange(N); rev=np.array([int(format(i,f'0{L}b')[::-1],2) for i in idx]); R=np.zeros((N,N)); R[rev,idx]=1
    tot=0; rep=[]
    for k,V in enumerate(sector_basis(T,L,N)):
        n=V.shape[1]; A=V.conj().T@U0@V; B=V.conj().T@Zt@V
        nul=comm_null([A,B],n); d=nul.shape[1]; tot+=d
        expected=1+(1 if (2*k)%L==0 and np.linalg.norm(V.conj().T@R@V-np.eye(n))>1e-9 and np.linalg.norm(V.conj().T@R@V+np.eye(n))>1e-9 else 0)
        rep.append(f"k={k}:dim{n},comm{d}(exp{expected})")
    print(f"L={L}: total commutant {tot}; "+"  ".join(rep),flush=True)
