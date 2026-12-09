import numpy as np,sys
from scipy.linalg import expm
L=int(sys.argv[1]);h=float(sys.argv[2]);D=2**L
idx=np.arange(D);bits=(idx[:,None]>>np.arange(L))&1;zs=1-2*bits
diag=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)))
ux=expm(-1j*np.pi/4*np.array([[0,1],[1,0]]))
M=np.eye(D,dtype=complex).reshape([2]*L+[D])
for j in range(L):M=np.moveaxis(np.tensordot(ux,np.moveaxis(M,j,0),axes=(1,0)),0,j)
U=M.reshape(D,D)*diag[None,:]
w,V=np.linalg.eig(U)
def flipx(v,j):return v[idx^(1<<j)]
for lam in ([1,-1] if L%4==0 else [1j,-1j]):
    sel=np.abs(w-lam)<1e-7;d=sel.sum()
    if d==0:print(L,h,lam,'dim 0');continue
    Q,_=np.linalg.qr(V[:,sel])
    def top(apply):
        A=sum(Q.conj().T@apply(Q,j) for j in range(L))/L;A=(A+A.conj().T)/2;e=np.linalg.eigvalsh(A);return e
    e=top(lambda Q,j:flipx(flipx(Q,j),(j+1)%L));print(L,h,lam,'dim',d,'XX density spectrum: min %.3f max %.3f mean %.4f  #|e|>0.2: %d'%(e.min(),e.max(),e.mean(),(abs(e)>0.2).sum()));continue
    xx=top(lambda Q,j:flipx(flipx(Q,j),(j+1)%L))
    zz=top(lambda Q,j:(zs[:,j])[:,None]*Q)
    x1=top(lambda Q,j:flipx(Q,j))
    print(L,h,lam,'dim',d,' max|<XX>|=%.4f max|<Z>|=%.4f max|<X>|=%.4f'%(xx,zz,x1),flush=True)
