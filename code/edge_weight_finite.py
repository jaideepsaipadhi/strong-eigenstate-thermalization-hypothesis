import numpy as np,sys
from scipy.linalg import expm
L=int(sys.argv[1]);h=float(sys.argv[2]);D=2**L
idx=np.arange(D);bits=(idx[:,None]>>np.arange(L))&1;zs=1-2*bits
# U = exp(-i pi/4 sum X) exp(-i(pi/4 sum ZZ + h sum Z))
diag=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)))
ux=expm(-1j*np.pi/4*np.array([[0,1],[1,0]]))
def applyX(v):
    v=v.reshape([2]*L)
    for j in range(L):v=np.moveaxis(np.tensordot(ux,np.moveaxis(v,j,0),axes=(1,0)),0,j)
    return v.reshape(-1)
U=np.array([applyX(diag*e) for e in np.eye(D)]).T
sh=((idx<<1)|(idx>>(L-1)))&(D-1)   # cyclic shift
Tm=np.zeros((D,D));Tm[sh,idx]=1
M=U+np.sqrt(2)*1e-3*Tm
w,V=np.linalg.eig(M)
# phases
eu=np.array([np.vdot(V[:,k],U@V[:,k]) for k in range(D)]);et=np.array([np.vdot(V[:,k],Tm@V[:,k]) for k in range(D)])
phi=np.angle(eu*np.conj(et))  # Phi-phase up to convention
Z0=zs[:,0].astype(float)
A=V.conj().T@(Z0[:,None]*V)   # matrix elements
z=np.real(np.diag(A))
for c in [1,2,4]:
    d=c*2*np.pi/D*L  # window
    W=[]
    for k in range(D):
        dp=np.abs(np.angle(np.exp(1j*(phi-phi[k]))));m=(dp<d);m[k]=False
        W.append(np.sum(np.abs(A[m,k])**2))
    W=np.array(W);print(L,h,'win',round(d,4),'max offdiag edge weight',round(W.max(),4),'mean',round(W.mean(),5),'max|z|',round(np.abs(z).max(),4))
