import numpy as np,itertools,sys
from scipy.linalg import expm
exec(open('deformQ.py').read().split("cval=np.vdot")[0].replace("L=int(sys.argv[1]);phi=float(sys.argv[2])","L=8;phi=1/3"))
P=[np.eye(2,dtype=complex),X,Y,Z]
UU_=UU
def pauli_string(start,labels):
    ops=[np.eye(2,dtype=complex)]*L
    for i,a in enumerate(labels): ops[(start+i)%L]=P[a]
    return layer(ops)
kmax=int(sys.argv[1]) if len(sys.argv)>1 else 3
basis=[]
for k in range(1,kmax+1):
    for labels in itertools.product(range(4),repeat=k):
        if labels[0]==0 or labels[-1]==0: continue
        for off in (0,1):
            Q=sum(pauli_string(off+2*m,labels) for m in range(L//2))
            basis.append(Q)
print("basis size",len(basis))
Ud=UU_.conj().T
M=np.array([(Ud@Q@UU_-Q).ravel() for Q in basis]).T
sv=np.linalg.svd(M,compute_uv=False)
print("smallest singular values",np.round(sv[-6:],8))
print("conserved local quantities (support<=%d):"%kmax,(sv<1e-8).sum())
