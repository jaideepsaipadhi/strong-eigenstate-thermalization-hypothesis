# max over eigenspaces E of U_h of ||P_E O P_E||: the worst eigenvector in ANY eigenbasis (no momentum restriction)
import numpy as np, sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);I=np.eye(2)
def kr(o):
    M=np.array([[1]],complex)
    for x in o: M=np.kron(M,x)
    return M
h=float(sys.argv[1])
for L in (6,8,10):
    n=2**L;idx=np.arange(n);sg=1-2*((idx[:,None]>>(L-1-np.arange(L)))&1)
    D=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L)))
    U=kr([expm(-1j*np.pi/4*X)]*L)@np.diag(D*np.exp(-1j*h*sg.sum(1)))
    w,V=np.linalg.eig(U); th=np.angle(w)
    order=np.argsort(th); th=th[order]; V=V[:,order]
    groups=[[0]]
    for i in range(1,n):
        if abs(th[i]-th[groups[-1][0]])<1e-7: groups[-1].append(i)
        else: groups.append([i])
    ops={'X0':kr([X]+[I]*(L-1)),'Z0Z1':kr([Z,Z]+[I]*(L-2)),'Z0':kr([Z]+[I]*(L-1)),'X0X1':kr([X,X]+[I]*(L-2))}
    res={k:0 for k in ops}; dmax=max(len(g) for g in groups)
    for g in groups:
        Q,_=np.linalg.qr(V[:,g])
        for k,O in ops.items():
            res[k]=max(res[k],abs(np.linalg.eigvalsh(Q.conj().T@O@Q)).max())
    print(f"L={L} max degeneracy {dmax}: "+", ".join(f"{k} {v:.3f}" for k,v in res.items()),flush=True)
