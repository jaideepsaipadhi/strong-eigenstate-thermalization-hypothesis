# worst joint (T,U) eigenvector: max over joint eigenspaces of ||P Z0 P|| (= ||P m P||, m = mean Z)
import numpy as np, sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
def kr(o):
    M=np.array([[1]],complex)
    for x in o: M=np.kron(M,x)
    return M
h=float(sys.argv[1])
for L in [int(a) for a in sys.argv[3:]]:
    n=2**L;idx=np.arange(n);sg=1-2*((idx[:,None]>>(L-1-np.arange(L)))&1)
    D=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L)))
    U=kr([expm(-1j*np.pi/4*X)]*L)@np.diag(D*np.exp(-1j*h*sg.sum(1)))
    sh=((idx<<1)|(idx>>(L-1)))&(n-1); T=np.zeros((n,n));T[sh,idx]=1
    X1=np.array([[0,1],[1,0]],complex); Zz=np.diag([1.,-1]); P2={'XX':(X1,X1),'XZ':(X1,Zz),'ZX':(Zz,X1)}[sys.argv[2]]; m=sum(np.roll(np.roll(kr([P2[0],P2[1]]+[np.eye(2)]*(L-2)),0,0),0,1) for _ in [0]); m=sum(np.linalg.matrix_power(T,j)@kr([P2[0],P2[1]]+[np.eye(2)]*(L-2))@np.linalg.matrix_power(T.T,j) for j in range(L))/L; worst=0; wd=0
    for k in range(L):
        w=np.exp(2j*np.pi*k/L)
        # momentum projector
        P=sum(np.linalg.matrix_power(T.conj().T*w,j) for j in range(L))/L
        Q,s,_=np.linalg.svd(P);Q=Q[:,s>.5]
        Uk=Q.conj().T@U@Q; e,V=np.linalg.eig(Uk); th=np.angle(e); o=np.argsort(th); th=th[o];V=V[:,o]
        i=0
        while i<len(th):
            j=i
            while j+1<len(th) and abs(th[j+1]-th[i])<1e-7: j+=1
            B,_=np.linalg.qr(Q@V[:,i:j+1]); v=abs(np.linalg.eigvalsh(B.conj().T@m@B)).max()
            if v>worst: worst,wd=v,j-i+1
            i=j+1
    print(f"L={L}: worst joint-eigenvector |<Z0>| = {worst:.3f} (eigenspace dim {wd})",flush=True)
