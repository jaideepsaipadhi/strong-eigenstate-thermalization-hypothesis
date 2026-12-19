import numpy as np,sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
V=expm(-1j*0.45*X)@expm(-1j*0.3*Z)@expm(-1j*0.2*X); V=V/np.sqrt(np.linalg.det(V))
L=int(sys.argv[1]);n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
cz=np.ones(n)
for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
def tp(M):
    R=M
    for _ in range(L-1):R=np.kron(R,M)
    return R
U=tp(V)*cz[None,:]
a=np.array([np.trace(V@P).imag/2 for P in (X,Y,Z)]);nv=a/np.linalg.norm(a)
m=np.cross(nv,[0,0,1]);m/=np.linalg.norm(m);sm=m[0]*X+m[1]*Y
A=tp(V@sm)
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1); S=np.eye(n)[sh]
rf=(bits[:,::-1]*(1<<np.arange(L))).sum(1); P=np.eye(n)[rf]
def pa(M,p,j):
    if p=='Z': return sg[:,j][:,None]*M
    out=M[idx^(1<<j)]
    return out if p=='X' else out*(-1j*sg[:,j])[:,None]
def tavg(M,p,q): return sum(pa(pa(M,q,(j+1)%L),p,j) for j in range(L))/L
w,E=np.linalg.eig(U)
for lam in (1,-1):
    Q,_=np.linalg.qr(E[:,np.abs(w-lam)<1e-8])
    for k in (0,L//2):
        Sk=Q.conj().T@S@Q; ev,W=np.linalg.eig(Sk); Qk,_=np.linalg.qr(Q@W[:,np.abs(ev-np.exp(2j*np.pi*k/L))<1e-8])
        if Qk.shape[1]==0: continue
        for par in (1,-1):
            ev,W=np.linalg.eigh((lambda M:(M+M.conj().T)/2)(Qk.conj().T@P@Qk)); Qp,_=np.linalg.qr(Qk@W[:,np.abs(ev-par)<1e-8])
            if Qp.shape[1]==0: continue
            for sa in (1,-1):
                ev,W=np.linalg.eigh((lambda M:(M+M.conj().T)/2)(Qp.conj().T@A@Qp)); Qa=Qp@W[:,np.abs(ev-sa)<1e-8]
                d=Qa.shape[1]
                if d==0: continue
                best=[]
                for pq in ('XX','YY','ZZ','XZ'):
                    C=Qa.conj().T@tavg(Qa,pq[0],pq[1]);C=(C+C.conj().T)/2;e=np.linalg.eigvalsh(C)
                    best.append((round(abs(e).max(),3),round(abs(np.trace(C)/d),3),pq))
                best.sort(reverse=True)
                print(f"L={L} U={lam:+d} k={'0' if k==0 else 'pi'} P={par:+d} A={sa:+d} dim={d} best(max,avg)={best[0]}",flush=True)
