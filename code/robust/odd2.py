import numpy as np,sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
V=expm(-1j*0.6*X)@expm(-1j*0.37*Z)@expm(-1j*0.9*Z)@expm(-1j*0.25*X)
L=int(sys.argv[1]);n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
cz=np.ones(n)
for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
K=V
for _ in range(L-1):K=np.kron(K,V)
U=K*cz[None,:]
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1);S=np.eye(n)[sh]
w,E=np.linalg.eig(U+0.31*S+0.07*S@S)
o=np.argsort(w.real+1e3*np.round(w.imag,7));w,E=w[o],E[:,o]
def pa(M,p,j):
    if p=='Z': return sg[:,j][:,None]*M
    out=M[idx^(1<<j)]
    return out if p=='X' else out*(-1j*sg[:,j])[:,None]
def tavg(M,p,q): return sum(pa(pa(M,q,(j+1)%L),p,j) for j in range(L))/L
# group degenerate clusters
groups=[];i=0
while i<n:
    j=i
    while j+1<n and abs(w[j+1]-w[i])<1e-7:j+=1
    Q,_=np.linalg.qr(E[:,i:j+1]);groups.append(Q);i=j+1
best={}
for p in 'XYZ':
    for q in 'XYZ':
        if q<p: continue
        mx=0
        for Q in groups:
            A=Q.conj().T@tavg(Q,p,q);A=(A+A.conj().T)/2;mx=max(mx,abs(np.linalg.eigvalsh(A)).max())
        best[p+q]=round(mx,3)
print(L,"max deg",max(Q.shape[1] for Q in groups),sorted(best.items(),key=lambda t:-t[1])[:3],flush=True)
