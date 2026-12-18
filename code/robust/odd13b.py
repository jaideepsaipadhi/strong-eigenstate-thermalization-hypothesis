import numpy as np,sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
V=expm(-1j*0.6*X)@expm(-1j*0.37*Z)@expm(-1j*0.9*Z)@expm(-1j*0.25*X)
L=int(sys.argv[1]);n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
cz=np.ones(n)
for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1)
def Uap(M):
    M=(cz[:,None]*M).reshape([2]*L+[-1])
    for q in range(L): M=np.moveaxis(np.tensordot(V,M,axes=([1],[q])),0,q)
    return M.reshape(n,-1)
def pa(M,p,j):
    if p=='Z': return sg[:,j][:,None]*M
    out=M[idx^(1<<j)]
    return out if p=='X' else out*(-1j*sg[:,j])[:,None]
def tavg(M,p,q): return sum(pa(pa(M,q,(j+1)%L),p,j) for j in range(L))/L
seen=np.zeros(n,bool);orbs=[]
for s0 in range(n):
    if seen[s0]:continue
    o=[s0];t=sh[s0]
    while t!=s0:o.append(t);t=sh[t]
    seen[o]=True;orbs.append(o)
best={}
for k in range(L):
    cols=[]
    for o in orbs:
        P=len(o)
        if (k*P)%L:continue
        v=np.zeros(n,complex)
        for r,b in enumerate(o): v[b]=np.exp(-2j*np.pi*k*r/L)
        cols.append(v/np.linalg.norm(v))
    B=np.array(cols).T
    w,E=np.linalg.eig(B.conj().T@Uap(B)); E,_=np.linalg.qr(E); Q=B@E
    for p,q in ('XX','YY','ZZ','XY','XZ','YZ'):
        vals=np.einsum('ij,ij->j',Q.conj(),tavg(Q,p,q)).real
        best[p+q]=max(best.get(p+q,0),abs(vals).max()); best["rms"+p+q]=np.sqrt((vals**2).mean())
print(L,sorted(((k,round(v,3)) for k,v in best.items()),key=lambda t:-t[1])[:3],flush=True)
