import numpy as np,sys
from scipy.stats import unitary_group
L=int(sys.argv[1]);seed=int(sys.argv[2]);from scipy.linalg import expm
X_=np.array([[0,1],[1,0]]);Z_=np.diag([1,-1]);V=expm(-1j*0.45*X_)@expm(-1j*0.3*Z_)@expm(-1j*0.2*X_)
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
cz=np.ones(n)
for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1)
def Uap(M):  # M: n x m
    M=(cz[:,None]*M).reshape([2]*L+[-1])
    for q in range(L): M=np.moveaxis(np.tensordot(V,M,axes=([1],[q])),0,q)
    return M.reshape(n,-1)
def Xap(M):
    out=np.zeros_like(M)
    for j in range(L): out+=M[idx^(1<<j)]
    return out/L
seen=np.zeros(n,bool);orbs=[]
for s0 in range(n):
    if seen[s0]:continue
    o=[s0];t=sh[s0]
    while t!=s0:o.append(t);t=sh[t]
    seen[o]=True;orbs.append(o)
for k in (0,1):
    cols=[]
    for o in orbs:
        P=len(o)
        if (k*P)%L:continue
        v=np.zeros(n,complex)
        for r,b in enumerate(o): v[b]=np.exp(-2j*np.pi*k*r/L)
        cols.append(v/np.linalg.norm(v))
    B=np.array(cols).T
    Us=B.conj().T@Uap(B); As=B.conj().T@Xap(B)
    w,E=np.linalg.eig(Us);E,_=np.linalg.qr(E)
    vals=np.einsum('ij,ik,kj->j',E.conj(),As,E).real
    print("L",L,"k",k,"dim",B.shape[1],"max|<X>|",round(abs(vals).max(),3),"typical",round(np.sqrt((vals**2).mean()),3),flush=True)
    th=np.angle(w)
    print("  corr <X> vs cos(theta)",round(np.corrcoef(vals,np.cos(th))[0,1],3),"vs sin",round(np.corrcoef(vals,np.sin(th))[0,1],3))
