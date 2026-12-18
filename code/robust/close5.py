import numpy as np,sys
from scipy.linalg import expm
L=int(sys.argv[1]);b,h=0.5,0.6;delta=float(sys.argv[2])
X=np.array([[0,1],[1,0]],complex)
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
zz=sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L));hz=sg.sum(1)
diag=np.exp(-1j*(np.pi/4+delta)*zz-1j*h*hz);k=expm(-1j*b*X)
def Uap(M):
    M=(diag[:,None]*M).reshape([2]*L+[-1])
    for q in range(L): M=np.moveaxis(np.tensordot(k,M,axes=([1],[q])),0,q)
    return M.reshape(n,-1)
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1)
seen=np.zeros(n,bool);orbs=[]
for s0 in range(n):
    if seen[s0]:continue
    o=[s0];t=sh[s0]
    while t!=s0:o.append(t);t=sh[t]
    seen[o]=True;orbs.append(o)
mingap=9;rs=[]
for kk in range(L):
    cols=[]
    for o in orbs:
        P=len(o)
        if (kk*P)%L:continue
        v=np.zeros(n,complex)
        for r,bb in enumerate(o): v[bb]=np.exp(-2j*np.pi*kk*r/L)
        cols.append(v/np.linalg.norm(v))
    B=np.array(cols).T;w=np.linalg.eigvals(B.conj().T@Uap(B))
    th=np.sort(np.angle(w));d=np.diff(np.r_[th,th[0]+2*np.pi]);mingap=min(mingap,d.min())
    if kk not in (0,L//2):
        d=d[d>1e-9];r=np.minimum(d[1:],d[:-1])/np.maximum(d[1:],d[:-1]);rs.append(r.mean())
print("L",L,"delta",delta,"min level spacing within sectors",f"{mingap:.2e}","<r> over generic sectors",round(np.mean(rs),3),flush=True)
