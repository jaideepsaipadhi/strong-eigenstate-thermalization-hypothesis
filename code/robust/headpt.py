import numpy as np,sys
from scipy.linalg import expm
L=int(sys.argv[1]);b,h=float(sys.argv[2]),float(sys.argv[3]);J=np.pi/4
X=np.array([[0,1],[1,0]],complex)
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
zz=sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L));hz=sg.sum(1)
diag=np.exp(-1j*J*zz-1j*h*hz);k=expm(-1j*b*X)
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
kk=1;cols=[]
for o in orbs:
    P=len(o)
    if (kk*P)%L:continue
    v=np.zeros(n,complex)
    for r,bb in enumerate(o): v[bb]=np.exp(-2j*np.pi*kk*r/L)
    cols.append(v/np.linalg.norm(v))
B=np.array(cols).T;Us=B.conj().T@Uap(B)
w,E=np.linalg.eig(Us);th=np.sort(np.angle(w));d=np.diff(np.r_[th,th[0]+2*np.pi])
r=np.minimum(d[1:],d[:-1])/np.maximum(d[1:],d[:-1])
E,_=np.linalg.qr(E);Q=B@E
zzv=np.einsum('ij,ij->j',Q.conj(),(zz/L)[:,None]*Q).real
print("L",L,"k=1 dim",B.shape[1],"<r>",round(r.mean(),3),"(COE .53, CUE .60, Poisson .39)","rms ZZ",round(np.sqrt((zzv**2).mean()),3),"max|ZZ| in k=1",round(abs(zzv).max(),3),flush=True)
