import numpy as np,sys
from ring import U
J=float(sys.argv[1]);L=int(sys.argv[2]);b,h=float(sys.argv[3]),float(sys.argv[4])
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
u=U(L,J,b,h)
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1);S=np.eye(n)[sh]
w,E=np.linalg.eig(u+0.31*S+0.07*S@S)
o=np.argsort(w.real+1e3*np.round(w.imag,7));w,E=w[o],E[:,o]
def pa(M,p,j):
    if p=='Z': return sg[:,j][:,None]*M
    out=M[idx^(1<<j)]
    return out if p=='X' else out*(-1j*sg[:,j])[:,None]
def tavg(M,p,q): return sum(pa(pa(M,q,(j+1)%L),p,j) for j in range(L))/L
groups=[];i=0
while i<n:
    j=i
    while j+1<n and abs(w[j+1]-w[i])<1e-7:j+=1
    Q,_=np.linalg.qr(E[:,i:j+1]);groups.append(Q);i=j+1
best=0;bp=''
for p,q in ('XX','YY','ZZ','XY','XZ','YZ'):
    mx=max(abs(np.linalg.eigvalsh((lambda A:(A+A.conj().T)/2)(Q.conj().T@tavg(Q,p,q)))).max() for Q in groups)
    if mx>best: best,bp=mx,p+q
vals=np.concatenate([np.real(np.einsum('ij,ij->j',Q.conj(),tavg(Q,bp[0],bp[1]))) for Q in groups])
srt=np.sort(np.abs(vals))[::-1]
dims=[Q.shape[1] for Q in groups]
print("maxdeg",max(dims),"J",J,"L",L,"max",round(best,3),bp,bp+" top3",np.round(srt[:3],3),"rms",round(np.sqrt((vals**2).mean()),3),flush=True)
