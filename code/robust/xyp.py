import numpy as np,sys
from scipy.linalg import expm
from ring import U
L=int(sys.argv[1]);b,h=0.7,0.6;delta=float(sys.argv[2])
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
def pa(M,p,j):
    if p=='Z': return sg[:,j][:,None]*M
    out=M[idx^(1<<j)]
    return out if p=='X' else out*(-1j*sg[:,j])[:,None]
I=np.eye(n,dtype=complex)
Hp=sum(pa(pa(I,'X',(j+1)%L),'X',j)+pa(pa(I,'Y',(j+1)%L),'Y',j) for j in range(L))
Hp=(Hp+Hp.conj().T)/2
u=U(L,np.pi/4,b,h)@expm(-1j*delta*Hp)
w,E=np.linalg.eig(u);E/=np.linalg.norm(E,axis=0)
th=np.sort(np.angle(w));gap=np.diff(th).min()
O=Hp/L;vals=np.einsum('ij,ij->j',E.conj(),O@E).real
T=np.tan(np.pi/4-b);B=np.tan(h)*(1-T);d=((1+T)**2+4*T-B**2)/((1-T)**2+B**2)
print(L,"delta",delta,"min spacing",f"{gap:.1e}","max|<XX+YY>|",round(np.abs(vals).max(),4),"bound |d|/2",round(abs(d)/2,4),"median",round(np.median(np.abs(vals)),4),flush=True)
