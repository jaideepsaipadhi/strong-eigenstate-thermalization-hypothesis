import numpy as np,sys
from ring import U
J=float(sys.argv[1]);L=int(sys.argv[2]);b,h=0.7,0.6
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
u=U(L,J,b,h)
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1);S=np.eye(n)[sh]
w,E=np.linalg.eig(u+0.31*S+0.07*S@S)
def pa(M,p,j):
    if p=='Z': return sg[:,j][:,None]*M
    out=M[idx^(1<<j)]
    return out if p=='X' else out*(-1j*sg[:,j])[:,None]
def tavg(M,p,q): return sum(pa(pa(M,q,(j+1)%L),p,j) for j in range(L))/L
E=E/np.linalg.norm(E,axis=0)
xx=np.einsum('ij,ij->j',E.conj(),tavg(E,'X','X')).real; yy=np.einsum('ij,ij->j',E.conj(),tavg(E,'Y','Y')).real
wit=np.abs(xx)+np.abs(yy); s=np.sort(wit)[::-1]
print("J",J,"L",L,"|XX|+|YY| top3",np.round(s[:3],3),"median",round(np.median(wit),3),flush=True)
