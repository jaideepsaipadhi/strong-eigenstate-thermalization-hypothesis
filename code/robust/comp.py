import numpy as np,sys
from ring import U
L=int(sys.argv[1]);b,h=0.3,0.37;J0=np.pi/4
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
zz=sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L))/L
u0=U(L,J0,b,h);w,E=np.linalg.eig(u0)
# group eigenspaces, compress ZZavg, extreme eigenvalue
order=np.argsort(np.angle(w));w,E=w[order],E[:,order];best=0;i=0;dmax=0
while i<n:
    j=i
    while j+1<n and abs(w[j+1]-w[i])<1e-8:j+=1
    Q,_=np.linalg.qr(E[:,i:j+1]);ev=np.linalg.eigvalsh(Q.conj().T@(zz[:,None]*Q));best=max(best,abs(ev).max());dmax=max(dmax,j-i+1);i=j+1
# perturbed
for d in (1e-3,-1e-3):
    w2,E2=np.linalg.eig(U(L,J0+d,b,h));E2/=np.linalg.norm(E2,axis=0)
    vals=np.einsum('ij,ij->j',E2.conj(),zz[:,None]*E2).real
    print(L,"delta",d,"max|ZZ| perturbed",round(np.abs(vals).max(),4))
T=np.tan(np.pi/4-b);be=np.tan(h)*(1-T)
print(L,"maxdeg",dmax,"compression extreme",round(best,4),"bound",round((4*T-be**2)/(1+T)**2,4))
