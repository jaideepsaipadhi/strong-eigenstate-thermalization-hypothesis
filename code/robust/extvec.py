import numpy as np
from ring import U
L=10;b,h=0.7,0.6;J0=np.pi/4
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
zz=sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L))/L
u0=U(L,J0,b,h);w,E=np.linalg.eig(u0)
order=np.argsort(np.angle(w));w,E=w[order],E[:,order];best=(0,None);i=0
while i<n:
    j=i
    while j+1<n and abs(w[j+1]-w[i])<1e-8:j+=1
    Q,_=np.linalg.qr(E[:,i:j+1]);ev,W=np.linalg.eigh(Q.conj().T@(zz[:,None]*Q))
    k=np.argmax(abs(ev))
    if abs(ev[k])>best[0]: best=(abs(ev[k]),Q@W[:,k],j-i+1)
    i=j+1
v=best[1];print("val",round(best[0],4),"dimE",best[2])
for c in (1,2,3,4,5): s=np.linalg.svd(v.reshape(2**c,-1),compute_uv=False);print("cut",c,np.round(s[:5],3),"rank>1e-6",(s>1e-6).sum())
