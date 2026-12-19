import numpy as np
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
for L in (8,10):
  n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
  zz=sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L))
  sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1);S=np.eye(n)[sh]
  def bond(a,b):
    t=0
    for j in range(L):
      ops=[np.eye(2)]*L;ops[j]=a;ops[(j+1)%L]=b;M=ops[L-1]
      for q in range(L-2,-1,-1):M=np.kron(M,ops[q])
      t=t+M
    return t/L
  AZ=bond(Z,Z);AXY=bond(X,X)+bond(Y,Y);AXm=bond(X,X)-bond(Y,Y)
  for th in (0.6,1.2,2.0):
    rx=expm(-1j*th/2*X);K=rx
    for _ in range(L-1):K=np.kron(K,rx)
    U=K*np.exp(1j*np.pi/4*zz)[None,:]
    w,E=np.linalg.eig(U+0.31*S+0.07*S@S);o=np.argsort(w.real+1e3*np.round(w.imag,7));w,E=w[o],E[:,o]
    best={}
    for nm,A in (("ZZ",AZ),("XX+YY",AXY),("XX-YY",AXm)):
      mx=0;i=0
      while i<n:
        j=i
        while j+1<n and abs(w[j+1]-w[i])<1e-7:j+=1
        Q,_=np.linalg.qr(E[:,i:j+1]);mx=max(mx,abs(np.linalg.eigvalsh(Q.conj().T@A@Q)).max());i=j+1
      best[nm]=round(mx,3)
    pred=1-np.tan(th/2)**2 if abs(th)<np.pi/2 else 0.5
    print(L,th,best,"predicted >=",round(pred,3),flush=True)
