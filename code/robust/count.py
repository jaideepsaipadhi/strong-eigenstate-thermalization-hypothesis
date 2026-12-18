import numpy as np,sys
from scipy.linalg import expm
from scipy.stats import unitary_group
X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1])
Vs={"farV":expm(-1j*0.45*X)@expm(-1j*0.3*Z)@expm(-1j*0.2*X),"haar7":unitary_group.rvs(2,random_state=7)}
for nm,V in Vs.items():
  V=V/np.sqrt(np.linalg.det(V))  # fix global phase to SU(2)
  for L in (4,6,8,10,12):
    n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
    cz=np.ones(n)
    for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
    K=V
    for _ in range(L-1):K=np.kron(K,V)
    w=np.linalg.eigvals(K*cz[None,:])
    vals,cnt=np.unique(np.round(w,7),return_counts=True)
    print(nm,L,[(np.round(v,3),c) for v,c in zip(vals,cnt) if c>2],flush=True)
