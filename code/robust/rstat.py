import numpy as np
from scipy.stats import unitary_group
L=12;n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
cz=np.ones(n)
for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1)
# momentum k=1 basis
seen=np.zeros(n,bool);cols=[]
for s in range(n):
    if seen[s]: continue
    orb=[s];t=sh[s]
    while t!=s: orb.append(t);t=sh[t]
    seen[orb]=True;P=len(orb)
    if (1*P)%L: continue
    v=np.zeros(n,complex)
    for r,o in enumerate(orb): v[o]=np.exp(-2j*np.pi*1*r/L)
    cols.append(v/np.linalg.norm(v))
B=np.array(cols).T
for t in (3,4):
    V=unitary_group.rvs(2,random_state=t);K=V
    for _ in range(L-1):K=np.kron(K,V)
    Us=B.conj().T@(K*cz[None,:])@B
    e=np.sort(np.angle(np.linalg.eigvals(Us)));d=np.diff(np.r_[e,e[0]+2*np.pi])
    r=np.minimum(d[1:],d[:-1])/np.maximum(d[1:],d[:-1]);print("dim",len(e),"<r>",round(r.mean(),3))
