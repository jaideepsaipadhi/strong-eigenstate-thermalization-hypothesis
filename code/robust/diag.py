import numpy as np
from scipy.stats import unitary_group
X=np.array([[0,1],[1,0]],complex)
L=10;V=unitary_group.rvs(2,random_state=4)
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
cz=np.ones(n)
for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
K=V
for _ in range(L-1):K=np.kron(K,V)
U=K*cz[None,:]
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1); S=np.eye(n)[sh]
w,E=np.linalg.eig(U+0.31*S+0.07*S@S)
o=np.argsort(w.real+1e3*np.round(w.imag,7));w,E=w[o],E[:,o]
A=0
for j in range(L):
    ops=[np.eye(2)]*L;ops[j]=X;M=ops[L-1]
    for q in range(L-2,-1,-1):M=np.kron(M,ops[q])
    A=A+M
A/=L;i=0;out=[];dims=[]
while i<n:
    j=i
    while j+1<n and abs(w[j+1]-w[i])<1e-7:j+=1
    Q,_=np.linalg.qr(E[:,i:j+1]);ev,W=np.linalg.eigh(Q.conj().T@A@Q)
    k=np.argmax(abs(ev)); out.append((abs(ev[k]),j-i+1,Q@W[:,k])); dims.append(j-i+1); i=j+1
out.sort(key=lambda t:-t[0])
print("degeneracy histogram",np.unique(dims,return_counts=True))
for v,dm,vec in out[:6]:
    p=np.abs(vec)**2; ent=-(p*np.log(p+1e-30)).sum()
    print(round(v,3),"eigspace dim",dm,"Z-basis participation entropy",round(ent,2),"top basis weights",np.round(np.sort(p)[-3:],3))
vec=out[0][2]
for c in range(1,6):
    s=np.linalg.svd(vec.reshape(2**c,-1),compute_uv=False); print("cut",c,"schmidt",np.round(s[:6],4))
for c in range(1,6):
    s=np.linalg.svd(vec.reshape(2**c,-1),compute_uv=False); print("rank cut",c,(s>1e-8).sum())
print("val",repr(out[0][0]),"quasienergy",np.angle(np.vdot(vec,U@vec)),"momentum phase",np.angle(np.vdot(vec,S@vec))/(2*np.pi/L))
print("V",np.round(V,4))
