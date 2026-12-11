import numpy as np
rng=np.random.default_rng(0); h=0.83; D=3
X=np.array([[0,1],[1,0]],complex); I=np.eye(2)
G=(I-1j*X)/np.sqrt(2)@np.diag([np.exp(-1j*h),np.exp(1j*h)])
z=np.array([1,-1]); c=np.array([2**-.25, np.sqrt(-1j/np.sqrt(2)+0j)])
v=[np.array([c[0],c[1]*z[t]]) for t in range(2)]
g=np.array([[v[u]@v[t] for t in range(2)] for u in range(2)])
print('g == exp(-i pi/4 z z):',np.allclose(g,np.exp(-1j*np.pi/4*np.outer(z,z))))
A=rng.normal(size=(2,D,D))+1j*rng.normal(size=(2,D,D))
B=[sum(G[s,t]*np.kron(np.outer(v[t],v[t]),A[t]) for t in range(2)) for s in range(2)]
# check B reproduces U on a ring (ZZ phase + G) for L=5
L=5
def mps(T,L):
  d=T[0].shape[0]; psi=np.zeros(2**L,complex)
  for i in range(2**L):
    M=np.eye(d,dtype=complex)
    for j in range(L): M=M@T[(i>>(L-1-j))&1]
    psi[i]=np.trace(M)
  return psi
psi=mps(A,L); idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
w=(np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))*psi).reshape([2]*L)
for j in range(L): w=np.moveaxis(np.tensordot(G,w,axes=([1],[j])),0,j)
print('MPO matches U on ring:',np.allclose(w.reshape(-1),mps(B,L)))
# reduction identity: for random X, (v_u^T⊗I)B^s X == sum_t G_st g_ut A^t Y_t
Xm=rng.normal(size=(2*D,D))+0j; Y=[np.kron(v[t][None,:],np.eye(D))@Xm for t in range(2)]
ok=all(np.allclose(np.kron(v[u][None,:],np.eye(D))@B[s]@Xm, sum(G[s,t]*g[u,t]*A[t]@Y[t] for t in range(2))) for s in range(2) for u in range(2))
print('projection identity:',ok)
