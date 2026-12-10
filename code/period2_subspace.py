# The period-2 subspace P = ker(U^2 - c^2) built as the space where the involutions Sigma and V' = Sigma U / c' commute.
import numpy as np,sys,time,itertools
h=float(sys.argv[1]);L=int(sys.argv[2]);D=2**L;t0=time.time()
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);S1=(Y+Z)/np.sqrt(2);Pm={'X':X,'Y':Y,'Z':Z}
idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
d=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)))
def ap(M,op,j):return np.moveaxis(np.tensordot(op,np.moveaxis(M,j,0),axes=(1,0)),0,j)
def allsite(V,op):
    M=V.reshape([2]*L+[-1])
    for j in range(L):M=ap(M,op,j)
    return M.reshape(D,-1)
# V = Y^{(x)L} diag(d):  V|z> = d(z) (prod_j i z_j) |zbar>
yph=(1j)**L*np.prod(zs,axis=1);flip=D-1-idx;a=d*yph                 # V|z> = a(z)|flip(z)>
cp=np.sqrt(complex((-1j)**L));assert np.allclose(a*a[flip],cp**2)
half=idx[idx<flip];n=len(half)
def Bq(eps):
    B=np.zeros((D,n),complex);B[half,np.arange(n)]=1/np.sqrt(2);B[flip[half],np.arange(n)]=eps*a[half]/cp/np.sqrt(2);return B
Ps=[]
for eps in (1,-1):
    B=Bq(eps);Bo=Bq(-eps);G=Bo.conj().T@allsite(B,S1)
    u,s,vh=np.linalg.svd(G);k=(s<1e-9).sum();Ps.append(B@vh[len(s)-k:].conj().T)
Pb=np.hstack(Ps);dimP=Pb.shape[1]
# sanity: U^2 = c^2 on P
ux=(np.eye(2)-1j*X)/np.sqrt(2)
def U(V):return allsite(d[:,None]*V,ux)
res=np.linalg.norm(U(U(Pb))-(-1j)**L*Pb)   # c^2 = (-i)^L up to our phase convention
print('L=%d h=%.2f: dim P = %d (V\'=+1: %d, V\'=-1: %d) ; ||U^2 P - (-i)^L P|| = %.1e   (%.0fs)'%(L,h,dimP,Ps[0].shape[1],Ps[1].shape[1],res,time.time()-t0),flush=True)
def comp(ops):
    M=Pb.reshape([2]*L+[-1])
    for j,p in ops:M=ap(M,Pm[p],j)
    A=Pb.conj().T@M.reshape(D,-1);A=(A+A.conj().T)/2;w=np.linalg.eigvalsh(A);return np.abs(w).max(),np.trace(A).real/dimP
out=[]
for name,ops in [('Z0',[(0,'Z')]),('X0',[(0,'X')]),('Y0',[(0,'Y')]),('X0X1',[(0,'X'),(1,'X')]),('Y0Z1',[(0,'Y'),(1,'Z')]),('Y0Y1',[(0,'Y'),(1,'Y')]),('Z0Z1',[(0,'Z'),(1,'Z')]),
                 ('X0X2',[(0,'X'),(2,'X')]),('Z0Z2',[(0,'Z'),(2,'Z')]),('X0X3',[(0,'X'),(3,'X')]),('X0X1X2',[(0,'X'),(1,'X'),(2,'X')]),('Z0Z1Z2',[(0,'Z'),(1,'Z'),(2,'Z')])]:
    mx,av=comp(ops);out.append('%s: max %.3f avg %+.3f'%(name,mx,av))
print('   over all period-2 vectors (max |<A>|) and in the maximally mixed state on P (avg):');print('   '+' | '.join(out[:6]));print('   '+' | '.join(out[6:]),'  (%.0fs)'%(time.time()-t0))
