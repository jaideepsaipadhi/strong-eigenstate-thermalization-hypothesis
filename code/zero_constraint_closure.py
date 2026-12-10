# Constraint closure ("quantum subshift") for (T^2,tau^2)-invariant states with a local zero.
import numpy as np,sys
from scipy.linalg import expm
h=float(sys.argv[1]);N=int(sys.argv[2]);mode=sys.argv[3];seedn=int(sys.argv[4]) if len(sys.argv)>4 else 0
X=np.array([[0,1],[1,0]],complex);ux=expm(-1j*np.pi/4*X);rng=np.random.default_rng(seedn)
def Uop(n):
    idx=np.arange(2**n);bits=(idx[:,None]>>np.arange(n-1,-1,-1))&1;zs=1-2*bits   # axis j = site j
    d=np.exp(-1j*(np.pi/4*(zs[:,:-1]*zs[:,1:]).sum(1)+h*zs.sum(1)))
    K=np.array([[1.]],complex)
    for j in range(n):K=np.kron(K,ux)
    return K*d[None,:]
def orth(M,tol=1e-9):
    if M.shape[1]==0:return M
    u,s,_=np.linalg.svd(M,full_matrices=False);return u[:,s>tol]
I2=np.eye(2)
def scar_dimer():
    L=8;idx=np.arange(2**L);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));K=np.array([[1.]],complex)
    for j in range(L):K=np.kron(K,ux)
    U=K*d[None,:];Z=np.diag([1.,-1]).astype(complex);m=np.array([1,-1])/np.sqrt(2);Fd=expm(1j*h*Z);Dd=expm(1j*np.pi/4*np.kron(Z,Z))
    for a in (Dd@np.kron(m,Fd@m),Dd@np.kron(Fd@m,m)):
        s=np.array([1.+0j])
        for _ in range(L//2):s=np.kron(s,a)
        if abs(abs(np.vdot(s,U@(U@s)))-1)<1e-9:return a,U@s
    raise SystemExit('scar not found')
A,Us=scar_dimer()
# families K[b][p][n]: orthonormal bases
K={(b,p,n):np.zeros((2**n,0),complex) for b in (0,1) for p in (0,1) for n in range(1,N+1)}
perp=orth(np.eye(4)-np.outer(A,A.conj()))          # 3-dim complement of the dimer
if mode=='perp1':c=rng.normal(size=3)+1j*rng.normal(size=3);K[(0,0,2)]=orth((perp@c).reshape(4,1))
elif mode=='perp2':c=rng.normal(size=(3,2))+1j*rng.normal(size=(3,2));K[(0,0,2)]=orth(perp@c)
elif mode=='perp3':K[(0,0,2)]=perp
elif mode=='rand1':K[(0,0,2)]=orth((rng.normal(size=4)+1j*rng.normal(size=4)).reshape(4,1))
elif mode=='rand3':
    v=rng.normal(size=(2,2,2))+1j*rng.normal(size=(2,2,2));v=v.reshape(8,1)
    for b in (0,1):
        for p in (0,1):K[(b,p,3)]=orth(v)      # T- and tau-invariant single 3-site zero
Ap=np.linalg.eigh(np.einsum('aijb,akjb... ->ik' if False else 'abcd,aecd->be',Us.reshape(2,4,4,2*2**4//2//1//1//1//1//1//1//1//1//1//1//1//1//1//1//1//1//1//1//1//1//1//1) if False else Us.reshape(2,4,-1)[:,:,:].reshape(2,4,32,1),Us.conj().reshape(2,4,32,1)))[1][:,-1]
perpm=orth(np.eye(4)-np.outer(Ap,Ap.conj()))
def rv(n):return rng.normal(size=n)+1j*rng.normal(size=n)
if mode=='mirror1':K[(0,0,2)]=orth((perpm@rv(3)).reshape(4,1))
elif mode=='both1':
    B=orth(np.eye(4)-orth(np.stack([A,Ap],1))@orth(np.stack([A,Ap],1)).conj().T);K[(0,0,2)]=orth((B@rv(2)).reshape(4,1))
elif mode=='randn3':K[(0,0,3)]=orth(rv(8).reshape(8,1))
elif mode=='randn4':K[(0,0,4)]=orth(rv(16).reshape(16,1))
elif mode=='scar4':
    AA=np.kron(A,A);P=orth(np.eye(16)-np.outer(AA,AA.conj()));K[(0,0,4)]=orth((P@rv(15)).reshape(16,1))
Us_={n:Uop(n) for n in range(3,N+1)}
def sweep():
    ch=False
    for n in range(2,N+1):
        for b in (0,1):
            for p in (0,1):
                parts=[K[(b,p,n)],np.kron(K[(b,p,n-1)],I2),np.kron(I2,K[(b,(p+1)%2,n-1)])]
                if n>=3:
                    U=Us_[n]
                    parts.append(U.conj().T@np.kron(np.kron(I2,K[((b+1)%2,(p+1)%2,n-2)]),I2))
                    parts.append(U@np.kron(np.kron(I2,K[((b+1)%2,(p+1)%2,n-2)]),I2))
                new=orth(np.hstack(parts))
                if new.shape[1]>K[(b,p,n)].shape[1]:ch=True
                K[(b,p,n)]=new
    for n in range(N-1,0,-1):                      # downward closure
        for b in (0,1):
            for p in (0,1):
                big=K[(b,p,n+1)];PV=np.eye(2**(n+1))-big@big.conj().T
                Mx=np.vstack([PV@np.kron(np.eye(2**n),e.reshape(2,1)) for e in np.eye(2)])
                big2=K[(b,(p-1)%2,n+1)];PV2=np.eye(2**(n+1))-big2@big2.conj().T
                Mx2=np.vstack([PV2@np.kron(e.reshape(2,1),np.eye(2**n)) for e in np.eye(2)])
                add=[]
                for Mm in (Mx,Mx2):
                    u,s,vh=np.linalg.svd(Mm);r=(s>1e-9).sum();add.append(vh[r:].conj().T)
                new=orth(np.hstack([K[(b,p,n)]]+add))
                if new.shape[1]>K[(b,p,n)].shape[1]:ch=True
                K[(b,p,n)]=new
    return ch
it=0
while sweep() and it<12:it+=1
print('h=%.2f N=%d mode=%s seed=%d sweeps=%d ; dim V (support) per (b,p):'%(h,N,mode,seedn,it+1))
for n in range(1,N+1):print('  n=%d:'%n,[2**n-K[(b,p,n)].shape[1] for b in (0,1) for p in (0,1)])
k2=K[(0,0,2)];print('  K[0][0][2] dim',k2.shape[1],' ; |<A_h|K>| =',np.linalg.norm(k2.conj().T@A))
