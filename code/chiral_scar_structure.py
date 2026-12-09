import numpy as np,sys,time
from scipy.linalg import expm
import scipy.sparse as sp
L=int(sys.argv[1]);h=float(sys.argv[2]);D=2**L;t0=time.time()
idx=np.arange(D);rot=lambda v:((v<<1)|(v>>(L-1)))&(D-1)
orb=np.empty((L,D),int);orb[0]=idx
for r in range(1,L):orb[r]=rot(orb[r-1])
rep=orb.min(0);isrep=rep==idx
bits=(idx[:,None]>>np.arange(L))&1;zs=1-2*bits
diag=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)))
ux=expm(-1j*np.pi/4*np.array([[0,1],[1,0]]))
OUT=[]
for kk in (0,L//2):
    ph=np.exp(-2j*np.pi*kk*np.arange(L)/L)
    reps=idx[isrep];cols=[];rows=[];vals=[];n=0
    for a in reps:
        v={}
        for r in range(L):v[orb[r][a]]=v.get(orb[r][a],0)+ph[r]
        nv=np.sqrt(sum(abs(x)**2 for x in v.values()))
        if nv<1e-9:continue
        for s_,x in v.items():rows.append(s_);cols.append(n);vals.append(x/nv)
        n+=1
    B=sp.csc_matrix((vals,(rows,cols)),shape=(D,n))
    Bd=B.multiply(diag[:,None]).tocsc();Bh=B.conj().T.tocsr();Uk=np.empty((n,n),complex)
    for a in range(0,n,400):
        b=min(n,a+400);M=Bd[:,a:b].toarray().reshape([2]*L+[b-a])
        for j in range(L):M=np.moveaxis(np.tensordot(ux,np.moveaxis(M,L-1-j,0),axes=(1,0)),0,L-1-j)
        Uk[:,a:b]=Bh@M.reshape(D,b-a);del M
    w,V=np.linalg.eig(Uk)
    XB=B.tocsr()[idx^3,:];Ak=(B.conj().T@XB).toarray();Ak=(Ak+Ak.conj().T)/2
    for lam in ([1,-1] if L%4==0 else [1j,-1j]):
        sel=np.abs(w-lam)<1e-7;d=sel.sum()
        if d==0:continue
        Q,_=np.linalg.qr(V[:,sel]);e=np.linalg.eigvalsh(Q.conj().T@Ak@Q)
        ee,ev=np.linalg.eigh(Q.conj().T@Ak@Q);psi=B@(Q@ev[:,0]);OUT.append(psi/np.linalg.norm(psi))
        print('L',L,'h',h,'k',kk,'lam',lam,'sector dim',n,'d',d,'lowest',np.round(e[:3],3),'highest',np.round(e[-2:],3),' random scale %.3f'%(2*np.sqrt(d/n/L)),'t=%.0fs'%(time.time()-t0),flush=True)

O=np.array(OUT).T
def XXv(v,a,b):return v[idx^(1<<a)^(1<<b)]
rotm=orb[1]  # T: state index map
def Tn(v,n):
    for _ in range(n):
        w=np.empty_like(v);w[rotm]=v;v=w
    return v
def Uap(v):
    M=(diag*v).reshape([2]*L)
    for j in range(L):M=np.moveaxis(np.tensordot(ux,np.moveaxis(M,L-1-j,0),axes=(1,0)),0,L-1-j)
    return M.reshape(-1)
G=O.conj().T@np.column_stack([XXv(O[:,i],0,1) for i in range(4)]);G=(G+G.conj().T)/2
e,W=np.linalg.eigh(G);print('X0X1 in 4-dim outlier span: eig',np.round(e,3))
for i in range(4):
    phi=O@W[:,i]
    sv=np.linalg.svd(phi.reshape(2**(L//2),-1),compute_uv=False);p=sv**2;S=-(p*np.log2(p+1e-300)).sum()
    bonds=[np.vdot(phi,XXv(phi,j,j+1)).real for j in range(4)]
    print(' state',i,'S_half=%.3f'%S,'rank(>1e-8)=',(p>1e-8).sum(),'top p',np.round(p[:5],3),'<X_jX_j+1> j=0..3',np.round(bonds,3),'|<T^2>|=%.3f |<U^2>|=%.3f |<T>|=%.3f |<U>|=%.3f'%(abs(np.vdot(phi,Tn(phi,2))),abs(np.vdot(phi,Uap(Uap(phi)))),abs(np.vdot(phi,Tn(phi,1))),abs(np.vdot(phi,Uap(phi)))))
phi=O@W[:,0]
def rdm(v,sites):
    t=v.reshape([2]*L);ax=[L-1-s_ for s_ in sites];t=np.moveaxis(t,ax,range(len(ax))).reshape(2**len(ax),-1);return t@t.conj().T
def ent(r):
    p=np.linalg.eigvalsh(r);p=p[p>1e-14];return -(p*np.log2(p)).sum()
print('S(0)=%.3f S(01)=%.3f S(12)=%.3f S(0123)=%.3f S(1234)=%.3f S(0..5)=%.3f'%tuple(ent(rdm(phi,s_)) for s_ in ([0],[0,1],[1,2],[0,1,2,3],[1,2,3,4],[0,1,2,3,4,5])))
r=rdm(phi,[0,1]);Pm={'I':np.eye(2),'X':np.array([[0,1],[1,0]]),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1.,-1])}
print('2-site Paulis (site0,site1) on strong bond:',{a+b:round(np.trace(r@np.kron(Pm[a],Pm[b])).real,3) for a in 'IXYZ' for b in 'IXYZ' if abs(np.trace(r@np.kron(Pm[a],Pm[b])))>0.02})
print('spec rho01',np.round(np.linalg.eigvalsh(r),4),' spec rho12',np.round(np.linalg.eigvalsh(rdm(phi,[1,2])),4))
