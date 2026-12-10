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
from scipy.linalg import expm as _e
X2=np.array([[0,1],[1,0]],complex);Y2=np.array([[0,-1j],[1j,0]]);Z2=np.diag([1.,-1]).astype(complex);PP={'I':np.eye(2),'X':X2,'Y':Y2,'Z':Z2}
def op1(v,g,j):
    M=v.reshape([2]*L+[-1]);return np.moveaxis(np.tensordot(g,np.moveaxis(M,L-1-j,0),axes=(1,0)),0,L-1-j).reshape(D,-1)
def Uf(v):
    v=diag[:,None]*v
    for j in range(L):v=op1(v,ux,j)
    return v
rotm=orb[1]
def Sf(v):
    w=np.empty_like(v);w[rotm]=v;return w
minus=np.array([1,-1])/np.sqrt(2);Ad=_e(1j*np.pi/4*np.kron(Z2,Z2))@np.kron(_e(1j*h*Z2)@minus,minus)
psi=np.array([1.+0j])
for m in range(L//2):psi=np.kron(Ad,psi)
psi=psi.reshape(D,1);MULT=np.hstack([psi,Sf(psi),Uf(psi),Sf(Uf(psi))]);MULT,_=np.linalg.qr(MULT)
STORE={}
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
    for lam in ([1,-1] if L%4==0 else [1j,-1j]):
        sel=np.abs(w-lam)<1e-7;d=sel.sum();Q,_=np.linalg.qr(V[:,sel]);QF=B@Q
        QF=QF-MULT@(MULT.conj().T@QF);u_,s_,_=np.linalg.svd(QF,full_matrices=False);QF=u_[:,s_>1e-6]
        STORE[(kk,lam)]=QF
for lam in ([1,-1] if L%4==0 else [1j,-1j]):
    Q0,Qp=STORE[(0,lam)],STORE[(L//2,lam)]
    out=[]
    for a in 'XYZ':
        A=sum(((-1)**j)*op1(Qp,PP[a],j) for j in range(L))/L          # staggered single-site
        C=Q0.conj().T@A;sv=np.linalg.svd(C,compute_uv=False);out.append((a+'_stag',round(float(sv[0]),3)))
    for a,b in (('X','X'),('Z','Z'),('Y','Y'),('Y','Z'),('Z','Y')):
        A=sum(((-1)**j)*op1(op1(Qp,PP[b],(j+1)%L),PP[a],j) for j in range(L))/L
        C=Q0.conj().T@A;sv=np.linalg.svd(C,compute_uv=False);out.append((a+b+'_stag',round(float(sv[0]),3)))
    print('L',L,'h',h,'lam',lam,'dims',Q0.shape[1],Qp.shape[1],' top singular values of K_0 -> K_pi blocks:',out,' (%.0fs)'%(time.time()-t0),flush=True)
