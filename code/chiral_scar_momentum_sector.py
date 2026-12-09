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
for kk in (0,):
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
        print('L',L,'h',h,'k',kk,'lam',lam,'sector dim',n,'d',d,'lowest',np.round(e[:3],3),'highest',np.round(e[-2:],3),' random scale %.3f'%(2*np.sqrt(d/n/L)),'t=%.0fs'%(time.time()-t0),flush=True)
