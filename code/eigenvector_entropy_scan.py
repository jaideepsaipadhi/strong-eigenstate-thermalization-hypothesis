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
RES=[]
for kk in range(L//2+1):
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
    Bd2=B.tocsr()
    zdiag=zs[:,0]
    for i in range(n):
        if np.sum(np.abs(w-w[i])<1e-7)>1:continue
        psi=B@V[:,i];psi/=np.linalg.norm(psi)
        sv=np.linalg.svd(psi.reshape(2**(L//2),-1),compute_uv=False);p=sv**2;S=-(p*np.log2(p+1e-300)).sum()
        RES.append((S,kk,np.vdot(psi,zdiag*psi).real,np.vdot(psi,psi[idx^3]).real,np.angle(w[i])))
RES.sort()
print('L',L,'h',h,'non-degenerate eigenvectors:',len(RES),' entropy: min %.3f  1%%-quantile %.3f median %.3f max %.3f'%(RES[0][0],RES[len(RES)//100][0],RES[len(RES)//2][0],RES[-1][0]))
print('lowest-entropy eigenvectors (S, k, <Z0>, <X0X1>, phase):')
for r in RES[:8]:print('  %.3f  k=%d  z=%.3f  xx=%.3f  ph=%.3f'%r)
zs_=sorted(RES,key=lambda r:-abs(r[2]))[:4];print('largest |<Z0>|:',[(round(r[2],3),round(r[0],2),r[1]) for r in zs_])
