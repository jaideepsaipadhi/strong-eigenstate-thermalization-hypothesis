import numpy as np, sys
from commutant import ring_ops
def null_basis(M,tol=1e-9):
    if M.shape[0]==0: return np.eye(M.shape[1])
    u,s,vh=np.linalg.svd(M,full_matrices=True); return vh[(s>tol).sum():].conj().T
for L in [int(a) for a in sys.argv[1:]]:
    U0,Zt,T=ring_ops(L); N=2**L; zd=np.real(np.diag(Zt)).astype(int)
    res_all=[]
    for m in sorted(set(zd)):
        S=np.where(zd==m)[0]; W=np.zeros((N,len(S)),complex); W[S,np.arange(len(S))]=1
        while True:
            P=W@W.conj().T; M=(np.eye(N)-P)@U0@W           # leakage of U0 W out of span W
            K=null_basis(M); Wn=W@K
            if Wn.shape[1]==W.shape[1] or Wn.shape[1]==0: W=Wn; break
            W,_=np.linalg.qr(Wn)
        if W.shape[1]==0: continue
        Uh=U0@np.diag(np.exp(-0.6j*zd)); res=np.linalg.norm(Uh@W-W@(W.conj().T@Uh@W))
        res_all.append((m,W.shape[1],res,W))
    print(f"L={L}: invariant subspaces of U0 inside fixed-magnetization sectors: "+(", ".join(f"m={m}: dim {d} (U_h-invariance residual {r:.1e})" for m,d,r,_ in res_all) or "none"),flush=True)
    z=1-2*((np.arange(N)[:,None]>>(L-1-np.arange(L)))&1)
    zz=np.diag(np.mean([z[:,j]*z[:,(j+1)%L] for j in range(L)],axis=0))
    for m,d,r,W in res_all:
        lam,vv=np.linalg.eig(W.conj().T@U0@W); Wv=W@vv
        for j in range(d):
            psi=Wv[:,j]/np.linalg.norm(Wv[:,j]); M2=psi.reshape(2**(L//2),-1); sv=np.linalg.svd(M2,compute_uv=False)**2; sv=sv[sv>1e-14]
            print(f"   state: phase {np.angle(lam[j]):+.3f}  <Z_jZ_j+1>={np.real(psi.conj()@zz@psi):+.4f}  S_half={-(sv*np.log(sv)).sum():.3f}  top configs {[format(t,f'0{L}b') for t in np.argsort(-np.abs(psi))[:4]]}")

def local_dist(psi,L,l=3):
    T=psi.reshape([2]*L); rho=np.tensordot(T,T.conj(),axes=(list(range(l,L)),list(range(l,L)))).reshape(2**l,2**l)
    return 0.5*np.abs(np.linalg.eigvalsh(rho-np.eye(2**l)/2**l)).sum()
