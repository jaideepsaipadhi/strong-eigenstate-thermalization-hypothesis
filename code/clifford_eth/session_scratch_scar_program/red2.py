import numpy as np, sys
from scipy.optimize import minimize
h=float(sys.argv[1]); D=int(sys.argv[2]); sing=sys.argv[3]; R=int(sys.argv[4])
I=np.eye(D)
def op(Pp,Pm,kap):
  a=kap*np.exp(1j*h)/np.sqrt(2); b=1j*kap*np.exp(-1j*h)/np.sqrt(2)
  A0=(Pp+Pm)/2; A1=(Pp-Pm)/2j
  L=lambda M,N: np.kron(M,N.T)   # vec(M X N)= kron(M,N^T) vec(X) row-major
  Z=np.zeros((D*D,D*D))
  rows=[np.hstack([L(I,Pp),Z]),            # P Pi+ =0
        np.hstack([Z,L(I,Pm)]),            # Q Pi- =0
        np.hstack([L(A0,I), a*L(I,Pp)-L(A0,I)]),   # a Q Pi+ - A0(Q-P)=0
        np.hstack([b*L(I,Pm)-L(A1,I), -L(A1,I)])]  # b P Pi- - A1(P+Q)=0
  return np.vstack(rows)
def unpack(x):
  n=D*D; c=x[:4*n]+1j*x[4*n:8*n]; Pp=c[:n].reshape(D,D); Pm=c[n:2*n].reshape(D,D)
  if sing=='p': u=c[2*n:3*n].reshape(D,D); Pp=Pp@ (I-np.outer(u[:,0],u[:,0].conj())/np.vdot(u[:,0],u[:,0]))
  return Pp,Pm,np.exp(1j*x[-1])
def inj(Pp,Pm):  # injectivity proxy: second transfer eigenvalue
  A=[(Pp+Pm)/2,(Pp-Pm)/2j]; E=sum(np.kron(a,a.conj()) for a in A); e=np.sort(np.abs(np.linalg.eigvals(E)))[::-1]; return (e[1]/e[0] if len(e)>1 else 0)
def cost(x):
  Pp,Pm,k=unpack(x); s=np.sqrt((np.abs(Pp)**2).sum()+(np.abs(Pm)**2).sum())
  sv=np.linalg.svd(op(Pp/s,Pm/s,k),compute_uv=False); w=np.linalg.svd(np.hstack([Pp,Pm])/s,compute_uv=False)[-1]; w2=np.linalg.svd(np.vstack([Pp,Pm])/s,compute_uv=False)[-1]; return sv[-1]/min(w,w2)
rng=np.random.default_rng(2); out=[]
for r in range(R):
  res=minimize(cost,rng.normal(size=8*D*D+1),method='L-BFGS-B',options={'maxiter':500})
  Pp,Pm,k=unpack(res.x); out.append((res.fun,inj(Pp,Pm)))
out.sort(); print(f"h={h} D={D} singular={sing}: best sigma_min, |lam2/lam1| =",[(f'{a:.1e}',f'{b:.3f}') for a,b in out[:3]])
