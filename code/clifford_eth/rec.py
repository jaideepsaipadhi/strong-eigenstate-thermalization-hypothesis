import numpy as np,time
exec(open('/tmp/th/cert.py').read().split("print('Q =")[0])
trans,out=automaton(numerator((1,0,1,1)));Qn=len(trans)
T=np.array([trans[q] for q in range(Qn)]);O=np.array(out)
R=O[:,None].copy()
for k in range(21):
  nR=np.empty((Qn,2*R.shape[1]),dtype=R.dtype);nR[:,0::2]=R[T[:,0]];nR[:,1::2]=R[T[:,1]];nR[:,0]=O;R=nR
a=R[0].astype(float)   # a(n), n<2^21, from certified automaton
kap=0.65
def Sset(K): return np.array([sum(((n>>j)&1)*4**j for j in range(K)) for n in range(2**K)])
t0=time.time()
for K in range(4,12):
  S=Sset(K);D=np.abs(S[:,None]-S[None,:]);M=np.where(a[D]==1,-kap,1.0)
  lam=np.linalg.eigvalsh(M)[-1]
  # C_K: rows s' (eps0=1), cols t' (eps0=0): lag 1+4(s'-t')
  Dc=np.abs(1+4*(S[:,None]-S[None,:]));C=np.where(a[Dc]==1,-kap,1.0)
  nc=np.linalg.norm(C,2)
  print(f'K={K} |S|={2**K} λmax(M_K)={lam:.2f} ε<={np.sqrt(lam/2**K):.3f}  ||C_K||={nc:.2f}  [{time.time()-t0:.0f}s]',flush=True)
