import sys;sys.path.insert(0,'/tmp/th')
exec(open('/tmp/th/fix.py').read().split("for name,sp in [('X0',")[0])
N=60000;a=seqg(mk({0:'X',1:'Y'}),N).astype(float)
res=[]
for K in range(3,9):
  S=np.array([sum(((n>>j)&1)*4**j for j in range(K)) for n in range(2**K)])
  D=np.abs(S[:,None]-S[None,:]);Aac=a[D];np.fill_diagonal(Aac,0)
  best=(np.inf,0)
  for k in np.linspace(0,3,61):
    M=np.where(Aac==1,-k,1.0);lam=np.linalg.eigvalsh(M)[-1];best=min(best,(lam,k))
  lam,k=best;res.append((K,lam,k));print(f'K={K} |S|={2**K} best κ={k:.2f} λmax={lam:.2f} ε<={np.sqrt(lam/2**K):.3f}',flush=True)
for (K1,l1,_),(K2,l2,_) in zip(res,res[1:]): print(f'  growth ratio {K1}->{K2}: {l2/l1:.3f}')
