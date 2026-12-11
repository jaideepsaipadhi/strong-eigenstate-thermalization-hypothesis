exec(open('/tmp/th/gen.py').read().split("if __name__")[0])
import networkx as nx
def seq_from(T,O,N):
  Qn=len(O);R=O[:,None].copy();K=int(np.log2(N))
  for k in range(K):
    nR=np.empty((Qn,2*R.shape[1]),dtype=R.dtype);nR[:,0::2]=R[T[:,0]];nR[:,1::2]=R[T[:,1]];nR[:,0]=O;R=nR
  return R[0]
for name,sp in [('X1X2X3X4X5',{1:'X',2:'X',3:'X',4:'X',5:'X'}),('Y1Y2Z3Y4Z5',{1:'Y',2:'Y',3:'Z',4:'Y',5:'Z'}),('X0Y1Y2X3Z4',{0:'X',1:'Y',2:'Y',3:'X',4:'Z'})]:
  T,O=certified(sp);a=seq_from(T,O,1<<18)
  Bm=np.zeros((len(O),)*2)
  for q in range(len(O)):
    for b in (0,1): Bm[q,T[q,b]]+=1
  ev=np.round(sorted(np.linalg.eigvals(Bm),key=abs)[::-1][:5],3)
  zc=[(m,r) for m in range(2,65) for r in range(m) if not a[r::m][1 if r==0 else 0:].any()]
  mins=[(m,r) for (m,r) in zc if not any(m%m2==0 and r%m2==r2 for (m2,r2) in zc if m2<m)]
  print(name,'states',len(O),'top eig B(0):',ev,'anticomm density',round(a[1:].mean(),3))
  print('   always-commuting lag classes (minimal, m<=64):',mins[:10])
  for Tn in (64,256,1024):
    idx=np.arange(Tn);A=a[np.abs(idx[:,None]-idx[None,:])].astype(bool);np.fill_diagonal(A,False)
    G=nx.from_numpy_array(A);cl=max(nx.find_cliques(G),key=len) if Tn<=256 else None
    print(f'   T={Tn}: max anticommuting clique',len(cl) if cl else '-',sorted(cl) if cl and Tn==256 else '')
