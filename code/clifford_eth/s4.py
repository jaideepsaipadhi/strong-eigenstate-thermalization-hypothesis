import sys;sys.path.insert(0,'/tmp/th')
exec(open('/tmp/th/fix.py').read().split("for name,sp in [('X0',")[0])
import networkx as nx
N=60000
a=seqg(mk({0:'X',1:'Y'}),N)
def v2(d):
  k=0
  while d%2==0: d//=2;k+=1
  return k
E=[d for d in range(1,N) if v2(d)%2==1]
print('a(d)=0 on all d<60000 with v2(d) odd:',not a[E].any(), ' anticomm density on v2-even lags:',round(a[[d for d in range(1,N) if v2(d)%2==0]].mean(),3))
for K in ():
  S=[sum(((n>>j)&1)*4**j for j in range(K)) for n in range(2**K)]
  S=[t for t in S if t<N]
  A=np.array([[a[abs(s-t)] if s!=t else 0 for t in S] for s in S]).astype(bool)
  Gc=nx.from_numpy_array((~A)&~np.eye(len(S),dtype=bool))
  m=max(nx.coloring.greedy_color(Gc,strategy='DSATUR').values())+1
  mc=len(max(nx.find_cliques(Gc),key=len)) if len(S)<=64 else None
  print(f'|S|={len(S)} (T={max(S)+1}) clique-cover m={m} bound sqrt(m/|S|)={np.sqrt(m/len(S)):.3f} max commuting set={mc}')
import cvxpy as cp
for K in (4,5,6):
  S=[sum(((n>>j)&1)*4**j for j in range(K)) for n in range(2**K)]
  A=np.array([[a[abs(s-t)] if s!=t else 0 for t in S] for s in S]).astype(bool)
  n=len(S);Bv=cp.Variable((n,n),symmetric=True);iu=np.argwhere(np.triu(A,1))
  p=cp.Problem(cp.Maximize(cp.sum(Bv)),[Bv>>0,cp.trace(Bv)==1,Bv[iu[:,0],iu[:,1]]==0]);p.solve(solver='CLARABEL')
  print(f'theta on S, |S|={n}: {p.value:.2f}  eps<= {np.sqrt(p.value/n):.3f}',flush=True)
