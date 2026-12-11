exec(open('/tmp/cl/crit.py').read().split("M=MM\nflag=")[0])
import collections,random
def Dodd(Dc): return frozenset((e,j) for j,c in enumerate(Dc) for e in c if e%2)
# 1) Lemma A check on random circuits
DT=Dt_of;bad=0
for t in range(40):
  Mo=Mmat(stim.Tableau.random(2),stim.Tableau.random(2));M2=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  Dc2=DT(M2);f=[set(x) for x in series_inv(Dc2,200)];c=np.zeros(210,dtype=np.uint8)
  for a,b in Dodd(Dc2):
    for n in range(200):
      if -a in f[n]: c[n+b]^=1
  bad+=c[:200].any()
print('Lemma A: D_odd in K failures over 40 random circuits:',bad)
# 2) VaVb flagged strings: structure of Lambda^j(Q_v)
M=MM
Va=np.kron(I2,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
fl={(n,s0):f for k,s0,n,f in threshold(Mmat(stim.Tableau.from_unitary_matrix(Va,endian='big'),stim.Tableau.from_unitary_matrix(Vb,endian='big')))[1]}
u=frozenset({(1,0),(-1,1)})
def inspan(P,gens):
  basis=sorted(set().union(P,*gens));idx={b:i for i,b in enumerate(basis)}
  def vecof(Q):
    x=np.zeros(len(basis),dtype=np.uint8)
    for m in Q: x[idx[m]]=1
    return x
  A=np.array([vecof(g) for g in gens]) if gens else np.zeros((0,len(basis)),dtype=np.uint8)
  r1=len(rref(A)[1]) if len(gens) else 0
  r2=len(rref(np.vstack([A,vecof(P)]))[1])
  return r1==r2
shown=0
for (n,s0),p in list(fl.items()):
  PP=Qv(vec(n,s0))
  for j in range(2): PP=Lam(bm(PP,D2))
  # generators: t^b y^k D (trivial), t^b u  within PP's box
  ys=[a for a,b in PP] or [0];bs=[b for a,b in PP] or [0]
  gens=[bm(frozenset({(k,b)}),D2) for k in range(min(ys)-3,max(ys)+4) if k!=0 for b in range(0,max(bs)+1)]
  gu=[bm(frozenset({(k,b)}),u) for k in (0,) for b in range(0,max(bs)+2)]
  ok_u=inspan(PP,gu);ok_all=inspan(PP,gens+gu)
  if shown<6: print(n,s0,'Lambda^2(Q_v)=',fmt(PP) if PP else '0','| in F2[t]u:',ok_u,'| in triv+F2[t]u:',ok_all);shown+=1
cnt=collections.Counter()
for (n,s0),p in fl.items():
  PP=Qv(vec(n,s0))
  for j in range(2): PP=Lam(bm(PP,D2))
  cnt['zero' if not PP else ('F2[t]u' if inspan(PP,[bm(frozenset({(0,b)}),u) for b in range(6)]) else 'other')]+=1
print('VaVb flagged strings, Lambda^2(Q_v) classification:',dict(cnt))
