exec(open('/tmp/cl/gen_qca.py').read().split("if __name__")[0])
import itertools
def pm(a,b):
  r=set()
  for i in a:
    for j in b: r^={i+j}
  return frozenset(r)
def pa(*xs):
  r=set()
  for x in xs: r^=set(x)
  return frozenset(r)
Z=frozenset();One=frozenset({0})
def Mmat_gen(m,layers,L=None):
  L=L or 24*m;Ui=build(L,m,layers);c0=L//(2*m);n=2*m
  M=[[set() for _ in range(n)] for _ in range(n)]
  for c in range(n):
    sub,kind=divmod(c,2);p=stim.PauliString(L);p[c0*m+sub]='XZ'[kind];q=Ui(p);xs,zs=q.to_numpy()
    for site in range(L):
      cell,s=divmod(site,m);off=cell-c0
      if xs[site]: M[2*s][c]^={off}
      if zs[site]: M[2*s+1][c]^={off}
  return [[frozenset(x) for x in row] for row in M]
def charpoly(M):
  n=len(M);tot={}
  # Faddeev–LeVerrier fails in char 2; use permutation expansion with lambda on diagonal
  for perm in itertools.permutations(range(n)):
    t={0:One}
    for i in range(n):
      e={0:M[i][perm[i]]} if i!=perm[i] else {0:M[i][i],1:One}
      nt={}
      for a,x in t.items():
        for b,y in e.items(): nt[a+b]=pa(nt.get(a+b,Z),pm(x,y))
      t=nt
    for k,x in t.items(): tot[k]=pa(tot.get(k,Z),x)
  return tot
def rref(A):
  A=A.copy()%2;piv=[];row=0
  for col in range(A.shape[1]):
    nz=np.nonzero(A[row:,col])[0]
    if len(nz)==0: continue
    r=row+nz[0];A[[row,r]]=A[[r,row]]
    rows=np.nonzero(A[:,col])[0]
    for i in rows:
      if i!=row: A[i]^=A[row]
    piv.append(col);row+=1
    if row==A.shape[0]: break
  return A[:row],piv
def core_dim(Dc,A=None):
  deg=len(Dc)-1;ys=[e for c in Dc for e in c];w=max(ys)-min(ys);A=A or 2*w+4
  D2=frozenset((e,j) for j,c in enumerate(Dc) for e in c)
  box=[(a,b) for b in range(deg+1) for a in range(-A,A+1)];idx={x:i for i,x in enumerate(box)}
  def Lam1(P):
    r=set()
    for (a,b) in P:
      for (e,j) in D2:
        r^={(a+e,b+j)}
    return [((a)//2,(b)//2) for a,b in r if a%2==0 and b%2==0]
  L=np.zeros((len(box),len(box)),dtype=np.uint8)
  for i,x in enumerate(box):
    for y in Lam1({x}):
      if y not in idx: return None
      L[idx[y],i]^=1
  Img=np.eye(len(box),dtype=np.uint8);dims=[]
  for it in range(14):
    Img=(L.astype(int)@Img.astype(int)%2).astype(np.uint8)
    R,piv=rref(Img.T.copy());dims.append(len(piv));Img=R.T.copy()
    if len(dims)>2 and dims[-1]==dims[-2]==dims[-3]: break
  return dims
random.seed(4);T0=time.time()
for trial in range(4):
  lay=[(stim.Tableau.random(2),i%3) for i in range(6)]
  M=Mmat_gen(3,lay);chi=charpoly(M);n=6
  Dc=[chi.get(n-k,Z) for k in range(n+1)]
  dims=core_dim(Dc)
  print('m=3, 6 layers: D~ t-degree',n,' Lambda image dims',dims,' => Chevalley-Warning guarantees an obstruction on <=',(dims[-1] if dims else '?'),'+1 sites',f'[{time.time()-T0:.0f}s]',flush=True)
