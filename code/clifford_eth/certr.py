LIMIT=400000
import sys,itertools,time,numpy as np,stim,pickle
sys.path.insert(0,'/tmp/cl')
exec(open('/tmp/cl/gen_qca.py').read().split("def shift")[0])
# bivariate polys over F2: dict zdeg -> int bitmask in y (y^a <-> bit a), all exponents >= 0
def clmul(a,b):
  r=0
  while b:
    if b&1: r^=a
    a<<=1;b>>=1
  return r
def padd(P,Q):
  R=dict(P)
  for k,v in Q.items():
    x=R.get(k,0)^v
    if x: R[k]=x
    else: R.pop(k,None)
  return R
def pmul(P,Q):
  R={}
  for b1,r1 in P.items():
    for b2,r2 in Q.items():
      x=R.get(b1+b2,0)^clmul(r1,r2)
      if x: R[b1+b2]=x
      else: R.pop(b1+b2,None)
  return R
def evenbits(x,eps):
  x>>=eps;r=0;i=0
  while x:
    if x&1: r|=1<<i
    x>>=2;i+=1
  return r
def lam(P,eps,beta):
  R={}
  for b,row in P.items():
    if b%2==beta:
      x=evenbits(row,eps)
      if x: R[b//2]=x
  return R
def key(P): return tuple(sorted(P.items()))
def Mmat_cells(m,layers,L=None):
  L=L or 40*m;Ui=build(L,m,layers);c0=L//(2*m);n=2*m
  M=[[set() for _ in range(n)] for _ in range(n)]
  for c in range(n):
    sub,kind=divmod(c,2);p=stim.PauliString(L);p[c0*m+sub]='XZ'[kind];q=Ui(p);xs,zs=q.to_numpy()
    for site in range(L):
      cell,s=divmod(site,m);off=cell-c0
      if xs[site]: M[2*s][c]^={off}
      if zs[site]: M[2*s+1][c]^={off}
  return M
class Circuit:
  def __init__(s,m,layers):
    s.m=m;s.n=2*m;M=Mmat_cells(m,layers)
    s.r=max(abs(o) for row in M for c in row for o in c)
    r=s.r;n=s.n
    # A = I - zN, N = y^r M  (z-degree 1)
    A=[[{} for _ in range(n)] for _ in range(n)]
    for i in range(n):
      for j in range(n):
        row=0
        for o in M[i][j]: row^=1<<(o+r)
        P={1:row} if row else {}
        if i==j: P=padd(P,{0:1})
        A[i][j]=P
    s.A=A;s.Q=s.det(A);s.adj=s.adjugate(A)
  def det(s,A):
    n=len(A)
    if n==1: return A[0][0]
    R={}
    for j in range(n):
      if not A[0][j]: continue
      minor=[row[:j]+row[j+1:] for row in A[1:]]
      R=padd(R,pmul(A[0][j],s.det(minor)))
    return R
  def adjugate(s,A):
    n=len(A);adj=[[None]*n for _ in range(n)]
    for i in range(n):
      for j in range(n):
        minor=[row[:j]+row[j+1:] for k,row in enumerate(A) if k!=i]
        adj[j][i]=s.det(minor)
    return adj
  def automaton(s,v):
    # v: list over cells e of length-n bit lists ; returns minimized DFAO (T,O) for a(d)
    n=s.n;r=s.r;Q=s.Q
    vpoly=[{} for _ in range(n)]
    for e,cellv in enumerate(v):
      for j in range(n):
        if cellv[j]: vpoly[j]=padd(vpoly[j],{0:1<<e})
    sw=lambda u:[u[i^1] for i in range(n)]
    auts=[]
    for e,cellv in enumerate(v):
      if not any(cellv): continue
      w=sw(cellv);P={}
      for i in range(n):
        if not w[i]: continue
        for j in range(n):
          if vpoly[j]: P=padd(P,pmul(s.adj[i][j],vpoly[j]))
      # states (P,e') ; sequence d -> [y^{r d + e'} z^d] P/Q
      start=(key(P),e);st={start:0};order=[(P,e)];tr=[]
      k=0
      while k<len(order):
        PP,ee=order[k];PQ=pmul(PP,Q);t=[]
        for beta in (0,1):
          E=r*beta+ee;eps=E&1;nxt=(lam(PQ,eps,beta),(E-eps)//2);kk=(key(nxt[0]),nxt[1])
          if kk not in st: st[kk]=len(order);order.append(nxt)
          t.append(st[kk])
        tr.append(t);k+=1
        if len(order)>LIMIT: raise RuntimeError('closure too large')
      out=[(PP.get(0,0)>>ee)&1 for PP,ee in order]
      auts.append((np.array(tr),np.array(out)))
    return product_xor(auts)
def minimize_arr(T,O):
  part={q:int(O[q]) for q in range(len(O))}
  while True:
    sig={q:(part[q],part[T[q,0]],part[T[q,1]]) for q in part};ids={x:i for i,x in enumerate(sorted(set(sig.values())))}
    new={q:ids[sig[q]] for q in part}
    if len(set(new.values()))==len(set(part.values())): break
    part=new
  nn=len(set(part.values()));Tm=np.zeros((nn,2),int);Om=np.zeros(nn,int)
  for q in part: Tm[part[q]]=[part[T[q,0]],part[T[q,1]]];Om[part[q]]=O[q]
  s0=part[0];perm=list(range(nn));perm[0],perm[s0]=s0,0;inv={perm[i]:i for i in range(nn)}
  return np.array([[inv[Tm[perm[i],b]] for b in (0,1)] for i in range(nn)]),np.array([Om[perm[i]] for i in range(nn)])
def product_xor(auts):
  if not auts: return np.array([[0,0]]),np.array([0])
  start=tuple(0 for _ in auts);st={start:0};order=[start];tr=[]
  k=0
  while k<len(order):
    t=[]
    for b in (0,1):
      x=tuple(A[0][q][b] for A,q in zip(auts,order[k]))
      if x not in st: st[x]=len(order);order.append(x)
      t.append(st[x])
    tr.append(t);k+=1
  out=[int(sum(A[1][q] for A,q in zip(auts,x))%2) for x in order]
  return minimize_arr(np.array(tr),np.array(out))
def run(T,O,bits):
  q=0
  for b in bits: q=T[q][b]
  return q
def bits_of(x): return [(x>>i)&1 for i in range(x.bit_length())]
def obstruction(T,O,jmax=12):
  # certified: a(2^j n)=0 for all n>=1  <=> all states reachable (by >=1 more symbol path that is a valid number) after reading j zeros output 0
  for j in range(0,jmax+1):
    q=run(T,O,[0]*j);reach=set();st=[]
    # numbers n>=1: read bits of n (LSB first) ending with 1; collect states after reading a word with last symbol 1
    seen={(q,0)};frontier=[(q,0)]  # (state, last symbol was 1?)
    good=True;visited=set([q])
    stack=[q];allstates=set([q])
    while stack:
      x=stack.pop()
      for b in (0,1):
        y=T[x][b]
        if b==1 and O[y]==1: good=False
        if y not in allstates: allstates.add(y);stack.append(y)
      if not good: break
    if good: return 2**j
  return None
def clique(T,O,cmax=64,bs=(2,4,8,16)):
  Qn=len(O)
  for b in bs:
    rr=b.bit_length()-1;Zs=[0];q=0
    while True:
      q=run(T,O,[0]*rr)
      if q in Zs: break
      Zs.append(q)
    for c in range(1,cmax+1):
      ok=True
      for k in range(1,c.bit_length()+2*Qn+4):
        w=bits_of(c*(b**k-1))
        if any(O[run(T,O,[0]*0) if False else run(T,O,[0]*0)]!=0 and False for _ in ()): pass
        if any(O[run_from(T,z,w)]!=1 for z in Zs): ok=False;break
      if ok: return (b,c)
  return None
def run_from(T,q,bits):
  for b in bits: q=T[q][b]
  return q
def strings_cells(m,k):
  P={'X':(1,0),'Y':(1,1),'Z':(0,1)}
  for s0 in range(m):
    for ps in itertools.product('XYZ',repeat=k):
      nc=(s0+k-1)//m+1;v=[[0]*(2*m) for _ in range(nc)]
      for i,p in enumerate(ps):
        cell,sub=divmod(s0+i,m);x,z=P[p];v[cell][2*sub]=x;v[cell][2*sub+1]=z
      yield s0,''.join(ps),v
