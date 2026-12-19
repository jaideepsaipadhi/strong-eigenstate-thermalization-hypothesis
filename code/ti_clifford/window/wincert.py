# Generic window certification for 1D TI Clifford QCAs.
# M: r x r matrix (r=2q), entries = frozenset of y-exponents (Laurent poly over F2).
# Ordering of components: (x_0..x_{q-1}, z_0..z_{q-1}); form = sum x_i z'_i + z_i x'_i.
import itertools
from collections import deque
def padd(a,b): return a^b
def pmul(a,b):
  r=set()
  for i in a:
    for j in b: r^={i+j}
  return frozenset(r)
Z=frozenset(); ONE=frozenset([0])
def charpoly(M):
  # Berkowitz-free: expand det(tI-M) via Laplace with t-polys: entries dict t-degree -> laurent
  r=len(M)
  E=[[({1:ONE} if i==j else {}) for j in range(r)] for i in range(r)]
  for i in range(r):
    for j in range(r):
      if M[i][j]:
        d=dict(E[i][j]); d[0]=d.get(0,Z)^M[i][j]; E[i][j]={k:v for k,v in d.items() if v}
  def tmul(a,b):
    o={}
    for i,x in a.items():
      for j,y in b.items():
        o[i+j]=o.get(i+j,Z)^pmul(x,y)
    return {k:v for k,v in o.items() if v}
  def tadd(a,b):
    o=dict(a)
    for k,v in b.items(): o[k]=o.get(k,Z)^v
    return {k:v for k,v in o.items() if v}
  from functools import lru_cache
  @lru_cache(None)
  def det(rows,cols):
    if not rows: return ((0,ONE),)
    i=rows[0];acc={}
    for c in cols:
      if E[i][c]:
        sub=dict(det(rows[1:],tuple(x for x in cols if x!=c)))
        acc=tadd(acc,tmul(E[i][c],sub))
    return tuple(sorted(acc.items()))
  return dict(det(tuple(range(r)),tuple(range(r))))
class QCA:
  def __init__(s,M):
    s.M=M;s.r=len(M);s.q=s.r//2
    cp=charpoly(M); assert cp.get(s.r)==ONE
    s.coef=[cp.get(k,Z) for k in range(s.r)]   # t^r = sum coef[k] t^k  (char 2)
  def step(s,v):  # v: list of r ints (bitsets with offset)
    out=[]
    for i in range(s.r):
      a=0
      for j in range(s.r):
        if v[j]:
          for e in s.M[i][j]: a^=(v[j]<<e) if e>=0 else (v[j]>>-e)
      out.append(a)
    return out
  def form(s,a,b):
    q=s.q;t=0
    for i in range(q): t+=bin(a[i]&b[q+i]).count('1')+bin(a[q+i]&b[i]).count('1')
    return t&1
  def Bs(s,v,R=400):
    w=v;out=[]
    for n in range(s.r):
      e=set()
      for j in range(-R,R+1):
        sv=[(x<<j) if j>=0 else (x>>-j) for x in v]
        if s.form(sv,w): e.add(j)
      out.append(frozenset(e));w=s.step(w)
    return tuple(out)
  def ext(s,st,n):
    seq=[set(x) for x in st]
    while len(seq)<n:
      nx=set()
      for k in range(s.r): nx^=pmul(s.coef[k],seq[-s.r+k])
      seq.append(nx)
    return seq
  def D(s,st,d):
    seq=s.ext(st,d+2*s.r)
    return tuple(frozenset(e//2 for e in seq[d+2*i] if e%2==0) for i in range(s.r))
OFF=2000
def vec(Q,cells):  # cells: list of (xbits,zbits) tuples of length q each
  v=[0]*Q.r
  for c,(xs,zs) in enumerate(cells):
    b=1<<(OFF+c)
    for i in range(Q.q):
      if xs[i]: v[i]^=b
      if zs[i]: v[Q.q+i]^=b
  return v
def strings(Q,W):
  # all Pauli strings on <=W cells, first and last cell non-identity
  single=[(tuple((m>>i)&1 for i in range(Q.q)),tuple((m>>(Q.q+i))&1 for i in range(Q.q))) for m in range(1<<Q.r)]
  idc=single[0]
  for w in range(1,W+1):
    for cs in itertools.product(range(1<<Q.r),repeat=w):
      if cs[0]==0 or cs[-1]==0: continue
      yield [single[c] for c in cs]
def cert(Q,v,maxlev=400,caps=None,bfscap=3000):
  s=Q.Bs(v); lv=[s]
  first={}
  cyc=None
  for i in range(maxlev):
    if lv[-1] in first: cyc=(first[lv[-1]],len(lv)-1-first[lv[-1]]);break
    first[lv[-1]]=len(lv)-1; lv.append(Q.D(lv[-1],0))
  if not cyc: return 'nocycle'
  i0,per=cyc
  # pumping clique from cycle state x=lv[i0]
  x=lv[i0]
  def run(st,nn,nd):
    for _ in range(nd): st=Q.D(st,nn&1);nn>>=1
    return st
  for Lp in (caps or [per*m for m in range(1,9) if per*m<=64] or [per]):
    if Lp%per: continue
    for k in range(1,1<<min(Lp,10)):
      st=run(x,(1<<Lp)-k,Lp);seen=set();m=1;ok=None
      while True:
        fin=run(st,k-1,Lp+12)
        if 0 not in fin[0]: ok=False;break
        if st in seen: ok=True;break
        seen.add(st);st=run(st,(1<<Lp)-1,Lp);m+=1
        if m>400: break
      if ok: return ('pump',Lp,k)
  return chain_test(Q,lv,i0,per,bfscap)

def chain_test(Q,lv,i0,per,bfscap):
  # chain test at each level up to cycle end: closed BFS with no output => chain
  for i in range(i0+per):
    seen={lv[i]};dq=deque([lv[i]]);hit=False
    while dq and len(seen)<bfscap:
      x=dq.popleft()
      if 0 in x[0]: hit=True;break
      for d in (0,1):
        y=Q.D(x,d)
        if y not in seen: seen.add(y);dq.append(y)
    if not hit and not dq: return ('chain',i)
  return 'unresolved'
