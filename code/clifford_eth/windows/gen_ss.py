import sys,pickle,itertools,time
exec(open('/tmp/cl/certr.py').read().split('class Circuit')[0])
import stim
name=sys.argv[1];K=int(sys.argv[2])
raw=pickle.load(open('/tmp/cl/circuits/%s.pkl'%name,'rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
M0=Mmat_cells(2,lay);pp=[0,2,1,3];M=[[set(M0[pp[i]][pp[j]]) for j in range(4)] for i in range(4)]
import os
PW=int(os.environ.get('QCA_POWER','1'))
def _mm(A,B):
  R=[[set() for _ in range(4)] for _ in range(4)]
  for i in range(4):
    for j in range(4):
      for k in range(4):
        for a in A[i][k]:
          for b in B[k][j]: R[i][j]^={a+b}
  return R
_M1=M
for _ in range(PW-1): M=_mm(M,_M1)
import itertools as _it
def _pm(a,b):
  r=set()
  for x in a:
    for z in b: r^={x+z}
  return r
def _det(idx):
  if len(idx)==0: return {0}
  tot=set()
  for perm in _it.permutations(idx):
    p={0}
    for i,j in zip(idx,perm):
      p=_pm(p,M[i][j])
      if not p: break
    tot^=p
  return tot
coef={4:{0}}
for k in range(1,5):
  e=set()
  for sub in _it.combinations(range(4),k): e^=_det(sub)
  coef[4-k]=e
print(name,'charpoly coeffs:',{k:sorted(v) for k,v in coef.items()})
P={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
OFF=1500
def vec(s0,w):
  v=[0]*4
  for i,ch in enumerate(w):
    cell,q=divmod(s0+i,2);x,z=P[ch];b=1<<(OFF+cell)
    if x: v[q]^=b
    if z: v[2+q]^=b
  return v
def step(w):
  out=[]
  for r in range(4):
    a=0
    for c in range(4):
      if w[c]:
        for e in M[r][c]: a^=(w[c]<<e) if e>=0 else (w[c]>>-e)
    out.append(a)
  return out
def form(a,b): return (bin(a[0]&b[2]).count('1')+bin(a[1]&b[3]).count('1')+bin(a[2]&b[0]).count('1')+bin(a[3]&b[1]).count('1'))&1
def mul(a,b):
  r=set()
  for x in a:
    for z in b: r^={x+z}
  return r
def ext(s,n):
  s=[set(x) for x in s]
  while len(s)<n:
    nx=set(s[-4]) if 0 in coef[0] and False else set()
    for k in range(4): nx^=mul(coef[k],s[-4+k])   # t^4 = sum_k coef[k] t^k (char 2), coef[4] assumed {0}
    s.append(nx)
  return s
Lam=lambda P:{e//2 for e in P if e%2==0}
def D(st,d):
  s=ext(st,d+7);return tuple(frozenset(Lam(s[d+2*i])) for i in range(4))
def Bs(v):
  w=v;out=[]
  for n in range(4):
    e=set()
    for j in range(-300,301):
      sv=[(x<<j) if j>=0 else (x>>-j) for x in v]
      if form(sv,w): e.add(j)
    out.append(frozenset(e));w=step(w)
  return tuple(out)
assert coef[4]=={0}
T0=time.time();hits=[]
for k in range(2,K+1):
  for s0 in (0,1):
    for tt in itertools.product('IXYZ',repeat=k):
      w=''.join(tt)
      if w[0]=='I' or w[-1]=='I': continue
      v=vec(s0,w);x=v;ok=True
      for n in range(1,256):
        x=step(x)
        if n%4==0 and form(v,x): ok=False;break
      if ok: hits.append((w,s0))
print('chain-condition strings (n<256) up to window',K,':',len(hits),hits[:12],f'{time.time()-T0:.0f}s',flush=True)
ss=0
for w,s0 in hits:
  s=D(D(Bs(vec(s0,w)),0),0)
  sim=(D(s,0)==s and all(len(x)==0 for x in D(s,1)))
  ss+=sim
  if not sim: print('  NOT self-similar:',w,s0)
print('self-similar:',ss,'/',len(hits))
