import numpy as np,sys,itertools,time
from math import gcd
sys.path.insert(0,'/tmp/th');from fast import step,OFF
def seqg(v0,N):
  v=v0;a=np.empty(N,np.int8)
  for d in range(N):
    p=(v0[0]&v[1])^(v0[1]&v[0])^(v0[2]&v[3])^(v0[3]&v[2])
    a[d]=bin(p).count('1')&1;v=step(v)
  return a
def kernel_aut(a,P=600):
  states={};order=[];q=[(1,0)];tr={}
  while q:
    m,r=q.pop(0);k=a[r::m][:P].tobytes()
    if k in states: continue
    if len(a[r::m])<P: return None
    states[k]=len(order);order.append((m,r));q+=[(2*m,r),(2*m,r+m)]
  T=np.array([[states[a[r::2*m][:P].tobytes()],states[a[r+m::2*m][:P].tobytes()]] for m,r in order])
  O=np.array([a[r] for m,r in order]);return T,O
def checks(T,O):
  Qn=len(O);B=np.zeros((Qn,Qn))
  for q in range(Qn):
    for b in (0,1): B[q,T[q,b]]+=1
  ev=sorted(abs(np.linalg.eigvals(B)))[::-1]
  dy=abs(ev[0]-2)<1e-9 and ev[1]<2-1e-6
  # MSB columns
  c1=tuple(O[T[:,1]]);cols={c1:0};lst=[c1];i=0
  while i<len(lst):
    c=np.array(lst[i])
    for b in (0,1):
      d=tuple(c[T[:,b]])
      if d not in cols: cols[d]=len(lst);lst.append(d)
    i+=1
  A=len(lst);succ=np.array([[cols[tuple(np.array(lst[i])[T[:,b]])] for b in (0,1)] for i in range(A)])
  Mb=np.zeros((A,A),bool)
  for i in range(A): Mb[i,succ[i]]=True
  R=Mb.copy()
  for _ in range(4*A):
    if R.all(): break
    R=(R.astype(int)@Mb.astype(int))>0
  K=16;u=np.zeros(1<<K,int)
  for n in range(1,1<<(K-1)): u[2*n]=succ[u[n],0];u[2*n+1]=succ[u[n],1]
  hs=1
  pos=np.nonzero(u[1<<(K-2):]==u[1])[0];g=0
  for d in np.diff(pos)[:3000]: g=gcd(g,int(d))
  while g%2==0 and g>0: g//=2
  return Qn,round(ev[1],3),dy,A,R.all(),g
B=1<<OFF
paulis={'X':(1,0),'Y':(1,1),'Z':(0,1)}
t0=time.time();rows=[]
cases=[]
for P in paulis: cases.append((f'{P}0',{0:P}));cases.append((f'{P}1',{1:P}))
for P,Q in itertools.product(paulis,repeat=2): cases.append((f'{P}0{Q}1',{0:P,1:Q}))
for P,Q in itertools.product(paulis,repeat=2): cases.append((f'{P}1{Q}2',{1:P,2:Q}))
fails=[]
for name,sp in cases:
  bits=[0,0,0,0]  # x0,z0,x1,z1 as bigints over cells
  for site,P in sp.items():
    cell,sub=divmod(site,2);x,z=paulis[P];sh=OFF+cell
    if x: bits[2*sub]^=1<<sh
    if z: bits[2*sub+1]^=1<<sh
  a=seqg(tuple(bits),1<<15);res=kernel_aut(a)
  if res is None: fails.append((name,'kernel too big'));continue
  r=checks(*res);ok=r[2] and r[4] and r[5]==1
  rows.append(f"{name}: states={r[0]} λ2={r[1]} dyadicOK={r[2]} MSB={r[3]} prim={r[4]} h={r[5]} {'PASS' if ok else 'FAIL'}")
  if not ok: fails.append(name)
print('\n'.join(rows));print('fails:',fails,f'[{time.time()-t0:.0f}s]')
