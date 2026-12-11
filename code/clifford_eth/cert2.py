import sys,itertools,time,numpy as np
exec(open('/tmp/th/cert.py').read().split("print('Q =")[0])
sys.path.insert(0,'/tmp/th')
from fast import step,OFF
def numer(we,vpoly,e):
  num=zero
  for i in range(4):
    if not we[i]: continue
    for j in range(4): num=add(num,mul(Ad[i][j],vpoly[j]))
  return mul(num,frozenset({(0,e)}))
def cartier(Pn):
  st={Pn:0};order=[Pn];tr=[]
  k=0
  while k<len(order):
    t=[]
    for b in (0,1):
      G=Lam(mul(order[k],Q),b,b)
      if G not in st: st[G]=len(order);order.append(G)
      t.append(st[G])
    tr.append(t);k+=1
  return np.array(tr),np.array([1 if (0,0) in F else 0 for F in order])
def combined(sp):
  Pm={'X':(1,0),'Y':(1,1),'Z':(0,1)}
  v=[[0]*4,[0]*4]
  for site,p in sp.items():
    cell,sub=divmod(site,2);x,z=Pm[p];v[cell][2*sub]^=x;v[cell][2*sub+1]^=z
  vpoly=[add(frozenset({(0,0)}) if v[0][j] else zero, frozenset({(1,0)}) if v[1][j] else zero) for j in range(4)]
  sw=lambda u:[u[1],u[0],u[3],u[2]]
  T0,O0=cartier(numer(sw(v[0]),vpoly,0));T1,O1=cartier(numer(sw(v[1]),vpoly,1))
  # product: (q0,q1,c), start (0,0,1); D1 shifted by +1
  start=(0,0,1);st={start:0};order=[start];tr=[]
  k=0
  while k<len(order):
    q0,q1,c=order[k];t=[]
    for b in (0,1):
      s=(T0[q0][b],T1[q1][b^c],b&c)
      if s not in st: st[s]=len(order);order.append(s)
      t.append(st[s])
    tr.append(t);k+=1
  out=[O0[q0]^(O1[T1[q1][1]] if c else O1[q1]) for (q0,q1,c) in order]
  T,O=np.array(tr),np.array(out)
  # minimize
  part={q:O[q] for q in range(len(O))}
  while True:
    sig={q:(part[q],part[T[q,0]],part[T[q,1]]) for q in part};ids={s:i for i,s in enumerate(sorted(set(sig.values())))}
    new={q:ids[sig[q]] for q in part}
    if len(set(new.values()))==len(set(part.values())): break
    part=new
  n=len(set(part.values()));Tm=np.zeros((n,2),int);Om=np.zeros(n,int)
  for q in part: Tm[part[q]]=[part[T[q,0]],part[T[q,1]]];Om[part[q]]=O[q]
  # relabel so start = 0
  s0=part[0];perm=list(range(n));perm[0],perm[s0]=s0,0
  inv={perm[i]:i for i in range(n)}
  Tm2=np.array([[inv[Tm[perm[i],b]] for b in (0,1)] for i in range(n)]);Om2=np.array([Om[perm[i]] for i in range(n)])
  return Tm2,Om2,v
