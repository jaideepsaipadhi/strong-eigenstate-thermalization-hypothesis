import sys,itertools,time,random,numpy as np
exec(open('/tmp/th/cert2.py').read().split("def combined")[0])
src=open('/tmp/th/clqall.py').read();exec(src[src.index('def ev_from'):src.index("P={'X'")])
def addconst_aut(T,O,e):
  # automaton for n -> out(n+e), states (q,c)
  start=(0,e);st={start:0};order=[start];tr=[]
  k=0
  while k<len(order):
    q,c=order[k];t=[]
    for b in (0,1):
      s=(T[q][(b+c)&1],(b+c)>>1)
      if s not in st: st[s]=len(order);order.append(s)
      t.append(st[s])
    tr.append(t);k+=1
  def endout(q,c):
    while c: q=T[q][c&1];c>>=1
    return O[q]
  return np.array(tr),np.array([endout(q,c) for q,c in order])
def product_xor(auts):
  start=tuple(0 for _ in auts);st={start:0};order=[start];tr=[]
  k=0
  while k<len(order):
    t=[]
    for b in (0,1):
      s=tuple(A[0][q][b] for A,q in zip(auts,order[k]))
      if s not in st: st[s]=len(order);order.append(s)
      t.append(st[s])
    tr.append(t);k+=1
  out=[int(sum(A[1][q] for A,q in zip(auts,s))%2) for s in order]
  return minimize_arr(np.array(tr),np.array(out))
def minimize_arr(T,O):
  part={q:O[q] for q in range(len(O))}
  while True:
    sig={q:(part[q],part[T[q,0]],part[T[q,1]]) for q in part};ids={s:i for i,s in enumerate(sorted(set(sig.values())))}
    new={q:ids[sig[q]] for q in part}
    if len(set(new.values()))==len(set(part.values())): break
    part=new
  n=len(set(part.values()));Tm=np.zeros((n,2),int);Om=np.zeros(n,int)
  for q in part: Tm[part[q]]=[part[T[q,0]],part[T[q,1]]];Om[part[q]]=O[q]
  s0=part[0];perm=list(range(n));perm[0],perm[s0]=s0,0;inv={perm[i]:i for i in range(n)}
  return np.array([[inv[Tm[perm[i],b]] for b in (0,1)] for i in range(n)]),np.array([Om[perm[i]] for i in range(n)])
Pm={'X':(1,0),'Y':(1,1),'Z':(0,1)}
def certified(sp):
  ncell=max(sp)//2+1;v=[[0]*4 for _ in range(ncell)]
  for site,p in sp.items():
    cell,sub=divmod(site,2);x,z=Pm[p];v[cell][2*sub]^=x;v[cell][2*sub+1]^=z
  vpoly=[frozenset(((e,0) for e in range(ncell) if v[e][j])) for j in range(4)]
  sw=lambda u:[u[1],u[0],u[3],u[2]]
  auts=[]
  for e in range(ncell):
    if not any(v[e]): continue
    T,O=cartier(numer(sw(v[e]),vpoly,e))
    auts.append(addconst_aut(T,O,e) if e else (T,O))
  return product_xor(auts)
if __name__=='__main__':
  random.seed(1);t0=time.time();res={}
  for k in range(4,9):
    ok=0;tot=0;bs=[];sizes=[]
    for trial in range(12):
      if time.time()-t0>100: break
      s0=random.choice([0,1]);sp={s0+i:random.choice('XYZ') for i in range(k)}
      T,O=certified(sp);f=find_clique(T,O);tot+=1;sizes.append(len(O))
      if f: ok+=1;bs.append(f)
    print(f'k={k}: clique found {ok}/{tot}, automaton sizes {min(sizes) if sizes else None}-{max(sizes) if sizes else None}, (b,c) e.g. {bs[:6]} [{time.time()-t0:.0f}s]',flush=True)
