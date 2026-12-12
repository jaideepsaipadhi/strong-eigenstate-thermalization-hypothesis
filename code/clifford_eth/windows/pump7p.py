exec(open('/tmp/cl/pumpp.py').read().split("stats={")[0])
_DC={}
def Dc(st,d):
  k=(st,d)
  r=_DC.get(k)
  if r is None:
    r=D(st,d);_DC[k]=r
  return r
def run_digits(st,nn,nd):
  for _ in range(nd): st=Dc(st,nn&1);nn>>=1
  return st
def all_m(x,k,Lp):
  # n_m = k(2^{mLp}-1) = (2^{Lp}-k) + sum_{j=1}^{m-1} (2^{Lp}-1)2^{jLp} + (k-1)2^{mLp}
  st=run_digits(x,(1<<Lp)-k,Lp);seen={}
  m=1
  while True:
    fin=run_digits(st,k-1,Lp+8)
    if 0 not in fin[0]: return False
    if st in seen: return True   # cycle in m covered
    seen[st]=m
    st=run_digits(st,(1<<Lp)-1,Lp);m+=1
    if m>5000: return None
stats={'hitsQ':0,'CT0!=0 (unphysical)':0,'proved pumping':0,'none':0}
NONE=[]
import time;T0=time.time()
PERIODS=[int(p) for p in os.environ['PERIODS'].split(',')]
for mask in range(1,1<<len(Vb)):
  if mask%256==0: print('progress',mask,stats,f'{time.time()-T0:.0f}s',flush=True)
  vec=np.zeros(n,dtype=np.uint8)
  for i in range(len(Vb)):
    if mask>>i&1: vec^=Vb[i]
  x=tup(vec)
  if 0 in x[0]: stats['CT0!=0 (unphysical)']+=1;continue
  orb=[x]
  for _ in range(4): orb.append(D(orb[-1],0))
  if any(inQ(z) for z in orb): stats['hitsQ']+=1;continue
  ok=False
  for Lp in PERIODS:
    zs=[x];z=x
    while True:
      for _ in range(Lp): z=Dc(z,0)
      if z==x: break
      zs.append(z)
      if len(zs)>200: break
    for k in range(1,64):
      if k>=(1<<Lp): break
      if all(all_m(z,k,Lp) for z in zs): ok=True;break
    if ok: break
  stats['proved pumping' if ok else 'none']+=1
  if not ok: NONE.append(x)
print(stats)
import pickle;pickle.dump(NONE,open('/tmp/cl/none_%s.pkl'%os.environ['CIRC'],'wb'))
