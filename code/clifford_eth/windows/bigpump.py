import sys,os,random,pickle,time
exec(open('/tmp/cl/bigbox.py').read().split("# symmetric subspace")[0])
dat=pickle.load(open('/tmp/cl/bigbox_%s_%d.pkl'%(os.environ['CIRC'],B),'rb'));Vinv=dat['Vinv']
# period of D0 on V_inv (on random vector, take lcm via orbit of several)
random.seed(1)
def rnd():
  v=0
  for b in Vinv:
    if random.random()<0.5: v^=b
  return v
P=1
for _ in range(3):
  v=rnd();w=apply(D0,v);p=1
  while w!=v: w=apply(D0,w);p+=1
  import math;P=P*p//math.gcd(P,p)
print('D0 period on V_inv (lcm of samples):',P,flush=True)
_DC={}
def Dc(st,d):
  k=(st,d);r=_DC.get(k)
  if r is None: r=D(st,d);_DC[k]=r
  return r
def run_digits(st,nn,nd):
  for _ in range(nd): st=Dc(st,nn&1);nn>>=1
  return st
def all_m(x,k,Lp):
  st=run_digits(x,(1<<Lp)-k,Lp);seen=set()
  while True:
    fin=run_digits(st,k-1,Lp+8)
    if 0 not in fin[0]: return False
    if st in seen: return True
    seen.add(st);st=run_digits(st,(1<<Lp)-1,Lp)
    if len(seen)>3000: return None
T0=time.time();stats={'unphys':0,'pump':0,'none':0}
for trial in range(int(os.environ.get('NS','60'))):
  v=rnd();x=tup(v)
  if 0 in x[0]: stats['unphys']+=1;continue
  ok=False
  for k in range(1,40):
    if all_m(x,k,P): ok=True;break
  stats['pump' if ok else 'none']+=1
  print(trial,stats,f'{time.time()-T0:.0f}s',flush=True)
