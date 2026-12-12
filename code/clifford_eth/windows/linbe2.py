import os,pickle,sys
exec(open('/tmp/cl/linbe.py').read().split("E0=[1<<j")[0])
Q,Nn=pickle.load(open('/tmp/cl/linbe_%s.pkl'%os.environ['CIRC'],'rb'))
Np=rref(Nn)
# complement basis of Q mod N
comp=[];cp=dict(Np)
for b in Q:
  r=reduce(cp,b)
  if r: comp.append(r);cp=rref(list(cp.values())+[r])
d=len(comp);print('quotient dim',d)
# coordinates: express vector mod N in comp basis via elimination
full=rref(Nn+comp)
def coords(v):
  # solve v = sum c_i comp_i + n
  rows=[(c,1<<i) for i,c in enumerate(comp)]+[(nv,0) for nv in Nn]
  piv={}
  for a,b in rows:
    while a:
      h=a.bit_length()-1
      if h in piv: pa,pb=piv[h];a^=pa;b^=pb
      else: piv[h]=(a,b);break
  a=v;b=0
  while a:
    h=a.bit_length()-1
    pa,pb=piv[h];a^=pa;b^=pb
  return b
A0=[coords(apply(D0,c)) for c in comp];A1=[coords(apply(D1,c)) for c in comp]
masks=[sum(1<<pos[(h,e)] for e in range(-B,B+1)) for h in range(4)]
phi=lambda v,h: bin(v&masks[h]).count('1')&1
F=[sum(phi(c,h)<<h for h in range(4)) for c in comp]
def ap(Mv,x):
  r=0;j=0
  while x:
    if x&1: r^=Mv[j]
    x>>=1;j+=1
  return r
N_=1<<d;E={x:(ap(A0,x),ap(A1,x)) for x in range(N_)}
acc={x for x in range(N_) if ap(F,x)}
live=set(acc);ch=True
while ch:
  ch=False
  for x,(a,b) in E.items():
    if x not in live and (a in live or b in live): live.add(x);ch=True
sys.setrecursionlimit(100000)
idx={};low={};st=[];on=set();comps=[];c=[0]
def sc(v):
  idx[v]=low[v]=c[0];c[0]+=1;st.append(v);on.add(v)
  for w in E[v]:
    if w not in live: continue
    if w not in idx: sc(w);low[v]=min(low[v],low[w])
    elif w in on: low[v]=min(low[v],idx[w])
  if low[v]==idx[v]:
    comp_=[]
    while True:
      w=st.pop();on.discard(w);comp_.append(w)
      if w==v: break
    comps.append(comp_)
for v in live:
  if v not in idx: sc(v)
cyc=[];branch=0
for cm_ in comps:
  cs=set(cm_);edges=sum(1 for v in cm_ for w in E[v] if w in cs)
  if edges>len(cm_): branch+=1
  if edges>=len(cm_): cyc.append(cs)
cid={v:i for i,cs in enumerate(cyc) for v in cs};chain=False
for i,cs in enumerate(cyc):
  q_=[w for v in cs for w in E[v] if w in live and w not in cs];vis=set(q_)
  while q_:
    u=q_.pop()
    if u in cid and cid[u]!=i: chain=True;break
    for w in E[u]:
      if w in live and w not in vis: vis.add(w);q_.append(w)
print(os.environ['CIRC'],'live',len(live),'cyclic SCCs',len(cyc),'branching',branch,'chained',chain,'=> BOUNDED' if (branch==0 and not chain) else '=> NOT slender')
