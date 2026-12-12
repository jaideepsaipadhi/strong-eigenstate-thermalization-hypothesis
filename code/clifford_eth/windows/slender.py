import sys,itertools
circ=sys.argv[1];WW=int(sys.argv[2])
exec(open('/tmp/cl/ctspace3.py').read().split("for W in (10,14,18):")[0])
def f(st):
  s=ext(st,4);return tuple(len(x)%2 for x in s)
B=basis(WW,140);n=len(B);print(circ,'W',WW,'dim V_sym',n,flush=True)
starts=[]
for mask in range(1,1<<n):
  st=[set() for _ in range(4)]
  for i in range(n):
    if mask>>i&1:
      for k in range(4): st[k]^=set(B[i][k])
  starts.append(tuple(frozenset(x) for x in st))
seen=set(starts);fr=list(starts);E={}
while fr:
  x=fr.pop();E[x]=(D(x,0),D(x,1))
  for y_ in E[x]:
    if y_ not in seen: seen.add(y_);fr.append(y_)
print('closure size',len(seen),flush=True)
# live states: can reach a state with nonzero f
acc={x for x in seen if any(f(x))}
live=set(acc);ch=True
while ch:
  ch=False
  for x,(a,b) in E.items():
    if x not in live and (a in live or b in live): live.add(x);ch=True
# SCCs among live via Tarjan-lite (small)
import sys as _s;_s.setrecursionlimit(100000)
idx={};low={};st=[];on=set();comps=[];c=[0]
def sc(v):
  idx[v]=low[v]=c[0];c[0]+=1;st.append(v);on.add(v)
  for w in E[v]:
    if w not in live: continue
    if w not in idx: sc(w);low[v]=min(low[v],low[w])
    elif w in on: low[v]=min(low[v],idx[w])
  if low[v]==idx[v]:
    comp=[]
    while True:
      w=st.pop();on.discard(w);comp.append(w)
      if w==v: break
    comps.append(comp)
for v in live:
  if v not in idx: sc(v)
cyc=[]
for comp in comps:
  cs=set(comp);edges=sum(1 for v in comp for w in E[v] if w in cs)
  if edges>len(comp): print('BRANCHING SCC (exponential growth) size',len(comp));
  if edges>=len(comp) and edges>0: cyc.append(cs)
# polynomial growth: a path from one cyclic SCC to another
reach={}
def R(v,mem={}):
  pass
cid={v:i for i,cs in enumerate(cyc) for v in cs}
chain=False
for i,cs in enumerate(cyc):
  # BFS from cs, excluding cs itself, see if any other cyclic comp reachable
  q=[w for v in cs for w in E[v] if w in live and w not in cs];vis=set(q)
  while q:
    u=q.pop()
    if u in cid and cid[u]!=i: chain=True;break
    for w in E[u]:
      if w in live and w not in vis: vis.add(w);q.append(w)
print('live states',len(live),'cyclic SCCs',len(cyc),'sizes',[len(c) for c in cyc],'| two cycles chained (poly growth):',chain)
