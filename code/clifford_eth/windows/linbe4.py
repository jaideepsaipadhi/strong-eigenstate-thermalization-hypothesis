import os,sys
src=open('/tmp/cl/linbe2.py').read().split("N_=1<<d")[0]
exec(src)
# matrices as tuple of column images (d ints); product A_w = A_{last} ... A_first ; transition by digit: M -> A_d ∘ M
par=lambda v: bin(v).count('1')&1
def fdual(f,Am): return sum(par(f&Am[j])<<j for j in range(d))
def comp(Am,Ft): return tuple(fdual(f,Am) for f in Ft)
# functionals phi_h restricted to quotient coords: phi_h(comp_j)
I=tuple(sum(((F[j]>>h)&1)<<j for j in range(d)) for h in range(4))
seen={I:0};fr=[I];E={}
while fr:
  Mt=fr.pop()
  nx=(comp(A0,Mt),comp(A1,Mt));E[Mt]=nx
  for z in nx:
    if z not in seen:
      seen[z]=1;fr.append(z)
      if len(seen)>200000: print('too many matrices');sys.exit()
Z=tuple(0 for _ in range(4))
live={m for m in E if m!=Z}
print('distinct matrices',len(seen),'nonzero',len(live))
sys.setrecursionlimit(1000000)
idx={};low={};st=[];on=set();comps=[];c=[0]
def sc(v):
  idx[v]=low[v]=c[0];c[0]+=1;st.append(v);on.add(v)
  for w in E[v]:
    if w not in live: continue
    if w not in idx: sc(w);low[v]=min(low[v],low[w])
    elif w in on: low[v]=min(low[v],idx[w])
  if low[v]==idx[v]:
    cm_=[]
    while True:
      w=st.pop();on.discard(w);cm_.append(w)
      if w==v: break
    comps.append(cm_)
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
print(os.environ['CIRC'],'dual functional automaton: cyclic',len(cyc),'branching',branch,'chained',chain,'=> BOUNDED (all states at once)' if branch==0 and not chain else '=> not slender')
