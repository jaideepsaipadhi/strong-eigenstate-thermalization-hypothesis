import sys,random
circ=sys.argv[1]
exec(open('/tmp/cl/ctspace3.py').read().split("for W in (10,14,18):")[0])
from collections import Counter
def f(st):
  s=ext(st,4);return tuple(len(x)%2 for x in s)
def counts(s,amax):
  cur=Counter({s:1});res=[];allst={s}
  for j in range(amax-1):
    if j>=3: res.append(sum(c*sum(f(x)) for x,c in cur.items()))
    nxt=Counter()
    for x,c in cur.items():
      for d in (0,1): y_=D(x,d);nxt[y_]+=c;allst.add(y_)
    cur=nxt
    if len(allst)>3000: return None,len(allst)
  return res,len(allst)
B=basis(18,100)
print(circ,'dim V(W=18)=',len(B))
random.seed(1)
for trial in range(12):
  mask=random.randrange(1,1<<len(B)) if trial>=len(B) else 1<<trial
  st=[set() for _ in range(4)]
  for i in range(len(B)):
    if mask>>i&1:
      for k in range(4): st[k]^=set(B[i][k])
  s=tuple(frozenset(x) for x in st)
  r,ns=counts(s,22)
  print(' elem',bin(mask),'R0=',sorted(s[0]),'closure',ns,'exception counts',None if r is None else sorted(set(r)),flush=True)
