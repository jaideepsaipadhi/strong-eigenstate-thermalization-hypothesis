import sys
exec(open('/tmp/cl/sA.py').read().split("for w,s0 in")[0])
from collections import Counter
def counts(s,amax):
  # states after reading j digits, with multiplicity; value at (k>>(a-2)) = h in 0..3
  cur=Counter({s:1});res=[]
  allst={s}
  for j in range(amax-1):
    if j>=3: res.append((j+2,sum(c*sum(f(x)) for x,c in cur.items())))
    nxt=Counter()
    for x,c in cur.items():
      for d in (0,1): y_=D(x,d);nxt[y_]+=c;allst.add(y_)
    cur=nxt
  return res,len(allst)
for w,s0 in (('ZIXIZIYXX',1),('ZIZZYZZYX',1),('ZIYYZZXIX',1),('XXZXIX',1)):
  s=D(D(Bs(vec(s0,w)),0),0)
  r,ns=counts(s,40)
  print(w,s0,'automaton states',ns,'| #anticommuting multiples of 4 per period on 2^a ring, a=5..40:',sorted(set(c for a,c in r)), r[:3],flush=True)
