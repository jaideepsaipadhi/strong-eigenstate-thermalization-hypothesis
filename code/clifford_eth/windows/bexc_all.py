import sys,itertools
circ=sys.argv[1];KK=int(sys.argv[2])
sys.argv=['x',circ,'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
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
  return res,len(allst)
summ=Counter()
for k in range(6,KK+1):
  for s0 in (0,1):
    for tt in itertools.product('IXYZ',repeat=k):
      w=''.join(tt)
      if w[0]=='I' or w[-1]=='I': continue
      v=vec(s0,w);x=v;ok=True
      for n in range(1,256):
        x=step(x)
        if n%4==0 and form(v,x): ok=False;break
      if not ok: continue
      r,ns=counts(D(D(Bs(v),0),0),24)
      summ[(ns,tuple(sorted(set(r))))]+=1
print(circ,'windows 6..%d chain strings (automaton states, exception counts a=5..24):'%KK,dict(summ),flush=True)
