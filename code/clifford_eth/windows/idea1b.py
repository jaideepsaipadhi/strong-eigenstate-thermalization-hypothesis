exec(open('/tmp/cl/lam2q.py').read().split("random.seed(5)")[0])
import random
random.seed(7)
for q in (8,16,32,64,128):
  st=ringops(q);n=4*q;a=None
  for i in range(n):
    w=[0]*4;w[i//q]=1<<(i%q);m2=w
    for _ in range(2*q): m2=st(m2)
    x=[p^r for p,r in zip(w,m2)]
    if any(x): a=x;break
  a0=tuple(c&1 for c in a)
  ok=True
  for t_ in range(20):
    w=[random.getrandbits(q) for _ in range(4)];m2=w
    for _ in range(2*q): m2=st(m2)
    pred=[p^(r if frm(a,w) else 0) for p,r in zip(w,a)]
    ok&= (m2==pred)
  # single-site lambda: for e with omega(a,e)=0, c_ring(q)
  vals={}
  for k in range(4):
    e=[0]*4;e[k]=1
    if frm(a,e): vals[k]='not fixed';continue
    mq=e
    for _ in range(q): mq=st(mq)
    vals[k]=frm(e,mq)
  print(q,'a0 (per-cell X0,X1,Z0,Z1):',a0,'| M^{2q} = transvection along a:',ok,'| single-site c_ring(q):',vals,flush=True)
