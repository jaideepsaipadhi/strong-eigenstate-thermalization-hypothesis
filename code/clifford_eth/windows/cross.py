import random,numpy as np
from collections import Counter
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
random.seed(7)
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  if trial!=5: continue
  for q in (31,63):
    Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
    w=vq[:]; seq=[0]
    for n in range(1,300000):
      w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
      if tuple(w)==tuple(vq): break
      seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
    a=1-2*np.array(seq); P=len(a); rng=np.random.default_rng(0); vals=Counter()
    for _ in range(3000):
      h1,h2=rng.integers(1,P,2)
      if (h1+h2)%P==0: continue
      s=int(np.sum(a*np.roll(a,-h1)*np.roll(a,-h2)*np.roll(a,-(h1+h2))))
      vals[s]+=1
    top=sorted(vals.items(),key=lambda t:-t[1])[:8]
    print(trial,q,'P',P,'cross sums: most common values',top,'max',max(abs(k) for k in vals),flush=True)
