import random,numpy as np
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
random.seed(7)
def getseq(M,v,q,maxn):
  Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
  w=vq[:]; seq=[0]
  for n in range(1,maxn):
    w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
    if tuple(w)==tuple(vq): break
    seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
  return seq
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  if trial not in (5,13): continue
  for d in (5,7):
    q=2**d-1; s=getseq(M,v,q,1<<(2*d)+5); Pn=len(s)
    c=lambda n: s[n%Pn]
    res=[]
    for t in range(1,d):
      funcs=set()
      for w in range(4**t):
        base=0
        for i in range(t):
          b=(w>>(2*i))&3; base|=((b&1)<<i)|((b>>1)<<(i+d))
        rest=[]
        for u in range(4**(d-t)):
          n=base
          for i in range(d-t):
            b=(u>>(2*i))&3; n|=((b&1)<<(t+i))|((b>>1)<<(t+i+d))
          rest.append(c(n))
        funcs.add(bytes(rest))
      res.append((t,len(funcs),4**t))
    print(trial,'d',d,'P',Pn,'column-kernel sizes (t, distinct, 4^t):',res,flush=True)
