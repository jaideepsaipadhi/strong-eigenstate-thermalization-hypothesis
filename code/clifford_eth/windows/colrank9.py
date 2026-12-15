exec(open('colk.py').read().split('for trial in range'+'(400)')[0])
exec('def f2rank'+open('colrank.py').read().split('def f2rank')[1].split('for trial in range'+'(400)')[0])
def getseq2(M,v,q,maxn):
  Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
  rv=[rev(vq[0],q),rev(vq[1],q)]
  w=vq[:]; seq=[0]
  for n in range(1,maxn):
    w=[cm(w[0],Mq[0][0],q)^cm(w[1],Mq[0][1],q),cm(w[0],Mq[1][0],q)^cm(w[1],Mq[1][1],q)]
    if w==vq: break
    seq.append((cm(w[1],rv[0],q)^cm(w[0],rv[1],q))&1)
  return seq
import time
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  if trial!=5: continue
  for d in (11,):
    q=2**d-1; t0=time.time(); s=getseq2(M,v,q,1<<(2*d)+5); Pn=len(s); c=lambda n: s[n%Pn]
    print('d',d,'P',Pn,'time',round(time.time()-t0,1),flush=True)
    for t in (5,6):
      rows=[]
      for w_ in range(4**t):
        base=0
        for i in range(t):
          b=(w_>>(2*i))&3; base|=((b&1)<<i)|((b>>1)<<(i+d))
        rest=[]
        for u in range(min(4**(d-t),4096)):
          n=base
          for i in range(d-t):
            b=(u>>(2*i))&3; n|=((b&1)<<(t+i))|((b>>1)<<(t+i+d))
          rest.append(c(n))
        rows.append(rest)
      print(' t',t,'matrix',len(rows),'x',len(rows[0]),'F2 rank',f2rank(rows),flush=True)
  break
