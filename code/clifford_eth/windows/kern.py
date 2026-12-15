import random,numpy as np
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
random.seed(7)
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  if trial!=5: continue
  for q in (31,127,64,128):
    Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
    w=vq[:]; seq=[0]
    for n in range(1,300000):
      w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
      if tuple(w)==tuple(vq): break
      seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
    a=np.array(seq,np.uint8); Pn=len(a); out=[]
    for j in range(1,9):
      L=Pn//2**j
      subs=set()
      for r in range(2**j):
        idx=(np.arange(L)*2**j+r)%Pn
        subs.add(a[idx].tobytes())
      out.append((j,len(subs)))
    print(q,'P',Pn,'distinct 2^j-kernel seqs (of 2^j):',out,flush=True)
  break
