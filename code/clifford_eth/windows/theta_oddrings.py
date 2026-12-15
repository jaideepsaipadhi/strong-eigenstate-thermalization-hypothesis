import numpy as np,time
exec(open('c41.py').read().split('random.seed(2)')[0])
exec(open('tmth.py').read().split('t=lambda')[0])
random.seed(2)
for trial in range(500):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))],[(1<<O)|(1<<(O+2)),1<<(O+1)]][trial%3]
  if trial not in (26,41,106,119,137): continue
  for q in (31,63,127,255,511):
    Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
    w=vq[:]; seq=[0]
    for n in range(1,8*q):
      w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
      if tuple(w)==tuple(vq): break
      seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
    t0=time.time(); print(trial,q,len(seq),round(theta(seq)/len(seq),4),round(time.time()-t0),flush=True)

