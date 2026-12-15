import random,numpy as np
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
random.seed(7)
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  if trial not in (5,13): continue
  for q in (31,63,127,255):
    Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
    w=vq[:]; seq=[0]
    for n in range(1,300000):
      w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
      if tuple(w)==tuple(vq): break
      seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
    a=1-2*np.array(seq,float); Pn=len(a); F=np.abs(np.fft.fft(a)); 
    U2=(np.sum(np.abs(np.fft.fft(a))**4)/Pn**4)**0.25; print(trial,q,Pn,"U2",round(U2,4),"random-pred",round((3/Pn)**0.25,4),flush=True)
