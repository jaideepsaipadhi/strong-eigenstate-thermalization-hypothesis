import random
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
exec(open('tmth.py').read().split('t=lambda')[0])
random.seed(7)
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  if trial not in (5,13): continue
  q=31
  Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
  w=vq[:]; seq=[0]
  for n in range(1,20000):
    w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
    if tuple(w)==tuple(vq): break
    seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
  Pn=len(seq)
  import numpy as np
  a=np.array(seq,float); F=np.real(np.fft.fft(a)); k=a.sum(); lm=F[1:].min()
  hof=(-lm)/(k-lm)
  out={'whole':round(theta(seq)/Pn,4),'hoffman':round(hof,4),'dens':round(k/Pn,3),'minF/P':round(lm/Pn,4),'maxF/P (k!=0)':round(F[1:].max()/Pn,4)}
  for d in ():
    if Pn%d: continue
    sub=[seq[(d*k)%Pn] for k in range(Pn//d)]
    out[d]=round(theta(sub)/(Pn//d),4) if any(sub) else 'all-commute'
  print(trial,Pn,out,flush=True)
