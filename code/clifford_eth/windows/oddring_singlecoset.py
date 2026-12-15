import random,numpy as np
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
random.seed(7); cnt=0
for trial in range(60):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  out=[]
  for q in (11,13):
    Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
    w=vq[:]; seq=[0]
    for n in range(1,3_000_000):
      w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
      if tuple(w)==tuple(vq): break
      seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
    a=1-2*np.array(seq,float); Pn=len(a)
    F=np.abs(np.fft.fft(a))
    d=q-1; weil=q*2**(1+d/2)
    out.append((q,Pn,round(F[1:].max()/Pn,4),round(F[0]/Pn,4),'WeilCompletion/P',round(weil/Pn,3)))
  print(trial,'m',m,out,flush=True); cnt+=1
  if cnt>=6: break
