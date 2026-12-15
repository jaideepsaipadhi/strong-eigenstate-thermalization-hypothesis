import numpy as np
from scipy.optimize import linprog
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
random.seed(2)
for trial in range(500):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))],[(1<<O)|(1<<(O+2)),1<<(O+1)]][trial%3]
  if trial==41: break
for q in (128,256,512):
  Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
  w=vq[:]; seq=[0]
  for n in range(1,8*q):
    w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
    if tuple(w)==tuple(vq): break
    seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
  P=len(seq); a=np.array(seq,float); x=np.arange(P); dist=np.minimum(x,P-x)/P
  best=None
  for W1 in (1/64,1/32,1/16,1/8):
    K=np.clip(1-dist/W1,0,None)
    for (lo,hi) in ((.2,.41),(.15,.45),(.25,.5)):
      Phi=np.where((dist>=lo)&(dist<=hi),np.sin(np.pi*(dist-lo)/(hi-lo))**2,0)
      basis=[a*K,a*Phi]
      for b in basis: b[0]=0
      F=[np.real(np.fft.fft(b)) for b in basis]
      A_ub=-np.array(F).T; r=linprog(-np.array([b.sum() for b in basis]),A_ub=A_ub,b_ub=np.ones(P),bounds=[(0,None)]*2,method='highs')
      mass=-r.fun
      if best is None or mass>best[0]: best=(mass,W1,(lo,hi),r.x)
  print(q,P,'2-param mass',round(best[0],2),'theta/P bound',round(1/(1+best[0]),4),'W1',best[1],'band',best[2],flush=True)
