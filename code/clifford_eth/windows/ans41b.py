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
  basis=[]
  j=0
  while 2**j < P//2:
    sh_=(np.minimum(x,P-x)>=2**j)&(np.minimum(x,P-x)<2**(j+1))
    for sub in range(4):  # split each shell in 4 sub-bands
      lo=2**j*(1+sub/4); hi=2**j*(1+(sub+1)/4)
      b=a*((np.minimum(x,P-x)>=lo)&(np.minimum(x,P-x)<hi)); b[0]=0
      if b.sum()>0: basis.append(b)
    j+=1
  F=[np.real(np.fft.fft(b)) for b in basis]
  r=linprog(-np.array([b.sum() for b in basis]),A_ub=-np.array(F).T,b_ub=np.ones(P),bounds=[(None,None)]*len(basis),method='highs')
  print(q,P,'shell-band params',len(basis),'mass',round(-r.fun,2),'theta/P bound',round(1/(1-r.fun),4),flush=True)
