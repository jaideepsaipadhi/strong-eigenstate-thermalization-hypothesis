import random,numpy as np
from fractions import Fraction
src=open('s.py').read().split('TM=0')[0]; exec(src)
def tor(p,q):
  r=0
  while p:
    l=p&-p; e=l.bit_length()-1-O; r^=1<<(e%q); p^=l
  return r
def cm(a,b,q):
  r=0;m=(1<<q)-1
  while b:
    l=b&-b; s=l.bit_length()-1; r^=((a<<s)|(a>>(q-s)))&m; b^=l
  return r
def rev(a,q):
  r=0
  for i in range(q):
    if a>>i&1: r|=1<<((-i)%q)
  return r
def sh(m): return (1<<(O+m))
random.seed(2); want={26,41,106,119,137}
for trial in range(500):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))],[(1<<O)|(1<<(O+2)),1<<(O+1)]][trial%3]
  if trial not in want: continue
  out=[]
  for q in (64,256):
    Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
    w=vq[:]; seq=[0]
    for n in range(1,8*q):
      w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
      if tuple(w)==tuple(vq): break
      seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
    a=np.array(seq,float); Pn=len(a); F=np.real(np.fft.fft(a))
    idx=np.argsort(F)[:3]
    out.append((q,Pn,round(a.mean(),3),[(str(Fraction(int(k),Pn)),round(F[k]/Pn,3)) for k in idx]))
  print(trial,out,flush=True)
