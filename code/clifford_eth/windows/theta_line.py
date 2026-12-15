import random,numpy as np
from scipy.optimize import linprog
src=open('s.py').read().split('TM=0')[0]; src=src.replace('O=420','O=2600'); exec(src)
def sh(m): return (1<<(O+m))
random.seed(2)
for trial in range(500):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))],[(1<<O)|(1<<(O+2)),1<<(O+1)]][trial%3]
  if trial not in (26,41): continue
  W=240; seq=[0]; w=v[:]
  for n in range(1,W+1):
    w=[mul(M[0][0],w[0])^mul(M[0][1],w[1]),mul(M[1][0],w[0])^mul(M[1][1],w[1])]
    seq.append(ct(v,w))
  for Wc in (30,60,120,240):
    D=[d for d in range(1,Wc+1) if seq[d]]
    th=np.linspace(0,0.5,8*Wc+1)
    A=-np.array([[2*np.cos(2*np.pi*t*d) for d in D] for t in th])
    r=linprog(-2*np.ones(len(D)),A_ub=A,b_ub=np.ones(len(th)),bounds=[(None,None)]*len(D),method='highs')
    Mass=-r.fun; print(trial,'W',Wc,'line mass',round(Mass,2),'=> ring theta/P <=',round(1/(1+Mass),4),flush=True)
