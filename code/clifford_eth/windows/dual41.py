import numpy as np
from scipy.optimize import linprog
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
random.seed(2)
for trial in range(500):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))],[(1<<O)|(1<<(O+2)),1<<(O+1)]][trial%3]
  if trial==41: break
q=256
Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
w=vq[:]; seq=[0]
for n in range(1,8*q):
  w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
  if tuple(w)==tuple(vq): break
  seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
P=len(seq); D=[d for d in range(1,P//2+1) if seq[d]==1]; mult=[1 if 2*d==P else 2 for d in D]
# maximize sum mult*w s.t. 1 + sum mult w cos(2pi k d/P) >= 0, w>=? (any sign allowed)
A=-np.array([[mult[j]*np.cos(2*np.pi*k*d/P) for j,d in enumerate(D)] for k in range(P)])
r=linprog(-np.array(mult,float),A_ub=A,b_ub=np.ones(P),bounds=[(None,None)]*len(D),method='highs')
W=np.array(r.x); mass=-r.fun
print('P',P,'mass',round(mass,2),'theta/P via dual',round(1/(1+mass),4),'neg weights',int((W<-1e-9).sum()),'pos',int((W>1e-9).sum()))
order=np.argsort(-np.abs(W))[:20]
for j in order: print(D[j],round(D[j]/P,4),bin(D[j])[2:],round(W[j],3))
