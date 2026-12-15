import numpy as np
from scipy.optimize import linprog
exec(open('aut.py').read().split('found=0')[0])
def run(T,out,a):
  P=2**a; st=[]
  for d in range(P):
    s=0;x=d
    for _ in range(max(1,d.bit_length())): s=T[s][x&1]; x>>=1
    st.append(s)
  return st
cases={19:([[0,3],[1,3],[2,2],[0,1]],[0,1,0,0]),78:([[1,1],[0,2],[1,0]],[1,0,0]),107:([[1,0],[1,2],[2,1]],[1,1,0])}
for k,(T,out) in cases.items():
  for a in (8,9,10):
    P=2**a; c=seqf(T,out,a,'AND'); st=run(T,out,a); x=np.arange(P); dist=np.minimum(x,P-x)
    basis=[]
    for flat in (True,False):
      basis=[]
      j=0
      while 2**j<P//2:
        for sub in range(4):
          lo=2**j*(1+sub/4); hi=2**j*(1+(sub+1)/4); band=(dist>=lo)&(dist<hi)
          if flat:
            b=np.array(c,float)*band; b[0]=0
            if b.sum()>0: basis.append(b)
          else:
            for s in set(st):
              sel=np.array([(st[i]==s) or (st[(P-i)%P]==s) for i in range(P)])
              b=np.array(c,float)*band*sel; b[0]=0
              if b.sum()>0: basis.append(b)
        j+=1
      F=[np.real(np.fft.fft(b)) for b in basis]
      r=linprog(-np.array([b.sum() for b in basis]),A_ub=-np.array(F).T,b_ub=np.ones(P),bounds=[(None,None)]*len(basis),method='highs')
      if flat: fl=1/(1-r.fun)
      else: sx=1/(1-r.fun)
    print(k,a,'true',round(theta(c)/P,4),'flat',round(fl,4),'state-indexed',round(sx,4),'params',len(basis),flush=True)
