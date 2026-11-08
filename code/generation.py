# Generation property: is M_k = closure of Pi(M_{k-2}) under {hopping, domain-wall diagonal} (and rotation)?
import numpy as np, itertools, sys
from math import comb
def layer(L,k):
    S=list(itertools.combinations(range(L),k)); idx={s:i for i,s in enumerate(S)}; return S,idx
def hop(L,k):
    S,idx=layer(L,k); n=len(S); H=np.zeros((n,n))
    for a,s in enumerate(S):
        ss=set(s)
        for x in s:
            for d in (1,-1):
                y=(x+d)%L
                if y not in ss: H[idx[tuple(sorted((ss-{x})|{y}))],a]+=1
    return H
def dw(L,k):
    S,idx=layer(L,k); return np.diag([sum(((i in s)!=(((i+1)%L) in s)) for i in range(L)) for s in S]).astype(float)
def pi_op(L,k):  # M_{k-2} -> M_k : sum_j create downs at j,j+1
    S0,_=layer(L,k-2); S1,idx=layer(L,k); P=np.zeros((len(S1),len(S0)))
    for a,s in enumerate(S0):
        ss=set(s)
        for j in range(L):
            if j not in ss and (j+1)%L not in ss: P[idx[tuple(sorted(ss|{j,(j+1)%L}))],a]+=1
    return P
if __name__=='__main__':
  for L in [int(a) for a in sys.argv[1:]]:
      out=[]
      for k in range(2,L//2+1):
          Hk,Dk=hop(L,k),dw(L,k); W=pi_op(L,k)
          Q,_=np.linalg.qr(W); r=np.linalg.matrix_rank(W)
          basis=np.linalg.svd(W,full_matrices=False)[0][:,:r]
          while True:
              new=np.hstack([basis,Hk@basis,Dk@basis]); u,s,_=np.linalg.svd(new,full_matrices=False)
              r2=(s>1e-9*s[0]).sum(); nb=u[:,:r2]
              if r2==basis.shape[1]: break
              basis=nb
          out.append(f"k={k}: {basis.shape[1]}/{comb(L,k)}")
      print(f"L={L}: "+"  ".join(out),flush=True)
