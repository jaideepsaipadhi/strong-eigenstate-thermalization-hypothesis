# (NE_k): no momentum-K vector in layer k, killed by the lowering map D, supported on a single cluster parity.
import numpy as np, itertools, sys
from scipy.linalg import null_space
def check(L):
    bad=[]
    for k in range(1,L//2+1):
        S=list(itertools.combinations(range(L),k)); ix={s:i for i,s in enumerate(S)}
        Sd=list(itertools.combinations(range(L),k-1)); jx={s:i for i,s in enumerate(Sd)}
        D=np.zeros((len(Sd),len(S)))
        for i,s in enumerate(S):
            for x in s: D[jx[tuple(y for y in s if y!=x)],i]=1
        T=np.zeros((len(S),len(S)))
        for i,s in enumerate(S): T[ix[tuple(sorted((x+1)%L for x in s))],i]=1
        par=np.array([sum(1 for x in s if (x-1)%L not in s)%2 for s in S])
        for K in range(L):
            w=np.exp(2j*np.pi*K/L)
            for p in (0,1):
                cols=np.where(par==p)[0]
                if len(cols)==0: continue
                M=np.vstack([D[:,cols],(T-w*np.eye(len(S)))[:,cols]])
                n=null_space(M).shape[1]
                if n: bad.append((k,K,p,n))
    print(f"L={L}: violations (k,K,parity,dim): {bad if bad else 'none'}",flush=True)
for L in map(int,sys.argv[1:]): check(L)
