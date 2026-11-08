# two-magnon base case WITH hopping: solutions vs dihedral count
import numpy as np, itertools, sys
from pairlayer import nulldim
def base(L):
    P=list(itertools.combinations(range(L),2)); idx={q:i for i,q in enumerate(P)}; p=len(P)
    O1=np.zeros((p,p)); O2=np.zeros((p,p)); Adj=np.zeros((p,p)); C=np.zeros((p,p)); Hop=np.zeros((p,p))
    for a,q in enumerate(P):
        Adj[a,a]=1.0 if (q[1]-q[0])%L in (1,L-1) else 0.0
        C[idx[tuple(sorted(((q[0]+1)%L,(q[1]+1)%L)))],a]=1
        for b,r in enumerate(P):
            s=len(set(q)&set(r)); O1[a,b]=(s==1); O2[a,b]=(s==0)
        for i in (0,1):
            for d in (1,-1):
                new=(q[i]+d)%L; other=q[1-i]
                if new!=other: Hop[idx[tuple(sorted((new,other)))],a]+=1
    return nulldim([O1,O2,Adj,Hop,C],p)
if __name__=='__main__':
    for L in [int(a) for a in sys.argv[1:]]: print(f"L={L}: base (pair layer + hopping) solutions = {base(L)}  (dihedral = {L})",flush=True)
