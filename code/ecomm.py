import numpy as np, itertools
def run(L):
    N=2**L; idx=np.arange(N); b=(idx[:,None]>>(L-1-np.arange(L)))&1
    c=np.array([sum(b[s,i]==1 and b[s,(i-1)%L]==0 for i in range(L)) for s in range(N)])
    Q=np.diag((-1.0)**c)
    Sm=np.zeros((N,N))
    for s in range(N):
        for x in range(L):
            if b[s,x]==0: Sm[s|(1<<(L-1-x)),s]=1
    Em=(Sm+Q@Sm@Q)/2; Ep=Em.T
    C=Ep@Em-Em@Ep
    off=np.abs(C-np.diag(np.diag(C))).max()
    # predicted diagonal: n_{gap>=2} - n_{cluster>=2}, times 2
    def runs(s,val):
        bits=b[s]; out=[]
        if bits.sum() in (0,L): return []
        start=next(i for i in range(L) if bits[i]!=bits[i-1])
        cur=0; v=bits[start]; res=[]
        for t in range(L):
            x=bits[(start+t)%L]
            if x==v: cur+=1
            else: res.append((v,cur)); v=x; cur=1
        res.append((v,cur)); return [l for vv,l in res if vv==val]
    pred=np.array([2*(sum(g>=2 for g in runs(s,0))-sum(l>=2 for l in runs(s,1))) for s in range(N)])
    print(f"L={L}: max off-diagonal of [E+,E-] = {off:.3g};  diag == 2(n_gap>=2 - n_cl>=2) on non-trivial configs: "
          f"{np.allclose(np.diag(C)[(b.sum(1)>0)&(b.sum(1)<L)], pred[(b.sum(1)>0)&(b.sum(1)<L)])}")
for L in (6,7,8,9): run(L)
