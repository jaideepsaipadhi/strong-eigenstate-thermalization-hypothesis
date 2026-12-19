import numpy as np
for L in (4,6,8,10,12):
    n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
    cz=np.ones(n)
    for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
    zA=np.prod(1-2*bits,axis=1).astype(float)          # Z^L diagonal
    sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1)
    rf=(bits[:,::-1]*(1<<np.arange(L))).sum(1)           # reflection
    flip=idx^(n-1)                                        # X^L
    # characters: tr(A S^r R^e), tr(B S^r R^e) with A=Z^L, B=X^L CZ
    def perm_pow(p,r):
        q=idx.copy()
        for _ in range(r): q=p[q]
        return q
    tot_p=tot_m=0
    for k in range(L):
        for par in ((0,1) if k in (0,L//2) else (None,)):
            def proj_tr(diagM,permM):
                # (1/|G|) sum_g chi(g)^* tr(M g)
                s=0;cnt=0
                for r in range(L):
                    Sr=perm_pow(sh,r)
                    for e in ((0,1) if par is not None else (0,)):
                        g=Sr if e==0 else Sr[rf]
                        chi=np.exp(2j*np.pi*k*r/L)*(1 if e==0 else (1 if par==0 else -1))
                        # tr(M g) where M = diag * perm: M[i,j]=diagM[i] if permM[j]==i ; g permutation matrix g[i,j]=1 if g[j]==i
                        # tr(M g)=sum_j (M g)[j,j] = sum_j M[j, g? ]...
                        # compute directly: (M g) e_j = M e_{g[j]} = diagM[permM[g[j]]] e_{permM[g[j]]}
                        s+=np.conj(chi)*np.sum(diagM[permM[g]]*(permM[g]==idx)); cnt+=1
                return s/cnt
            trA=proj_tr(zA,idx); trB=proj_tr(cz,flip)
            tot_p+=abs(trA+trB)/2; tot_m+=abs(trA-trB)/2
    print(L,"forced mult at +1 >=",round(tot_p.real if hasattr(tot_p,'real') else tot_p),"at -1 >=",round(tot_m.real if hasattr(tot_m,'real') else tot_m),"total",round((tot_p+tot_m).real))
