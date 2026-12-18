exec(open("idembase.py").read())
exec(open("idfast.py").read())
GF2=galois.GF(2)
for Az in ([0,2,4],[0,1,4],[0,3,4,6]):
    Aexp=[2*i for i in Az]; T0,T1,lam,n=build(Aexp)
    e1=idpow_fast(T1,6000); G=e1[:n,n:]%2
    K=np.array(T1[:n,:n],dtype=np.int64); L=np.array(T1[:n,n:],dtype=np.int64)
    a0=np.zeros(n,dtype=np.int64); a0[2]=1; em2=np.zeros(n,dtype=np.int64); em2[0]=1
    target=(a0@G+em2)%2
    M=GF2(((K-np.eye(n,dtype=np.int64))%2).T)
    aug=np.hstack([M,GF2(target).reshape(-1,1)]); R=np.array(aug.row_reduce())
    cons=not any(R[i,:n].sum()==0 and R[i,n]==1 for i in range(R.shape[0]))
    mu=np.zeros(n,dtype=int)
    for i in range(R.shape[0]):
        nz=np.nonzero(R[i,:n])[0]
        if len(nz): mu[nz[0]]=R[i,n]
    # candidates
    cands={}
    for j in range(1,6):
        v=a0.copy()
        for _ in range(j): v=(v@L)%2
        cands[f"a0 L^{j}"]=v
    # test whether target is in image (consistency) and mu supports
    print(Az,"solvable:",cons,"mu support (exps):",[i-2 for i in range(n) if mu[i]])
