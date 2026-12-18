exec(open("shortsep.py").read().split("for Aexp in (")[0])
exec(open("idfast.py").read())
def table(Aexp,W,B):
    T0,T1,lam,n=build(Aexp)
    S=strvecs(Aexp,W,T0,T1,n).T
    rows=[]
    for a_ in range(B+1):
        for b_ in range(B+1):
            w=[0]*a_+[1]+[0]*b_
            M=GF(np.eye(2*n,dtype=int))
            for x in w: M=(T1 if x else T0)@M
            e=idpow_fast(M,8000)
            rows.append(np.array(lam,dtype=np.int64)@e%2@np.array(S,dtype=np.int64)%2 if e is not None else np.full(S.shape[1],-1))
    return np.array(rows)
for low in ([0,1],[0,1,2]):
    tabs={}
    for m in (3,4,5):
        Az=low+[2**m]; tabs[m]=table([2*i for i in Az],2,3)
    print("A_low",low,"identical tables m=3..6 (W=2):",[np.array_equal(tabs[3],tabs[m]) for m in (4,5)],
          "consecutive:",[np.array_equal(tabs[m],tabs[m+1]) for m in (3,4)],flush=True)
