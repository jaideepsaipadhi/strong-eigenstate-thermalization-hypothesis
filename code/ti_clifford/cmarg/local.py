exec(open("shortsep.py").read().split("for Aexp in (")[0])
def table(Aexp,W,B):
    T0,T1,lam,n=build(Aexp)
    S=strvecs(Aexp,W,T0,T1,n).T
    rows=[]
    for a_ in range(B+1):
        for b_ in range(B+1):
            w=[0]*a_+[1]+[0]*b_
            M=GF(np.eye(2*n,dtype=int))
            for x in w: M=(T1 if x else T0)@M
            rows.append(np.array(lam@idpow(M)@S))
    return np.array(rows)
for pair in (([0,2,8],[0,2,8,14]),([0,2,8],[0,2,8,16]),([0,2,10],[0,2,10,16]),([0,4,6,12],[0,4,6,12,18])):
    for W in (2,3):
        t1=table(pair[0],W,6); t2=table(pair[1],W,6)
        print(pair,"W",W,"readout tables identical:",np.array_equal(t1,t2),"mismatches",int((t1!=t2).sum()),"of",t1.size,flush=True)
