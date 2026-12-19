exec(open("shortsep.py").read().split("for Aexp in (")[0])
import math
def table(Aexp,W,amax):
    T0,T1,lam,n=build(Aexp)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1)
    S=strvecs(Aexp,W,T0,T1,n).T
    rows=[]
    for a_ in range(amax+1):
        acc=np.zeros(S.shape[1],dtype=int)
        for b_ in range(8,8+p):   # full period, past nilpotent index
            w=[0]*a_+[1]+[0]*b_
            M=GF(np.eye(2*n,dtype=int))
            for x in w: M=(T1 if x else T0)@M
            acc^=np.array(lam@idpow(M)@S,dtype=int)
        rows.append(acc)
    return np.array(rows),p
for pair in (([0,2,8],[0,2,8,14]),([0,2,8],[0,2,8,16]),([0,2,10],[0,2,10,16])):
    for W in (2,3):
        (t1,pa),(t2,pb)=table(pair[0],W,6),table(pair[1],W,6)
        print(pair,"periods",pa,pb,"W",W,"trace-table identical:",np.array_equal(t1,t2),"mismatch",int((t1!=t2).sum()),"/",t1.size,"rank",np.linalg.matrix_rank(GF(t1)),flush=True)
