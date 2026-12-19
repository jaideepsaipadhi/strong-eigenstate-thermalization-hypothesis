exec(open("idembase.py").read())
from collections import defaultdict
for Aexp in ([0,2,8],[0,2,8,14]):
    T0,T1,lam,n=build(Aexp)
    byr=defaultdict(list)
    for l in range(1,8):
        for w in itertools.product((0,1),repeat=l):
            M=GF(np.eye(2*n,dtype=int))
            for x in w: M=(T1 if x else T0)@M
            e=idpow(M); r=np.linalg.matrix_rank(e); byr[r].append(lam@e)
    acc=[]
    for r in sorted(byr):
        acc+=byr[r]
        print(Aexp,"idempotents of rank<=",r,"count",len(byr[r]),"cum span",np.linalg.matrix_rank(GF(np.array(acc))),"target",2*n-2,flush=True)
