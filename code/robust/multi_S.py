# exact anticommutation between A in {Z0,X0} and T^a tau^k B, B in {Z0,X0}, generic h
import sys
exec(open('pauli_evolve.py').read().split('O={((0,3),):1.0}')[0])
import pickle
res={}
for bname,bp in (('Z',3),('X',1)):
    O={((0,bp),):1.0}
    for k in range(0,kmax+1):
        if k>0: O=tau(O)
        for aname,ap in (('Z',3),('X',1)):
            anti=[]
            for a in range(-k-1,k+2):
                s=-a
                # A at site s; anticommute iff every string has a Pauli at s anticommuting with ap
                okk=all(((dict(key).get(s,0) not in (0,ap))) for key in O)
                if okk: anti.append(a)
            res[(aname,bname,k)]=anti
            print(f"{{{aname}0, T^a tau^{k} {bname}0}}=0 for a={anti}",flush=True)
pickle.dump(res,open(f"multiS_h{h}.pkl","wb"))
