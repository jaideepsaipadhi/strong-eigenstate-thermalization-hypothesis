exec(open('/tmp/phisolve.py').read().split("# unknowns")[0].replace("A={0,2,8}","A={0,4,6}"))
print("T irreducible",T.is_irreducible(),T.degree)
import random
random.seed(9)
rowsP=[];rowsJ=[]
for _ in range(400):
    f={random.randint(-12,12) for _ in range(7)};g={random.randint(-12,12) for _ in range(7)}
    for _ in range(40): f,g=random.choice((T0,T1))(f,g)
    p=rv(Phi(f,g));l=1 if 0 in f else 0
    rowsP.append(p);rowsJ.append(np.append(p,l))
G2=galois.GF(2)
print("rank Phi on stable states",np.linalg.matrix_rank(G2(np.array(rowsP))),"rank [Phi|lambda0]",np.linalg.matrix_rank(G2(np.array(rowsJ))))
