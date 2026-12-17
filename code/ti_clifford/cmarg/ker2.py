exec(open('/tmp/lamphi.py').read().split("import itertools")[0])
K2=20;D=2*(2*K2+1)
def full(f,g):
    v=np.zeros(D,dtype=np.uint8)
    for e in f: v[e+K2]=1
    for e in g: v[2*K2+1+e+K2]=1
    return v
def unfull(v): return ({i-K2 for i in range(2*K2+1) if v[i]},{i-K2 for i in range(2*K2+1) if v[2*K2+1+i]})
def basis(rows):
    if len(rows)==0: return np.zeros((0,D),dtype=np.uint8)
    M=G2(np.array(rows,dtype=np.uint8)); R=M.row_reduce(); R=np.array(R,dtype=np.uint8)
    return R[R.any(axis=1)]
S=np.eye(D,dtype=np.uint8)
for it in range(60):
    new=[]
    for v in S:
        f,g=unfull(v)
        for Td in (T0,T1):
            a,b=Td(f,g); assert all(abs(e)<=K2 for e in a|b); new.append(full(a,b))
    S2=basis(new)
    if S2.shape[0]==S.shape[0] and np.linalg.matrix_rank(G2(np.vstack([S,S2])))==S.shape[0]: break
    S=S2
print("stable span dim (exact):",S.shape[0],"after",it,"iterations")
PH=np.array([rv(Phi(*unfull(v))) for v in S])
ns=G2(PH.T).null_space(); Kv=basis((np.array(ns,dtype=np.uint8)@S)%2)
print("dim ker Phi in stable span:",Kv.shape[0],"| Phi rank:",np.linalg.matrix_rank(G2(PH)))
def inspan(v,B): return np.linalg.matrix_rank(G2(np.vstack([B,v])))==B.shape[0]
for name,Td in (("T0",T0),("T1",T1)):
    out=sum(1 for v in Kv if not inspan(full(*Td(*unfull(v))),Kv))
    print(name,": basis vectors of kerPhi mapped outside kerPhi:",out,"of",Kv.shape[0])
