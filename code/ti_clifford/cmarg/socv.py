exec(open("idembase.py").read())
exec(open("idfast.py").read())
GF2=galois.GF(2)
Az=[0,2,3,5,6,7,8]
T0,T1,lam,n=build([2*i for i in Az]); d=8
T1m=np.array(T1,dtype=np.int64); T0g=GF2(np.array(T0,dtype=np.int64))
K=GF2(T1m[:n,:n]); I=GF2.Identity(n)
y=GF2.Zeros(n); y[3]=1
sol=np.linalg.lstsq if False else None
# solve (K+I)g = y
A=np.hstack([K+I, y.reshape(-1,1)]); ns=A.null_space()
g=None
for r in ns:
    if r[-1]==1: g=r[:-1]; break
print("y in Im(K+I):",g is not None, " g supp:",[i-2 for i in range(n) if g is not None and g[i]])
c=[0]*(2*d+3)
for e in Az: c[2*e+2]^=1
c[3]^=1;c[0]^=1
P=galois.Poly(c[::-1],field=GF2); Fq=galois.Poly([1,1,1],field=GF2)
q=((P//Fq)*Fq.derivative()).coefficients(order='asc'); hq=np.zeros(n,dtype=np.int64)
for i,cf in enumerate(q):
    if cf: hq[i-1+2]^=1
tau=np.zeros(n,dtype=np.int64); tau[0]=1
for i in Az: tau[2*i+2]^=1
vecs={'tau+y':tau,'h_q':hq,'g':np.array(g,dtype=np.int64)}
rows=[]; M=np.eye(2*n,dtype=np.int64); R=16
T0m=np.array(T0,dtype=np.int64)
for N in range(0,64):
    if N>0: M=T0m@M%2
    E=np.array(idpow_fast(GF2(T1m@M%2),20000),dtype=np.int64)
    row=[]
    for k,h in vecs.items():
        v=np.zeros(2*n,dtype=np.int64); v[n:]=h; row.append(int((E@v)[2]%2))
    rows.append(row)
print("rows N=0..15:",rows[:16])
print("rank over N<64:",np.linalg.matrix_rank(GF2(np.array(rows))))
