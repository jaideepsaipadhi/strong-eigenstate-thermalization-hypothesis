import galois,numpy as np,itertools
GF=galois.GF(2)
def run(Aexp,maxk=7):
    d=max(Aexp)//2; lo,hi=-2,2*d; n=hi-lo+1; Ay={e//2 for e in Aexp}
    Lam=lambda v:{k//2 for k in v if k%2==0}
    def mul(a,b):
        r=set()
        for x in a:
            for y in b: r^={x+y}
        return r
    Kf=lambda v: mul(Ay^{-1},Lam(v))^Lam(mul({1},v))
    def mat(op):
        M=np.zeros((n,n),dtype=int)
        for i in range(n):
            for e in op({lo+i}):
                if lo<=e<=hi: M[e-lo,i]=1
        return GF(M)
    K=mat(Kf); L=mat(Lam); Z=GF(np.zeros((n,n),dtype=int)); I=GF(np.eye(n,dtype=int))
    T0=np.block([[L,Z],[L,K]]); T1=np.block([[K,L],[Z,L]])  # (f,g) columns
    T0=GF(T0);T1=GF(T1)
    a0=GF([1 if lo+i==0 else 0 for i in range(n)]); lam=np.concatenate([a0,GF(np.zeros(n,dtype=int))])
    Dg=np.vstack([I,I]); Xm=np.vstack([I,Z])
    for k in range(1,maxk+1):
        rowsD=[];rowsX=[]
        for m in range(k+1):
            for w in itertools.product((0,1),repeat=m):
                f=lam
                for x in reversed(w): f=f@(T1 if x else T0)
                rowsD.append(f@Dg); rowsX.append(f@Xm)
        RD=GF(np.array(rowsD)); RX=GF(np.array(rowsX))
        ns=RD.null_space()  # f with all D-readouts zero (rows basis)
        bad=np.linalg.matrix_rank(RX@ns.T) if ns.shape[0] else 0
        print(Aexp,"k",k,"dim{Δ-invisible f}",ns.shape[0],"X-readout rank on it",bad)
for A in ([0,2,8],[0,2,8,14],[0,4,6,12]): run(A)
print("--- span inclusion test")
def run2(Aexp,maxk=6):
    import itertools
    exec(open('dsplit.py').read().split("    for k in range(1,maxk+1):")[0].split("def run(Aexp,maxk=7):\n")[1].replace("\n    ","\n"),globals())
