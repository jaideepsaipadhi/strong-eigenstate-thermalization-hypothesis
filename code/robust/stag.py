exec(open('brick.py').read().split('gates={}')[0])
idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
czall=np.ones(n)
for j in range(L): czall*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
def prodop(ops):
    M=ops[L-1]
    for q in range(L-2,-1,-1): M=np.kron(M,ops[q])
    return M
cases={}
for t in range(2):
    V1,V2=ru(60+t),ru(70+t); cases[f"stagger #{t}"]=prodop([V1 if j%2==0 else V2 for j in range(L)])*czall[None,:]
    W,V=ru(80+t),ru(90+t); cases[f"two-kick #{t}"]=(prodop([W]*L)*czall[None,:])@(prodop([V]*L)*czall[None,:])
for nm,U in cases.items():
    out=[]
    for p in (1,2,3,4):
        Up=np.linalg.matrix_power(U,p)
        best=9
        for off in (0,1):
            f=lambda x: 1-abs(np.vdot(s:=blk(x[:4]+1j*x[4:],off),Up@s))
            r=min((minimize(f,rng.normal(size=8),method='BFGS') for _ in range(10)),key=lambda r:r.fun); best=min(best,r.fun)
        out.append(f"{best:.0e}")
    print(nm,out,flush=True)
