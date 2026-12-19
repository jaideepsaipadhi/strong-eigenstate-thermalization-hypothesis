import numpy as np, scipy.optimize as so, time
L=10;N=2**L;rng=np.random.default_rng(7)
idx=np.arange(N); bits=(idx[:,None]>>(L-1-np.arange(L)))&1
def bond(G,a,b):
    M=np.zeros((N,N),complex); cin=2*bits[:,a]+bits[:,b]
    for co in range(4):
        nb=bits.copy(); nb[:,a]=co>>1; nb[:,b]=co&1
        t=(nb<<(L-1-np.arange(L))).sum(1); M[t,idx]+=G[co,cin]
    return M
def Md(G):
    We=np.linalg.multi_dot([bond(G,2*k,2*k+1) for k in range(L//2)]); Wo=np.linalg.multi_dot([bond(G,2*k+1,(2*k+2)%L) for k in range(L//2)])
    return np.linalg.matrix_power(We@Wo,2).conj().T
def D(x,M):
    ps=[(x[4*k:4*k+2]+1j*x[4*k+2:4*k+4]) for k in range(L)]; ps=[p/np.linalg.norm(p) for p in ps]
    P=ps[0]
    for q in ps[1:]: P=np.kron(P,q)
    v=(M@P).reshape(2,-1); rho=v@v.conj().T
    return 1-np.real(ps[0].conj()@rho@ps[0])
def haar():
    z=(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)));q,r=np.linalg.qr(z);return q*np.diag(r)/abs(np.diag(r))
t=time.time();res=[]
while time.time()-t<150:
    G=haar();M=Md(G)
    d=min(so.minimize(D,rng.normal(size=4*L),args=(M,),method='L-BFGS-B',options={'maxiter':300}).fun for _ in range(5))
    res.append(d);print(round(d,4),flush=True)
    if d>max(res[:-1],default=0): np.save('/tmp/bestG.npy',G)
print("best",max(res),"n",len(res))
