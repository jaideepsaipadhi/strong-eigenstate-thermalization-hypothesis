import numpy as np, scipy.optimize as so
rng=np.random.default_rng(1); L=4
def haar(n):
    z=(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))/2**.5; q,r=np.linalg.qr(z); return q*np.diag(r)/abs(np.diag(r))
def layer(G,odd):
    T=np.kron(G,G).reshape([2]*8)
    def f(v):
        v=v.reshape([2]*L)
        if odd: v=np.roll(v,-1,axis=range(L)) if False else np.moveaxis(v,[1,2,3,0],[0,1,2,3])
        v=np.tensordot(T,v,axes=([4,5,6,7],[0,1,2,3]))
        if odd: v=np.moveaxis(v,[0,1,2,3],[1,2,3,0])
        return v.ravel()
    return f
def res(x,We,Wo):
    p=[x[4*j:4*j+2]+1j*x[4*j+2:4*j+4] for j in range(L)]
    P=p[0]
    for q in p[1:]: P=np.kron(P,q)
    P=P/np.linalg.norm(P); v=We(Wo(We(Wo(P))))
    return 1-abs(np.vdot(P,v))**2
for t in range(6):
    G=haar(4); We,Wo=layer(G,0),layer(G,1)
    best=min(so.minimize(res,rng.normal(size=4*L),args=(We,Wo),method='BFGS').fun for _ in range(40))
    print(t,best)
