# Necessary condition: W_eW_o P ∝ W_o^* W_e^* P  =>  equal 1- and 2-site reduced states (window +-2/3 sites)
import numpy as np, scipy.optimize as so
L=6;N=2**L;rng=np.random.default_rng(3)
idx=np.arange(N); bits=(idx[:,None]>>(L-1-np.arange(L)))&1
def bond(G,a,b):
    M=np.zeros((N,N),complex); cin=2*bits[:,a]+bits[:,b]
    for co in range(4):
        nb=bits.copy(); nb[:,a]=co>>1; nb[:,b]=co&1
        M[(nb<<(L-1-np.arange(L))).sum(1),idx]+=G[co,cin]
    return M
for name,G in [("cayley",None),("best",np.load('bestG_window.npy'))]:
    if G is None:
        H=np.array([[1,2+1j,0,1],[2-1j,-1,3,1j],[0,3,2,1-1j],[1,-1j,1+1j,0]])/3
        G=(np.eye(4)-1j*H)@np.linalg.inv(np.eye(4)+1j*H)
    We=bond(G,0,1)@bond(G,2,3)@bond(G,4,5); Wo=bond(G,1,2)@bond(G,3,4)@bond(G,5,0)
    F=We@Wo; B=Wo.conj().T@We.conj().T
    for sites in [(0,),(1,),(0,1),(1,2)]:
        def f(x):
            ps=[(x[4*k:4*k+2]+1j*x[4*k+2:4*k+4]) for k in range(L)]; ps=[p/np.linalg.norm(p) for p in ps]
            P=ps[0]
            for q in ps[1:]: P=np.kron(P,q)
            out=0
            r=[]
            for v in (F@P,B@P):
                v=np.moveaxis(v.reshape([2]*L),list(sites),list(range(len(sites)))).reshape(2**len(sites),-1)
                r.append(v@v.conj().T)
            return np.linalg.norm(r[0]-r[1])**2
        m=min(so.minimize(f,rng.normal(size=4*L),method='L-BFGS-B').fun for _ in range(20))
        print(name,sites,m)
