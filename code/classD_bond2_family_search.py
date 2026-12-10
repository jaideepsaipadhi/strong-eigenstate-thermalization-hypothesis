import numpy as np,sys,itertools,time
from scipy.linalg import expm
from scipy.optimize import minimize
h=float(sys.argv[1]);nr=int(sys.argv[2]);Ls=[int(x) for x in sys.argv[3].split(',')]
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);pa=[np.eye(2),X,Y,Z]
def buildP(L):
    g={'sys':type('s',(),{'argv':['x',str(h),str(L)]})}
    src=open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)),"period2_subspace.py")).read().split("# sanity")[0].replace("import numpy as np,sys,time,itertools","import numpy as np,time,itertools")
    exec(src,g);Q,_=np.linalg.qr(g['Pb']);return Q,g
PB={L:buildP(L) for L in Ls}
def uni(p):return expm(1j*sum(c*m for c,m in zip(p,pa)))
def state(par,L):
    uL,Q,uR=uni(par[0:4]),uni(par[4:8]),uni(par[8:12])
    T=np.array([0.5*(1j)**(a^b)*np.linalg.matrix_power(uL,a)@Q@np.linalg.matrix_power(uR,b) for a in (0,1) for b in (0,1)])
    cur=T
    for m in range(L//2-1):cur=np.einsum('xij,yjk->xyik',cur,T).reshape(-1,2,2)
    return np.einsum('xii->x',cur)
def f(par,L):
    v=state(par,L);n2=np.vdot(v,v).real
    return 1. if n2<1e-12 else 1-np.linalg.norm(PB[L][0].conj().T@v)**2/n2
def ent(par,L):
    v=state(par,L);v/=np.linalg.norm(v);sv=np.linalg.svd(v.reshape(2**(L//2),-1),compute_uv=False);p=sv**2;p=p[p>1e-14];return -(p*np.log2(p)).sum()
L0=Ls[0];rng=np.random.default_rng(3);rows=[]
for it in range(nr):
    r=minimize(f,rng.normal(size=12),args=(L0,),method='BFGS',options={'gtol':1e-11,'maxiter':500})
    if r.fun<1e-9:rows.append((round(ent(r.x,L0),3),)+tuple(f(r.x,L) for L in Ls[1:]))
print('h=%.2f: %d of %d starts land in P at L=%d. For each: entropy at L=%d, then 1 - weight in P at L=%s (same tensors):'%(h,len(rows),nr,L0,L0,Ls[1:]))
for row in sorted(rows):print('   S=%.3f  '%row[0],' '.join('%.1e'%x for x in row[1:]))
