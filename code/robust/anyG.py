import numpy as np,sys
from scipy.stats import unitary_group
from scipy.optimize import minimize
L=int(sys.argv[1]);seed=int(sys.argv[2]);rng=np.random.default_rng(seed)
G=unitary_group.rvs(4,random_state=seed);Gd=G.conj().T
def rstate(): v=rng.normal(size=2)+1j*rng.normal(size=2);return v/np.linalg.norm(v)
def mat(psi): return psi.reshape(2,2)          # psi[a,b], a=left site
def schmidt(psi): return np.linalg.svd(mat(psi),compute_uv=False)
def locmap(psi1,psi2):
    U1,s1,V1h=np.linalg.svd(mat(psi1));U2,s2,V2h=np.linalg.svd(mat(psi2))
    A=U2@U1.conj().T; C=V1h.conj().T@V2h; return A,C.T   # (A x B) psi1 = psi2
def find_prod(target_s,Mgate):
    def f(x):
        a=np.array([np.cos(x[0]),np.exp(1j*x[1])*np.sin(x[0])]);b=np.array([np.cos(x[2]),np.exp(1j*x[3])*np.sin(x[2])])
        return (schmidt(Mgate@np.kron(a,b))[0]-target_s[0])**2
    best=min((minimize(f,rng.uniform(0,3,4),method='Nelder-Mead',options=dict(xatol=1e-14,fatol=1e-28,maxiter=20000)) for _ in range(20)),key=lambda r:r.fun)
    x=best.x;a=np.array([np.cos(x[0]),np.exp(1j*x[1])*np.sin(x[0])]);b=np.array([np.cos(x[2]),np.exp(1j*x[3])*np.sin(x[2])]);return a,b,best.fun
def unit_to(a,b):  # single-qubit unitary mapping a->b
    A=np.column_stack([a,np.array([-np.conj(a[1]),np.conj(a[0])])]);B=np.column_stack([b,np.array([-np.conj(b[1]),np.conj(b[0])])]);return B@A.conj().T
# orbit design
p,q=rstate(),rstate()
psiA=Gd@np.kron(p,q)                           # even dimer (site 2m, 2m+1)
S1=[unitary_group.rvs(2,random_state=seed+100),unitary_group.rvs(2,random_state=seed+101)]  # generic, on even/odd sites
qq,pp=S1[1]@q,S1[0]@p                          # odd bond (2m+1,2m+2): left site odd carries q', right even carries p'
B1=G@np.kron(qq,pp)
w1,w2,e1=find_prod(schmidt(B1),Gd); A2,B2=locmap(B1,Gd@np.kron(w1,w2))   # S2: odd site A2, even site B2
x,y,e2=find_prod(schmidt(psiA),G)                # need G(x y) with Schmidt of psiA (even bond: x on even, y on odd)
S3e=unit_to(w2,x); S3o=unit_to(w1,y)             # after odd layer: odd site holds w1, even site holds w2
A4,B4=locmap(G@np.kron(x,y),psiA)                # S4 on even bond: even site A4, odd site B4
print("design residuals",e1,e2)
# build circuit as tensor ops
def apply1(T,ops):  # ops[j] on site j
    for j,o in enumerate(ops): T=np.moveaxis(np.tensordot(o,T,axes=([1],[j])),0,j)
    return T
def apply2(T,Gm,par):
    G4=Gm.reshape(2,2,2,2)
    for m in range(L//2):
        a=(2*m+par)%L;b=(a+1)%L
        T=np.moveaxis(np.tensordot(G4,T,axes=([2,3],[a,b])),[0,1],[a,b])
    return T
S1l=[S1[0] if j%2==0 else S1[1] for j in range(L)]
S2l=[A2 if j%2==1 else B2 for j in range(L)]
S3l=[S3e if j%2==0 else S3o for j in range(L)]
S4l=[A4 if j%2==0 else B4 for j in range(L)]
def step(T):
    T=apply2(T,G,0);T=apply1(T,S1l);T=apply2(T,G,1);T=apply1(T,S2l)
    T=apply2(T,G,1);T=apply1(T,S3l);T=apply2(T,G,0);T=apply1(T,S4l);return T
psi=psiA.reshape(2,2)
T=psi
for _ in range(L//2-1): T=np.multiply.outer(T,psi)
T=T/np.linalg.norm(T)
T2=step(T);ov=np.vdot(T.ravel(),T2.ravel());print("scar overlap",abs(ov))
n=2**L;Umat=np.column_stack([step(np.eye(n)[:,i].reshape([2]*L)).ravel() for i in range(n)])
w=np.linalg.eigvals(Umat);print("unitary check",np.allclose(Umat.conj().T@Umat,np.eye(n),atol=1e-8))
print("multiplicity of scar eigenvalue",(abs(w-ov)<1e-7).sum())
th=np.sort(np.angle(w));d=np.diff(np.r_[th,th[0]+2*np.pi]);d=d[d>1e-9];r=np.minimum(d[1:],d[:-1])/np.maximum(d[1:],d[:-1])
print("<r> full spectrum (no symmetry resolution)",round(r.mean(),3))
rho=np.einsum('ab,cb->ac',psiA.reshape(2,2),psiA.reshape(2,2).conj())
print("single-site Bloch length of scar factor",round(np.linalg.norm([np.trace(rho@P).real for P in (np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))]),4))
idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
# our tensor axis j = site j, ravel puts site 0 most significant: index = sum s_j 2^(L-1-j)
code=lambda b:(b*(1<<np.arange(L-1,-1,-1))).sum(1)
shift2=code(np.roll(bits[:,::-1][:,::-1],0,axis=1)) # placeholder
B=bits  # B[:,j] is bit j of index in LSB order; convert: site j bit = (idx>>(L-1-j))&1
sites=(idx[:,None]>>np.arange(L-1,-1,-1))&1
perm=code(np.roll(sites,2,axis=1))
S2=np.eye(n)[perm]
w2,E2=np.linalg.eig(Umat+0.37*S2)
lam=np.array([np.vdot(E2[:,i],S2@E2[:,i])/np.vdot(E2[:,i],E2[:,i]) for i in range(n)])
uev=np.array([np.vdot(E2[:,i],Umat@E2[:,i])/np.vdot(E2[:,i],E2[:,i]) for i in range(n)])
rs=[]
for kk in range(L//2):
    sel=np.abs(lam-np.exp(2j*np.pi*kk/(L//2)))<1e-5
    th=np.sort(np.angle(uev[sel]));d=np.diff(np.r_[th,th[0]+2*np.pi]);d=d[d>1e-9]
    rs.append(round((np.minimum(d[1:],d[:-1])/np.maximum(d[1:],d[:-1])).mean(),3))
print("<r> per shift-by-2 sector",rs)
