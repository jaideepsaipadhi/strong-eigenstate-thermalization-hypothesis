# Rigorous-certificate hierarchy: smallest lam with  lam - Z0 + tau(B) - B  ==  P  (mod translation), P >= 0 on w sites.
# Then every (T,tau_h)-invariant state has omega(Z0) <= lam  (and by Z->-Z symmetry-free run, also -Z0).
import numpy as np, itertools, sys, cvxpy as cp
from scipy.linalg import expm
h=float(sys.argv[1]); r=int(sys.argv[2]); w=r+2; sgn=float(sys.argv[3]) if len(sys.argv)>3 else 1.0
P1=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])]
Pb=np.array(P1)
def kr(ms):
    M=np.array([[1]],complex)
    for m in ms: M=np.kron(M,m)
    return M
def decomp(M,n):
    T=M.reshape([2]*(2*n))
    for k in range(n):
        # current axes: [a_0..a_{k-1}, rows k..n-1, cols k..n-1]; contract row k (axis k) and col k (axis n)
        T=np.tensordot(Pb,T,axes=([1,2],[k+ (n-k), k]))  # Tr(P_a M): sum_{ij} P_a[i,j] M[j,i]
        T=np.moveaxis(T,0,k)
    return T.reshape(-1).real/2**n   # index = base-4 string
def canon(s):
    s=list(s)
    while s and s[0]==0: s.pop(0)
    while s and s[-1]==0: s.pop()
    return tuple(s)
strs=lambda n: list(itertools.product(range(4),repeat=n))
X=P1[1]; n=w
sg=np.array([[1-2*((i>>(n-1-j))&1) for j in range(n)] for i in range(2**n)])
D=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,j+1] for j in range(n-1)))
U=kr([expm(-1j*np.pi/4*X)]*n)@np.diag(D*np.exp(-1j*h*sg.sum(1)))
keys={}
def key(k):
    if k not in keys: keys[k]=len(keys)
    return keys[k]
Wstr=strs(w)
for s in Wstr: key(canon(s))
cols=[]
Bstr=[s for s in strs(r) if s[0]!=0]
for s in Bstr:
    O=kr([np.eye(2)]+[P1[i] for i in s]+[np.eye(2)]*(w-1-r))
    c=decomp(U.conj().T@O@U,w); v={}
    for t,ct in zip(Wstr,c):
        if abs(ct)>1e-12: kk=key(canon(t)); v[kk]=v.get(kk,0)+ct
    kk=key(canon(s)); v[kk]=v.get(kk,0)-1; cols.append(v)
K=len(keys); Tm=np.zeros((K,len(Bstr)))
for j,v in enumerate(cols):
    for i,c in v.items(): Tm[i,j]=c
# linear map P -> densities
d=2**w; Re=cp.Variable((d,d),symmetric=True); Im=cp.Variable((d,d)); lam=cp.Variable(); b=cp.Variable(len(Bstr))
rows={}
for t in Wstr: rows.setdefault(key(canon(t)),[]).append(t)
import scipy.sparse as spr
ri=[];ci=[];vr=[];vi=[]
idxd=np.arange(d)
for t in Wstr:
    kk=key(canon(t)); xm=0; ph=np.ones(d,complex)
    for q,a in enumerate(t):
        bitq=(idxd>>(w-1-q))&1
        if a in (1,2): xm|=1<<(w-1-q)
        if a==2: ph*=1j*(1-2*bitq)      # Y|b> = i(-1)^b |1-b> : entry (row=b^1? ) handled below
        if a==3: ph*=(1-2*bitq)
    # P_s |c> = ph(c) |c^xm>  => P_s[c^xm, c] = ph(c); Tr(P_s P)=sum_c ph(c) P[c, c^xm]
    # vec order C: index row*d+col for P[c, c^xm]
    ri+= [kk]*d; ci+= list(idxd*d+(idxd^xm)); vr+=list(ph.real/d); vi+=list(ph.imag/d)
Mre=spr.csr_matrix((vr,(ri,ci)),shape=(K,d*d)); Mim=spr.csr_matrix((vi,(ri,ci)),shape=(K,d*d))
# Tr(Ps P) = sum Ps_ij P_ji ; with P=Re+iIm real part: Tr(Ps_re Re) - Tr(Ps_im Im)
cP=Mre@cp.vec(Re,order='C')-Mim@cp.vec(Im,order='C')
rhs=Tm@b; e=np.zeros(K); e[keys[()]]=1
z=np.zeros(K); z[keys[(3,)]]=1
cons=[cP==lam*e - sgn*z + rhs, Im==-Im.T, cp.bmat([[Re,-Im],[Im,Re]])>>0]
pr=cp.Problem(cp.Minimize(lam),cons); pr.solve(solver='SCS',eps=float(__import__('os').environ.get('EPS','1e-7')),max_iters=200000)
lamh=0.5*np.sqrt((1+abs(np.sin(h)))/(1+3*abs(np.sin(h))))
print(f"h={h} r={r} (window {w}): sup omega({'+' if sgn>0 else '-'}Z0) <= {lam.value:.4f}   [paper-3 lambda(h)={lamh:.4f}]  status {pr.status}",flush=True)
np.savez(f"cert_h{h}_r{r}_s{int(sgn)}.npz",b=b.value,lam=lam.value,P=Re.value+1j*Im.value,Tm=Tm,
         Bstr=np.array(Bstr),keyZ=keys[(3,)],keyI=keys[()],K=K)
import pickle; pickle.dump(keys,open(f"keys_h{h}_r{r}.pkl","wb"))
