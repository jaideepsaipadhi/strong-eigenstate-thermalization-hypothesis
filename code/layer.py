import numpy as np, sys, itertools, time
import scipy.sparse as sp
from scipy.optimize import minimize
h=1.1; w=4; m=9; n=11; Nb=2**m; Nn=2**n
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Zs=np.diag([1.,-1.])
Pl=np.array([I2,X,Y,Zs])
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
K=np.array([[1]]); kick=(I2-1j*X)/np.sqrt(2)
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E)); Ud=U.conj().T
Bc=np.load('B_w3.npy')                       # 7-site core
Bcore=np.kron(np.kron(I2,Bc),I2)             # on 9 sites
def topauli(B):  # coefficients c[p1..p9] = Tr(P B)/2^m
    T=B.reshape([2]*(2*m))
    for k in range(m):
        T=np.tensordot(Pl,T,axes=([1,2],[m-k-1+0*k,(2*m-1)-k]))  # placeholder, replaced below
    return T
# simpler explicit transforms via einsum per qubit
def to_c(B):
    T=B.reshape([2]*m+[2]*m)
    for k in range(m):
        T=np.tensordot(T,Pl,axes=([k,m],[2,1]))   # contract row k with P[b,a] col; moves new axis to end
        T=np.moveaxis(T,-1,0) if False else T
        # after contraction axes k and m removed; new axis appended; rebuild order
        T=np.moveaxis(T,-1,m-1)                    # keep 'done' axes as a block before remaining col axes
    return T
# --- robust approach: use explicit basis restricted to allowed strings (manageable count)
allowed=[]
for e1 in 'YZ':
  for e2 in 'YZ':
    for mid in itertools.product('XYZ',repeat=7):
        allowed.append(e1+''.join(mid)+e2)
# symmetry reduction: reflection + G (Y<->Z, sign (-1)^#X)
def G(s): return ''.join({'Y':'Z','Z':'Y'}.get(ch,ch) for ch in s)
orbits={}; 
for s in allowed:
    sg=(-1)**s.count('X'); key=min(s,s[::-1],G(s),G(s)[::-1])
    orbits.setdefault(key,set()).update([(s,1),(s[::-1],1),(G(s),sg),(G(s)[::-1],sg)])
orbits=list(orbits.values()); print('layer params (symmetry orbits):',len(orbits),flush=True)
def pmat(s):
    O=sp.csr_matrix(np.array([[1.+0j]]))
    for ch in s: O=sp.kron(O,sp.csr_matrix(Pl['IXYZ'.index(ch)].astype(complex)),format='csr')
    return O
# build each orbit operator lazily as sparse-ish: store as dense 512x512 complex (len(orbits)*4MB)
t0=time.time(); OB=[sum(sg*pmat(s) for s,sg in orb) for orb in orbits]
OBs=sp.vstack([o.reshape(1,Nb*Nb) for o in OB]).tocsr(); print('built',time.time()-t0,flush=True)
Z0=np.diag(zd[:,w+1]).astype(complex)
def emb(B): return np.kron(np.kron(I2,B),I2)
def ptr(M): M=M.reshape(2,Nb,2,2,Nb,2); return np.einsum('aibajb->ij',M)
def f(c,beta):
    B=Bcore+(OBs.T@c).reshape(Nb,Nb); Be=emb(B); M=Z0+Ud@Be@U-Be
    ev,V=np.linalg.eigh(M); mx=ev[-1]; wt=np.exp(beta*(ev-mx)); Zp=wt.sum()
    R=(V*wt)@V.conj().T/Zp; Gm=ptr(U@R@Ud)-ptr(R)
    g=np.real(OBs@Gm.T.reshape(-1)); return mx+np.log(Zp)/beta, g
c=np.zeros(len(orbits))
print('frozen core alone: %.4f'%np.linalg.eigvalsh(Z0+Ud@emb(Bcore)@U-emb(Bcore))[-1],flush=True)
for beta,it in ((60,120),(600,120)):
    t0=time.time(); r=minimize(f,c,args=(beta,),jac=True,method='L-BFGS-B',options={'maxiter':it}); c=r.x
    B=Bcore+(OBs.T@c).reshape(Nb,Nb); print('beta %d: lam_max %.4f  (%.0fs)'%(beta,np.linalg.eigvalsh(Z0+Ud@emb(B)@U-emb(B))[-1],time.time()-t0),flush=True)
