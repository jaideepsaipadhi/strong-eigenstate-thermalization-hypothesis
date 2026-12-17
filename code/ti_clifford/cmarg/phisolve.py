import galois,numpy as np
exec(open('/tmp/phi.py').read().split("random.seed(1)")[0])
K=14;n=T.degree
mons=list(range(-K,K+1));idx={e:i for i,e in enumerate(mons)}
NB=len(mons)
def vec_mod(S):  # Laurent set -> F2^n vector mod T (shift-consistent via red)
    p=red(S);c=p.coeffs.tolist()[::-1] if p.degree>=0 else []
    v=np.zeros(n,dtype=np.uint8)
    for i,x in enumerate(c[:n]): v[i]=int(x)
    return v
# rho as n x n matrix on residues: rho is F2-linear on Laurent; need rho mod tau well-defined: compute on residue reps y^0..y^{n-1} shifted by -80? use reps with shift: red uses shift 80; residues represent y^80*h. Work directly with Laurent sets in window.
# unknown Phi: alpha_e in F2^n for f-monomial e, beta_e for g-monomial e. Constraint for each basis x and d: Phi(T_d x) = rho(Phi(x)) -- rho acts on Phi values which are residues: need rho on residue classes. Represent residue class by Laurent rep h; rho(h) defined on Laurent; is rho well-defined mod tau? rho(tau*k) = ? check numerically.
import random
bad=0
for _ in range(50):
    k={random.randint(-6,6) for _ in range(4)}
    if red(rho(lp(tau,k))).degree>=0 and any(red(rho(lp(tau,k))).coeffs): bad+=1
print("rho well-defined mod tau failures:",bad)
def rv(S):
    p=red(S);v=np.zeros(n,dtype=np.uint8)
    if p.degree>=0:
        for i,x in enumerate(p.coeffs.tolist()[::-1]): v[i]=int(x)
    return v
def rep(v): return {i-80 for i in range(n) if v[i]}
Rm=np.zeros((n,n),dtype=np.uint8)
for i in range(n):
    e=np.zeros(n,dtype=np.uint8);e[i]=1
    Rm[:,i]=rv(rho(rep(e)))
# unknowns: alpha (n x NB), beta (n x NB): Phi(f,g)=alpha*fvec+beta*gvec ; constraint Phi(T_d x)=Rm*Phi(x)
nu=2*n*NB
rows=[]
def unk(which,r,c): return (0 if which=='a' else n*NB)+r*NB+c
def lin(f,g):  # returns dict: for each output row r, list of unknown indices summing
    out=[[] for _ in range(n)]
    for e in f:
        if e in idx:
            for r in range(n): out[r].append(unk('a',r,idx[e]))
    for e in g:
        if e in idx:
            for r in range(n): out[r].append(unk('b',r,idx[e]))
    return out
for which in ('f','g'):
    for e in mons:
        x=({e},set()) if which=='f' else (set(),{e})
        for Td in (T0,T1):
            f2,g2=Td(*x)
            assert all(abs(t)<=K for t in f2|g2)
            L=lin(f2,g2); Rx=lin(*x)
            for r in range(n):
                row=np.zeros(nu,dtype=np.uint8)
                for u in L[r]: row[u]^=1
                for s in range(n):
                    if Rm[r,s]:
                        for u in Rx[s]: row[u]^=1
                rows.append(row)
M=np.array(rows)
GFm=galois.GF(2)
Mg=GFm(M)
ns=Mg.null_space()
print("solution space dim",ns.shape[0])
