# max of sublattice single-site observables over all (U^2,T^2)-invariant states on a ring
import numpy as np,sys,time
from scipy.linalg import expm,schur
h=float(sys.argv[1]);L=int(sys.argv[2]);D=2**L;t0=time.time()
Pm={'X':np.array([[0,1],[1,0]],complex),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1.,-1]).astype(complex)}
ux=expm(-1j*np.pi/4*Pm['X']);idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
d=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)))
def ap(M,op,j):return np.moveaxis(np.tensordot(op,np.moveaxis(M,j,0),axes=(1,0)),0,j)
def U(V):      # V: D x m
    M=(d[:,None]*V).reshape([2]*L+[-1])
    for j in range(L):M=ap(M,ux,j)
    return M.reshape(D,-1)
def obs(V,terms):   # terms: list of (coef,[(site,pauli),...])
    out=np.zeros_like(V)
    for cf,ops in terms:
        M=V.reshape([2]*L+[-1])
        for j,p in ops:M=ap(M,Pm[p],j)
        out+=cf*M.reshape(D,-1)
    return out
ev=range(0,L,2);od=range(1,L,2);n2=L//2
O={'Z_even':[(1/n2,[(j,'Z')]) for j in ev],'Y_even':[(1/n2,[(j,'Y')]) for j in ev],'X_even':[(1/n2,[(j,'X')]) for j in ev],
   'Zev+Yod':[(.5/n2,[(j,'Z')]) for j in ev]+[(.5/n2,[(j,'Y')]) for j in od],'Zev-Yod':[(.5/n2,[(j,'Z')]) for j in ev]+[(-.5/n2,[(j,'Y')]) for j in od],
   'XX_oddbonds':[(1/n2,[(j,'X'),((j+1)%L,'X')]) for j in od],'Z_odd':[(1/n2,[(j,'Z')]) for j in od],'Zev+Zod':[(.5/n2,[(j,'Z')]) for j in range(L)],'XX_evenbonds(scar check)':[(1/n2,[(j,'X'),(j+1,'X')]) for j in ev]}
# T^2 momentum blocks
def T2(i):return ((i<<2)&(D-1))|(i>>(L-2))
seen=np.zeros(D,bool);orbs=[]
for i in range(D):
    if not seen[i]:
        o=[i];seen[i]=True;j=T2(i)
        while j!=i:o.append(j);seen[j]=True;j=T2(j)
        orbs.append(o)
best={k:0. for k in O};ngrp=0;maxdeg=0
for q in range(n2):
    cols=[]
    for o in orbs:
        if (q*len(o))%n2==0:
            v=np.zeros(D,complex);v[o]=np.exp(-2j*np.pi*q*np.arange(len(o))/n2)/np.sqrt(len(o));cols.append(v)
    V=np.array(cols).T;Ub=V.conj().T@U(V)
    Tm,Zm=schur(Ub,output='complex');mu=np.diag(Tm);W=V@Zm
    m2=mu**2*np.exp(0.3711j);key=np.round(np.angle(m2)/1e-7).astype(np.int64);order=np.argsort(key);ks=key[order]
    cuts=np.flatnonzero(np.abs(np.diff(ks))>2)+1;groups=np.split(order,cuts)
    # merge wrap-around irrelevant; evaluate
    OW={k:obs(W,t) for k,t in O.items()}
    for g in groups:
        ngrp+=1;maxdeg=max(maxdeg,len(g))
        for k in O:
            A=W[:,g].conj().T@OW[k][:,g];best[k]=max(best[k],np.abs(np.linalg.eigvalsh((A+A.conj().T)/2)).max())
print('h=%.2f L=%d  (U^2,T^2)-joint eigenspaces: %d, max degeneracy %d  (%.0fs)'%(h,L,ngrp,maxdeg,time.time()-t0))
for k,v in best.items():print('   max |<%s>| over invariant states = %.4f'%(k,v))
