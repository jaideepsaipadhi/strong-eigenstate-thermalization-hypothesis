import numpy as np, sys
from scipy.optimize import minimize
w=int(sys.argv[1]); h=float(sys.argv[2]); n=2*w+3; Nn=2**n; m=2*w+1; Nb=2**m
X=np.array([[0,1],[1,0]]); Zs=np.diag([1.,-1.]); I2=np.eye(2)
def site(op,j):
    out=np.array([[1.]]); 
    for k in range(n): out=np.kron(out, op if k==j else I2)
    return out
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
kick=(I2-1j*X)/np.sqrt(2); K=np.array([[1]])
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E))
sgn=float(sys.argv[3]); Z0=sgn*np.diag(zd[:,w+1]).astype(complex)
def emb(B): return np.kron(np.kron(I2,B),I2)   # B on middle 2w+1 sites
def ptr(M): # partial trace over first and last site -> Nb x Nb
    M=M.reshape(2,Nb,2,2,Nb,2); return np.einsum('aibajb->ij',M)
def unpack(p):
    A=p[:Nb*Nb].reshape(Nb,Nb); Bm=p[Nb*Nb:].reshape(Nb,Nb); H=A+A.T+1j*(Bm-Bm.T); return H/2
perm=np.array([int(format(st,'0%db'%n)[::-1],2) for st in range(Nn)])
Rm=np.zeros((Nn,Nn)); Rm[perm,np.arange(Nn)]=1
ev_,Vr=np.linalg.eigh(Rm); Qp=Vr[:,ev_>0]; Qm=Vr[:,ev_<0]
def symB(B):  # enforce reflection symmetry of B on middle sites
    pm=np.array([int(format(st,'0%db'%m)[::-1],2) for st in range(Nb)]); return (B+B[np.ix_(pm,pm)])/2
def f(p,beta):
    B=emb(symB(unpack(p))); M=Z0+U.conj().T@B@U-B
    e1,V1=np.linalg.eigh(Qp.T@M@Qp); e2,V2=np.linalg.eigh(Qm.T@M@Qm)
    ev=np.r_[e1,e2]; V=np.c_[Qp@V1,Qm@V2]; o=np.argsort(ev); ev=ev[o]; V=V[:,o]; mx=ev[-1]; wts=np.exp(beta*(ev-mx)); Zp=wts.sum()
    val=mx+np.log(Zp)/beta; R=(V*wts)@V.conj().T/Zp
    G=ptr(U@R@U.conj().T)-ptr(R)          # d val / dB (B Hermitian)
    gA=(G+G.T).real; gB=(1j*(G-G.T)).real   # chain rule for unpack (approx; both parts)
    gA=np.real(G+G.T)/2; gB=np.real(1j*(G.T-G))/2
    return val, np.concatenate([gA.ravel(),gB.ravel()])
p=np.zeros(2*Nb*Nb)

import os
if os.path.exists('Bp_w%d_b60.npy'%w):
    Bi=np.load('Bp_w%d_b60.npy'%w); p=np.concatenate([Bi.real.ravel(),Bi.imag.ravel()])
for beta in ([600,3000] if os.path.exists('Bp_w%d_b60.npy'%w) else [60,600,3000]):
    r=minimize(f,p,args=(beta,),jac=True,method='L-BFGS-B',options={'maxiter':int(sys.argv[4]) if len(sys.argv)>4 else 700})
    p=r.x
    B=emb(unpack(p)); M=Z0+U.conj().T@B@U-B; ev=np.linalg.eigvalsh(M)
    print(' beta',beta,ev[-1],flush=True); np.save('Bp_w%d_b%d.npy'%(w,beta),symB(unpack(p)))
print('w=%d sign=%+d  bound on sign*<Z>: %.4f'%(w,sgn,ev[-1]),flush=True)
np.save('Bp_w%d.npy'%w,symB(unpack(p))); raise SystemExit
Bf=unpack(p); m_=2*w+1
P={'I':np.eye(2),'X':np.array([[0,1],[1,0]]),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1.,-1.])}
import itertools
co=[]
for lab in itertools.product('IXYZ',repeat=m_):
    O=np.array([[1.]])
    for l in lab: O=np.kron(O,P[l])
    c=np.real(np.trace(O@Bf))/Nb
    if abs(c)>1e-3: co.append((abs(c),c,''.join(lab)))
co.sort(reverse=True); tot=sum(x[0]**2 for x in co)
print('nonzero Pauli terms:',len(co),' top:'); 
for a,c,l in co[:25]: print('  %s %+.4f'%(l,c))
np.save('B_w%d.npy'%w,Bf)
raise SystemExit
