# Part 2: given a step-0 block list (spectral cycle), fix u_L,u_R in block form and search for Q.
import numpy as np, sys, scipy.optimize as so
from scipy.linalg import expm, block_diag
from collections import Counter
h=0.7; L=8
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
def kr(o):
    M=np.array([[1]],complex)
    for x in o: M=np.kron(M,x)
    return M
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>(L-1-np.arange(L)))&1;sg=1-2*bits
Dg=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L)))
U=kr([expm(-1j*np.pi/4*X)@expm(-1j*h*Z)]*L)*Dg[None,:]; U2=U@U
ev=lambda v: (-1)**v[0]*np.exp(2j*h*v[1])
def us(blocks):
    R=[];Lm=[]
    for o in blocks:
        if o[0]=='A':
            a=o[1][0][1]; b=o[2][0][1]; sr=(-1)**o[1][0][0]; sl=(-1)**o[2][0][0]
            R.append(sr*np.diag([np.exp(2j*h*a),np.exp(-2j*h*a)])); Lm.append(sl*expm(2j*h*b*X))
        else:
            R.append(np.array([[ev(o[1])]])); Lm.append(np.array([[ev(o[2])]]))
    rt=block_diag(*R); lt=block_diag(*Lm); c=np.exp(-2j*h)
    return c*lt, c*rt   # u_L, u_R
def mps(uL,uR,Q):
    D=Q.shape[0]
    Ks=np.array([0.5*(1j)**(a^b)*np.linalg.matrix_power(uL,a)@Q@np.linalg.matrix_power(uR,b) for a in (0,1) for b in (0,1)])
    A=Ks.copy()
    for m in range(1,L//2): A=np.einsum('pij,qjk->pqik',A,Ks).reshape(-1,D,D)
    return np.einsum('pii->p',A), Ks
def unit(p,D):
    A=(p[:D*D]+1j*p[D*D:]).reshape(D,D); return expm(1j*(A+A.conj().T)/2)
def run(blocks,starts=8,seed=0):
    uL,uR=us(blocks); D=uL.shape[0]; rng=np.random.default_rng(seed); best=None
    def loss(p):
        psi,_=mps(uL,uR,unit(p,D)); nr=np.vdot(psi,psi).real
        return 1.0 if nr<1e-10 else 1-abs(np.vdot(psi,U2@psi))/nr
    out=[]
    for s in range(starts):
        r=so.minimize(loss,rng.normal(size=2*D*D)*1.5,method='L-BFGS-B',options={'maxiter':500})
        _,Ks=mps(uL,uR,unit(r.x,D)); E=sum(np.kron(k,k.conj()) for k in Ks); e=np.sort(abs(np.linalg.eigvals(E)))[::-1]
        out.append((r.fun,np.round(e[:3],3)))
    return out
if __name__=='__main__':
    known=(('A',((0,2),(0,-2)),((0,1),(0,-1))),('B2',(0,0),(0,1)),('B2',(0,0),(0,3)))
    for f,e in run(known,6): print("known D4 cycle: loss %.2e transfer top %s"%(f,e))
