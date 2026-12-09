import numpy as np,itertools,time
from scipy.optimize import minimize
from scipy.linalg import expm
exec(open('blk2.py').read().split('def run')[0])
Aops=ops([2,3]);Gops=ops([1,2,3])
def sh(G):
    Gt=G.reshape([2]*(2*n));Gt=np.moveaxis(Gt,list(range(2*n)),[(k+1)%n for k in range(n)]+[n+(k+1)%n for k in range(n)]);return Gt.reshape(2**n,2**n)
Gg=[G-sh(G) for G in Gops]
SZ=sum(site(Z,j) for j in range(1,5));spanS=8.0
def gens(h):
    u=U(h);return [A-u.conj().T@A@u for A in Aops]+Gg
assert np.allclose(U(1.1).conj().T@site(Y,2)@U(1.1),-site(Z,2))
def lam(x,G,base):
    M=base+sum(a*g for a,g in zip(x,G));return np.linalg.eigvalsh((M+M.conj().T)/2)[-1]
def opt(h,base,x0):
    G=gens(h)
    def fs(x,b):
        M=base+sum(a*g for a,g in zip(x,G));M=(M+M.conj().T)/2
        w,V=np.linalg.eigh(M);e=np.exp(b*(w-w[-1]));p=e/e.sum()
        return w[-1]+np.log(e.sum())/b,np.array([np.real(np.sum(p*np.einsum('ij,jk,ki->i',V.conj().T,g,V))) for g in G])
    x=x0
    for b in [5,20,80,300]:x=minimize(lambda v:fs(v,b),x,jac=True,method='L-BFGS-B',options={'maxiter':300}).x
    return x
def L_of(x):  # ||d/dh M|| <= spanS * ||sum x_A A||
    B=sum(a*A for a,A in zip(x[:len(Aops)],Aops));return spanS*np.linalg.norm(B,2)
lo,hi=float(__import__('sys').argv[1]),float(__import__('sys').argv[2])
anchors=np.arange(lo,hi+1e-9,0.1);res={}
t=time.time()
for sg in (1,-1):
    base=sg*site(Z,2);xs=[];x0=np.zeros(len(Aops)+len(Gg))
    for a in anchors:x0=opt(a,base,x0);xs.append((x0.copy(),L_of(x0)))
    hgrid=np.arange(lo,hi,0.002);worst=0;ok=True
    for h in hgrid:
        G=gens(h);best=min(lam(x,G,base)+L*0.002 for x,L in xs)
        worst=max(worst,best);ok&=best<0.5-1e-9
    res[sg]=(worst,ok)
print(lo,hi,res,round(time.time()-t))
