import numpy as np, sys
from scipy.optimize import minimize
w=int(sys.argv[1]); h=float(sys.argv[2]); n=2*w+3; Nn=2**n; c=w+1
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Zs=np.diag([1.,-1.])
Pm={'I':I2,'X':X,'Y':Y,'Z':Zs}
def op(s,off):
    lab=['I']*n
    for i,ch in enumerate(s): lab[off+i]=ch
    O=np.array([[1.]])
    for l in lab: O=np.kron(O,Pm[l])
    return O
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
K=np.array([[1]]); kick=(I2-1j*X)/np.sqrt(2)
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E)); Ud=U.conj().T
import itertools
seeds=[op(p,c) for p in 'XYZ']+[op(''.join(s),c-1) for s in itertools.product('IXYZ',repeat=3) if s[0]!='I' and s[2]!='I']  # 3-site with both ends non-I
basis=[]
for s in seeds:
    O=s.copy(); r=1 if s is seeds[0] or any(s is q for q in seeds[:3]) else 3
    for t in range(0, w if r==1 else w-1+0):
        if (r+2*t)>2*w+1: break
        basis.append(O); O=Ud@O@U
D=[Ud@b@U-b for b in basis]; Z0=op('Z',c)
print('w=%d support %d, ansatz dim %d'%(w,n,len(D)),flush=True)
Dm=np.array(D)
def f(x,beta):
    M=Z0+np.tensordot(x,Dm,1); ev,V=np.linalg.eigh(M); mx=ev[-1]; wt=np.exp(beta*(ev-mx)); Zp=wt.sum()
    R=(V*wt)@V.conj().T/Zp; g=np.real(np.einsum('kij,ji->k',Dm,R)); return mx+np.log(Zp)/beta, g
x=np.zeros(len(D))
for beta in (20,200,2000):
    x=minimize(f,x,args=(beta,),jac=True,method='L-BFGS-B',options={'maxiter':800}).x
print('w=%d support %d: recursive-ansatz bound %.4f'%(w,n,np.linalg.eigvalsh(Z0+np.tensordot(x,Dm,1))[-1]),flush=True)
