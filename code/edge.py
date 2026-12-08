# Edge channel E_W(x) = Phi_W(beta(x)) on A_[0,W): spectral radius on traceless ops
import numpy as np, sys
exec(open('loc.py').read().split("M=4\nUm=U(M)")[0])
def Phi(A,M,W):  # normalized partial trace over sites W..M-1
    d=2**W; e=2**(M-W); return np.trace(A.reshape(d,e,d,e),axis1=1,axis2=3)/e
for h_ in [0.0, 0.3, 0.7, np.pi/4, 1.1]:
    h=h_; row=[]
    for W in [1,2,3,4]:
        M=W+2; Um=U(M); d=2**W
        basis=[]
        for k in range(d*d):
            E=np.zeros((d,d),complex); E.flat[k]=1; basis.append(E)
        cols=[Phi(beta(np.kron(B,np.eye(4)),M,Um),M,W).ravel() for B in basis]
        Em=np.array(cols).T
        ev=np.linalg.eigvals(Em); ev=sorted(np.abs(ev),reverse=True)
        row.append(f'W={W}: top |ev| {ev[0]:.3f},{ev[1]:.3f}')
    print(f'h={h_:.3f}',' | '.join(row))
