import numpy as np
L=10;D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
X=np.array([[0,1],[1,0]],complex);I=np.eye(2)
def H(J1,J2,hx,hz):
    Hm=np.diag((J1*(zs*np.roll(zs,-1,1)).sum(1)+J2*(zs*np.roll(zs,-2,1)).sum(1)+hz*zs.sum(1)).astype(complex))
    for j in range(L):
        O=np.array([[1.]],complex)
        for k in range(L):O=np.kron(O,X if k==j else I)
        Hm+=hx*O
    return Hm
s=np.array([0,1,-1,0])/np.sqrt(2);psi=np.array([1.+0j])
for m in range(L//2):psi=np.kron(psi,s)
for J1,J2 in ((1,0.5),(1,0.4)):
    Hm=H(J1,J2,0.9,0.5);w=Hm@psi;E=np.vdot(psi,w).real;ev=np.linalg.eigvalsh(Hm)
    print('J1=%.1f J2=%.1f hx=0.9 hz=0.5, L=%d: residual ||H psi - E psi|| = %.1e, E=%.3f, spectrum [%.1f, %.1f], level index %d of %d'%(J1,J2,L,np.linalg.norm(w-E*psi),E,ev[0],ev[-1],np.searchsorted(ev,E),D))
