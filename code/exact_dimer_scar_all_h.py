import numpy as np,sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex);I2=np.eye(2)
def run(L,h):
    D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L))&1;zs=1-2*bits
    diag=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));ux=expm(-1j*np.pi/4*X)
    def U(v):
        M=(diag*v).reshape([2]*L)
        for j in range(L):M=np.moveaxis(np.tensordot(ux,np.moveaxis(M,L-1-j,0),axes=(1,0)),0,L-1-j)
        return M.reshape(-1)
    minus=np.array([1,-1])/np.sqrt(2);v=expm(1j*h*Z)@minus
    A=expm(1j*np.pi/4*np.kron(Z,Z))@np.kron(v,minus)   # kron(site 2m+1, site 2m): bit order little-endian -> site 2m = low bit
    psi=np.array([1.+0j])
    for m in range(L//2):psi=np.kron(A,psi)
    p2=U(U(psi));ov=np.vdot(psi,p2)
    xx=lambda a,b:np.vdot(psi,psi[idx^(1<<a)^(1<<b)]).real
    return abs(ov),np.linalg.norm(p2-ov*psi),abs(np.vdot(psi,U(psi))),xx(0,1),xx(1,2),np.cos(2*h)
for L,h in [(8,1.1),(8,0.37),(10,1.1),(12,0.9),(6,2.0)]:
    r=run(L,h);print('L=%d h=%.2f  |<Psi|U^2|Psi>|=%.12f  ||U^2 Psi - c Psi||=%.1e  |<Psi|U|Psi>|=%.3f  <X0X1>=%.6f <X1X2>=%.1e  cos2h=%.6f'%((L,h)+r))
