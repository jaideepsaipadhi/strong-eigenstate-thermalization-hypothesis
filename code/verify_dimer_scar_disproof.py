"""Checks every numbered statement of notes/dimer_scar_disproof.tex on small even rings."""
import numpy as np
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);P1={'X':X,'Y':Y,'Z':Z}
def check(L,h):
    D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L))&1;zs=1-2*bits
    diag=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));ux=expm(-1j*np.pi/4*X)
    def op1(v,g,j):
        M=v.reshape([2]*L);return np.moveaxis(np.tensordot(g,np.moveaxis(M,L-1-j,0),axes=(1,0)),0,L-1-j).reshape(-1)
    def U(v):
        v=diag*v
        for j in range(L):v=op1(v,ux,j)
        return v
    rot=((idx<<1)|(idx>>(L-1)))&(D-1)
    def S(v):
        w=np.empty_like(v);w[rot]=v;return w
    ex=lambda v,a,pa,b,pb:np.vdot(v,op1(op1(v,P1[pb],b),P1[pa],a)).real
    minus=np.array([1,-1])/np.sqrt(2);A=expm(1j*np.pi/4*np.kron(Z,Z))@np.kron(expm(1j*h*Z)@minus,minus)
    psi=np.array([1.+0j])
    for m in range(L//2):psi=np.kron(A,psi)
    Upsi=U(psi);c=np.vdot(psi,U(Upsi));assert abs(abs(c)-1)<1e-12 and np.linalg.norm(U(Upsi)-c*psi)<1e-12          # Thm
    assert abs(ex(psi,0,'X',1,'X')-np.cos(2*h))<1e-12 and abs(ex(psi,0,'X',1,'Y')+np.sin(2*h))<1e-12                   # Lemma exp
    assert all(abs(np.vdot(psi,op1(psi,P1[p],j)))<1e-12 for p in 'XYZ' for j in (0,1))
    assert all(abs(ex(psi,1,p,2,q))<1e-12 for p in 'XYZ' for q in 'XYZ')
    assert abs(ex(Upsi,1,'X',2,'X')-np.cos(2*h))<1e-12 and abs(ex(Upsi,1,'X',2,'Y'))<1e-12 and abs(ex(Upsi,0,'X',1,'X'))<1e-12
    lam=np.sqrt(c);tot={'XX':0,'XY':0};best={'XX':0,'XY':0};nrm=0
    for sg in (1,-1):
        pm=(psi+sg*Upsi/lam)/2
        assert np.linalg.norm(U(pm)-sg*lam*pm)<1e-12
        for eps in (1,-1):
            v=(pm+eps*S(pm))/2;n2=np.vdot(v,v).real;nrm+=n2
            if n2<1e-14:continue
            assert np.linalg.norm(S(v)-eps*v)<1e-12 and np.linalg.norm(U(v)-sg*lam*v)<1e-12
            for key,q in (('XX','X'),('XY','Y')):
                a=sum(ex(v,j,'X',(j+1)%L,q) for j in range(L))/L;tot[key]+=a;best[key]=max(best[key],abs(a)/n2)
    assert abs(nrm-1)<1e-12 and abs(tot['XX']-np.cos(2*h)/2)<1e-12 and abs(tot['XY']+np.sin(2*h)/4)<1e-12             # Cor eig
    assert best['XX']>=abs(np.cos(2*h))/2-1e-12 and best['XY']>=abs(np.sin(2*h))/4-1e-12
    return best
for L,h in [(4,1.1),(6,0.37),(8,1.1),(8,np.pi/4),(10,2.0),(10,0.0),(12,0.9)]:
    b=check(L,h);print('L=%2d h=%.4f  all checks pass;  max joint-eigenvector |<X0X1>|=%.4f (>= %.4f), |<X0Y1>|=%.4f (>= %.4f)'%(L,h,b['XX'],abs(np.cos(2*h))/2,b['XY'],abs(np.sin(2*h))/4))
print('ALL CHECKS PASSED')
