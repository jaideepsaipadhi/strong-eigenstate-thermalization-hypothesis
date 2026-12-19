# Checks the two-site certificate M of Theorem rank1 (paper 3): M <= lambda(h) I, and
# M - (Z0+Z1-Y0-Y1)/4 lies in span{X0,X1,Z0Z1,Y0Y1, two coboundary combinations}.
import numpy as np
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);I=np.eye(2)
k=np.kron
for h in (0.3,1.0,-0.7,2.0):
    s=abs(np.sin(h)); u=np.sqrt((1+3*s)/(2*(1+s))); a=(1+u)/2;c=(1-u)/2;b=np.sqrt(2*a*c); lam=1/(2*np.sqrt(2)*u)
    eta=-1 if np.sin(h)*np.cos(h)>=0 else 1
    Dm=(Y-Z)/np.sqrt(2); Em=(Y+Z)/np.sqrt(2)
    w,V=np.linalg.eigh(Dm); vp=V[:,1]; vm=V[:,0]
    vm=vm*np.vdot(vm,Em@vp).conj()/abs(np.vdot(vm,Em@vp))
    sgn=1 if abs(np.vdot(vm,X@vp)-1j)<1e-9 else -1
    phi=a*k(vp,vp)+sgn*1j*eta*b*(k(vp,vm)+k(vm,vp))/np.sqrt(2)+c*k(vm,vm)
    M=lam*(np.eye(4)-4*np.outer(phi,phi.conj()))
    tgt=0.25*(k(Z,I)+k(I,Z)-k(Y,I)-k(I,Y))
    B=[k(X,I),k(I,X),k(Z,Z),k(Y,Y),np.sin(h)*(k(Z,Y)+k(Y,Z))-np.cos(h)*(k(Z,X)+k(X,Z)),(k(X,Y)+k(Y,X))+(k(Z,X)+k(X,Z))]
    A=np.array([x.ravel() for x in B]).T; r=(M-tgt).ravel(); co=np.linalg.lstsq(A,r,rcond=None)[0]
    print(f"h={h}: span residual {np.linalg.norm(A@co-r):.1e}, max eig {np.linalg.eigvalsh(M).max():.12f}, lambda {lam:.12f}")
