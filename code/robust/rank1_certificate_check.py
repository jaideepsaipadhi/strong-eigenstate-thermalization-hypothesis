import numpy as np
I=np.eye(2);X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1])
k=np.kron
for h in [0.3,0.7,1.1,2.0,-0.5]:
    s=abs(np.sin(h));u=np.sqrt((1+3*s)/(2*(1+s)));a=(1+u)/2;c=(1-u)/2;b=np.sqrt(2*a*c)
    eta=-1 if np.sin(h)*np.cos(h)>=0 else 1
    D=(Y-Z)/np.sqrt(2);E=(Y+Z)/np.sqrt(2)
    w,V=np.linalg.eigh(D);p=V[:,1];m=V[:,0]   # D eigvecs +,-
    # fix basis so E acts as sigma_x: phase m so <p|E|m> real positive
    ph=p.conj()@E@m; m=m*np.conj(ph)/abs(ph)
    pp=k(p,p);pm=k(p,m);mp=k(m,p);mm=k(m,m)
    phi=a*pp+1j*eta*b*(pm+mp)/np.sqrt(2)+c*mm;phi/=np.linalg.norm(phi)
    lam=1/(2*np.sqrt(2)*u)
    Mop=lam*(np.eye(4)-4*np.outer(phi,phi.conj()))
    tgt=0.25*(k(Z,I)+k(I,Z)-k(Y,I)-k(I,Y))
    sh,ch=np.sin(h),np.cos(h)
    nulls=[k(X,I),k(I,X),k(Z,Z),k(Y,Y),sh*(k(Z,Y)+k(Y,Z))-ch*(k(Z,X)+k(X,Z)),(k(X,Y)+k(Y,X))+(k(Z,X)+k(X,Z))]
    A=np.array([n.flatten() for n in nulls]).T;r=(Mop-tgt).flatten()
    co,res,*_=np.linalg.lstsq(A,r,rcond=None)
    print(h,lam,np.linalg.norm(A@co-r))
