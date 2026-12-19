exec(open('xy.py').read().split('for b,h in')[0])
Am=bondavg(X,X)-bondavg(Yp,Yp)
for b,h in [(0.3,1.4),(1.1,0.37),(1.1,1.0),(-0.6,0.9),(0.6,1.3),(2.0,0.5)]:
    T=np.tan(np.pi/4-b);B=np.tan(h)*(1-T)
    x=(1j*B+np.sqrt(complex(4*T-B**2)))/2; y=-T/x
    psi=dimer(Dm.conj().T@np.kron(st(y),st(x)),L); u=U(L,np.pi/4,b,h); phi=u@psi
    print(b,h,round((np.vdot(psi,Am@psi)+np.vdot(phi,Am@phi)).real/2,6),round(np.cos(2*h)/2,6))
h=np.pi/2
for b in (0.3,1.1,-0.6):
    u=U(L,np.pi/4,b,h)
    for (r1,r2) in ((0,1e9),(1e9,0)):
        psi=dimer(Dm.conj().T@np.kron(st(r2),st(r1)),L); print("h=pi/2",b,r1,round(abs(np.vdot(psi,u@u@psi)),8),round((np.vdot(psi,Am@psi)+np.vdot(u@psi,Am@u@psi)).real/2,6))
