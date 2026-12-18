exec(open('brick.py').read().split('gates={}')[0])
SW=np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]],complex)
gates={}
for J in (np.pi/4,0.5):
  for t in range(2):
    s=20*t+int(J*100); gates[f"DU J={J:.2f} #{t}"]=np.kron(ru(s),ru(s+1))@SW@expm(-1j*J*np.kron(Z,Z))@np.kron(ru(s+2),ru(s+3))
for nm,G in gates.items():
    U=layer(G,1)@layer(G,0)
    out=[]
    for p in (1,2,3,4):
        Up=np.linalg.matrix_power(U,p)
        for off in (0,):
            f=lambda x: 1-abs(np.vdot(s:=blk(x[:4]+1j*x[4:],off),Up@s))
            r=min((minimize(f,rng.normal(size=8),method='BFGS') for _ in range(12)),key=lambda r:r.fun)
            out.append(f"{r.fun:.0e}")
    print(nm,out,flush=True)
