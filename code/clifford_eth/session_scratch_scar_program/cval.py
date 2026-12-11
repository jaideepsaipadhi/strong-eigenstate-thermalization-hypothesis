import numpy as np, glob, sys
D=int(sys.argv[1]); LL=12
exec(open('/tmp/q/l5.py').read().split("def test")[0].replace("L=12","L=%d"%LL).replace("h=float(sys.argv[1])","h=1.1"),globals())
mvec=np.array([1,-1])/np.sqrt(2); Fd=np.diag([e(h),e(-h)])
Dg=np.diag(np.exp(-1j*np.pi/4*np.array([1,-1,-1,1]))); pair=Dg.conj().T@np.kron(mvec,Fd@mvec)
P=pair
for _ in range(L//2-1): P=np.kron(P,pair)
psiD=P/np.linalg.norm(P)
def Tsh(v): return np.moveaxis(v.reshape([2]*L),0,L-1).reshape(-1)
p4=mps_dimer(K4)
fams=[psiD,Uf(psiD),Tsh(psiD),Tsh(Uf(psiD)),p4,Uf(p4),Tsh(p4),Tsh(Uf(p4))]
Qm,_=np.linalg.qr(np.array(fams[:4]).T); Q8,_=np.linalg.qr(np.array(fams).T)
for f in sorted(glob.glob('/tmp/q/cens_%d_*.npy'%D)):
  x=np.load(f); n=D*D; c=x[:4*n]+1j*x[4*n:]; N=c.reshape(2,2,D,D)
  psi=np.zeros(2**L,complex)
  for i in range(2**L):
    M=np.eye(D,dtype=complex)
    for d in range(L//2): M=M@N[bits[2*d][i],bits[2*d+1][i]]
    psi[i]=np.trace(M)
  psi/=np.linalg.norm(psi)
  print(f.split('/')[-1],'1-ov %.1e'%(1-abs(np.vdot(psi,Uf(Uf(psi))))),' dimer-multiplet wt %.6f'%np.linalg.norm(Qm.conj().T@psi)**2,' dimer+Psi4 span wt %.6f'%np.linalg.norm(Q8.conj().T@psi)**2)
