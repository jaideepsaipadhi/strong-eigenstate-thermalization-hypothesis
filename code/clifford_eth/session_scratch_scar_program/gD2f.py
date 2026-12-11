import numpy as np
x=np.load('hit2.npy'); LL=12
exec(open('l5.py').read().split("def test")[0].replace("L=12","L=%d"%LL).replace("h=float(sys.argv[1])","h=1.1"),globals())
c=x[:16]+1j*x[16:]; Kt={k:c[i*4:(i+1)*4].reshape(2,2) for i,k in enumerate([(0,0),(0,1),(1,0),(1,1)])}
psi=np.zeros(2**L,complex)
for i in range(2**L):
  M=np.eye(2,dtype=complex)
  for d in range(L//2): M=M@Kt[(bits[2*d][i],bits[2*d+1][i])]
  psi[i]=np.trace(M)
psi/=np.linalg.norm(psi)
def rank(v,region):
  v=np.moveaxis(v.reshape([2]*L),region,list(range(len(region)))).reshape(2**len(region),-1)
  s=np.linalg.svd(v,compute_uv=False); return int(np.sum(s>1e-6*s[0]))
for name,v in (('psi',psi),('U psi',Uf(psi))):
  print(name,' rank(region even-cuts [0..5])',rank(v,list(range(0,6))),' rank(region odd-cuts [1..6])',rank(v,list(range(1,7))))
# also dimer scar and Psi4 for reference
print('Psi4 ranks', rank(mps_dimer(K4),list(range(0,6))), rank(mps_dimer(K4),list(range(1,7))))
mvec=np.array([1,-1])/np.sqrt(2); Fd=np.diag([e(h),e(-h)])
Dg=np.diag(np.exp(-1j*np.pi/4*np.array([1,-1,-1,1])))
pair=Dg.conj().T@np.kron(mvec,Fd@mvec)
P=pair
for _ in range(L//2-1): P=np.kron(P,pair)
psiD=P/np.linalg.norm(P)
def Tsh(v): return np.moveaxis(v.reshape([2]*L),0,L-1).reshape(-1)
span=np.array([psiD,Uf(psiD),Tsh(psiD),Tsh(Uf(psiD))]).T
Qm,_=np.linalg.qr(span)
print('weight of hit in dimer-scar multiplet span:',np.linalg.norm(Qm.conj().T@psi)**2)
