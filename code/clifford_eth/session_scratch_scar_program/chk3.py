import numpy as np,sys
sys.argv=['x','1.1','3','n','0']; exec(open('red2.py').read().split('rng=')[0])
X=np.array([[0,1],[1,0]],complex); G=(np.eye(2)-1j*X)/np.sqrt(2)@np.diag([np.exp(-1j*h),np.exp(1j*h)])
rng=np.random.default_rng(7); best=None
for r in range(4):
  res=minimize(cost,rng.normal(size=8*D*D+1),method='L-BFGS-B',options={'maxiter':500})
  if best is None or res.fun<best.fun: best=res
Pp,Pm,k=unpack(best.x); A=[(Pp+Pm)/2,(Pp-Pm)/2j]; print('cost',best.fun,'inj',inj(Pp,Pm))
for L in (5,7,9):
  psi=np.zeros(2**L,complex)
  for i in range(2**L):
    M=np.eye(D,dtype=complex)
    for j in range(L): M=M@A[(i>>(L-1-j))&1]
    psi[i]=np.trace(M)
  psi/=np.linalg.norm(psi); idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  w=(np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))*psi).reshape([2]*L)
  for j in range(L): w=np.moveaxis(np.tensordot(G,w,axes=([1],[j])),0,j)
  print(L,abs(np.vdot(psi,w.reshape(-1))))
