import sys
sys.argv=['x','1.1','13']; exec(open('dw.py').read().split('# sanity')[0])
pv=pair/np.linalg.norm(pair)
def pairfid(psi,a,b):
  v=np.moveaxis(psi.reshape([2]*L),[a,b],[0,1]).reshape(4,-1)
  rho=v@v.conj().T; return np.vdot(pv,rho@pv).real
for f in ([1,0],[1,1j]):
  f=np.array(f,complex)/np.linalg.norm(f)
  B=defect_basis(0); psi=f[0]*B[0]+f[1]*B[1]
  for t in range(0,9,2):
    w=psi.copy()
    for _ in range(t): w=U(w)
    fids=[pairfid(w,(1+2*m)%L,(2+2*m)%L) for m in range((L-1)//2)]
    print(f,'U^%d'%t,np.round(fids,3))
