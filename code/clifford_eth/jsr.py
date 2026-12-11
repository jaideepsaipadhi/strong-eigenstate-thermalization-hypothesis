import numpy as np,sys
exec(open('/tmp/th/cert.py').read().split("print('Q =")[0])
r=1.6956207695598621
for nm,v in [('Z0Z1',(0,1,0,1)),('X0',(1,0,0,0)),('Z0',(0,1,0,0))]:
  trans,out=automaton(numerator(v));part=minimize(trans,out)
  # minimal automaton
  ids=sorted(set(part.values()));Qn=len(ids)
  T={part[q]:(part[trans[q][0]],part[trans[q][1]]) for q in trans}
  def Bm(t):
    M=np.zeros((Qn,Qn),complex)
    for q in range(Qn):
      for b in (0,1): M[q,T[q][b]]+=np.exp(2j*np.pi*b*t)
    return M
  u=np.ones(Qn);assert all(np.allclose(Bm(t)@u,(1+np.exp(2j*np.pi*t))*u) for t in np.random.rand(5))
  # quotient by u: coordinates w[1:]-w[0]
  Lf=np.zeros((Qn,Qn-1));Lf[1:,:]=np.eye(Qn-1)          # lift
  Pr=np.hstack([-np.ones((Qn-1,1)),np.eye(Qn-1)])          # projection
  Bq=lambda t:Pr@Bm(t)@Lf
  B0=Bq(0).real;w,V=np.linalg.eig(B0)
  print(nm,'quotient eig B(0):',np.round(sorted(abs(w))[::-1],3))
  # similarity: diagonalize if well-conditioned else identity
  S=V if np.linalg.cond(V)<1e6 else np.eye(Qn-1);Si=np.linalg.inv(S)
  for m in (6,8,10,12):
    G=1<<(m+8);ts=np.arange(G)/G
    Bs=np.array([Si@Bq(t)@S for t in ts])          # B̄ at grid points
    sup=0;bmax=max(np.linalg.norm(b,2) for b in Bs)
    for g in range(G):
      Pm=np.eye(Qn-1,dtype=complex)
      for i in range(m): Pm=Pm@Bs[(g*(1<<i))%G]
      sup=max(sup,np.linalg.norm(Pm,2))
    # Lipschitz margin: |dB/dθ| <= 2π*||Si E S|| ; E = derivative pattern
    dB=np.linalg.norm(Si@(Pr@(Bm(0.25)-Bm(0))@Lf)@S,2)*2*np.pi  # crude: ||B(t)-B(t')||<=|e^{}-e^{}|*||Si Pr E1 Lf S||
    Lip=dB*bmax**(m-1)*(2**m)
    bound=(sup+Lip/(2*G))**(1/m)
    print(f'  m={m}: grid sup^(1/m)={sup**(1/m):.4f}  rigorous rho<={bound:.4f}  (r*={r:.4f}, need <2)',flush=True)
