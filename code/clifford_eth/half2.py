exec(open("/tmp/cl/fix.py").read().split("for name,lay in")[0])
def ring_tab(lay,L):
  T=stim.Tableau(L)
  for t,off in lay:
    for j in range(off,L,2): T.append(t,[j,(j+1)%L])
  return T
for name,lay in [('VaVb',lv),('4-layer',ln)]:
  for L in (16,32,64):
    Tab=ring_tab(lay,L);M=symplectic_matrix(lay,L);I=np.eye(2*L,dtype=np.uint8)
    P=M.copy();T=1
    while not (P==I).all(): P=(P.astype(np.int64)@M%2).astype(np.uint8);T+=1
    Th=Tab**(T//2);Mh=mpow(M,T//2);D=Mh^I
    a=D[:,[c for c in range(2*L) if D[:,c].any()][0]]
    pa=stim.PauliString(L)
    for j in range(L): pa[j]='_XZY'[a[j]+2*a[L+j]]
    # solve for Q: for every single-site Pauli P (X_j,Z_j) commuting with pa, U^{T/2} P U^{-T/2} = s P ; s=-1 iff Q anticommutes with P.
    # Unknown Q (2L bits); constraints linear: <Q,P> = [s==-1] for commuting P. Solve over F2.
    rows=[];rhs=[]
    for j in range(L):
      for k,ch in enumerate('XZ'):
        Pj=stim.PauliString(L);Pj[j]=ch
        if not Pj.commutes(pa): continue
        img=Th(Pj)
        assert img==Pj or img==-Pj
        v=np.zeros(2*L,dtype=np.uint8)
        # <Q,P_j>: Q=(qx|qz); X_j anticommutes iff qz_j=1 ; Z_j iff qx_j=1
        if ch=='X': v[L+j]=1
        else: v[j]=1
        rows.append(v);rhs.append(1 if img==-Pj else 0)
    A=np.array(rows);b=np.array(rhs,dtype=np.uint8)
    # gaussian elimination solve
    Aug=np.concatenate([A,b[:,None]],1)%2;r=0;piv=[]
    for c in range(2*L):
      nz=np.nonzero(Aug[r:,c])[0]
      if len(nz)==0: continue
      p=r+nz[0];Aug[[r,p]]=Aug[[p,r]];oth=np.nonzero(Aug[:,c])[0];oth=oth[oth!=r];Aug[oth]^=Aug[r];piv.append(c);r+=1
      if r==len(Aug): break
    q=np.zeros(2*L,dtype=np.uint8)
    for i,c in enumerate(piv): q[c]=Aug[i,-1]
    Q=stim.PauliString(L)
    for j in range(L): Q[j]='_XZY'[q[j]+2*q[L+j]]
    QP=Q*pa
    print(f'{name} L={L}: U^(T/2) = phase * Q (a + b P_a);  weight(P_a)={pa.weight}, weight(Q)={Q.weight}, weight(Q P_a)={QP.weight}  (Q fixed up to P_a)',flush=True)
