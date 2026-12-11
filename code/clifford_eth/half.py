exec(open('/tmp/cl/fix.py').read().split("for name,lay in")[0])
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
    Th=Tab**(T//2)
    # find Paulis moved: compute (M^{T/2}-I) image vectors -> the transvection direction a
    Mh=mpow(M,T//2);D=(Mh^I)
    cols=[c for c in range(2*L) if D[:,c].any()]
    a=D[:,cols[0]]
    pa=stim.PauliString(L)
    for j in range(L):
      x,z=a[j],a[L+j];pa[j]='_XZY'[x+2*z]
    # global Pauli part: U^T itself
    Tfull=Tab**T
    # U^T acts trivially symplectically -> it's a Pauli up to phase; find which Pauli: its action signs
    signs=[]
    PL=stim.PauliString(L)
    for j in range(L):
      sx=Tfull.x_output(j).sign; sz=Tfull.z_output(j).sign
      # U^T X_j U^-T = sx X_j -> PL anticommutes with X_j iff sx=-1 -> PL has Z (or Y) at j
      zbit= sx.real<0; xbit= sz.real<0
      PL[j]='_XZY'[int(xbit)+2*int(zbit)]
    print(f'{name} L={L}: T={T}; transvection direction weight {pa.weight} (of {L}); U^T = Pauli of weight {PL.weight}',flush=True)
