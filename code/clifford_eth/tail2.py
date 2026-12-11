exec(open("/tmp/cl/cosetlib.py").read())
for name,lay in [('VaVb',lv),('4-layer',ln)]:
  for L in (12,20,24,28,40,48,56):
    t0=time.time();M=symplectic_matrix(lay,L);I=np.eye(2*L,dtype=np.uint8)
    P=M.copy();T=1
    while not (P==I).all():
      P=(P.astype(np.int64)@M%2).astype(np.uint8);T+=1
      if T>9000: break
    Pt=np.eye(2*L,dtype=np.uint8);tail=0.0;cmin=None
    for t in range(1,T):
      if time.time()-t0>14: tail=None;break
      Pt=(Pt.astype(np.int64)@M%2).astype(np.uint8);c=gf2_rank(Pt^I)
      if c>12:
        tail+=2.0**(-c/2);cmin=c if cmin is None else min(cmin,c)
    print(f'{name} L={L} T={T}: sum over t with codim>12 of 2^(-codim/2) = {tail if tail is None else f"{tail:.2e}"} (min such codim {cmin})  [{time.time()-t0:.0f}s]',flush=True)
