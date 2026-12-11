exec(open('/tmp/cl/fix.py').read().split("for name,lay in")[0])
import collections
for name,lay in [('VaVb',lv),('4-layer',ln)]:
  for L in (32,64):
    M=symplectic_matrix(lay,L);I=np.eye(2*L,dtype=np.uint8)
    P=M.copy();T=1
    while not (P==I).all(): P=(P.astype(np.int64)@M%2).astype(np.uint8);T+=1
    cod={}
    Pt=np.eye(2*L,dtype=np.uint8)
    for t in range(1,T):
      Pt=(Pt.astype(np.int64)@M%2).astype(np.uint8);cod[t]=gf2_rank(Pt^I)
    small=sorted((c,t) for t,c in cod.items())[:8]
    tail=sum(2.0**(-c/2) for c in cod.values())
    big=sum(2.0**(-c/2) for t,c in cod.items() if c>2*np.log2(T)+6)
    print(f'{name} L={L}, T={T}: smallest codims (codim,t): {small};  sum_t 2^(-codim/2) = {tail:.3f}; from t with codim > 2log2T+6: {big:.2e}',flush=True)
