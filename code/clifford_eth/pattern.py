exec(open("/tmp/cl/cosetlib.py").read())
import collections
for name,lay in [('VaVb',lv),('4-layer',ln)]:
  for L in (12,16,20,24,28,32,40,48):
    t0=time.time();Tab=ring_tab(lay,L);M=symplectic_matrix(lay,L);I=np.eye(2*L,dtype=np.uint8)
    P=M.copy();T=1
    while not (P==I).all(): P=(P.astype(np.int64)@M%2).astype(np.uint8);T+=1
    cod={};Pt=np.eye(2*L,dtype=np.uint8)
    for t in range(1,T):
      Pt=(Pt.astype(np.int64)@M%2).astype(np.uint8);cod[t]=gf2_rank(Pt^I)
    srt=sorted(cod.items(),key=lambda x:x[1])
    small=[(c,t) for t,c in srt if c<=L//2+2][:6]
    second=min((c for t,c in cod.items() if c>2),default=None)
    tail=sum(2.0**(-c/2) for t,c in cod.items() if c>2)
    # coset weights for each t with codim 2
    info=[]
    for t,c in cod.items():
      if c!=2: continue
      Th=Tab**t;S=mpow(M,t);Fix=nullspace(S^I)
      J=np.zeros((2*L,2*L),dtype=np.uint8);J[:L,L:]=np.eye(L,dtype=np.uint8);J[L:,:L]=np.eye(L,dtype=np.uint8)
      rows=[];rhs=[]
      for f in Fix:
        p=vec2ps(f,L);img=Th(p);rows.append((J@f)%2);rhs.append(0 if img==p else 1)
      q=solve(np.array(rows),np.array(rhs,dtype=np.uint8))
      imb=[]
      for col in range(2*L):
        v=(S^I)[:,col]
        if not v.any(): continue
        cand=imb+[v]
        if len(nullspace(np.array(cand).T))==0: imb=cand
        if len(imb)==2: break
      wts=sorted(vec2ps(cc,L).weight for cc in [q,q^imb[0],q^imb[1],q^imb[0]^imb[1]])
      info.append((t,wts))
    print(f'{name} L={L} T={T}: codim-2 times & coset weights {info}; next-smallest codim {second}; tail sum {tail:.1e}  [{time.time()-t0:.0f}s]',flush=True)
