exec(open('/tmp/cl/refl.py').read().split("print('VaVb:'")[0])
import collections
def ratio_rel(Dc):
  # gamma_e(t) = [y^e] D~ as set of t-exponents
  g=collections.defaultdict(set)
  for j,c in enumerate(Dc):
    for e in c: g[e]^={j}
  out=[]
  for e in range(1,4):
    a,b=g.get(-e,set()),g.get(e,set())
    if a and b:
      for s in range(-6,7):
        if {x+s for x in b}==a: out.append((e,s))
  return out
DT=Dt_of
stat=collections.Counter();ex=[]
for t in range(60):
  Mo=Mmat(stim.Tableau.random(2),stim.Tableau.random(2));M2=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  Dc=DT(M2);rr=ratio_rel(Dc);z,rel=binoms(M2)
  for e,s in rr:
    # predicted: h_{-e} = t^s h_e  (a=-e,c=e,b=s) if s>=0 ; or h_e = t^{-s} h_{-e}
    pred=(-e,e,s) if s>=0 else (e,-e,-s)
    hit=pred in rel or (e in z and -e in z)
    stat[('ratio at e=%d'%e,hit)]+=1
    if not hit and len(ex)<3: ex.append((e,s,[show(c) for c in Dc],rel[:6]))
  if not rr: stat['no matching ratio']+=1;stat[('no ratio, has binomial', bool(rel) or bool([k for k in z if k]))]+=1
print(dict(stat))
for e in ex: print('  counterexample:',e)
