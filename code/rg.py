# Decompose fine chain = Psi(coarse) (x) env, at pi/4. Find env generators, env dynamics tau_c^2|env, and how Z_j, K_j=tau_c(Z_j) split.
import itertools
exec(open('ct.py').read().split("random.seed(0)")[0])
def show(v,lo=-4,hi=6):
    m={(0,0):'.',(1,0):'X',(0,1):'Z',(1,1):'Y'}
    return ''.join(m[(int(v[0][i+OFF]),int(v[1][i+OFF]))] for i in range(lo,hi))
X0=(lp([0]),lp([])); Z0=(lp([]),lp([0]))
gens=[sh(Psi(X0),2*k) for k in range(-6,7)]+[sh(Psi(Z0),2*k) for k in range(-6,7)]
print('Psi(X0)=',show(Psi(X0)),' Psi(Z0)=',show(Psi(Z0)))
# search env generators supported on sites [-1..2]
cands=[]
for xs in itertools.product([0,1],repeat=4):
  for zs in itertools.product([0,1],repeat=4):
    v=(lp([i-1 for i in range(4) if xs[i]]),lp([i-1 for i in range(4) if zs[i]]))
    if not v[0].any() and not v[1].any(): continue
    if all(comm(v,g)==0 for g in gens): cands.append(v)
cands.sort(key=lambda v:(v[0].sum()+v[1].sum()))
for v in cands[:8]: print('env cand',show(v))
def add(*vs):
    x=sum(v[0] for v in vs)%2; z=sum(v[1] for v in vs)%2; return (x,z)
def eq(a,b): return np.array_equal(a[0],b[0]) and np.array_equal(a[1],b[1])
P_=lambda c,i:{'X':(lp([i]),lp([])),'Z':(lp([]),lp([i])),'Y':(lp([i]),lp([i]))}[c]
cX=lambda j: sh(Psi(X0),2*j); cZ=lambda j: sh(Psi(Z0),2*j)
eY=lambda j: P_('Y',2*j+1); eK=lambda j: add(P_('Z',2*j),P_('X',2*j+1),P_('Z',2*j+2))
eS=lambda j: add(eK(j),eY(j))
# check algebra: coarse/env commute; env pair anticommutes
ok=all(comm(a,b)==0 for j in range(-2,3) for k in range(-2,3) for a in (cX(j),cZ(j)) for b in (eY(k),eK(k)))
print('coarse-env commute:',ok,' env pair anticomm:',comm(eY(0),eK(0)))
print('Z_odd = cZ_j cZ_j+1 * envS_j :',eq(P_('Z',1),add(cZ(0),cZ(1),eS(0))))
K0=add(P_('Z',-1),P_('X',0),P_('Z',1))
# find expression of K_0 (even) in coarse(site0 + nbrs) x env(sites -1,0): brute force over small products
import itertools
cb={'cX0':cX(0),'cZ0':cZ(0),'cZ-1':cZ(-1),'cZ1':cZ(1),'cX-1':cX(-1),'cX1':cX(1)}
eb={'eY-1':eY(-1),'eK-1':eK(-1),'eY0':eY(0),'eK0':eK(0),'eY-2':eY(-2),'eK-2':eK(-2),'eY1':eY(1),'eK1':eK(1)}
for rc in range(0,6):
  for cs in itertools.combinations(cb,rc):
    for re_ in range(0,5):
      for es in itertools.combinations(eb,re_):
        if eq(K0,add(*([cb[c] for c in cs]+[eb[e] for e in es]+[(lp([]),lp([]))]))): print('K_even =',cs,es)
eb2={f'eY{k}':eY(k) for k in range(-3,4)}; eb2.update({f'eK{k}':eK(k) for k in range(-3,4)})
def express(target,basis,maxr=5):
    for r in range(1,maxr+1):
        for cs in itertools.combinations(basis,r):
            if eq(target,add(*[basis[c] for c in cs])): return cs
for name,v in (('eY0',eY(0)),('eK0',eK(0))):
    print('tau_c^2(',name,') =',express(M(M(v)),eb2))
