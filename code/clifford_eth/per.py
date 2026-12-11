import sys;sys.path.insert(0,'/tmp/th')
exec(open('/tmp/th/fix.py').read().split("for name,sp in [('X0',")[0])
N=60000
for name,sp in [('X0Y1',{0:'X',1:'Y'}),('Z0Z1',{0:'Z',1:'Z'})]:
  a=seqg(mk(sp),N)
  zero_classes=[(m,r) for m in range(2,65) for r in range(1,m) if not a[r::m][1 if r==0 else 0:].any()]
  # minimal ones only
  mins=[(m,r) for (m,r) in zero_classes if not any(m%m2==0 and r%m2==r2 for (m2,r2) in zero_classes if m2<m)]
  print(name,'lag classes d≡r (mod m) with a(d)=0 for all d<60000 (minimal):',mins)
  print('  all-commuting multiples p (a(pk)=0 ∀k):',[p for p in range(1,200) if not a[p::p].any()])
