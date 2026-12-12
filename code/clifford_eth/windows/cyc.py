exec(open('/tmp/cl/krylov.py').read().split('for p in ()')[0].split('for p in (')[0])
for q in (4,8,16,32,64,128,256):
  print(q,'cells: orbit rank',ring_rank('IXXZXIX',q),'dim',4*q,flush=True)
