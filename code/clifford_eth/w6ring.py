exec(open('/tmp/cl/zij.py').read().split("for q in (8,16,32,64):")[0])
for w,s0 in [('XIYYZY',1),('YXIYYZ',1),('XXZXIX',1)]:
  word='I'*s0+w
  res=[]
  for q in (16,32,64,128):
    r1=ring_value_word(ln,2,q,word,4,0,double=False);r2=ring_value_word(ln,2,q,word,4,8)
    res.append((2*q,r1,r2))
  print(w,'@',s0,' (ring sites, single, doubled):',res,flush=True)
