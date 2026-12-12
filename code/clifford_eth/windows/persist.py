src=open('/tmp/cl/ringclq.py').read().split('for word,s0 in')[0].replace('  # greedy clique','  return T,D\n  # greedy clique')
exec(src)
for w,s0 in [('XYZY',0),('YZIY',0),('YIXY',1),('XXIXY',0),('XXYYY',0),('ZZYIX',0),('XXZXIX',1),('XIYYZY',1)]:
  out=[]
  for q in (64,128,256,512,1024):
    T,D=run(w,s0,q);m=min([p for p in (4,8,16,32,64,128,256) if T%p==0 and sum(D[0::p])<=2] or [None])
    out.append((q,m))
  print(w,s0,'(cells, min p with |D∩pZ|<=2):',out,flush=True)
