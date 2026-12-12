src=open('/tmp/cl/ringclq.py').read().split('for word,s0 in')[0].replace('  # greedy clique','  return T,D\n  # greedy clique')
exec(src)
L=[('XIIIZIZ', 0), ('XIYXYZZ', 0), ('XXIZXIZ', 0), ('XXZXYYZ', 0), ('XXZYZZY', 0), ('XZZXZIX', 0), ('YIZZYXZ', 0), ('YZIYYXX', 0), ('ZIIYZYX', 0), ('ZIZXIZZ', 0), ('ZYIYYIZ', 0), ('ZZYIXZZ', 0), ('XIIXIIZ', 1), ('XIZZZYX', 1), ('XXYYXIY', 1), ('XYZIYXY', 1), ('XZXYIZY', 1), ('YIIYIXY', 1), ('YIYXZZX', 1), ('YIZZXIY', 1), ('YYIXXYX', 1), ('YYIZIZY', 1), ('YYXXYIX', 1), ('YYXYIZZ', 1), ('YZYIXZZ', 1), ('ZIIZIXX', 1), ('ZIYYYYX', 1), ('ZIZYXIX', 1), ('ZYXYZXX', 1), ('ZYYIIZZ', 1)]
for w,s0 in L:
  out=[]
  for q in (64,256,1024):
    T,D=run(w,s0,q);E=[d for d in range(0,T,4) if D[d]]
    out.append((T//q,[e*4//T if e*4%T==0 else 'x%d'%e for e in E][:6]))
  print(w,s0,out,flush=True)
