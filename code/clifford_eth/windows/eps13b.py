exec(open('/tmp/cl/zij.py').read().split("for q in (8,16,32,64):")[0])
R=[('XIYYZY',1),('YXIYYZ',1),('XIYXYZZ',0),('XZZXZIX',0),('YIZZYXZ',0),('ZYIYYIZ',0),('XZXYIZY',1),('YIYXZZX',1),('YYIZIZY',1),('YZYIXZZ',1),('ZIIZIXX',1),('ZIYYYYX',1),('ZIZYXIX',1)]
import time;T0=time.time()
for q in (256,512):
  L=2*q;Ui=build(L,2,ln);res=[]
  U2=None
  for w,s0 in R:
    O=stim.PauliString(L)
    for i,c in enumerate('I'*s0+w):
      if c!='I': O[i]=c
    cc=O
    for _ in range(2*q): cc=Ui(cc)
    res.append('+' if cc==O else ('-' if cc==-O else '?'))
  print(q,'cells: sign of U^{2q} O U^{-2q} vs O:',''.join(res),f'{time.time()-T0:.0f}s',flush=True)
