import random,numpy as np
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
exec(open('tmth.py').read().split('t=lambda')[0])
random.seed(1); done=0
for trial in range(300):
  M=rnd(); v=[1<<O,0]
  res=[]
  ok=True
  for q in (15,31,63,127):
    Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
    w=vq[:]; seq=[0]
    for n in range(1,4000):
      w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
      if tuple(w)==tuple(vq): break
      seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
    else: ok=False;break
    if not any(seq): ok=False;break
    Pn=len(seq); res.append((q,Pn,round(theta(seq)/Pn,3) if Pn<=1600 else None))
  if ok and len(res)==4:
    print(trial,res,flush=True); done+=1
  if done>=6: break
