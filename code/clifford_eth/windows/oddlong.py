import random
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
random.seed(1); found=0
for trial in range(300):
  M=rnd(); v=[1<<O,0]; q=31
  Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
  w=vq[:]; seq=[0]
  for n in range(1,40000):
    w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
    if tuple(w)==tuple(vq): break
    seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
  Pn=len(seq)
  if Pn>200:
    s=[s for s in (1,2,3,4,6) if all(seq[(s*k)%Pn]==0 for k in range(Pn//s+1))]
    print(trial,"P",Pn,'chain steps',s,'density',round(sum(seq)/Pn,3),flush=True); found+=1
  if found>=6: break
