import random
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
exec(open('tmth.py').read().split('t=lambda')[0])
random.seed(7)
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  if trial not in (5,13): continue
  q=31
  Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
  w=vq[:]; seq=[0]
  for n in range(1,20000):
    w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
    if tuple(w)==tuple(vq): break
    seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
  Pn=len(seq)
  out={'whole':round(theta(seq)/Pn,4)}
  for d in (3,11,31,33,93):
    if Pn%d: continue
    sub=[seq[(d*k)%Pn] for k in range(Pn//d)]
    out[d]=round(theta(sub)/(Pn//d),4) if any(sub) else 'all-commute'
  print(trial,Pn,out,flush=True)
