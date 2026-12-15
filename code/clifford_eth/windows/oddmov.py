import random
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
exec(open('tmth.py').read().split('t=lambda')[0])
random.seed(7); found=0
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  q=31
  Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
  w=vq[:]; seq=[0]
  for n in range(1,20000):
    w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
    if tuple(w)==tuple(vq): break
    seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
  Pn=len(seq)
  if Pn<=4*q or not any(seq): continue
  # line-window chain: steps s with c(s k)=0 for s k < q/4
  win=[s for s in (2,3,4,6) if all(seq[s*k]==0 for k in range(1,(q//4)//s+1))]
  if not win: continue
  dens={s:round(sum(seq[(s*k)%Pn] for k in range(Pn//s))/(Pn//s),3) for s in win}
  th=round(theta(seq)/Pn,3) if Pn<=1600 else None
  print(trial,'m',m,'P',Pn,'window-chain',win,'ring anticomm density on sZ',dens,'theta/P',th,flush=True); found+=1
  if found>=6: break
print('done')
