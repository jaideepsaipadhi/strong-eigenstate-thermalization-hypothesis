exec(open('s5base.py').read().split('TM=0')[0])
def sh(m): return (1<<(O+m))
random.seed(2); found=0
for trial in range(500):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))],[(1<<O)|(1<<(O+2)),1<<(O+1)]][trial%3]
  seq=[];w=v[:]
  for n in range(1,37):
    w=[mul(M[0][0],w[0])^mul(M[0][1],w[1]),mul(M[1][0],w[0])^mul(M[1][1],w[1])]
    seq.append(ct(v,w))
  if not any(seq) or all(seq): continue
  if any(all(seq[s*k-1]==0 for k in range(1,36//s+1)) for s in range(1,13)): continue
  N=160
  for n in range(37,N+1):
    w=[mul(M[0][0],w[0])^mul(M[0][1],w[1]),mul(M[1][0],w[0])^mul(M[1][1],w[1])]
    seq.append(ct(v,w))
  c=lambda n:seq[abs(n)-1] if n else 0
  chain=[s for s in range(1,41) if all(c(s*k)==0 for k in range(1,N//s+1))]
  tail=max([n for n in range(1,N+1) if c(n)]+[0])
  # greedy clique among 0..N
  best=[]
  for st in range(0,40):
    cl=[st]
    for x in range(st+1,N+1):
      if all(c(x-y) for y in cl): cl.append(x)
    if len(cl)>len(best): best=cl
  print(trial,'m',m,'chain',chain[:3],'last nonzero n',tail,'clique',len(best),best[:8])
  found+=1
  if found>=8: break
