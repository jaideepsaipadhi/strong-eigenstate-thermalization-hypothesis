exec(open('aut.py').read().split('found=0')[0])
T=[[3,3],[3,0],[1,2],[1,2]];out=[0,1,0,1]
for a in (8,10):
  c=seqf(T,out,a,'AND');P=len(c)
  best=[]
  for st in range(0,P,max(1,P//64)):
    S=[st]
    for t in range(P):
      if t!=st and all(c[(t-s)%P]==0 for s in S): S.append(t)
    if len(S)>len(best): best=S
  B=sorted(best); print(a,len(B)/P, [bin(x)[2:].zfill(a) for x in B[:12]],flush=True)
