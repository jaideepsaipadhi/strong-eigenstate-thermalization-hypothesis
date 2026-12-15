exec(open('colk.py').read().split("for trial in range(400)")[0])
def f2rank(rows):
  rows=[int(''.join(map(str,r)),2) for r in rows]; r=0; piv=[]
  basis=[]
  for x in rows:
    for b in basis: x=min(x,x^b)
    if x: basis.append(x); r+=1
  return r
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  if trial not in (5,13): continue
  d=7; q=2**d-1; s=getseq(M,v,q,1<<(2*d)+5); Pn=len(s); c=lambda n: s[n%Pn]
  for t in (2,3,4,5):
    rows=[]
    for w in range(4**t):
      base=0
      for i in range(t):
        b=(w>>(2*i))&3; base|=((b&1)<<i)|((b>>1)<<(i+d))
      rest=[]
      for u in range(4**(d-t)):
        n=base
        for i in range(d-t):
          b=(u>>(2*i))&3; n|=((b&1)<<(t+i))|((b>>1)<<(t+i+d))
        rest.append(c(n))
      rows.append(rest)
    # affine: include constant by rank of augmented differences
    print(trial,'t',t,'matrix',len(rows),'x',len(rows[0]),'F2 rank',f2rank(rows),flush=True)
