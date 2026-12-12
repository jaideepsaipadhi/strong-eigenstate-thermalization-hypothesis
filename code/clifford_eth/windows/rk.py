exec(open('/tmp/cl/rscan.py').read().split('for k in (4,5,6,7)')[0])
def coeffs(v,w,p,R=600):
  out=[]
  for j in range(-p*(R//p),R+1,p):
    sv=[(x<<j) if j>=0 else (x>>-j) for x in v]
    if form(sv,w): out.append(j)
  return out
OFF=1200
for word,s0 in (('XXZXIX',1),('XIYYZY',1)):
  v=vec(s0,word);w=v
  for n in range(0,161):
    if n%4==0 and n%16==0: print(word,'n=',n,'residue-0 exps of B_n:',coeffs(v,w,4))
    w=step(w)
