exec(open('/tmp/cl/lam2q.py').read().split("random.seed(5)")[0])
q=8;st=ringops(q);n=4*q;rows=[]
for i in range(n):
  w=[0]*4;w[i//q]=1<<(i%q);m2=w
  for _ in range(2*q): m2=st(m2)
  x=[p^r for p,r in zip(w,m2)]
  rows.append(x)
dist=set(tuple(x) for x in rows);print('distinct images',len(dist),[ [bin(c) for c in x] for x in dist][:3])
a=[x for x in rows if any(x)][0]
for i in range(8):
  w=[0]*4;w[i//q]=1<<(i%q)
  print(i,any(rows[i]),frm(a,w))
