exec(open('/tmp/cl/lam2q.py').read().split("random.seed(5)")[0])
import itertools
exec(open('/tmp/cl/w10.py').read().split("T0=time.time();tab=Counter()")[0].split("def ring_rank")[1].join(["def ring_rank",""]) if False else "")
for q in (16,32,64):
  st=ringops(q);n=4*q;img=set()
  for i in range(n):
    w=[0]*4;w[i//q]=1<<(i%q);m2=w
    for _ in range(2*q): m2=st(m2)
    x=tuple(a^b for a,b in zip(w,m2))
    img.add(x)
  ti=all(all(c in (0,(1<<q)-1) for c in x) for x in img)
  print(q,'im(1+M^{2q}) distinct vectors:',len(img),'all translation-invariant:',ti,flush=True)
