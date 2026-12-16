import time
src=open('local.py').read().split("random.seed(23);c23")[0]
exec(src)
t0=time.time();stats={}
random.seed(202);hits=[]
for trial in range(2000):
  D=random.choice((12,16,20,24,28));Mx=circuit(D);cp=charpoly(Mx);R=set()
  for c in cp: R^=set(c)
  if not R: continue
  lo=min(R);fp=sp.Poly(sum(Y**(e-lo) for e in R),Y,modulus=2)
  for h,mult in sp.factor_list(fp.as_expr(),modulus=2)[1]:
    hp=sp.Poly(h,Y,modulus=2);d=hp.degree();co_=[int(c)%2 for c in hp.all_coeffs()]
    if d<4 or co_!=co_[::-1] or d>12: continue
    fe=[d-i for i,c in enumerate(co_) if c]
    try: _,ds,nt=analyse_f(Mx,fe)
    except Exception as e: continue
    key=(d,min(mult,2));s=stats.setdefault(key,[0,0]);s[0]+=1;s[1]+=(nt>0)
    if nt>0: hits.append((trial,D,d,mult,nt))
  if time.time()-t0>420: break
print("trials",trial+1)
print("(deg, mult>=2?) -> [count, with local ring functional]:",dict(sorted(stats.items())))
print("hits:",hits)
