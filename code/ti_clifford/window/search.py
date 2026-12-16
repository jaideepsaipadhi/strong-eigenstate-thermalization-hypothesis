import sys;sys.argv=["x"]
exec(open("jordan.py").read().split('print("seed 7")')[0])
import time
t0=time.time();found=[]
random.seed(101)
for trial in range(400):
  D=random.choice((12,16,20,24))
  Mx=circuit(D);cp=charpoly(Mx);R=set()
  for c in cp: R^=set(c)
  if not R: continue
  lo=min(R);fp=sp.Poly(sum(Y**(e-lo) for e in R),Y,modulus=2)
  for h,mult in sp.factor_list(fp.as_expr(),modulus=2)[1]:
    hp=sp.Poly(h,Y,modulus=2);d=hp.degree()
    co_=[int(c)%2 for c in hp.all_coeffs()]
    if d>=3 and mult>=2 and co_==co_[::-1]:
      f=int(''.join(map(str,co_)),2);yi=pinv(2,f)
      def ev(S):
        r=0
        for e in S:
          t=1
          for _ in range(abs(e)): t=pmulm(t,2 if e>0 else yi,f)
          r^=t
        return r
      A=[[ev(Mx[i][j])^(1 if i==j else 0) for j in range(4)] for i in range(4)]
      if rank(A,f)==3: found.append((trial,D,d,mult,[i for i,c in enumerate(co_) if c]))
  if time.time()-t0>100: break
print("trials",trial+1,"candidates",found)
