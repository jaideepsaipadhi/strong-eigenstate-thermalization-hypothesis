import sys
sys.argv=['x','0,4,6','6']   # a = A(y^2), A = 1+y^2+y^3
exec(open('/tmp/obs3.py').read().split("agree=dis=0")[0])
print("tau",sorted(tau),"T",T,"irred",T.is_irreducible())
def red(S): 
    return ap(S)%T if S else ap({0})*0
cnt={'F2':0,'F4':0,'other':0};f4list=[]
for bits in range(1,1<<(2*W)):
    v1={k for k in range(W) if bits>>(2*k)&1};w2={k for k in range(W) if bits>>(2*k+1)&1}
    r=R(v1,w2)
    if not r: cnt['F2']+=1;continue
    p=ap(r)%T
    # ap shifts by 60: p = y^60 r mod T. Need r itself: multiply by y^{-60}
    yi=pow(galois.Poly([1,0],field=GF),2**T.degree-2,T)
    q=(p*pow(yi,60,T))%T
    if q.degree<=0: cnt['F2']+=1;continue
    if pow(q,4,T)==q: cnt['F4']+=1;f4list.append((v1,w2))
    else: cnt['other']+=1
print(cnt)
th=sum(1 for v1,w2 in f4list if thermal(*cc(v1,w2)))
print("strings with Phi in F4\\F2:",len(f4list),"certified thermal:",th)
