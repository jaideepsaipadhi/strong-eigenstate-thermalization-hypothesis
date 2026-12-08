import sys, itertools
sys.argv=[sys.argv[0],sys.argv[1]]+[]
exec(open('pert.py').read().split('worst=0')[0])
N=L//3
res=[]
for s in list(itertools.product('IXYZ',repeat=2))[1:]+list(itertools.product('IXYZ',repeat=3)):
    if s[0]=='I' or s[-1]=='I': continue
    B=(0,{i:c for i,c in enumerate(s) if c!='I'}); S=0; ps=[]
    for n in range(N):
        S+=f(B)*{0:1,2:-1}[B[0]]; ps.append(S); B=tau(B)
    if any(abs(x)>1e-9 for x in ps): res.append((max(abs(x) for x in ps),''.join(s),[round(x,2) for x in ps[::max(1,N//12)]]))
res.sort(reverse=True)
for r in res[:6]: print(r)
print('n strings with nonzero partial sums:',len(res))
