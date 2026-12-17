import sys,subprocess,itertools
sys.argv=['x']
exec(open('b0.py').read().split("for f,e in")[0])
I4=[[int(i==j) for j in range(4)] for i in range(4)]
def det(A):
    tot=Z
    for p in itertools.permutations(range(4)):
        acc=ONE
        for i in range(4): acc=mul(acc,A[i][p[i]])
        tot=add(tot,acc)
    return norm(tot)
bad=0;n=0
for D in [8,12,16,24,32]:
  for seed in range(1,21):
    out=subprocess.run(['./layers',str(D),str(seed),'0'],capture_output=True,text=True).stdout
    open('/tmp/lc.txt','w').write(out);M=loadM('/tmp/lc.txt')
    P=M;l=1
    while [[ev1(P[i][j]) for j in range(4)] for i in range(4)]!=I4: P=mm(P,M);l+=1
    A=[[add(P[i][j],ONE) if i==j else P[i][j] for j in range(4)] for i in range(4)]
    d=det(A);n+=1
    if d[0]==0: bad+=1;print("det(M^l-I)=0 at",D,seed)
print(n,"circuits; det(M^l - I) == 0 in",bad)
