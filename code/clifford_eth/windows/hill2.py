import sys
circ=sys.argv[1]
sys.argv=['x',circ,'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
Mg=M
src=open('/tmp/cl/val.py').read().split("P={'I'")[0].replace("M=pickle.load(open('/tmp/cl/M.pkl','rb'))","M=Mg")
exec(src)
def mm(A,B): return [[ __import__('functools').reduce(lambda a,b:a^b,[cm(A[r][k],B[k][c]) for k in range(4)],0) for c in range(4)] for r in range(4)]
N2=mm(N,N);N4=mm(N2,N2)
print(circ,'N^4 mod u == 0:',all((x&1)==0 for row in N4 for x in row))
def f(st):
  s=ext(st,4);return tuple(len(x)%2 for x in s)
for s0,w in ((0,'X'),(0,'Z'),(1,'X'),(1,'Z')):
  x=Bs(vec(s0,w));seen=[]
  while x not in seen: seen.append(x);x=D(x,0)
  i=seen.index(x);print(' site',s0,w,'cycle len',len(seen)-i,'any nonzero:',any(f(st)[2] for st in seen[i:]),'pre',[f(st)[2] for st in seen[:i]])
