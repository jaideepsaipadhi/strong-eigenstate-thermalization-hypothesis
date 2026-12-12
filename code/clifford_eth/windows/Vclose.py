import sys
circ=sys.argv[1]
exec(open('/tmp/cl/ctspace3.py').read().split("for W in (10,14,18):")[0])
def is_sym(s,K=12):
  S=ext([set(x) for x in s],K);Bk=back([set(x) for x in s],4)
  if S[0]!={-x for x in S[0]}: return False
  return all(Bk[4-k]=={-x for x in S[k]} for k in range(1,5))
def ct0(s,K=200):
  S=ext([set(x) for x in s],K);return all(0 not in S[k] for k in range(K))
B=basis(14,120)
print(circ,'dim',len(B))
for b in B:
  for d in (0,1):
    t=D(b,d);print('  D%d: sym'%d,is_sym(t),'CT0',ct0(t),'maxexp',max([abs(e) for x in t for e in x] or [0]))
