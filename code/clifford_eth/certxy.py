exec(open('/tmp/th/cert.py').read().split("print('Q =")[0])
trans,out=automaton(numerator((1,0,1,1)))   # X0Y1 = x0 * (x1 z1)
part=minimize(trans,out);print('X0Y1 certified automaton: raw',len(trans),'minimal',len(set(part.values())))
def go(q,bits):
  for b in bits: q=trans[q][b]
  return q
q00=go(0,[0,0]);print('state after reading 00 equivalent to start (a(4n)=a(n)):',part[q00]==part[0])
q01=go(0,[0,1]);reach={q01};st=[q01]
while st:
  q=st.pop()
  for b in (0,1):
    r=trans[q][b]
    if r not in reach: reach.add(r);st.append(r)
print('all states reachable after reading 01 output 0 (a(4m+2)=0):',all(out[q]==0 for q in reach))
import sys;sys.path.insert(0,'/tmp/th');from fast import seq,B
a=seq((B,0,B,B),1<<13)
def ev(n):
  q=0
  while n: q=trans[q][n&1];n>>=1
  return out[q]
print('matches exact orbit sequence n<2^13:',all(ev(n)==a[n] for n in range(1<<13)))
