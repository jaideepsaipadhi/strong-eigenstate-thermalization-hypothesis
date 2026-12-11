exec(open('/tmp/th/cert.py').read().split("print('Q =")[0])
trans,out=automaton(numerator((1,0,1,1)))
def go(q,bits):
  for b in bits: q=trans[q][b]
  return q
# n_k = 3*4^k - 3, LSB-first bits: [1,0] + [1,1]*(k-1) + [0,1]
q=go(0,[1,0]);seen={};k=1;outs=[]
while q not in seen:
  seen[q]=k;outs.append(out[go(q,[0,1])]);q=go(q,[1,1]);k+=1
print('states under pumping "11": preperiod/period from k =',seen[q],'cycle length',k-seen[q])
print('outputs a(3*4^k-3) for k over preperiod+one period:',outs,'=> all 1:',all(outs))
print('check direct small k:',[ (lambda n: out[go(0,[ (n>>i)&1 for i in range(n.bit_length())])])(3*4**k-3) for k in range(1,8)])
