import pickle,numpy as np,sys
sys.path.insert(0,'/tmp/th')
exec(open('/tmp/th/cert.py').read().split("print('Q =")[0])
beta=np.log2(1.6956207695598621)
for nm,v in [('Z0Z1',(0,1,0,1)),('X0',(1,0,0,0)),('Z0',(0,1,0,0))]:
  trans,out=automaton(numerator(v));K=21;Nmax=1<<K
  # vectorized evaluation: state of n from state of n>>1 ... LSB-first so use n -> (state after reading bits) via dp on high part: a(n)=out[f(0,n)]
  # compute S[n] = state reached from 0 reading bits of n LSB-first: S[n] = g(n) where reading LSB first: S[2m+b] = read m from state trans[0][b]  -> need per-start-state table
  Qn=len(trans);T=np.array([trans[q] for q in range(Qn)]);O=np.array(out)
  # R[q][n] = output after starting at q and reading n: R[q][2m+b]=R[T[q,b]][m]; R[q][0]=out[q]
  R=O[:,None].copy()
  for k in range(K):
    newR=np.empty((Qn,2*R.shape[1]),dtype=R.dtype)
    newR[:,0::2]=R[T[:,0]];newR[:,1::2]=R[T[:,1]]
    newR[:,0]=O  # n=0 must output current state (leading zeros not read)
    R=newR
  a=R[0].astype(float);res=[]
  for n in range(10,K+1):
    N=1<<n;ad=a[:N];na=ad[1:].sum();nc=N-1-na;kap=nc/na
    h=1-(1+kap)*ad;h[0]=1
    sym=np.concatenate([h[::-1],h[1:]])
    F=np.abs(np.fft.rfft(sym,4*len(sym))).max()
    res.append(f"2^{n}:{F/N**beta:.2f}")
  print(nm,'sup|h^_N|/N^beta:',' '.join(res),flush=True)
