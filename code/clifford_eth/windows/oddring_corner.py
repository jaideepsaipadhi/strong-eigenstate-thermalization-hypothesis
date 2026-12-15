import numpy as np
exec(open('colk.py').read().split('for trial in range'+'(400)')[0])
exec('def getseq2'+open('colrank9.py').read().split('def getseq2')[1].split('import time')[0])
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  if trial not in (5,13): continue
  for q in (73,89):
    s=getseq2(M,v,q,1<<23); a=1-2*np.array(s,float); P=len(a)
    F=np.abs(np.fft.fft(a))
    print(trial,'q',q,'P',P,'P/q',round(P/q),'max|F|/sqrtP',round(F[1:].max()/np.sqrt(P),2),'sqrt(2lnP)',round(np.sqrt(2*np.log(P)),2),'mean',round(a.mean(),4),flush=True)
