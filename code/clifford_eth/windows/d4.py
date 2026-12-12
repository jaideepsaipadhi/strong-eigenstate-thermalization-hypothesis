src=open('/home/claude/strong-eigenstate-thermalization-hypothesis/code/clifford_eth/windows/fastc.py').read().split('\nfor')[0]
exec(src)
import time;t=time.time()
for w in ('XIYYZY','YXIYYZ','XXZXIX','XYZXY'):
  for pre in ('','I'):
    s=cseq(pre+w,4096);D=[i for i,b in enumerate(s) if b and i%4==0]
    print(pre+w,'mult of 4 in D:',len(D),D[:8],f'{time.time()-t:.0f}s',flush=True)
