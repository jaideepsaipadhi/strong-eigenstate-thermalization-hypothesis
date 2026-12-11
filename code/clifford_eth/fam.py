import sys;sys.path.insert(0,'/tmp/cl');import drive;from drive import *
import random
random.seed(3)
c1=[stim.Tableau.random(1) for _ in range(400)]
iS=stim.Tableau.from_named_gate('ISWAP');CZ=stim.Tableau.from_named_gate('CZ');SWp=stim.Tableau.from_named_gate('SWAP')
cores={'iSWAP':iS,'SWAP*CZ':SWp.then(CZ),'CZ':CZ}
def gate(core):
  t=stim.Tableau(2);t.append(core,[0,1]);t.append(random.choice(c1),[0]);t.append(random.choice(c1),[1]);return t
STR6=strings(6)
res=collections.Counter();best=[];t0=time.time()
while time.time()-t0<95:
  cn=random.choice(list(cores));tA=gate(cores[cn]);tB=gate(cores[cn]);M=Mmat(tA,tB)
  k,_=threshold(M);key=(cn,k if k else '>5');res[key]+=1
  if not k:
    drive.STR=[s for s in STR6 if s[0]==6];k6,bad=threshold(M);drive.STR=strings(5)
    best.append((cn,'k*=6' if k6 else 'k*>6',str(tA),str(tB)))
print(sorted(res.items(),key=str));print('circuits passing k<=5:',[(b[0],b[1]) for b in best])
