exec(open('/tmp/cl/hunt2.py').read().split("tag=sys.argv[1]")[0])
import pickle
T0=time.time();lay=None;tries=0
while time.time()-T0<50:
  l=[(stim.Tableau.random(2),i%2) for i in range(6)];tries+=1
  if scan_window(l,6)>=6:
    C=Circuit(2,l)
    if not any_clique(Lazy(C,[[1,0,0,0]]),cmax=32): lay=l;break
print('depth-6 survivor without X0 clique:',lay is not None,f'({tries} tries, {time.time()-T0:.0f}s)',flush=True)
if lay:
  pickle.dump([([str(t.x_output(k)) for k in range(2)],[str(t.z_output(k)) for k in range(2)],o) for t,o in lay],open('/tmp/cl/d6surv.pkl','wb'))
  Nmax=1024;L=2*(3*Nmax+20);Ui=build(L,2,lay)
  for word in ['X','Z']:
    O=stim.PauliString(L);O[L//2]=word;cur=O;a=[0]
    for d in range(1,Nmax): cur=Ui(cur);a.append(0 if O.commutes(cur) else 1)
    a=np.array(a,float);out=[]
    for n in (64,128,256,512,1024):
      ad=a[:n];na=ad[1:].sum();nc=n-1-na;kap=nc/na;h=1-(1+kap)*ad;h[0]=1
      sym=np.concatenate([h[::-1],h[1:]]);F=np.abs(np.fft.rfft(sym,8*len(sym)));k=int(np.argmax(F))
      out.append(f"N={n}: eps<={np.sqrt(F.max()/n):.3f} (peak at theta={k/(8*len(sym)):.4f})")
    print(word,'\n  '+'\n  '.join(out),flush=True)
