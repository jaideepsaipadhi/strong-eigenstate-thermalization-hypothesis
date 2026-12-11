import sys
exec(open('gr.py').read().replace("print(sorted(rows))","").replace('print("UB implements g:",okc,"/",tot)','').replace('print("Q",Q,"|C|",len(C))','').split("# affine test of phase")[0] + open('gr.py').read().split("# generator: element")[1].join(["# generator: element",""]) if False else open('gr.py').read().replace("print(sorted(rows))","ROWS=rows"))
# elements of F_{Q^2} as pairs (x,y)=x+theta y ; multiply: (x+ty)(x'+ty') with t^2=t+n
def m2(u,w):
    x,y=map(GF,u); x2,y2=map(GF,w)
    return (int(x*x2+GF(n)*y*y2), int(x*y2+y*x2+y*y2))
def inv2(u):
    for w in [(a,b) for a in els for b in els]:
        if m2(u,w)==(1,0): return w
qs={}
for (tau0,p) in ROWS:
    # c from tau0: find c in Cn with (1+a)/b == tau0
    c=next(cc for cc in Cn if int((GF(1)+GF(cc[0]))/GF(cc[1]))==tau0)
    onepc=(int(GF(1)+GF(c[0])),c[1])
    qs[tau0]=m2(p,inv2(onepc))
bad=0
for a in els:
  for b in els:
    for c3 in els:
      d=a^b^c3
      if d in qs and all(x in qs for x in (a,b,c3)):
        bad+= (qs[a][0]^qs[b][0]^qs[c3][0]^qs[d][0]) or (qs[a][1]^qs[b][1]^qs[c3][1]^qs[d][1])
print("q_c affine violations:",bad, "  (tau0 values present:",len(qs),")")
q0=qs[0]
diff={t:(qs[t][0]^q0[0],qs[t][1]^q0[1]) for t in qs}
# test diff = tau0 * beta (F_{Q^2} mult with tau0 in F_Q embedded as (tau0,0))
rat=set()
for t,dv in diff.items():
    if t==0: continue
    rat.add(m2(dv,inv2((t,0))))
print("q0",q0,"diff/tau0 distinct:",len(rat), list(rat)[:3])
for e in [2,4,Q//2]:
    rat=set(m2(dv,inv2((int(GF(t)**e),0))) for t,dv in diff.items() if t)
    print("diff/tau0^%d distinct:"%e,len(rat))
