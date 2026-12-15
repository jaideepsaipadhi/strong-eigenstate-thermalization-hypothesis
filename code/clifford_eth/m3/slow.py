exec(open('m3c.py').read().split("if __name__")[0])
for seed,sv in ((200,[1,0,0,1,0,0]),(204,[1,0,0,1,0,0]),(204,[1,1,0,0,0,1]),(208,[1,1,0,0,0,1])):
  out=[]
  for q in (128,256):
    s=run(seed,q,sv); P=len(s)
    out.append((q,P,round(theta(s)/P,3) if P<=1800 else 'big'))
  print(seed,sv,out,flush=True)
