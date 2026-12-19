import sys,pickle
sys.argv=['x','1010001','01','1']
src=open('as13.py').read().split("print(\"deg tau\"")[0]
exec(src)
sig=pickle.load(open('/tmp/sig.pkl','rb'))
W=5;both=fo=po=0
for (v1,v2_),s in sig.items():
    f=chain(set(v1),set(v2_));p=(s==0)
    both+=f and p;fo+=f and not p;po+=p and not f
print("formula-chain & pump-zero",both,"| formula only",fo,"| pump-zero only",po)
