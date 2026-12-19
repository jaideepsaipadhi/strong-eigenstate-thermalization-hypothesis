import sys,subprocess,itertools
sys.argv=['x'];exec(open('b0.py').read().split("for f,e in")[0])
def chi_monos(M):
    Mt=[[{0:M[i][j]} if i!=j else {0:M[i][j],1:ONE} for j in range(4)] for i in range(4)]
    tot={}
    for p in itertools.permutations(range(4)):
        prod={0:ONE}
        for i in range(4):
            e=Mt[i][p[i]];new={}
            for d1,a in prod.items():
                for d2,b in e.items(): new[d1+d2]=add(new.get(d1+d2,Z),mul(a,b))
            prod=new
        for d,v in prod.items(): tot[d]=add(tot.get(d,Z),v)
    out=[]
    for d,p in tot.items():
        x,s=p;i=0
        while x:
            if x&1: out.append((d,i-s))
            x>>=1;i+=1
    return out
def run(lay,label):
    open('/tmp/fl.txt','w').write(lay);M=loadM('/tmp/fl.txt')
    mon=chi_monos(M)
    inp="chi\n"+"\n".join(f"{a} {b}" for a,b in mon)
    o1=subprocess.run(['python3','hw2.py'],input=inp,capture_output=True,text=True).stdout
    o2=subprocess.run(['python3','ordinarity.py'],input=inp,capture_output=True,text=True).stdout
    line=[l for l in o1.split('\n') if 'all lattice' in l]
    print(label,"|",line[0].strip() if line else o1[-200:],"|",o2.strip(),flush=True)
for seed in [101,1,3]:
    base=subprocess.run(['./layers','8',str(seed),'0'],capture_output=True,text=True).stdout.split('\n')
    D=int(base[0].split()[1]);L0=[l.split() for l in base[1:1+D]]
    for k in [1,2,3,4]:
        lines=[]
        for j in range(k):
            for b,s0,s1 in L0: lines.append(f"{b} {int(s0)*2**j} {int(s1)*2**j}")
        run(f"D {len(lines)}\n"+"\n".join(lines)+"\n",f"seed{seed} k={k}")
