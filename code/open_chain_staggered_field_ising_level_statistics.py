import numpy as np
exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__),'open_chain_staggered_field_ising_rainbow_eigenstate.py')).read().split("J,hx,hz=")[0])
J,hx,hz=0.83,0.61,0.47
for N in (11,13):
    H=Hmat(N,J,hx,hz);D=2**N;idx=np.arange(D);bits=(idx[:,None]>>np.arange(N-1,-1,-1))&1
    rev=np.array([int(''.join(map(str,bb[::-1])),2) for bb in bits])
    out=[]
    for sgn in (1,-1):
        cols=[];seen=set()
        for i in range(D):
            j=rev[i]
            if i in seen:continue
            seen.add(i);seen.add(j)
            v=np.zeros(D)
            if i==j:
                if sgn==1:v[i]=1;cols.append(v)
            else:
                v[i]=1/np.sqrt(2);v[j]=sgn/np.sqrt(2);cols.append(v)
        B=np.array(cols).T;w=np.linalg.eigvalsh(B.T@H@B);m=len(w);w=w[m//5:4*m//5];s=np.diff(w);r=np.minimum(s[1:],s[:-1])/np.maximum(s[1:],s[:-1])
        out.append('mirror %+d: %d levels, <r> = %.3f, levels at E=hx: %d'%(sgn,m,r.mean(),int((abs(np.linalg.eigvalsh(B.T@H@B)-hx)<1e-8).sum())))
    print('N=%d  '%N+' ; '.join(out)+'   (GOE 0.531, Poisson 0.386)',flush=True)
# destroy it: uniform longitudinal field on every site
N=11;psi=rainbow(N);c=N//2;Hp=np.zeros_like(psi)
for j in range(N-1):Hp+=J*ap(psi,[(j,Z),(j+1,Z)],N)
for j in range(N):Hp+=hx*ap(psi,[(j,X)],N)+hz*ap(psi,[(j,Z)],N)
print('control, longitudinal field on every site: ||H psi - <H> psi|| = %.2f'%np.linalg.norm(Hp-np.vdot(psi,Hp)*psi))
