import sys,itertools,numpy as np,io,contextlib
sys.argv=['x'];import importlib.util
spec=importlib.util.spec_from_file_location('c','cert.py');c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)
P={'I':np.eye(2),'X':c.X,'Y':c.Y,'Z':c.Z}
def top(A,k=6):
    n=int(np.log2(A.shape[0]));out=[]
    for s in itertools.product('IXYZ',repeat=n):
        w=np.trace(c.kron_list([P[q] for q in s]).conj().T@A).real/2**n
        if abs(w)>1e-3:out.append((abs(w),''.join(s),round(w,3)))
    return sorted(out,reverse=True)[:k]
for h in [0.3,0.7,1.1,1.4]:
    with contextlib.redirect_stdout(io.StringIO()):
        r=c.run_certified_dual(5,h,reg_a=1e-5,maxiter=250,betas=(20.0,80.0,300.0))
    print(h,round(r[0],4),'A0:',top(r[4]),'A1:',top(r[5],4),flush=True)
