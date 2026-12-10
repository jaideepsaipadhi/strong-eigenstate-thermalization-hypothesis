import numpy as np, functools as ft
X=np.array([[0,1],[1,0.]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]);I=np.eye(2)
def op(L,d):
    return ft.reduce(np.kron,[d.get(i,I) for i in range(L)])
def H(L,Jx,Jy,Jz,hx,hz):
    h=np.zeros((2**L,2**L),complex)
    for j in range(L):
        k=(j+1)%L
        h+=Jx*op(L,{j:X,k:X})+Jy*op(L,{j:Y,k:Y})+Jz*op(L,{j:Z,k:Z})+hx*op(L,{j:X})+hz*op(L,{j:Z})
    return h
Jx,Jy,Jz=1.3,0.5,-0.7
c=np.sqrt((Jy-Jz)/(Jx-Jz));th=np.arccos(c)
for e in [0.0,0.05]:
    hz=(e+Jx-Jy-Jz)*c; hx=np.tan(th)*(hz-2*(Jx-Jz)*c)
    for L in [8,10,11]:
        h=H(L,Jx,Jy,Jz,hx,hz)
        v=ft.reduce(np.kron,[np.array([np.cos(th/2),np.sin(th/2)])]*L)
        res=np.linalg.norm(h@v-L*e*v)
        w=np.linalg.eigvalsh(h)
        idx=np.searchsorted(w,L*e)
        gap=np.sort(np.abs(w-L*e))[:2]
        print(e,L,"hx,hz=%.4f %.4f"%(hx,hz),"res=%.1e"%res,"rank %d/%d"%(idx,2**L),"E range %.2f %.2f"%(w[0],w[-1]),"nearest gaps",gap)
