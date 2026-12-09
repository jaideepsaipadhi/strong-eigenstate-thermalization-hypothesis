// Fast A_T apply via Horner (3T U-applications) and 3-vector Lanczos (no reorth). OP: 0 = Z_c ; 1 = Z_c X_{c+1}
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>
#include <string.h>
typedef float complex cf; int M; long N; double h; cf *ph; int c0,T,OP;
void applyU(cf *v,int inv){ long s; if(!inv) for(s=0;s<N;s++) v[s]*=ph[s]; float c=1/sqrtf(2); cf m=inv? I*c:-I*c;
  for(int j=0;j<M;j++){ long b=1L<<j; for(s=0;s<N;s++) if(!(s&b)){ cf a=v[s],d=v[s|b]; v[s]=c*a+m*d; v[s|b]=m*a+c*d; } }
  if(inv) for(s=0;s<N;s++) v[s]*=conjf(ph[s]); }
void applyO(cf *in, cf *out){ long s; if(OP==0){ for(s=0;s<N;s++) out[s]=(s>>c0&1)?-in[s]:in[s]; }
  else { long b=1L<<(c0+1); for(s=0;s<N;s++){ cf x=in[s^b]; out[s]=(s>>c0&1)?-x:x; } } }
cf *u,*R,*tmp;
void applyA(cf *v, cf *out){ memcpy(u,v,N*sizeof(cf)); for(int k=0;k<T-1;k++) applyU(u,0);
  applyO(u,R); for(int t=T-2;t>=0;t--){ applyU(u,1); applyU(R,1); applyO(u,tmp); for(long s=0;s<N;s++) R[s]+=tmp[s]; }
  for(long s=0;s<N;s++) out[s]=R[s]/T; }
int main(int argc,char**argv){ T=atoi(argv[1]); h=atof(argv[2]); OP=atoi(argv[3]); int K=atoi(argv[4]); M=2*T+3; N=1L<<M; c0=M/2;
  ph=malloc(N*sizeof(cf)); u=malloc(N*sizeof(cf)); R=malloc(N*sizeof(cf)); tmp=malloc(N*sizeof(cf));
  cf **V=malloc((K+1)*sizeof(cf*)); for(int i=0;i<=K;i++) V[i]=malloc(N*sizeof(cf)); cf *vp=calloc(N,sizeof(cf)),*v=V[0],*r=malloc(N*sizeof(cf));
  for(long s=0;s<N;s++){ double e=0; for(int j=0;j<M;j++){ int z1=(s>>j&1)?-1:1; e+=h*z1; if(j<M-1){int z2=(s>>(j+1)&1)?-1:1; e+=M_PI/4*z1*z2;} } ph[s]=cexpf(-I*e);}
  srand(5); double nn=0; for(long s=0;s<N;s++){ v[s]=(rand()/(float)RAND_MAX-.5f)+I*(rand()/(float)RAND_MAX-.5f); nn+=crealf(v[s]*conjf(v[s]));} nn=sqrt(nn); for(long s=0;s<N;s++) v[s]/=nn;
  double al[200],be[201]; be[0]=0; int k;
  for(k=0;k<K;k++){ applyA(v,r); double a=0; for(long s=0;s<N;s++) a+=crealf(conjf(v[s])*r[s]); al[k]=a;
    double b=0; for(long s=0;s<N;s++){ r[s]-=a*v[s]+be[k]*vp[s]; b+=crealf(r[s]*conjf(r[s])); } b=sqrt(b); be[k+1]=b;
    vp=v; v=V[k+1]; for(long s=0;s<N;s++) v[s]=r[s]/b;
    // Ritz max of current tridiagonal
    double lo=-1.5,hi=1.5; int m=k+1; for(int it=0;it<60;it++){ double x=(lo+hi)/2; int cnt=0; double q=al[0]-x; if(q<0)cnt++; for(int i=1;i<m;i++){ q=al[i]-x-be[i]*be[i]/(q==0?1e-300:q); if(q<0)cnt++;} if(cnt==m) hi=x; else lo=x; }
    if(k==K-1) printf("T=%d h=%.4f op=%d iter=%d ritz_max=%.4f\n",T,h,OP,k+1,(lo+hi)/2), fflush(stdout); }

  int m=K; double lo=-1.5,hi=1.5; for(int it=0;it<60;it++){ double x=(lo+hi)/2; int cnt=0; double q=al[0]-x; if(q<0)cnt++; for(int i=1;i<m;i++){ q=al[i]-x-be[i]*be[i]/(q==0?1e-300:q); if(q<0)cnt++;} if(cnt==m) hi=x; else lo=x; }
  double lam=(lo+hi)/2+1e-9, y[200]; // inverse iteration on tridiagonal
  for(int i=0;i<m;i++) y[i]=1;
  for(int rep=0;rep<5;rep++){ double a[200],b2[200],c[200],d[200]; for(int i=0;i<m;i++){a[i]=be[i];b2[i]=al[i]-lam;c[i]=be[i+1];d[i]=y[i];}
    for(int i=1;i<m;i++){ double w=a[i]/b2[i-1]; b2[i]-=w*c[i-1]; d[i]-=w*d[i-1]; }
    y[m-1]=d[m-1]/b2[m-1]; for(int i=m-2;i>=0;i--) y[i]=(d[i]-c[i]*y[i+1])/b2[i];
    double nn2=0; for(int i=0;i<m;i++) nn2+=y[i]*y[i]; nn2=sqrt(nn2); for(int i=0;i<m;i++) y[i]/=nn2; }
  cf *psi=calloc(N,sizeof(cf)); for(int i=0;i<m;i++) for(long s=0;s<N;s++) psi[s]+=y[i]*V[i][s];
  double nrm=0; for(long s=0;s<N;s++) nrm+=crealf(psi[s]*conjf(psi[s])); for(long s=0;s<N;s++) psi[s]/=sqrt(nrm);
  printf("profile <Z_c(t)>: "); memcpy(u,psi,N*sizeof(cf));
  for(int t=0;t<T;t++){ applyO(u,tmp); double e=0; for(long s=0;s<N;s++) e+=crealf(conjf(u[s])*tmp[s]); printf("%.2f ",e); applyU(u,0);} printf("\n");
  printf("site <Z_j>: "); for(int j=0;j<M;j++){ double e=0; for(long s=0;s<N;s++) e+=((s>>j&1)?-1:1)*crealf(psi[s]*conjf(psi[s])); printf("%.2f ",e);} printf("\n");
  printf("site <X_j>: "); for(int j=0;j<M;j++){ double e=0; long bb=1L<<j; for(long s=0;s<N;s++) e+=crealf(conjf(psi[s])*psi[s^bb]); printf("%.2f ",e);} printf("\n");
}
