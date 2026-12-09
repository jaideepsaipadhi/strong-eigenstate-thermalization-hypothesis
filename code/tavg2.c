// New idea test: for every eigenstate n, <n|Z|n> = <n|A_T|n> with A_T = (1/T) sum_{t<T} U^{-t} Z_c U^t  (exact, any T).
// So |<n|Z|n>| <= ||A_T||, and for T < L/2 this is an infinite-chain quantity. Compute lambda_max(A_T) by Lanczos on an open chain.
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>
#include <string.h>
typedef double complex cd; int M; long N; double h; cd *ph; int c0;
void applyU(cd *v,int inv){ if(!inv) for(long s=0;s<N;s++) v[s]*=ph[s]; double c=1/sqrt(2); cd m=inv? I*c:-I*c;
  for(int j=0;j<M;j++){ long b=1L<<j; for(long s=0;s<N;s++) if(!(s&b)){ cd a=v[s],d=v[s|b]; v[s]=c*a+m*d; v[s|b]=m*a+c*d; } }
  if(inv) for(long s=0;s<N;s++) v[s]*=conj(ph[s]); }
int T,OP; cd *w,*acc;
void applyA(cd *in, cd *out){ // out = (1/T) sum_t U^-t Z U^t in
  memset(out,0,N*sizeof(cd));
  for(int t=0;t<T;t++){ memcpy(w,in,N*sizeof(cd)); for(int k=0;k<t;k++) applyU(w,0);
    if(OP==0){for(long s=0;s<N;s++) if(s>>c0&1) w[s]=-w[s];} else {for(long s=0;s<N;s++) if(!(s>>(c0+1)&1)){cd a=w[s],b=w[s|(1L<<(c0+1))]; w[s]=b; w[s|(1L<<(c0+1))]=a;} for(long s=0;s<N;s++) if(s>>c0&1) w[s]=-w[s];}
    for(int k=0;k<t;k++) applyU(w,1); for(long s=0;s<N;s++) out[s]+=w[s]/T; } }
int main(int argc,char**argv){ T=atoi(argv[1]); h=atof(argv[2]); int sign=atoi(argv[3]); OP=argc>4?atoi(argv[4]):0; M=2*T+3; N=1L<<M; c0=M/2;
  ph=malloc(N*sizeof(cd)); w=malloc(N*sizeof(cd));
  for(long s=0;s<N;s++){ double e=0; for(int j=0;j<M;j++){ int z1=(s>>j&1)?-1:1; e+=h*z1; if(j<M-1){int z2=(s>>(j+1)&1)?-1:1; e+=M_PI/4*z1*z2;} } ph[s]=cexp(-I*e);}
  int K=40; cd **V=malloc((K+1)*sizeof(cd*)); double *al=calloc(K,8),*be=calloc(K+1,8);
  for(int i=0;i<=K;i++) V[i]=malloc(N*sizeof(cd));
  srand(3); double nn=0; for(long s=0;s<N;s++){V[0][s]=(rand()/(double)RAND_MAX-.5)+I*(rand()/(double)RAND_MAX-.5); nn+=creal(V[0][s]*conj(V[0][s]));}
  nn=sqrt(nn); for(long s=0;s<N;s++) V[0][s]/=nn;
  cd *r=malloc(N*sizeof(cd)); int k;
  for(k=0;k<K;k++){ applyA(V[k],r); if(sign<0) for(long s=0;s<N;s++) r[s]=-r[s];
    cd a=0; for(long s=0;s<N;s++) a+=conj(V[k][s])*r[s]; al[k]=creal(a);
    for(long s=0;s<N;s++) r[s]-=al[k]*V[k][s]+(k?be[k]*V[k-1][s]:0);
    for(int j=0;j<=k;j++){ cd p=0; for(long s=0;s<N;s++) p+=conj(V[j][s])*r[s]; for(long s=0;s<N;s++) r[s]-=p*V[j][s]; }
    double b=0; for(long s=0;s<N;s++) b+=creal(r[s]*conj(r[s])); b=sqrt(b); be[k+1]=b; if(b<1e-10){k++;break;}
    for(long s=0;s<N;s++) V[k+1][s]=r[s]/b; }
  // largest eigenvalue of tridiagonal via bisection
  int m=k; double lo=-1.5,hi=1.5;
  for(int it=0;it<60;it++){ double x=(lo+hi)/2; int cnt=0; double q=al[0]-x; if(q<0)cnt++;
    for(int i=1;i<m;i++){ q=al[i]-x-be[i]*be[i]/(q==0?1e-300:q); if(q<0)cnt++; }
    if(cnt==m) hi=x; else lo=x; }
  printf("T=%d h=%.4f %s lambda=%.4f  (sites %d)\n",T,h,sign>0?"max":"-min",(lo+hi)/2,M); }
