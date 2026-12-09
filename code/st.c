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

void applyZt(cf *in, cf *out, int d){ memcpy(out,in,N*sizeof(cf)); for(int k=0;k<d;k++) applyU(out,0); applyO(out,tmp); memcpy(out,tmp,N*sizeof(cf)); for(int k=0;k<d;k++) applyU(out,1); }

int RR; cf *acc,*x2;
void Dmul(cf*in,cf*out){ for(long s=0;s<N;s++){ int q=0; for(int r=0;r<RR;r++) q+=((s>>(c0+r))&1)?-1:1; out[s]=in[s]*q; } }
void Sv(cf*v,cf*out){ memcpy(x2,v,N*sizeof(cf)); for(int k=0;k<T-1;k++) applyU(x2,0); Dmul(x2,out);
  for(int t=T-2;t>=0;t--){ applyU(x2,1); applyU(out,1); Dmul(x2,acc); for(long s=0;s<N;s++) out[s]+=acc[s]; } }
int main(int argc,char**argv){ T=atoi(argv[1]); RR=atoi(argv[2]); h=atof(argv[3]); OP=0; M=2*T+RR+3; N=1L<<M; c0=T+1;
  ph=malloc(N*sizeof(cf)); u=malloc(N*sizeof(cf)); R=malloc(N*sizeof(cf)); tmp=malloc(N*sizeof(cf)); acc=malloc(N*sizeof(cf)); x2=malloc(N*sizeof(cf));
  cf *v=malloc(N*sizeof(cf)),*w=malloc(N*sizeof(cf));
  for(long s=0;s<N;s++){ double e=0; for(int j=0;j<M;j++){ int z1=(s>>j&1)?-1:1; e+=h*z1; if(j<M-1){int z2=(s>>(j+1)&1)?-1:1; e+=M_PI/4*z1*z2;} } ph[s]=cexpf(-I*e);}
  srand(5); for(long s=0;s<N;s++) v[s]=(rand()/(float)RAND_MAX-.5f)+I*(rand()/(float)RAND_MAX-.5f);
  double lam=0; for(int it=0;it<80;it++){ Sv(v,w); Sv(w,v); double nn=0; for(long s=0;s<N;s++) nn+=crealf(v[s]*conjf(v[s])); nn=sqrt(nn); lam=sqrt(nn); for(long s=0;s<N;s++) v[s]/=nn; }
  printf("T=%d R=%d  ||S||/(TR)=%.4f   free 2/sqrt(TR)=%.4f  sqrt(TR)*norm=%.3f\n",T,RR,lam/(T*RR),2/sqrt(T*RR),lam/sqrt(T*RR)); }
