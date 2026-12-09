// Fast A_T apply via Horner (3T U-applications) and 3-vector Lanczos (no reorth). OP: 0 = Z_c ; 1 = Z_c X_{c+1}
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>
#include <string.h>
typedef float complex cf; int M; long N; double h; cf *ph; int c0,T,OP; double hj[64]; int RR;
void applyU(cf *v,int inv){ long s; if(!inv) for(s=0;s<N;s++) v[s]*=ph[s]; float c=1/sqrtf(2); cf m=inv? I*c:-I*c;
  for(int j=0;j<M;j++){ long b=1L<<j; for(s=0;s<N;s++) if(!(s&b)){ cf a=v[s],d=v[s|b]; v[s]=c*a+m*d; v[s|b]=m*a+c*d; } }
  if(inv) for(s=0;s<N;s++) v[s]*=conjf(ph[s]); }
void applyO(cf *in, cf *out){ long s; if(OP==0){ for(s=0;s<N;s++) out[s]=(s>>c0&1)?-in[s]:in[s]; }
  else { long b=1L<<(c0+1); for(s=0;s<N;s++){ cf x=in[s^b]; out[s]=(s>>c0&1)?-x:x; } } }
cf *u,*R,*tmp;
void applyA(cf *v, cf *out){ memcpy(u,v,N*sizeof(cf)); for(int k=0;k<T-1;k++) applyU(u,0);
  applyO(u,R); for(int t=T-2;t>=0;t--){ applyU(u,1); applyU(R,1); applyO(u,tmp); for(long s=0;s<N;s++) R[s]+=tmp[s]; }
  for(long s=0;s<N;s++) out[s]=R[s]/T; }

int main(int argc,char**argv){ T=atoi(argv[1]); h=atof(argv[2]); OP=0; int S=atoi(argv[3]); M=2*T+3; N=1L<<M; c0=M/2; RR=atoi(argv[4]); srand(1000+RR); for(int j=0;j<M;j++) hj[j]=2*M_PI*rand()/(double)RAND_MAX;
  ph=malloc(N*sizeof(cf)); u=malloc(N*sizeof(cf)); R=malloc(N*sizeof(cf)); tmp=malloc(N*sizeof(cf));
  cf *v=malloc(N*sizeof(cf)),*a1=malloc(N*sizeof(cf)),*a2=malloc(N*sizeof(cf));
  for(long s=0;s<N;s++){ double e=0; for(int j=0;j<M;j++){ int z1=(s>>j&1)?-1:1; e+=hj[j]*z1; if(j<M-1){int z2=(s>>(j+1)&1)?-1:1; e+=M_PI/4*z1*z2;} } ph[s]=cexpf(-I*e);}
  srand(9+RR); double m2=0,m4=0,m6=0;
  for(int r=0;r<S;r++){ double nn=0; for(long s=0;s<N;s++){ v[s]=(rand()/(float)RAND_MAX-.5f)+I*(rand()/(float)RAND_MAX-.5f); nn+=crealf(v[s]*conjf(v[s]));} nn=sqrt(nn); for(long s=0;s<N;s++) v[s]/=nn;
    applyA(v,a1); applyA(a1,a2); double x=0,y=0,z=0; for(long s=0;s<N;s++){ x+=crealf(a1[s]*conjf(a1[s])); y+=crealf(a2[s]*conjf(a2[s])); }
    applyA(a2,a1); for(long s=0;s<N;s++) z+=crealf(a1[s]*conjf(a1[s])); m2+=x; m4+=y; m6+=z; }
  m2/=S; m4/=S; m6/=S; double Tt=T;
  printf("T=%d h=%.3f  m2*T=%.3f (free 1)  m4*T^4=%.2f (free 2T^2-T=%.0f, classical 3T^2-2T=%.0f)  m6*T^6=%.0f (free 5T^3-...=%.0f)\n",T,h,m2*Tt,m4*pow(Tt,4),2*Tt*Tt-Tt,3*Tt*Tt-2*Tt,m6*pow(Tt,6),5*Tt*Tt*Tt-6*Tt*Tt+2*Tt);
}
