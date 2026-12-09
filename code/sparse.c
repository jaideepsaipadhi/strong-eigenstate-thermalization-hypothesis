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

double cw[64]; cf *acc,*x2,*Q[64];
void Mv(cf*v,cf*out){ memcpy(x2,v,N*sizeof(cf)); for(int k=0;k<T-1;k++) applyU(x2,0); applyO(x2,out); for(long s=0;s<N;s++) out[s]*=cw[T-1];
  for(int t=T-2;t>=0;t--){ applyU(x2,1); applyU(out,1); applyO(x2,acc); for(long s=0;s<N;s++) out[s]+=cw[t]*acc[s]; } }
double dotr(cf*a,cf*b){ double r=0; for(long s=0;s<N;s++) r+=crealf(conjf(a[s])*b[s]); return r; }
double lanczos(cf*v0,int K,cf*ritz){ double al[64],be[64]; double nn=sqrt(dotr(v0,v0)); for(long s=0;s<N;s++) Q[0][s]=v0[s]/nn;
  int k; for(k=0;k<K;k++){ Mv(Q[k],Q[k+1]); al[k]=dotr(Q[k],Q[k+1]);
    for(int j=0;j<=k;j++){ cf c=0; for(long s=0;s<N;s++) c+=conjf(Q[j][s])*Q[k+1][s]; for(long s=0;s<N;s++) Q[k+1][s]-=c*Q[j][s]; }
    be[k]=sqrt(dotr(Q[k+1],Q[k+1])); if(be[k]<1e-9){k++;break;} for(long s=0;s<N;s++) Q[k+1][s]/=be[k]; }
  int m=k; // tridiagonal eig via power-shift: use Jacobi on small dense
  double A[64][64]={0},V[64][64]={0}; for(int i=0;i<m;i++){A[i][i]=al[i]; if(i<m-1){A[i][i+1]=A[i+1][i]=be[i];} V[i][i]=1;}
  for(int sw=0;sw<100;sw++){ double off=0; for(int p=0;p<m;p++) for(int q=p+1;q<m;q++){ if(fabs(A[p][q])<1e-14) continue; off+=fabs(A[p][q]);
     double th=(A[q][q]-A[p][p])/(2*A[p][q]); double t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1)); double c=1/sqrt(t*t+1),sn=t*c;
     for(int r=0;r<m;r++){ double a=A[r][p],b=A[r][q]; A[r][p]=c*a-sn*b; A[r][q]=sn*a+c*b; }
     for(int r=0;r<m;r++){ double a=A[p][r],b=A[q][r]; A[p][r]=c*a-sn*b; A[q][r]=sn*a+c*b; }
     for(int r=0;r<m;r++){ double a=V[r][p],b=V[r][q]; V[r][p]=c*a-sn*b; V[r][q]=sn*a+c*b; } } if(off<1e-12) break; }
  int bi=0; for(int i=1;i<m;i++) if(A[i][i]>A[bi][bi]) bi=i;
  for(long s=0;s<N;s++){ cf r=0; for(int i=0;i<m;i++) r+=V[i][bi]*Q[i][s]; ritz[s]=r; } return A[bi][bi]; }
int main(int argc,char**argv){ T=atoi(argv[1]); h=atof(argv[2]); int IT=atoi(argv[3]); OP=0; M=2*T+1; N=1L<<M; c0=T;
  ph=malloc(N*sizeof(cf)); u=malloc(N*sizeof(cf)); R=malloc(N*sizeof(cf)); tmp=malloc(N*sizeof(cf)); acc=malloc(N*sizeof(cf)); x2=malloc(N*sizeof(cf));
  for(int i=0;i<42;i++) Q[i]=malloc(N*sizeof(cf)); cf *v=malloc(N*sizeof(cf)),*rz=malloc(N*sizeof(cf)),*a=malloc(N*sizeof(cf));
  for(long s=0;s<N;s++){ double e=0; for(int j=0;j<M;j++){ int z1=(s>>j&1)?-1:1; e+=h*z1; if(j<M-1){int z2=(s>>(j+1)&1)?-1:1; e+=M_PI/4*z1*z2;} } ph[s]=cexpf(-I*e);}
  srand(3); for(long s=0;s<N;s++) v[s]=(rand()/(float)RAND_MAX-.5f)+I*(rand()/(float)RAND_MAX-.5f);
  int SP=argc>4?atoi(argv[4]):1; for(int t=0;t<T;t++) cw[t]=(t%SP==0)?1.0:0.0; double lam=lanczos(v,40,rz), lam0=lam, best=lam, bw[64]; memcpy(bw,cw,sizeof cw);
  double eta=0.5/T;
  for(int it=0;it<IT;it++){ double g[64],gm=0; for(int t=0;t<T;t++){ applyZt(rz,a,t); g[t]=dotr(rz,a); gm+=g[t]/T; }
    for(int t=0;t<T;t++) cw[t]-=eta*(g[t]-gm);
    memcpy(v,rz,N*sizeof(cf)); for(long s=0;s<N;s++) v[s]+=0.05f*((rand()/(float)RAND_MAX-.5f)+I*(rand()/(float)RAND_MAX-.5f))/sqrtf(N);
    lam=lanczos(v,40,rz); if(lam<best){best=lam; memcpy(bw,cw,sizeof cw);} else eta*=0.7; }
  printf("T=%d support %d: uniform %.4f  optimized %.4f  weights:",T,2*T-1,lam0,best); for(int t=0;t<T;t++) printf(" %.3f",bw[t]); printf("\n"); }
