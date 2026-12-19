// Ensemble marginal test for TI Clifford classes, q=2 (r=4). Laurent polys over F2 as 1024-bit sets, offset OFF.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define NW 16
#define OFF 512
typedef struct { uint64_t w[NW]; } P;
static inline void pz(P*a){memset(a,0,sizeof(P));}
static inline int pnz(const P*a){for(int i=0;i<NW;i++)if(a->w[i])return 1;return 0;}
static inline void pxor(P*a,const P*b){for(int i=0;i<NW;i++)a->w[i]^=b->w[i];}
static inline void pset(P*a,int e){int b=e+OFF;a->w[b>>6]^=1ULL<<(b&63);}
static void pshl(P*r,const P*a,int s){ // r ^= a shifted by s (exponent +s)
  if(s>=0){int ws=s>>6,bs=s&63;for(int i=NW-1;i>=ws;i--){uint64_t v=a->w[i-ws]<<bs; if(bs&&i-ws-1>=0) v|=a->w[i-ws-1]>>(64-bs); r->w[i]^=v;}}
  else{s=-s;int ws=s>>6,bs=s&63;for(int i=0;i+ws<NW;i++){uint64_t v=a->w[i+ws]>>bs; if(bs&&i+ws+1<NW) v|=a->w[i+ws+1]<<(64-bs); r->w[i]^=v;}}
}
static void pmul(P*r,const P*a,const P*b){ // r = a*b (exponents add; offsets: bit = e+OFF)
  P t;pz(&t);
  for(int i=0;i<NW;i++){uint64_t x=b->w[i];while(x){int k=__builtin_ctzll(x);x&=x-1;int e=i*64+k-OFF;pshl(&t,a,e);}}
  *r=t;
}
static void prev(P*r,const P*a){ // r = a(1/y)
  P t;pz(&t);for(int i=0;i<NW;i++){uint64_t x=a->w[i];while(x){int k=__builtin_ctzll(x);x&=x-1;int e=i*64+k-OFF;pset(&t,-e);}}*r=t;}
static void phalf(P*r,const P*a){ // keep even exponents, halve
  P t;pz(&t);for(int i=0;i<NW;i++){uint64_t x=a->w[i];while(x){int k=__builtin_ctzll(x);x&=x-1;int e=i*64+k-OFF;if(!(e&1))pset(&t,e/2);}}*r=t;}
static uint64_t rs=88172645463325252ULL;static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int om(int*a,int*b){return (a[0]&b[2])^(a[2]&b[0])^(a[1]&b[3])^(a[3]&b[1]);}
static void randsp(int A[4][4]){for(int i=0;i<4;i++)for(int j=0;j<4;j++)A[i][j]=(i==j);
  for(int it=0;it<30;it++){int h[4];for(int k=0;k<4;k++)h[k]=rnd()&1;if(!(h[0]|h[1]|h[2]|h[3]))continue;
    for(int j=0;j<4;j++){int col[4];for(int i=0;i<4;i++)col[i]=A[i][j];if(om(h,col))for(int i=0;i<4;i++)A[i][j]^=h[i];}}}
P M[4][4],coef[4];
static void circuit(int D){
  int A[64][4][4],sh[64][2];
  for(;;){int tot=0;for(int l=0;l<D;l++){randsp(A[l]);for(int q=0;q<2;q++){sh[l][q]=(int)(rnd()%3)-1;tot+=sh[l][q];}}if(tot==0)break;}
  for(int c=0;c<4;c++){P v[4];for(int a=0;a<4;a++)pz(&v[a]);pset(&v[c],0);
    for(int l=0;l<D;l++){P w[4];for(int a=0;a<4;a++){pz(&w[a]);for(int b=0;b<4;b++)if(A[l][a][b])pxor(&w[a],&v[b]);}
      for(int q=0;q<2;q++){for(int comp=q;comp<4;comp+=2){P t;pz(&t);pshl(&t,&w[comp],sh[l][q]);w[comp]=t;}}
      for(int a=0;a<4;a++)v[a]=w[a];}
    for(int a=0;a<4;a++)M[a][c]=v[a];}
}
// char poly det(tI+M) via expansion: poly in t with Laurent coefs, deg 4. t^4 = sum coef[k] t^k (char 2)
static void charpoly(void){
  P cp[5];for(int k=0;k<5;k++)pz(&cp[k]);
  int perm[24][4],np=0,p[4]={0,1,2,3};
  // generate permutations
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){if(a==b||a==c||a==d||b==c||b==d||c==d)continue;perm[np][0]=a;perm[np][1]=b;perm[np][2]=c;perm[np][3]=d;np++;}
  for(int pi=0;pi<np;pi++){ // product over i of (t*delta + M[i][perm])
    P acc[5];for(int k=0;k<5;k++)pz(&acc[k]);pset(&acc[0],0);
    for(int i=0;i<4;i++){int j=perm[pi][i];P nw[5];for(int k=0;k<5;k++)pz(&nw[k]);
      for(int k=0;k<5;k++){if(!pnz(&acc[k]))continue;P t;pmul(&t,&acc[k],&M[i][j]);pxor(&nw[k],&t);if(i==j&&k<4)pxor(&nw[k+1],&acc[k]);}
      for(int k=0;k<5;k++)acc[k]=nw[k];}
    for(int k=0;k<5;k++)pxor(&cp[k],&acc[k]);}
  for(int k=0;k<4;k++)coef[k]=cp[k];
}
static void step(P*w,const P*v){for(int a=0;a<4;a++){pz(&w[a]);for(int b=0;b<4;b++){if(!pnz(&v[b]))continue;P t;pmul(&t,&M[a][b],&v[b]);pxor(&w[a],&t);}}}
// state = B_0..B_3 ; B_n = sum_i v_i^* w_{2+i} + v_{2+i}^* w_i  with w = M^n v
static void Bs(P*st,const P*v){P vr[4];for(int a=0;a<4;a++)prev(&vr[a],&v[a]);P w[4];for(int a=0;a<4;a++)w[a]=v[a];
  for(int n=0;n<4;n++){pz(&st[n]);for(int i=0;i<2;i++){P t;pmul(&t,&vr[i],&w[2+i]);pxor(&st[n],&t);pmul(&t,&vr[2+i],&w[i]);pxor(&st[n],&t);}
    P nw[4];step(nw,w);for(int a=0;a<4;a++)w[a]=nw[a];}}
static void D0(P*st){P seq[11];for(int n=0;n<4;n++)seq[n]=st[n];
  for(int n=4;n<11;n++){pz(&seq[n]);for(int k=0;k<4;k++){P t;pmul(&t,&coef[k],&seq[n-4+k]);pxor(&seq[n],&t);}}
  for(int i=0;i<4;i++)phalf(&st[i],&seq[2*i]);}
static void cls(P*st,const P*v){Bs(st,v);for(int it=0;it<120;it++)D0(st);}
// rank of up to K class vectors (each 4*NW words)
static int rankv(uint64_t V[][4*NW],int K){int r=0;for(int col=0;col<4*NW*64&&r<K;col++){int wi=col>>6;uint64_t bm=1ULL<<(col&63);int p=-1;for(int i=r;i<K;i++)if(V[i][wi]&bm){p=i;break;}if(p<0)continue;
  if(p!=r)for(int k=0;k<4*NW;k++){uint64_t t=V[p][k];V[p][k]=V[r][k];V[r][k]=t;}
  for(int i=0;i<K;i++)if(i!=r&&(V[i][wi]&bm))for(int k=0;k<4*NW;k++)V[i][k]^=V[r][k];r++;}return r;}
int main(int argc,char**argv){
  int D=atoi(argv[1]);long N=atol(argv[2]);rs^=atol(argv[3])*2654435761ULL;
  // fixed test strings: (cell,comp) lists
  int S[3][3][2]={{{0,0},{1,2},{-1,-1}},{{0,1},{0,2},{2,3}},{{0,3},{1,1},{-1,-1}}};
  double sum2m=0;long zeros[3]={0,0,0};long n=0;long hist[64]={0};long zb[64]={0};
  for(long s=0;s<N;s++){
    circuit(D);charpoly();
    static uint64_t V[48][4*NW];int K=0;int z[3];
    for(int t=0;t<3;t++){P v[4];for(int a=0;a<4;a++)pz(&v[a]);for(int k=0;k<3;k++)if(S[t][k][0]>=0)pset(&v[S[t][k][1]],S[t][k][0]);
      P st[4];cls(st,v);z[t]=!(pnz(&st[0])||pnz(&st[1])||pnz(&st[2])||pnz(&st[3]));memcpy(V[K++],st,sizeof(st));}
    for(int g=1;g<=2;g++)for(int i=0;i<4;i++)for(int j=0;j<4;j++){if(K>=40)break;P v[4];for(int a=0;a<4;a++)pz(&v[a]);pset(&v[i],0);pset(&v[j],g);P st[4];cls(st,v);memcpy(V[K++],st,sizeof(st));}
    for(int i=0;i<4&&K<44;i++){P v[4];for(int a=0;a<4;a++)pz(&v[a]);pset(&v[i],0);P st[4];cls(st,v);memcpy(V[K++],st,sizeof(st));}
    int m=rankv(V,K);hist[m]++;for(int t=0;t<3;t++)zb[m]+=z[t];
    sum2m+=1.0/(double)(1ULL<<m);for(int t=0;t<3;t++)zeros[t]+=z[t];n++;
  }
  printf("D=%d N=%ld zeros per string %ld %ld %ld ; expected per string sum 2^-m' = %.3f ; ratios %.2f %.2f %.2f\n",D,n,zeros[0],zeros[1],zeros[2],sum2m,zeros[0]/sum2m,zeros[1]/sum2m,zeros[2]/sum2m);
  printf("m' histogram:");for(int i=0;i<40;i++)if(hist[i])printf(" %d:%ld",i,hist[i]);printf("\n");
  printf("per m\x27 bin: m: circuits, zeros(3 strings), expected 3*circuits*2^-m\n");for(int i=0;i<64;i++)if(hist[i])printf("  %d: %ld %ld %.2f\n",i,hist[i],zb[i],3.0*hist[i]/(double)(1ULL<<i));
}
