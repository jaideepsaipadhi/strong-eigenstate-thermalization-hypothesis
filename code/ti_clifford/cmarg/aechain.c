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
static void Dd(P*st,int d){P seq[12];for(int n=0;n<4;n++)seq[n]=st[n];
  for(int n=4;n<12;n++){pz(&seq[n]);for(int k=0;k<4;k++){P t;pmul(&t,&coef[k],&seq[n-4+k]);pxor(&seq[n],&t);}}
  for(int i=0;i<4;i++)phalf(&st[i],&seq[d+2*i]);}
#define HS (1<<16)
typedef struct{P s[4];int used;} H;
static H*tab;static P*queue;
static uint64_t hsh(const P*s){uint64_t h=1469598103934665603ULL;for(int a=0;a<4;a++)for(int i=0;i<NW;i++){h^=s[a].w[i];h*=1099511628211ULL;}return h;}
static int ctbit(const P*s){int b=OFF;return (s[0].w[b>>6]>>(b&63))&1;}
// returns 1 if chain (closure has CT=0 everywhere), 0 if witness found, -1 overflow
static long visited;
static int ischain(const P*v){
  P st[4];Bs(st,v);for(int it=0;it<120;it++)D0(st);
  static long *usedidx=0;static long nused=0;if(!usedidx)usedidx=malloc(sizeof(long)*HS);for(long u=0;u<nused;u++)tab[usedidx[u]].used=0;nused=0;long qh=0,qt=0;visited=0;
  #define PUSH(X) do{uint64_t h=hsh(X)&(HS-1);for(;;){if(!tab[h].used){tab[h].used=1;usedidx[nused++]=h;memcpy(tab[h].s,X,sizeof(P)*4);memcpy(&queue[4*qt],X,sizeof(P)*4);qt++;visited++;break;}if(!memcmp(tab[h].s,X,sizeof(P)*4))break;h=(h+1)&(HS-1);} }while(0)
  if(ctbit(st))return 0;PUSH(st);
  while(qh<qt){if(qt>HS/2)return -1;P cur[4];memcpy(cur,&queue[4*qh],sizeof(P)*4);qh++;
    for(int d=0;d<2;d++){P nx[4];memcpy(nx,cur,sizeof(P)*4);Dd(nx,d);if(ctbit(nx))return 0;PUSH(nx);}}
  return 1;}
static void cls(P*st,const P*v){Bs(st,v);for(int it=0;it<120;it++)D0(st);}
// rank of up to K class vectors (each 4*NW words)
static int rankv(uint64_t V[][4*NW],int K){int r=0;for(int col=0;col<4*NW*64&&r<K;col++){int wi=col>>6;uint64_t bm=1ULL<<(col&63);int p=-1;for(int i=r;i<K;i++)if(V[i][wi]&bm){p=i;break;}if(p<0)continue;
  if(p!=r)for(int k=0;k<4*NW;k++){uint64_t t=V[p][k];V[p][k]=V[r][k];V[r][k]=t;}
  for(int i=0;i<K;i++)if(i!=r&&(V[i][wi]&bm))for(int k=0;k<4*NW;k++)V[i][k]^=V[r][k];r++;}return r;}
static int pdeg(const P*a){for(int i=NW-1;i>=0;i--)if(a->w[i])return i*64+63-__builtin_clzll(a->w[i]);return -1;}
static void pmodp(P*a,const P*b){int db=pdeg(b);for(;;){int da=pdeg(a);if(da<db||da<0)return;P t;pz(&t);pshl(&t,b,da-db);pxor(a,&t);}}
static int sqfree(void){ // R = det(I+M) = sum of charpoly coefs incl leading 1 (t=1)
  P R;pz(&R);for(int k=0;k<4;k++)pxor(&R,&coef[k]);pset(&R,0); // t^4 term coef 1
  if(!pnz(&R))return 0;
  // R' : bit positions are (e+OFF); derivative: e*y^(e-1); e odd survive. use raw bit index b=e+OFF, OFF even so parity same
  P d;pz(&d);for(int i=0;i<NW;i++){uint64_t x=R.w[i];while(x){int k=__builtin_ctzll(x);x&=x-1;int b=i*64+k;if((b-OFF)&1){int nb=b-1;d.w[nb>>6]^=1ULL<<(nb&63);}}}
  if(!pnz(&d))return 0;
  P a=R,b=d; // gcd on raw bitsets (common y-power factor irrelevant: y does not divide... treat as polys in bit index)
  // strip trailing zeros (powers of y)
  while(pnz(&b)){pmodp(&a,&b);P t=a;a=b;b=t;}
  // a = gcd times y^k ; remove y factors
  int lo=0;for(int i=0;i<NW;i++)if(a.w[i]){lo=i*64+__builtin_ctzll(a.w[i]);break;}
  return pdeg(&a)-lo==0;
}

// ---- a.e.-chain test along steps s=2^e*M ----
#define NSMAX 200000
static P *SS; static int nS; static int *Tr; // transitions Tr[2*i+d]
#define HB (1<<19)
static uint64_t *hk; static int *hv;
static int sid(const P*x){uint64_t h=hsh(x);uint64_t k=h&(HB-1);for(;;){if(hv[k]<0){if(nS>=NSMAX)return -1;memcpy(&SS[4*nS],x,sizeof(P)*4);hv[k]=nS;hk[k]=h;Tr[2*nS]=Tr[2*nS+1]=-2;return nS++;}if(hk[k]==h&&!memcmp(&SS[4*hv[k]],x,sizeof(P)*4))return hv[k];k=(k+1)&(HB-1);}}
static int tr(int i,int d){if(Tr[2*i+d]!=-2)return Tr[2*i+d];P x[4];memcpy(x,&SS[4*i],sizeof(P)*4);Dd(x,d);int j=sid(x);Tr[2*i+d]=j;return j;}
static int ct(int i){return ctbit(&SS[4*i]);}
// density test: start descent-state x0 (index), odd M. nodes (x,carry). returns 1 if positive density of anticommutation, 0 if density zero (a.e.-chain), -1 overflow
static int *gid; static int *gx,*gc,*ga,*gb; 
static int flushct(int x,int c){while(c){x=tr(x,c&1);if(x<0)return -1;c>>=1;}return ct(x);}
static int posdens(int x0,int M){
  // BFS over nodes
  int cap=400000;static int*node=0,*adj0,*adj1;if(!node){node=malloc(sizeof(int)*cap*2);adj0=malloc(sizeof(int)*cap);adj1=malloc(sizeof(int)*cap);}
  // hash nodes by x*(2M)+c via simple map array keyed on (x,c): use open addressing
  static int *mk=0;static long mcap=1<<20;if(!mk)mk=malloc(sizeof(int)*mcap);
  for(long t=0;t<mcap;t++)mk[t]=-1;
  int nn=0;
  #define KEY(x,c) ((((long)(x))*131+(c))*2654435761UL % mcap)
  #define GETN(x,c,res) do{long k=KEY(x,c);for(;;){if(mk[k]<0){mk[k]=nn;node[2*nn]=x;node[2*nn+1]=c;res=nn++;break;}if(node[2*mk[k]]==x&&node[2*mk[k]+1]==c){res=mk[k];break;}k=(k+1)%mcap;}}while(0)
  int r0;GETN(x0,0,r0);
  for(int q=0;q<nn;q++){if(nn>cap-4)return -1;int x=node[2*q],c=node[2*q+1];
    for(int b=0;b<2;b++){int cc=c+b*M;int bit=cc&1;cc>>=1;int y=tr(x,bit);if(y<0)return -1;int r;GETN(y,cc,r);if(b)adj1[q]=r;else adj0[q]=r;}}
  // bottom SCCs via Tarjan (iterative-ish small recursion ok for small graphs)
  static int *idx=0,*low,*onst,*stk,*comp;if(!idx){idx=malloc(sizeof(int)*cap);low=malloc(sizeof(int)*cap);onst=malloc(sizeof(int)*cap);stk=malloc(sizeof(int)*cap);comp=malloc(sizeof(int)*cap);}
  for(int i=0;i<nn;i++){idx[i]=-1;onst[i]=0;comp[i]=-1;}
  int counter=0,sp=0,nc=0;
  // iterative Tarjan
  static int *cs=0,*ci;if(!cs){cs=malloc(sizeof(int)*cap);ci=malloc(sizeof(int)*cap);}
  for(int s0=0;s0<nn;s0++){if(idx[s0]>=0)continue;int csp=0;cs[csp]=s0;ci[csp]=0;idx[s0]=low[s0]=counter++;stk[sp++]=s0;onst[s0]=1;
    while(csp>=0){int v=cs[csp];if(ci[csp]<2){int w=ci[csp]==0?adj0[v]:adj1[v];ci[csp]++;
        if(idx[w]<0){idx[w]=low[w]=counter++;stk[sp++]=w;onst[w]=1;csp++;cs[csp]=w;ci[csp]=0;}
        else if(onst[w]&&idx[w]<low[v])low[v]=idx[w];}
      else{if(low[v]==idx[v]){int w;do{w=stk[--sp];onst[w]=0;comp[w]=nc;}while(w!=v);nc++;}
        csp--;if(csp>=0){int u=cs[csp];if(low[v]<low[u])low[u]=low[v];}}}}
  // bottom components: no edge leaving
  static char *isb=0,*has1;if(!isb){isb=malloc(cap);has1=malloc(cap);}
  for(int c=0;c<nc;c++){isb[c]=1;has1[c]=0;}
  for(int v=0;v<nn;v++){if(comp[adj0[v]]!=comp[v]||comp[adj1[v]]!=comp[v])isb[comp[v]]=0;}
  for(int v=0;v<nn;v++)if(isb[comp[v]]){int f=flushct(node[2*v],node[2*v+1]);if(f<0)return -1;if(f)has1[comp[v]]=1;}
  for(int c=0;c<nc;c++)if(isb[c]&&!has1[c])return 0; // a bottom class with f==0 everywhere -> positive-probability region of density 0? 
  return 1;
}
int main(int argc,char**argv){
  int D=atoi(argv[1]);int W=atoi(argv[2]);rs^=atol(argv[3])*2654435761ULL;int mmin=atoi(argv[4]);
  SS=malloc(sizeof(P)*4*NSMAX);Tr=malloc(sizeof(int)*2*NSMAX);hk=malloc(sizeof(uint64_t)*HB);hv=malloc(sizeof(int)*HB);
  for(;;){circuit(D);charpoly();if(!sqfree())continue;
    static uint64_t V[80][4*NW];int K=0;
    for(int g=1;g<=2;g++)for(int i=0;i<4;i++)for(int j=0;j<4;j++){P v[4];for(int a=0;a<4;a++)pz(&v[a]);pset(&v[i],0);pset(&v[j],g);P st[4];cls(st,v);memcpy(V[K++],st,sizeof(st));}
    for(int i=0;i<4;i++){P v[4];for(int a=0;a<4;a++)pz(&v[a]);pset(&v[i],0);P st[4];cls(st,v);memcpy(V[K++],st,sizeof(st));}
    if(rankv(V,K)<mmin)continue;break;}
  int Ms[4]={1,3,7,15};long tested=0,bad=0,ovf=0;
  for(int w=1;w<=W;w++){long tot=1L<<(4*w);
    for(long code=0;code<tot;code++){int c0=code&15,cl=(code>>(4*(w-1)))&15;if(!c0||!cl)continue;
      P v[4];for(int a=0;a<4;a++)pz(&v[a]);for(int c=0;c<w;c++){int b=(code>>(4*c))&15;for(int a=0;a<4;a++)if(b>>a&1)pset(&v[a],c);}
      for(long t=0;t<HB;t++)hv[t]=-1;nS=0;
      P st[4];Bs(st,v);for(int it=0;it<120;it++)D0(st);int x=sid(st);
      // zero-orbit sigma_e
      int seen_e[512];int ne=0;int cur=x;
      for(int e=0;e<400;e++){int dup=0;for(int k=0;k<ne;k++)if(seen_e[k]==cur){dup=1;break;}if(dup)break;seen_e[ne++]=cur;cur=tr(cur,0);if(cur<0){ovf++;break;}}
      int verdict=1;
      for(int k=0;k<ne&&verdict==1;k++)for(int mi=0;mi<4&&verdict==1;mi++){int r=posdens(seen_e[k],Ms[mi]);if(r<0){verdict=-1;}else if(r==0)verdict=0;}
      tested++;if(verdict==0){bad++;printf("a.e.-CHAIN candidate width %d code %lx\n",w,code);}if(verdict<0)ovf++;
    }
    printf("width %d: tested %ld, a.e.-chain candidates %ld, overflow %ld\n",w,tested,bad,ovf);fflush(stdout);}
  return 0;}
