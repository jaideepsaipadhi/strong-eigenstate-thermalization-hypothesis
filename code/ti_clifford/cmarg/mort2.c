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
// ===== linear a.e.-chain test (section 96) =====
#define NWV (4*NW)
#define KMAX 128
typedef unsigned __int128 C;
static inline int ctz128(C x){uint64_t l=(uint64_t)x;return l?__builtin_ctzll(l):64+__builtin_ctzll((uint64_t)(x>>64));}
static inline int par(C x){return __builtin_parityll((uint64_t)x)^__builtin_parityll((uint64_t)(x>>64));}
#define ONE ((C)1)
typedef struct{uint64_t w[NWV];} Vt;
static Vt Bv[KMAX]; static int piv[KMAX]; static Vt Ech[KMAX]; static C Ecomb[KMAX]; static int kdim;
// reduce vector against echelon; returns coords bitmask if in span (rem zero) else sets *rem
static C reduce(Vt*x){C c=0;for(int i=0;i<kdim;i++){int p=piv[i];if((x->w[p>>6]>>(p&63))&1){for(int j=0;j<NWV;j++)x->w[j]^=Ech[i].w[j];c^=Ecomb[i];}}return c;}
static int isz(const Vt*x){for(int j=0;j<NWV;j++)if(x->w[j])return 0;return 1;}
static int addvec(const Vt*v){Vt x=*v;C c=reduce(&x);if(isz(&x))return 0;if(kdim>=KMAX)return -1;
  int p=-1;for(int j=0;j<NWV&&p<0;j++)if(x.w[j])p=j*64+__builtin_ctzll(x.w[j]);
  // keep echelon: eliminate p from earlier rows
  Bv[kdim]=*v;C comb=c^(ONE<<kdim);
  for(int i=0;i<kdim;i++)if((Ech[i].w[p>>6]>>(p&63))&1){for(int j=0;j<NWV;j++)Ech[i].w[j]^=x.w[j];Ecomb[i]^=comb;}
  Ech[kdim]=x;Ecomb[kdim]=comb;piv[kdim]=p;kdim++;return 1;}
static C A[2][KMAX]; // A[d][j] = coords of D_d(Bv[j])
static C ctrow; // functional CT in coords
static int span(const Vt*x0){kdim=0;if(addvec(x0)<0)return -1;
  for(int j=0;j<kdim;j++)for(int d=0;d<2;d++){Vt y=Bv[j];Dd((P*)y.w,d);if(addvec(&y)<0)return -1;}
  for(int j=0;j<kdim;j++){for(int d=0;d<2;d++){Vt y=Bv[j];Dd((P*)y.w,d);A[d][j]=reduce(&y);}
    if(ctbit((P*)Bv[j].w))ctrow|=ONE<<j;}
  return kdim;}
static inline C app(int d,C x){C r=0;while(x){int j=ctz128(x);x&=x-1;r^=A[d][j];}return r;}
// functional l composed with A_d: (l∘A)(e_j)=l·A[d][j]
static inline C comp(C l,int d){C r=0;for(int j=0;j<kdim;j++)if(par(l&A[d][j]))r|=ONE<<j;return r;}
// row-reduced functional sets
typedef struct{C r[KMAX];int n;} FS;
static int fsadd(FS*f,C l){for(int i=0;i<f->n;i++){C hb=f->r[i]&-f->r[i];if(l&hb)l^=f->r[i];}if(!l)return 0;
  C hb=l&-l;for(int i=0;i<f->n;i++)if(f->r[i]&hb)f->r[i]^=l;f->r[f->n++]=l;return 1;}
static C qval(const FS*f,C x){C q=0;for(int i=0;i<f->n;i++)if(par(f->r[i]&x))q|=ONE<<i;return q;}
#define MM 16
static FS U[MM];
// returns 1 if positive density of anticommutation along step M from x (carry 0), 0 if a.e.-chain, -1 overflow
#define QN (1<<20)
static C qk[QN];static int qc[QN];static C qrep[QN];static int nq;static int *ht;static int *succ0,*succ1;
static int getn(C x,int c){C q=qval(&U[c],x);uint64_t h=(((uint64_t)q^(uint64_t)(q>>64)*31)*0x9E3779B97F4A7C15ULL^(uint64_t)c*0xBF58476D1CE4E5B9ULL)>>40;h&=(1<<22)-1;
  for(;;){int i=ht[h];if(i<0){if(nq>=QN)return -1;qk[nq]=q;qc[nq]=c;qrep[nq]=x;ht[h]=nq;return nq++;}if(qk[i]==q&&qc[i]==c)return i;h=(h+1)&((1<<22)-1);}}
static void buildU(int M){
  for(int c=0;c<M;c++){U[c].n=0;C l=ctrow;int cc=c;// flush: feed remaining carry bits
    // functional ct∘D_{bits}: compose in reverse
    int bits[8],nb=0;while(cc){bits[nb++]=cc&1;cc>>=1;}
    for(int i=nb-1;i>=0;i--)l=comp(l,bits[i]);fsadd(&U[c],l);}
  for(int ch=1;ch;){ch=0;for(int c=0;c<M;c++)for(int b=0;b<2;b++){int cc=c+b*M;int bit=cc&1;cc>>=1;
      FS t=U[cc];for(int i=0;i<t.n;i++)if(fsadd(&U[c],comp(t.r[i],bit)))ch=1;}}}
static int aetest(C x0,int M){
  for(int i=0;i<(1<<22);i++)ht[i]=-1;nq=0;
  // starts: zero-orbit under D0 in quotient (carry 0)
  int s=getn(x0,0);if(s<0)return -1;C x=x0;
  for(int e=0;e<4096;e++){x=app(0,x);int n0=nq;int r=getn(x,0);if(r<0)return -1;if(nq==n0)break;}
  for(int i=0;i<nq;i++){for(int b=0;b<2;b++){int cc=qc[i]+b*M;int bit=cc&1;cc>>=1;int r=getn(app(bit,qrep[i]),cc);if(r<0)return -1;if(b)succ1[i]=r;else succ0[i]=r;}}
  // reverse reachability to zero nodes
  static char *good=0;if(!good)good=malloc(QN);for(int i=0;i<nq;i++)good[i]=(qk[i]==0);
  for(int ch=1;ch;){ch=0;for(int i=0;i<nq;i++)if(!good[i]&&(good[succ0[i]]||good[succ1[i]])){good[i]=1;ch=1;}}
  for(int i=0;i<nq;i++)if(!good[i])return 1;
  return 0;}

// injectivity certificate: all quotient maps Q_c -> Q_c' injective and x0 notin U_0  => positive density (sec 96 Lemma)
static int injcert(C x0,int M){
  if(qval(&U[0],x0)==0)return 0; // exact chain at e=0
  for(int c=0;c<M;c++)for(int b=0;b<2;b++){int cc=c+b*M;int bit=cc&1;cc>>=1;
    FS t;t.n=0;for(int i=0;i<U[cc].n;i++)fsadd(&t,comp(U[cc].r[i],bit));
    if(t.n!=U[c].n)return -2;}
  return 1;}

// sec 96 certificate: U_c=0 for all c, A0,A1 bijective on R_inf, x0 in R_inf, x0!=0  => every path stays nonzero => positive density
static int rinfcert(C x0,int M){
  for(int c=0;c<M;c++)if(U[c].n!=kdim)return -2;
  FS R;R.n=0;for(int j=0;j<kdim;j++)fsadd(&R,ONE<<j); // column space basis (vectors in coords) -- reuse FS as vector echelon
  for(int it=0;it<200;it++){FS N;N.n=0;for(int i=0;i<R.n;i++)for(int d=0;d<2;d++)fsadd(&N,app(d,R.r[i]));if(N.n==R.n){R=N;break;}R=N;}
  {int rk[2];for(int d=0;d<2;d++){FS N;N.n=0;for(int i=0;i<R.n;i++)fsadd(&N,app(d,R.r[i]));rk[d]=N.n;}static int pr=0;if(pr++<3)printf("dimR %d rkA0 %d rkA1 %d (W %d)\n",R.n,rk[0],rk[1],kdim);if(rk[0]!=R.n||rk[1]!=R.n)return -3;}
  FS T=R;if(fsadd(&T,x0))return -4;
  if(!x0)return 0;
  return 1;}

// min-ideal certificate (sec 96): find word P, BFS over subspaces Im(QP) checking A0,A1 injective on each; then Px!=0 => positive density
typedef struct{C r[KMAX];int n;} SS_;
static int canon(SS_*S){ // full reduce rows to RREF by lowest bit pivots, sort
  FS t;t.n=0;for(int i=0;i<S->n;i++)fsadd(&t,S->r[i]);
  for(int i=0;i<t.n;i++)for(int j=0;j<t.n;j++)if(i!=j){C hb=t.r[j]&-t.r[j];if(t.r[i]&hb)t.r[i]^=t.r[j];}
  for(int i=1;i<t.n;i++)for(int j=i;j>0&&(t.r[j]&-t.r[j])<(t.r[j-1]&-t.r[j-1]);j--){C z=t.r[j];t.r[j]=t.r[j-1];t.r[j-1]=z;}
  S->n=t.n;for(int i=0;i<t.n;i++)S->r[i]=t.r[i];return t.n;}
#define SMAX 200000
static SS_ *Sl;static int nSl;static uint64_t *Sh;static int *Sht;
static uint64_t shash(const SS_*S){uint64_t h=1469598103934665603ULL;for(int i=0;i<S->n;i++){h^=(uint64_t)S->r[i];h*=1099511628211ULL;h^=(uint64_t)(S->r[i]>>64);h*=1099511628211ULL;}return h;}
static int sget(const SS_*S){uint64_t h=shash(S);uint64_t k=h&((1<<20)-1);for(;;){int i=Sht[k];if(i<0){if(nSl>=SMAX)return -1;Sl[nSl]=*S;Sh[nSl]=h;Sht[k]=nSl;return nSl++;}if(Sh[i]==h&&!memcmp(&Sl[i],S,sizeof(int)+0)&&Sl[i].n==S->n&&!memcmp(Sl[i].r,S->r,sizeof(C)*S->n))return i;k=(k+1)&((1<<20)-1);}}
static int rstar,nfam;static int ppd=0;static void pp_done(void){if(!ppd){printf("\n");ppd=1;}}
static int mincert_setup(void){ // returns r* or -1
  if(!Sl){Sl=malloc(sizeof(SS_)*SMAX);Sh=malloc(8*SMAX);Sht=malloc(sizeof(int)<<20);}
  for(int i=0;i<(1<<20);i++)Sht[i]=-1;nSl=0;
  SS_ S;S.n=0;for(int j=0;j<kdim;j++)S.r[S.n++]=ONE<<j;
  for(int t=0;t<20000;t++){int d=rnd()&1;for(int i=0;i<S.n;i++)S.r[i]=app(d,S.r[i]);if(t%50==49)canon(&S);}
  canon(&S);fprintf(stderr,"rank after 20000: %d\n",S.n);
  for(;;){int dropped=0;
    for(int L=1;L<=9&&!dropped;L++)for(int w=0;w<(1<<L)&&!dropped;w++){SS_ N=S;for(int t=0;t<L;t++){int d=(w>>t)&1;for(int i=0;i<N.n;i++)N.r[i]=app(d,N.r[i]);}canon(&N);if(N.n<S.n){S=N;dropped=1;}}
    if(!dropped)break;if(!ppd)fprintf(stderr,"%d ",S.n);if(!S.n)break;}
  if(!ppd){printf("greedy min rank %d\n",S.n);ppd=1;}
  canon(&S);
  restart: rstar=S.n;if(!rstar)return 0;
  for(int i=0;i<(1<<20);i++)Sht[i]=-1;nSl=0;
  if(sget(&S)<0)return -1;
  for(int q=0;q<nSl;q++){for(int d=0;d<2;d++){SS_ N;N.n=0;for(int i=0;i<Sl[q].n;i++)N.r[N.n++]=app(d,Sl[q].r[i]);canon(&N);if(N.n<rstar){S=N;fprintf(stderr,"[%d after %d]",N.n,nSl);goto restart;}if(sget(&N)<0)return -1;}}
  nfam=nSl;return rstar;}
// x0 positive-density iff some reachable product P in min ideal has Px0!=0. Check: exists family member that is image of P with P x0 != 0:
// simpler sufficient: random walk from x0 for 4000 steps stays nonzero -> the product along it is in min ideal (rank r*) w.h.p.; verify rank of that product == r*.
static int xcert(C x0){C x=x0;SS_ S;S.n=0;for(int j=0;j<kdim;j++)S.r[S.n++]=ONE<<j;
  for(int it=0;it<4000;it++){int d=rnd()&1;x=app(d,x);SS_ N;N.n=0;for(int i=0;i<S.n;i++)N.r[N.n++]=app(d,S.r[i]);canon(&N);S=N;}
  return x!=0 && S.n==rstar;}

// sec 97: V_inv = stable image of D0 on W. Check D1(V_inv) subset V_inv, D0,D1 injective on V_inv, x0 in V_inv.
static int vinvcert(C x0,int*dimv){
  FS R;R.n=0;for(int j=0;j<kdim;j++)fsadd(&R,ONE<<j);
  for(int it=0;it<300;it++){FS N;N.n=0;for(int i=0;i<R.n;i++)fsadd(&N,app(0,R.r[i]));int st=(N.n==R.n);R=N;if(st)break;}
  *dimv=R.n;
  FS T=R;if(fsadd(&T,x0))return -6; // x0 not in V_inv
  FS N1;N1.n=0;for(int i=0;i<R.n;i++){C y=app(1,R.r[i]);FS T2=R;if(fsadd(&T2,y))return -7;fsadd(&N1,y);}
  if(N1.n!=R.n)return -8;
  return x0?1:0;}

static void inter(FS*out,const FS*a,const FS*b){ // intersection of spans via Zassenhaus-lite: brute using kernel of [a;b]
  // vectors as C over k coords; find combos of a rows equal to combos of b rows
  int na=a->n,nb=b->n;C rows[2*KMAX];C tag[2*KMAX];C tagb[2*KMAX];int n=0;
  for(int i=0;i<na;i++){rows[n]=a->r[i];tag[n]=a->r[i];tagb[n]=0;n++;}
  for(int i=0;i<nb;i++){rows[n]=b->r[i];tag[n]=0;tagb[n]=1;n++;}
  // eliminate on rows; track tag (a-part value)
  out->n=0;int used[2*KMAX]={0};
  for(int i=0;i<n;i++){ // reduce row i against earlier pivot rows
    for(int j=0;j<i;j++)if(used[j]){C hb=rows[j]&-rows[j];if(rows[i]&hb){rows[i]^=rows[j];tag[i]^=tag[j];}}
    if(rows[i]){used[i]=1;}else if(tag[i])fsadd(out,tag[i]);}
  (void)tagb;}
static int corecert(C x0,int*dc){
  FS Cc;Cc.n=0;for(int j=0;j<kdim;j++)fsadd(&Cc,ONE<<j);
  for(int it=0;it<500;it++){FS I0,I1,t,u;I0.n=I1.n=0;for(int i=0;i<Cc.n;i++){fsadd(&I0,app(0,Cc.r[i]));fsadd(&I1,app(1,Cc.r[i]));}
    inter(&t,&Cc,&I0);inter(&u,&t,&I1);int st=(u.n==Cc.n);Cc=u;if(st)break;}
  *dc=Cc.n;FS T=Cc;if(fsadd(&T,x0))return -9;return x0?1:0;}

// Mort_F: largest invariant subspace in ker F, F random word of length L. Work with functionals: ann = span{ l∘F∘Q }.
static int mortF(C x0,int L,int*dm){
  // F as matrix: rows = coords of F e_j ; functionals of ker F: f_i(x)= i-th coord of F x  => functional row i of F^T
  C Fc[KMAX];for(int j=0;j<kdim;j++)Fc[j]=ONE<<j;
  for(int t=0;t<L;t++){int d=rnd()&1;for(int j=0;j<kdim;j++)Fc[j]=app(d,Fc[j]);}
  FS Ann;Ann.n=0;for(int i=0;i<kdim;i++){C l=0;for(int j=0;j<kdim;j++)if((Fc[j]>>i)&1)l|=ONE<<j;fsadd(&Ann,l);}
  for(int ch=1;ch;){ch=0;FS t=Ann;for(int i=0;i<t.n;i++)for(int d=0;d<2;d++)if(fsadd(&Ann,comp(t.r[i],d)))ch=1;}
  *dm=kdim-Ann.n; return qval(&Ann,x0)!=0; }
int main(int argc,char**argv){
  int D=atoi(argv[1]);int W=atoi(argv[2]);rs^=atol(argv[3])*2654435761ULL;int mmin=atoi(argv[4]);
  ht=malloc(sizeof(int)<<22);succ0=malloc(sizeof(int)*QN);succ1=malloc(sizeof(int)*QN);
  for(;;){circuit(D);charpoly();if(!sqfree())continue;
    static uint64_t V[80][4*NW];int K=0;
    for(int g=1;g<=2;g++)for(int i=0;i<4;i++)for(int j=0;j<4;j++){P v[4];for(int a=0;a<4;a++)pz(&v[a]);pset(&v[i],0);pset(&v[j],g);P st[4];cls(st,v);memcpy(V[K++],st,sizeof(st));}
    for(int i=0;i<4;i++){P v[4];for(int a=0;a<4;a++)pz(&v[a]);pset(&v[i],0);P st[4];cls(st,v);memcpy(V[K++],st,sizeof(st));}
    int m=rankv(V,K);if(m<mmin)continue;fprintf(stderr,"m'=%d\n",m);break;}
  int Ms[4]={1,3,7,15};long tested=0,bad[4]={0},ovf=0;int maxk=0,maxq=0;
  for(int w=1;w<=W;w++){long tot=1L<<(4*w);
    for(long code=0;code<tot;code++){int c0=code&15,cl=(code>>(4*(w-1)))&15;if(!c0||!cl)continue;
      P v[4];for(int a=0;a<4;a++)pz(&v[a]);for(int c=0;c<w;c++){int b=(code>>(4*c))&15;for(int a=0;a<4;a++)if(b>>a&1)pset(&v[a],c);}
      Vt x;cls((P*)x.w,v);ctrow=0;int k=span(&x);tested++;if(k<0){ovf++;continue;}if(k>maxk)maxk=k;
      C x0=reduce(&x);// coords
      {static int setup=0;static int rs_;if(!setup){setup=1;}}
      if(tested==1){int r=mincert_setup();printf("min-ideal cert: r*=%d family %d (neg=fail)\n",r,nSl);fflush(stdout);exit(0);}if(0){for(int L=50;L<=6400;L*=2){int dm;int o=mortF(x0,L,&dm);printf("code %lx L=%d dim Mort_F=%d x0 outside=%d\n",code,L,dm,o);}}{int dv;int r=corecert(x0,&dv);static long cnt[10];cnt[r<0?-r:r]++;if(r!=1&&cnt[r<0?-r:r]<=3)printf("code %lx vinv fail %d dimV %d\n",code,r,dv);static int mxd=0;if(dv>mxd){mxd=dv;}if(code==tot-1)printf("  V_inv cert: ok %ld, fail9 %ld fail7 %ld fail8 %ld, max dimV %d\n",cnt[1],cnt[9],cnt[7],cnt[8],mxd);}
      continue;
      for(int mi=0;mi<4;mi++){buildU(Ms[mi]);int r;{int uz=1;for(int c=0;c<Ms[mi];c++)if(U[c].n!=kdim)uz=0;int rr=mincert_setup();if(tested<=2&&mi==0)printf("r*=%d family %d uz %d\n",rr,nfam,uz);r=(!uz||rr<=0)?-2:(xcert(x0)?1:-2);}if(r<-1){static long why[8];why[-r]++;if(tested==1)printf("fail code %d\n",r);r=-1;}if(nq>maxq)maxq=nq;if(r<0)ovf++;else if(r==0){bad[mi]++;if(bad[mi]<=3)printf("a.e.-chain M=%d width %d code %lx\n",Ms[mi],w,code);}}
    }
    printf("width %d: tested %ld | a.e.-chains M=1:%ld M=3:%ld M=7:%ld M=15:%ld | ovf %ld | max dim %d max quotient nodes %d\n",w,tested,bad[0],bad[1],bad[2],bad[3],ovf,maxk,maxq);fflush(stdout);}
  return 0;}
