// Ensemble marginal test for TI Clifford classes, q=2 (r=4). Laurent polys over F2 as 1024-bit sets, offset OFF.
#include <stdio.h>
#include <math.h>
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
  if(getenv("MDIRECT")){FILE*f=fopen(getenv("MDIRECT"),"r");for(int a=0;a<4;a++)for(int c=0;c<4;c++)pz(&M[a][c]);
    int a,c,n;while(fscanf(f,"%d %d %d",&a,&c,&n)==3){for(int k=0;k<n;k++){int e;if(fscanf(f,"%d",&e)!=1)exit(3);pset(&M[a][c],e);}}fclose(f);return;}
  if(getenv("LAYERS")){FILE*f=fopen(getenv("LAYERS"),"r");if(fscanf(f,"D %d\n",&D)!=1)exit(2);for(int l=0;l<D;l++){char b[32];if(fscanf(f,"%16s %d %d\n",b,&sh[l][0],&sh[l][1])!=3)exit(2);for(int i=0;i<16;i++)A[l][i/4][i%4]=b[i]-'0';}fclose(f);goto build;}
  for(;;){int tot=0;for(int l=0;l<D;l++){randsp(A[l]);for(int q=0;q<2;q++){sh[l][q]=(int)(rnd()%3)-1;tot+=sh[l][q];}}if(tot==0)break;}
  build:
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
#define KMAX 512
#define NWC 8
struct C{uint64_t w[NWC];
  C(){for(int i=0;i<NWC;i++)w[i]=0;}
  C(int v){for(int i=0;i<NWC;i++)w[i]=0;w[0]=(uint64_t)(int64_t)v;if(v<0)for(int i=1;i<NWC;i++)w[i]=~0ULL;}
  explicit operator bool()const{for(int i=0;i<NWC;i++)if(w[i])return true;return false;}
  explicit operator uint64_t()const{return w[0];}
  bool operator!()const{return !(bool)*this;}
  C operator&(const C&o)const{C r;for(int i=0;i<NWC;i++)r.w[i]=w[i]&o.w[i];return r;}
  C operator|(const C&o)const{C r;for(int i=0;i<NWC;i++)r.w[i]=w[i]|o.w[i];return r;}
  C operator^(const C&o)const{C r;for(int i=0;i<NWC;i++)r.w[i]=w[i]^o.w[i];return r;}
  C&operator&=(const C&o){for(int i=0;i<NWC;i++)w[i]&=o.w[i];return *this;}
  C&operator|=(const C&o){for(int i=0;i<NWC;i++)w[i]|=o.w[i];return *this;}
  C&operator^=(const C&o){for(int i=0;i<NWC;i++)w[i]^=o.w[i];return *this;}
  bool operator==(const C&o)const{for(int i=0;i<NWC;i++)if(w[i]!=o.w[i])return false;return true;}
  bool operator!=(const C&o)const{return !(*this==o);}
  C operator<<(int k)const{C r;int ws=k/64,bs=k%64;for(int i=NWC-1;i>=0;i--){int j=i-ws;if(j<0)continue;uint64_t v=w[j]<<bs;if(bs&&j-1>=0)v|=w[j-1]>>(64-bs);r.w[i]=v;}return r;}
  C operator>>(int k)const{C r;int ws=k/64,bs=k%64;for(int i=0;i<NWC;i++){int j=i+ws;if(j>=NWC)continue;uint64_t v=w[j]>>bs;if(bs&&j+1<NWC)v|=w[j+1]<<(64-bs);r.w[i]=v;}return r;}
  C operator-()const{C r;uint64_t c=1;for(int i=0;i<NWC;i++){uint64_t x=~w[i];r.w[i]=x+c;c=(c&&r.w[i]==0);}return r;}
  C operator-(int one)const{C r=*this;for(int i=0;i<NWC;i++){if(r.w[i]){r.w[i]--;break;}r.w[i]=~0ULL;}return r;}
};
static inline int ctz128(const C&x){for(int i=0;i<NWC;i++)if(x.w[i])return 64*i+__builtin_ctzll(x.w[i]);return 64*NWC;}
static inline int par(const C&x){int p=0;for(int i=0;i<NWC;i++)p^=__builtin_parityll(x.w[i]);return p;}
static inline int operator&(const C&x,int b){return (int)(x.w[0]&(uint64_t)b);}
static inline uint64_t chash(const C&x){uint64_t h=0;for(int i=0;i<NWC;i++)h=h*1000003ULL^x.w[i];return h;}
#define ONE (C(1))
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
static int spanlist(Vt*L,int n){kdim=0;for(int i=0;i<n;i++)if(addvec(&L[i])<0)return -1;
  for(int j=0;j<kdim;j++)for(int d=0;d<2;d++){Vt y=Bv[j];Dd((P*)y.w,d);if(addvec(&y)<0)return -1;}
  ctrow=0;for(int j=0;j<kdim;j++){for(int d=0;d<2;d++){Vt y=Bv[j];Dd((P*)y.w,d);A[d][j]=reduce(&y);}if(ctbit((P*)Bv[j].w))ctrow|=ONE<<j;}
  return kdim;}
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
static int getn(C x,int c){C q=qval(&U[c],x);uint64_t h=((chash(q))*0x9E3779B97F4A7C15ULL^(uint64_t)c*0xBF58476D1CE4E5B9ULL)>>40;h&=(1<<22)-1;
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


// ===== sec 100: pumping-clique certificate via matrix powers =====
typedef struct{C c[KMAX];} Mx; // columns
static void mmul(Mx*r,const Mx*X,const Mx*Y){Mx t;for(int j=0;j<kdim;j++){C v=0,y=Y->c[j];while(y){int i=ctz128(y);y&=y-1;v^=X->c[i];}t.c[j]=v;}*r=t;}
static void mid(Mx*r){for(int j=0;j<kdim;j++)r->c[j]=ONE<<j;}
static C mapp(const Mx*X,C y){C v=0;while(y){int i=ctz128(y);y&=y-1;v^=X->c[i];}return v;}
// bignum exponent
#define BW 128
typedef struct{uint64_t w[BW];} Bn;
static void bset(Bn*b,uint64_t v){memset(b,0,sizeof *b);b->w[0]=v;}
static void bmulsmall_pow2m1(Bn*b,int d){ // b *= (2^d - 1) = (b<<d) - b
  Bn s;memset(&s,0,sizeof s);int ws=d/64,bs=d%64;for(int i=BW-1;i>=0;i--){uint64_t v=0;int k=i-ws;if(k>=0){v=b->w[k]<<bs;if(bs&&k-1>=0)v|=b->w[k-1]>>(64-bs);}s.w[i]=v;}
  uint64_t br=0;for(int i=0;i<BW;i++){uint64_t a=s.w[i],x=b->w[i];uint64_t r=a-x-br;br=(a<x)||(a-x<br);s.w[i]=r;}*b=s;}
static void bsubsmall(Bn*r,const Bn*b,uint64_t v){*r=*b;uint64_t br=v;for(int i=0;i<BW&&br;i++){uint64_t a=r->w[i];r->w[i]=a-br;br=(a<br);}}
static void maddsmall(Bn*r,const Bn*b,uint64_t v){*r=*b;uint64_t c=v;for(int i=0;i<BW&&c;i++){uint64_t a=r->w[i]+c;c=(a<c);r->w[i]=a;}}
static void mpow(Mx*r,const Mx*A,const Bn*e){Mx base=*A;mid(r);int top=BW*64-1;while(top>=0&&!((e->w[top>>6]>>(top&63))&1))top--;
  for(int i=0;i<=top;i++){if((e->w[i>>6]>>(i&63))&1)mmul(r,r,&base);mmul(&base,&base,&base);}}
static Mx A0,A1;
static void wordmat(Mx*r,uint64_t bits,int nb){mid(r);for(int i=0;i<nb;i++){Mx*D=((bits>>i)&1)?&A1:&A0;mmul(r,D,r);}}
#define KK 1024
static Mx Qk[KK+1],Bg;static C ellk[KK+1];static FS Zk[KK+1];static Mx P0g;
static void pumpprep(void){
  for(int j=0;j<kdim;j++){A0.c[j]=A[0][j];A1.c[j]=A[1][j];}
  Bn Lp;bset(&Lp,128);for(int d=1;d<=kdim;d++)bmulsmall_pow2m1(&Lp,d);
  if(getenv("LP")){memset(&Lp,0,sizeof Lp);const char*h=getenv("LP");int n=strlen(h);for(int i=0;i<n;i++){char c=h[n-1-i];int v=(c<='9')?c-'0':(c|32)-'a'+10;Lp.w[(4*i)/64]|=(uint64_t)v<<((4*i)%64);}fprintf(stderr,"Lp from env (%d hex digits)\n",n);}
  mpow(&P0g,&A0,&Lp);mpow(&Bg,&A1,&Lp);
  for(int k=1;k<=KK;k++){int nb=0;while(nb<63&&((uint64_t)(k-1)>>nb))nb++;
    Mx Wl;wordmat(&Wl,(((uint64_t)1<<nb)-k)&(((uint64_t)1<<nb)-1),nb);Bn e;bsubsmall(&e,&Lp,nb);Mx Pw;mpow(&Pw,&A1,&e);mmul(&Qk[k],&Pw,&Wl);
    Mx Wk;wordmat(&Wk,(uint64_t)(k-1),nb);Bn e2;maddsmall(&e2,&Lp,16-nb);Mx Pz;mpow(&Pz,&A0,&e2);
    C ell=0;for(int j=0;j<kdim;j++){C v=mapp(&Pz,Wk.c[j]);if(par(v&ctrow))ell|=ONE<<j;}ellk[k]=ell;
    // Zk = largest B-invariant subspace in ker ell, as functionals: span{ell∘B^m}
    FS F;F.n=0;C l=ell;for(int it=0;it<=kdim+1;it++){if(!fsadd(&F,l))break;C nl=0;for(int j=0;j<kdim;j++)if(par(l&Bg.c[j]))nl|=ONE<<j;l=nl;}
    Zk[k]=F;}}
static int pumpfast(C x){if(mapp(&P0g,x)!=x)return -1;
  for(int k=1;k<=KK;k++){C st0=mapp(&Qk[k],x);if(!par(ellk[k]&st0))continue;C z=mapp(&Bg,st0)^st0;if(qval(&Zk[k],z)==0)return k;}
  return 0;}
// returns k>0 on pump, 0 none, -1 x not periodic
static int pumpcert(C x){
  for(int j=0;j<kdim;j++){A0.c[j]=A[0][j];A1.c[j]=A[1][j];}
  Bn Lp;bset(&Lp,128);for(int d=1;d<=kdim;d++)bmulsmall_pow2m1(&Lp,d);
  Mx P0;mpow(&P0,&A0,&Lp);if(mapp(&P0,x)!=x)return -1;
  Mx B;mpow(&B,&A1,&Lp);
  for(int k=1;k<=512;k++){int nb=0;while(nb<63&&((uint64_t)(k-1)>>nb))nb++;
    // st0 = A1^{Lp-nb} * W_low(2^nb - k, nb bits) * x
    Mx Wl;wordmat(&Wl,(((uint64_t)1<<nb)-k)&(((uint64_t)1<<nb)-1),nb);Bn e;bsubsmall(&e,&Lp,nb);Mx Pw;mpow(&Pw,&A1,&e);
    C st0=mapp(&Pw,mapp(&Wl,x));
    // Cfin = A0^{Lp+16-nb} * W_{k-1}
    Mx Wk;wordmat(&Wk,(uint64_t)(k-1),nb);Bn e2;maddsmall(&e2,&Lp,16-nb);Mx Pz;mpow(&Pz,&A0,&e2);
    // ell(y) = ct(Pz*Wk*y): functional row
    C ell=0;for(int j=0;j<kdim;j++){C v=mapp(&Pz,Wk.c[j]);if(par(v&ctrow))ell|=ONE<<j;}
    if(!par(ell&st0))continue;
    // Krylov of (B+I)st0 under B must lie in ker ell
    C z=mapp(&B,st0)^st0;FS K;K.n=0;int ok=1;for(int it=0;it<=kdim+1;it++){if(par(ell&z)){ok=0;break;}if(!fsadd(&K,z))break;z=mapp(&B,z);}
    if(ok)return k;}
  return 0;}

// ===== sec 102: non-pumping class set U =====
static int red64(uint64_t*rows,int n,uint64_t v){for(int i=0;i<n;i++){uint64_t hb=rows[i]&-rows[i];if(v&hb)v^=rows[i];}return v!=0;}
static int addrow(uint64_t*rows,int*n,uint64_t v){for(int i=0;i<*n;i++){uint64_t hb=rows[i]&-rows[i];if(v&hb)v^=rows[i];}if(!v)return 0;uint64_t hb=v&-v;for(int i=0;i<*n;i++)if(rows[i]&hb)rows[i]^=v;rows[(*n)++]=v;return 1;}
static void classU(C*cb,int mc){
  // functional on global coords -> mask over class basis
  #define RESTRICT(fun) ({uint64_t _m=0;for(int _b=0;_b<mc;_b++)if(par((fun)&cb[_b]))_m|=1ULL<<_b;_m;})
  // periodicity: (P0g+I)x=0 -> functionals: coordinates of (P0g+I) applied; functional_i(x)= bit i of (P0g+I)x
  uint64_t per[128];int np=0;
  for(int r=0;r<kdim;r++){C f=0;for(int j=0;j<kdim;j++){C col=P0g.c[j]^(ONE<<j);if(((col>>r)&1))f|=ONE<<j;}addrow(per,&np,RESTRICT(f));}
  static uint64_t L[KK+1][128];static int nL[KK+1];static uint64_t af[KK+1];
  for(int k=1;k<=KK;k++){nL[k]=0;for(int i=0;i<np;i++)L[k][nL[k]++]=per[i];
    // a_k(x) = ellk(Qk x)
    C a=0;for(int j=0;j<kdim;j++)if(par(ellk[k]&Qk[k].c[j]))a|=ONE<<j;af[k]=RESTRICT(a);
    // Zk functionals f: f((B+I)Qk x)=0
    for(int i=0;i<Zk[k].n;i++){C f=Zk[k].r[i];C g=0;for(int j=0;j<kdim;j++){C col=mapp(&Bg,Qk[k].c[j])^Qk[k].c[j];if(par(f&col))g|=ONE<<j;}addrow(L[k],&nL[k],RESTRICT(g));}
    int cons=red64(L[k],nL[k],af[k]); // af in span of L => a constant 0 on solution set => empty
    if(k<=8)printf("  k=%d: codim %d, affine functional %s on the solution space\n",k,nL[k],cons?"nonconstant":"CONSTANT 0 (empty)");}
  printf("  periodicity codim on class span: %d\n",np);
  long nU=0;uint64_t N=1ULL<<mc;static uint64_t Ul[64];int nUl=0;uint64_t Uspan[64];int nus=0;
  for(uint64_t x=0;x<N;x++){int ok=0;
    for(int k=1;k<=KK&&!ok;k++){if(!__builtin_parityll(af[k]&x))continue;int z=1;for(int i=0;i<nL[k];i++)if(__builtin_parityll(L[k][i]&x)){z=0;break;}if(z)ok=1;}
    if(!ok){nU++;if(nUl<64)Ul[nUl++]=x;addrow(Uspan,&nus,x);}}
  printf("  |U| = %ld of 2^%d classes; span(U) dim %d\n",nU,mc,nus);
  int isSub=(nU==(1L<<nus));printf("  U is %sa linear subspace\n",isSub?"":"NOT ");
}
int main(int argc,char**argv){
  int D=atoi(argv[1]);int W=atoi(argv[2]);rs^=atol(argv[3])*2654435761ULL;int mmin=atoi(argv[4]);int wstart=argc>5?atoi(argv[5]):1;
  for(;;){circuit(D);charpoly();if(!getenv("LAYERS")&&!getenv("MDIRECT")&&!sqfree())continue;
    static uint64_t V[80][4*NW];int K=0;
    for(int g=1;g<=2;g++)for(int i=0;i<4;i++)for(int j=0;j<4;j++){P v[4];for(int a=0;a<4;a++)pz(&v[a]);pset(&v[i],0);pset(&v[j],g);P st[4];cls(st,v);memcpy(V[K++],st,sizeof(st));}
    for(int i=0;i<4;i++){P v[4];for(int a=0;a<4;a++)pz(&v[a]);pset(&v[i],0);P st[4];cls(st,v);memcpy(V[K++],st,sizeof(st));}
    int m=rankv(V,K);if(m<mmin)continue;fprintf(stderr,"m'=%d\n",m);
    static Vt Lst[200];int nl=0;for(int i=0;i<K;i++)memcpy(Lst[nl++].w,V[i],sizeof(Lst[0]));
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int off=3;off<=4;off++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);pset(&v[b],off);cls((P*)Lst[nl++].w,v);}
    int gdim=spanlist(Lst,nl);fprintf(stderr,"global invariant space dim %d\n",gdim);if(gdim<0)exit(1);if(getenv("DUMP")){FILE*f=fopen(getenv("DUMP"),"w");fprintf(f,"%d\n",kdim);for(int d=0;d<2;d++)for(int j=0;j<kdim;j++){for(int ww=NWC-1;ww>=0;ww--)fprintf(f,"%016llx",(unsigned long long)A[d][j].w[ww]);fprintf(f,"\n");}fclose(f);exit(0);}pumpprep();break;}
  if(getenv("BIAS")){int dmax=atoi(getenv("BIAS"));int NS=1<<16;int Wc=16;int nb=4*Wc;
    FS F;F.n=0;for(int k=1;k<=KK;k++){C a=0;for(int j=0;j<kdim;j++)if(par(ellk[k]&Qk[k].c[j]))a|=ONE<<j;fsadd(&F,a);}
    static C X1b[64],Bb2[64][64];
    for(int p=0;p<4;p++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[p],0);Vt x;cls((P*)x.w,v);X1b[p]=reduce(&x);}
    for(int p=4;p<nb;p++)X1b[p]=X1b[p&3];
    for(int a=0;a<4;a++)for(int q=0;q<nb;q++){if(q<=a)continue;P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);pset(&v[q&3],q>>2);Vt x;cls((P*)x.w,v);Bb2[a][q]=reduce(&x)^X1b[a]^X1b[q];}
    #define PROJ(v) ({uint64_t _r=0;for(int _i=0;_i<F.n;_i++)if(par(F.r[_i]&(v)))_r|=1ULL<<_i;_r;})
    static uint64_t X1p[4],Bo[4][64]; // Bo[a][4*off+b] = cross(a at 0, b at off)
    for(int a=0;a<4;a++){X1p[a]=PROJ(X1b[a]);for(int q=0;q<nb;q++)Bo[a][q]=(q>a)?PROJ(Bb2[a][q]):0;}
    uint64_t*smp=malloc(8*(size_t)NS);
    int vlist[3]={1,0x5,0x21};
    for(int vi=0;vi<3;vi++){printf("v = %x:",vlist[vi]);
     for(int d=1;d<=dmax;d++){
      for(int sI=0;sI<NS;sI++){ // v as 4 component masks over cells, offset 24
        uint64_t comp[4]={0,0,0,0};int code=vlist[vi];for(int c=0;c<2;c++){int b=(code>>(4*c))&15;for(int a=0;a<4;a++)if(b>>a&1)comp[a]|=1ULL<<(24+c);}
        for(int l=0;l<d;l++){int A[4][4];if(getenv("NOGATE")){for(int i=0;i<4;i++)for(int j=0;j<4;j++)A[i][j]=(i==j);}else randsp(A);uint64_t w[4];for(int a=0;a<4;a++){w[a]=0;for(int b=0;b<4;b++)if(A[a][b])w[a]^=comp[b];}
          int ov=0;int sh0=(int)(rnd()%3)-1;for(int q=0;q<2;q++){int sh=getenv("NOSHIFT")?0:(getenv("EVENDELTA")?sh0:(getenv("ODDDELTA")?(q?sh0:(sh0==0?((rnd()&1)?1:-1):0)):(int)(rnd()%3)-1));for(int cp=q;cp<4;cp+=2)w[cp]=sh>0?w[cp]<<1:sh<0?w[cp]>>1:w[cp];}
          for(int a=0;a<4;a++)comp[a]=w[a];}
        // list bits: (cell, comp)
        int pos[64],cm[64],n=0;uint64_t all=comp[0]|comp[1]|comp[2]|comp[3];int lo=all?__builtin_ctzll(all):0;
        for(int c=0;c<64;c++)for(int a=0;a<4;a++)if(comp[a]>>c&1){pos[n]=c-lo;cm[n]=a;n++;}
        uint64_t x=0;for(int i=0;i<n;i++){x^=X1p[cm[i]];for(int j=i+1;j<n;j++){int a=cm[i],b=cm[j],o=pos[j]-pos[i];if(o==0&&b<a){int t=a;a=b;b=t;}if(4*o+b<nb)x^=Bo[a][4*o+b];else{x=~0ULL;break;}}}
        smp[sI]=x;}
      // collision count
      qsort(smp,NS,8,[](const void*a,const void*b)->int{uint64_t u=*(uint64_t*)a,v=*(uint64_t*)b;return u<v?-1:u>v;});
      long col=0,run=1;for(int i=1;i<NS;i++){if(smp[i]==smp[i-1])run++;else{col+=run*(run-1)/2;run=1;}}col+=run*(run-1)/2;
      printf("  d=%d:%ld",d,col);fflush(stdout);}
     printf("   (uniform on 2^26 classes: ~32)\n");}
    return 0;}
  if(getenv("STR")){int S=atoi(getenv("STR"));
    FS F;F.n=0;for(int k=1;k<=KK;k++){C a=0;for(int j=0;j<kdim;j++)if(par(ellk[k]&Qk[k].c[j]))a|=ONE<<j;fsadd(&F,a);}
    static C X1[4];for(int a=0;a<4;a++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);Vt x;cls((P*)x.w,v);X1[a]=reduce(&x);}
    static uint64_t bs[4096][16];
    for(int sft=1;sft<=S;sft++)for(int a=0;a<4;a++)for(int b=0;b<4;b++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);pset(&v[b],sft);Vt x;cls((P*)x.w,v);C cc=reduce(&x)^X1[a]^X1[b];
      uint64_t r=0;for(int i=0;i<F.n;i++)if(par(F.r[i]&cc))r|=1ULL<<i;bs[sft][a*4+b]=r;}
    int mods[7]={2,4,8,16,3,5,7};
    for(int trial=0;trial<8;trial++){uint64_t lam=rnd();int e=rnd()%16;
      printf("proj %d: ",trial);double worst=0;int wm=0,wr=0;
      for(int mi=0;mi<7;mi++){int q=mods[mi];for(int r=0;r<q;r++){int n=0,o=0;for(int sft=1;sft<=S;sft++)if(sft%q==r){n++;o+=__builtin_parityll(lam&bs[sft][e]);}
          double z=(o-n/2.0)/sqrt(n/4.0);if(fabs(z)>fabs(worst)){worst=z;wm=q;wr=r;}}}
      printf("worst residue z-score %.2f (s mod %d = %d) over %d classes\n",worst,wm,wr,2+4+8+16+3+5+7);}
    return 0;}
  if(getenv("LC")){int S=atoi(getenv("LC"));
    FS F;F.n=0;for(int k=1;k<=KK;k++){C a=0;for(int j=0;j<kdim;j++)if(par(ellk[k]&Qk[k].c[j]))a|=ONE<<j;fsadd(&F,a);}
    static C X1[4];for(int a=0;a<4;a++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);Vt x;cls((P*)x.w,v);X1[a]=reduce(&x);}
    static uint64_t bs[1024][16];
    for(int sft=1;sft<=S;sft++)for(int a=0;a<4;a++)for(int b=0;b<4;b++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);pset(&v[b],sft);Vt x;cls((P*)x.w,v);C cc=reduce(&x)^X1[a]^X1[b];
      uint64_t r=0;for(int i=0;i<F.n;i++)if(par(F.r[i]&cc))r|=1ULL<<i;bs[sft][a*4+b]=r;}
    // BM over F2 for random projections
    for(int trial=0;trial<6;trial++){uint64_t lam=rnd();int e=rnd()%16;static int sq[1024];for(int t=0;t<S;t++)sq[t]=__builtin_parityll(lam&bs[t+1][e]);
      // Berlekamp-Massey
      static int Cp[1100],Bp_[1100],T[1100];memset(Cp,0,sizeof Cp);memset(Bp_,0,sizeof Bp_);Cp[0]=Bp_[0]=1;int L=0,m=-1;
      printf("trial %d (entry %d): L(N) at N=50,100,200,%d:",trial,e,S);
      for(int n=0;n<S;n++){int d=sq[n];for(int i=1;i<=L;i++)d^=Cp[i]&sq[n-i];
        if(d){memcpy(T,Cp,sizeof T);for(int i=0;i+n-m<1100;i++)Cp[i+n-m]^=Bp_[i];if(2*L<=n){L=n+1-L;m=n;memcpy(Bp_,T,sizeof T);}}
        if(n+1==50||n+1==100||n+1==200||n+1==S)printf(" %d",L);}
      printf("   (random: ~N/2)\n");}
    return 0;}
  if(getenv("BETAS")){int S=atoi(getenv("BETAS"));
    FS F;F.n=0;for(int k=1;k<=KK;k++){C a=0;for(int j=0;j<kdim;j++)if(par(ellk[k]&Qk[k].c[j]))a|=ONE<<j;fsadd(&F,a);}
    static C X1[4];for(int a=0;a<4;a++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);Vt x;cls((P*)x.w,v);X1[a]=reduce(&x);}
    // beta_s as 16 projected vectors; store as array of 16 uint64 per s
    static uint64_t bs[512][16];
    for(int sft=1;sft<=S;sft++)for(int a=0;a<4;a++)for(int b=0;b<4;b++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);pset(&v[b],sft);Vt x;cls((P*)x.w,v);C cc=reduce(&x)^X1[a]^X1[b];
      uint64_t r=0;for(int i=0;i<F.n;i++)if(par(F.r[i]&cc))r|=1ULL<<i;bs[sft][a*4+b]=r;}
    // 2-regularity test: exists linear L with beta_{2s+r}(e) = L(beta_s(e)) for all s,e ? consistency: rank[X]==rank[X|Y]
    for(int r=0;r<2;r++){uint64_t RX[64];int nx=0;
      // build combined 128-bit rows (X low 64, Y high 64): use pairs of uint64 via C type
      FS XY;XY.n=0;FS XX;XX.n=0;
      for(int sft=1;2*sft+r<=S;sft++)for(int e=0;e<16;e++){C xv=(C)bs[sft][e];C yv=(C)bs[2*sft+r][e];fsadd(&XX,xv);fsadd(&XY,xv|(yv<<64));}
      printf("Phi_%d: rank X %d, rank [X|Y] %d => %s\n",r,XX.n,XY.n,XX.n==XY.n?"CONSISTENT (2-regular step exists)":"no single linear map");(void)RX;(void)nx;}
    // periodicity
    int per=0;for(int T=1;T<S/2&&!per;T++){int ok=1;for(int sft=1;sft+T<=S&&ok;sft++)if(memcmp(bs[sft],bs[sft+T],sizeof bs[0]))ok=0;if(ok)per=T;}
    printf("beta_s for s=1..%d: smallest period %d\n",S,per);
    // eventual periodicity from s0
    for(int s0=1;s0<=S/3;s0++){for(int T=1;T<=(S-s0)/2;T++){int ok=1;for(int sft=s0;sft+T<=S&&ok;sft++)if(memcmp(bs[sft],bs[sft+T],sizeof bs[0]))ok=0;if(ok){printf("eventually periodic: from s=%d, period %d\n",s0,T);s0=S;break;}}}
    // linear recurrence order via rank of Hankel-like block: dims of span{bs[s..s+r]} stacked
    for(int r=1;r<=8;r++){ /* test relation beta_s = sum_{j=1..r} c_j beta_{s-j}, c_j in F2 */
      int found=0;for(int cm=1;cm<(1<<r)&&!found;cm++){int ok=1;for(int sft=r+1;sft<=S&&ok;sft++){for(int e=0;e<16&&ok;e++){uint64_t acc=0;for(int j=1;j<=r;j++)if(cm>>(j-1)&1)acc^=bs[sft-j][e];if(acc!=bs[sft][e])ok=0;}}if(ok){printf("F2-linear recurrence of order %d: coeff mask %x\n",r,cm);found=1;}}
      if(found)break;}
    return 0;}
  if(getenv("WIN")){ int Wc=atoi(getenv("WIN")); int nb=4*Wc; // bits p=4*cell+a
    // z: the nonzero element of U. Recover: find any class x with all a_k(x)=0, via kernel of a_k functionals on global coords
    FS F;F.n=0;for(int k=1;k<=KK;k++){C a=0;for(int j=0;j<kdim;j++)if(par(ellk[k]&Qk[k].c[j]))a|=ONE<<j;fsadd(&F,a);}
    static C X1b[64],Bb2[64][64];
    for(int p=0;p<nb;p++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[p&3],p>>2);Vt x;cls((P*)x.w,v);X1b[p]=reduce(&x);}
    for(int p=0;p<nb;p++)for(int q=p+1;q<nb;q++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[p&3],p>>2);pset(&v[q&3],q>>2);Vt x;cls((P*)x.w,v);Bb2[p][q]=Bb2[q][p]=reduce(&x)^X1b[p]^X1b[q];}
    // project to 64-bit via functionals F (x in U <=> all F vanish)
    if(getenv("DUMPQ")){FILE*fq=fopen(getenv("DUMPQ"),"w");fprintf(fq,"%d %d\n",F.n,nb);
      for(int i=0;i<F.n;i++){for(int p=0;p<nb;p++)if(par(F.r[i]&X1b[p]))fprintf(fq,"L %d %d\n",i,p);
        for(int p=0;p<nb;p++)for(int q=p+1;q<nb;q++)if(par(F.r[i]&Bb2[p][q]))fprintf(fq,"Q %d %d %d\n",i,p,q);}
      fclose(fq);fprintf(stderr,"dumped %d functionals\n",F.n);return 0;}
    if(F.n>64){FS G;G.n=0;fprintf(stderr,"F.n=%d >64: projecting onto 64 random combinations\n",F.n);for(int t=0;t<64;t++){C c=0;for(int i=0;i<F.n;i++)if(rnd()&1)c^=F.r[i];G.r[G.n++]=c;}F=G;}
    #define PROJ(v) ({uint64_t _r=0;for(int _i=0;_i<F.n;_i++)if(par(F.r[_i]&(v)))_r|=1ULL<<_i;_r;})
    static uint64_t X1p[64],Bp[64][64];for(int p=0;p<nb;p++){X1p[p]=PROJ(X1b[p]);for(int q=0;q<nb;q++)Bp[q][p]=(q==p)?0:PROJ(Bb2[q][p]);}
    if(getenv("LONGB")){int DD=atoi(getenv("LONGB"));
      for(int d=0;d<DD;d++)for(int a=0;a<4;a++)for(int b=0;b<4;b++){if(!d&&a==b)continue;P v[4];for(int c=0;c<4;c++)pz(&v[c]);
        if(d==0){pset(&v[a],0);pset(&v[b],0);}else{pset(&v[a],0);pset(&v[b],d);}Vt x;cls((P*)x.w,v);C r=reduce(&x)^X1b[a]^X1b[b];
        printf("B %d %d %d %llx\n",d,a,b,(unsigned long long)PROJ(r));}
      return 0;}
    if(getenv("DUMPB")){for(int a=0;a<4;a++)printf("X %d %llx\n",a,(unsigned long long)X1p[a]);for(int d=0;d<Wc;d++)for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(d||a!=b)printf("B %d %d %d %llx\n",d,a,b,(unsigned long long)Bp[a][4*d+b]);return 0;}
    if(getenv("RA")){uint64_t rows[64];int nr=0;for(int p=0;p<4;p++)addrow(rows,&nr,X1p[p]);
      for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)addrow(rows,&nr,Bp[a][b]);
      for(int d=1;d<Wc;d++){int bad=0;
        for(int ma=1;ma<16;ma++)for(int mb=1;mb<16;mb++){uint64_t v=0;for(int a=0;a<4;a++)if(ma>>a&1)for(int b=0;b<4;b++)if(mb>>b&1)v^=Bp[a][4*d+b];
          uint64_t t[64];int nt=nr;memcpy(t,rows,sizeof t);if(!addrow(t,&nt,v))bad++;}
        printf("RA offset %d: rank-1 tensors falling into span of offsets<%d: %d/225 (span dim %d)\n",d,d,bad,nr);
        for(int a=0;a<4;a++)for(int b=0;b<4;b++)addrow(rows,&nr,Bp[a][4*d+b]);}
      return 0;}
    if(getenv("RANKS")){uint64_t rows[64];int nr=0;
      for(int p=0;p<4;p++)addrow(rows,&nr,X1p[p]);printf("single-component classes: rank %d\n",nr);
      for(int off=0;off<Wc;off++){int before=nr;uint64_t own[64];int no=0;
        for(int a=0;a<4;a++)for(int b=0;b<4;b++){int p=a,q=4*off+b;if(p==q)continue;uint64_t v=Bp[p][q];addrow(rows,&nr,v);addrow(own,&no,v);}
        printf("offset %d: own rank %d, new rank %d, cumulative %d (of %d)\n",off,no,nr-before,nr,F.n);}
      return 0;}
    uint64_t x=0;static uint64_t Y[64];memset(Y,0,sizeof Y);uint64_t cur=0;int best=999;uint64_t bestv=0;long nsol=0;
    uint64_t N=1ULL<<nb;
    for(uint64_t i=1;i<N;i++){int p=__builtin_ctzll(i);x^=X1p[p]^Y[p];cur^=1ULL<<p;const uint64_t*bp=Bp[p];for(int q=0;q<nb;q++)Y[q]^=bp[q];
      if(__builtin_expect(x==0,0)){int lo=999,hi=-1;for(int r=0;r<nb;r++)if(cur>>r&1){int site=2*(r>>2)+((r&3)==1||(r&3)==3);if(site<lo)lo=site;if(site>hi)hi=site;}
        int sp=hi-lo+1;nsol++;if(getenv("ALL"))printf("  chain %llx span %d\n",(unsigned long long)cur,sp);if(sp<best){best=sp;bestv=cur;}}}
    printf("chains among all component patterns on %d cells: %ld; minimal site-span %d (pattern %llx)\n",Wc,nsol,best,(unsigned long long)bestv);return 0;}
  if(getenv("CLASSU")){ // class basis = span of all classes: use X1 and pair classes up to offset W-1
    static Vt Lc[600];int nc=0;
    for(int a=0;a<4;a++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);cls((P*)Lc[nc++].w,v);}
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int off=0;off<24;off++){if(off==0&&b<=a)continue;P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);pset(&v[b],off);cls((P*)Lc[nc++].w,v);}
    C cb[64];int mc=0;FS t;t.n=0;for(int i=0;i<nc;i++){Vt x=Lc[i];C c=reduce(&x);if(fsadd(&t,c)){if(mc>=64)break;cb[mc++]=c;}}
    printf("class span dim %d\n",mc);classU(cb,mc);return 0;}
  // precompute quadratic class data: X1[a] = x(e_a), Bt[a][b][off] = cross term
  static C X1[4],Bt[4][4][8];
  for(int a=0;a<4;a++){P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);Vt x;cls((P*)x.w,v);X1[a]=reduce(&x);}
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int off=0;off<W;off++){if(off==0&&b<=a)continue;P v[4];for(int c=0;c<4;c++)pz(&v[c]);pset(&v[a],0);pset(&v[b],off);Vt x;cls((P*)x.w,v);Bt[a][b][off]=reduce(&x)^X1[a]^X1[b];}
  // validate on random strings of width W
  for(int t=0;t<200;t++){long code=rnd()&((1L<<(4*W))-1);P v[4];for(int a=0;a<4;a++)pz(&v[a]);int pos[64],cmp[64],nn=0;
    for(int c=0;c<W;c++){int b=(code>>(4*c))&15;for(int a=0;a<4;a++)if(b>>a&1){pset(&v[a],c);pos[nn]=c;cmp[nn]=a;nn++;}}
    Vt x;cls((P*)x.w,v);C ref=reduce(&x);C q=0;for(int i=0;i<nn;i++){q^=X1[cmp[i]];for(int j=i+1;j<nn;j++){int a=cmp[i],b=cmp[j],o=pos[j]-pos[i];if(o==0&&b<a){int tt=a;a=b;b=tt;}q^=Bt[a][b][o];}}
    if(q!=ref){printf("QUADRATIC CHECK FAILED\n");exit(1);}}
  fprintf(stderr,"quadratic class formula verified on 200 random width-%d strings\n",W);
  for(int w=wstart;w<=W;w++){long tot=1L<<(4*w),tested=0,pumped=0,none=0,np=0,ovf=0;int kmax=0;
    for(long code=0;code<tot;code++){int c0=code&15,cl=(code>>(4*(w-1)))&15;if(!c0||!cl)continue;if(getenv("ODD")&&((c0&5)||(cl&10)))continue;
      P v[4];for(int a=0;a<4;a++)pz(&v[a]);for(int c=0;c<w;c++){int b=(code>>(4*c))&15;for(int a=0;a<4;a++)if(b>>a&1)pset(&v[a],c);}
      int pos[64],cmp[64],nn=0;for(int c=0;c<w;c++){int b=(code>>(4*c))&15;for(int a=0;a<4;a++)if(b>>a&1){pos[nn]=c;cmp[nn]=a;nn++;}}
      C x0=0;for(int i=0;i<nn;i++){x0^=X1[cmp[i]];for(int j=i+1;j<nn;j++){int a=cmp[i],b=cmp[j],o=pos[j]-pos[i];if(o==0&&b<a){int tt=a;a=b;b=tt;}x0^=Bt[a][b][o];}}
      tested++;int r=pumpfast(x0);if(r>0){pumped++;if(r>kmax)kmax=r;}else if(r==0){none++;if(none<=3)printf("  no pump: width %d code %lx\n",w,code);}else{np++;if(np<=3)printf("  x not D0-periodic: code %lx\n",code);}}
    printf("width %d: %ld strings | pumping clique %ld (max k %d) | none %ld | not periodic %ld | ovf %ld\n",w,tested,pumped,kmax,none,np,ovf);fflush(stdout);}
  return 0;}
