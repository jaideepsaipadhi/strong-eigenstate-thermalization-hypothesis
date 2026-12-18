#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define W 4
typedef struct{uint64_t r[256][W];} Mat;
int N,n;
static void mul(Mat*C,const Mat*A,const Mat*B){ // C=A*B over F2 (rows)
  Mat T; memset(&T,0,sizeof T);
  for(int i=0;i<N;i++) for(int k=0;k<N;k++) if(A->r[i][k>>6]>>(k&63)&1) for(int w=0;w<W;w++) T.r[i][w]^=B->r[k][w];
  *C=T;}
static void ident(Mat*M){memset(M,0,sizeof *M);for(int i=0;i<N;i++)M->r[i][i>>6]|=1ULL<<(i&63);}
static uint64_t hsh(const Mat*M){uint64_t h=1469598103934665603ULL;for(int i=0;i<N;i++)for(int w=0;w<W;w++){h^=M->r[i][w];h*=1099511628211ULL;}return h;}
static Mat T0,T1;

static int getb(const uint64_t*v,int i){return v[i>>6]>>(i&63)&1;}
static void setb(uint64_t*v,int i){v[i>>6]|=1ULL<<(i&63);}
// Fitting idempotent: e = proj onto Im(A^256) along Ker(A^256)
static int idem(const Mat*A,Mat*E){
  Mat B=*A; for(int t=0;t<8;t++) mul(&B,&B,&B);
  // columns of B
  static uint64_t col[256][W]; for(int j=0;j<N;j++){memset(col[j],0,sizeof col[j]); for(int i=0;i<N;i++) if(getb(B.r[i],j)) setb(col[j],i);}
  // image basis via elimination on columns
  static uint64_t img[256][W]; int ni=0; static uint64_t red[256][W]; int pv[256];
  for(int j=0;j<N;j++){ uint64_t c[W]; memcpy(c,col[j],sizeof c);
    for(int b=0;b<ni;b++) if(getb(c,pv[b])) for(int w=0;w<W;w++) c[w]^=red[b][w];
    int p=-1; for(int i=0;i<N;i++) if(getb(c,i)){p=i;break;}
    if(p>=0){memcpy(red[ni],c,sizeof c);pv[ni]=p;memcpy(img[ni],col[j],sizeof c);ni++;} }
  // kernel of B: solve B x = 0 via row reduction of B rows
  static uint64_t R[256][W]; for(int i=0;i<N;i++) memcpy(R[i],B.r[i],sizeof R[i]);
  int rk=0; int pc[256]; 
  for(int c=0;c<N&&rk<N;c++){ int p=-1; for(int i=rk;i<N;i++) if(getb(R[i],c)){p=i;break;} if(p<0) continue;
    uint64_t tmp[W]; memcpy(tmp,R[p],sizeof tmp); memcpy(R[p],R[rk],sizeof tmp); memcpy(R[rk],tmp,sizeof tmp);
    for(int i=0;i<N;i++) if(i!=rk && getb(R[i],c)) for(int w=0;w<W;w++) R[i][w]^=R[rk][w];
    pc[rk]=c; rk++; }
  static uint64_t ker[256][W]; int nk=0; int ispiv[256]={0}; for(int i=0;i<rk;i++) ispiv[pc[i]]=1;
  for(int f=0;f<N;f++) if(!ispiv[f]){ uint64_t x[W]={0}; setb(x,f); for(int i=0;i<rk;i++) if(getb(R[i],f)) setb(x,pc[i]); memcpy(ker[nk++],x,sizeof x);}
  if(ni+nk!=N) return 0;
  // S columns: img then ker. Build S as matrix (rows), invert.
  static uint64_t S[256][2*W];  // augmented [S | I]
  for(int i=0;i<N;i++){ memset(S[i],0,sizeof S[i]); for(int j=0;j<ni;j++) if(getb(img[j],i)) setb(S[i],j); for(int j=0;j<nk;j++) if(getb(ker[j],i)) setb(S[i],ni+j); setb(S[i]+W,i);}
  for(int c=0;c<N;c++){ int p=-1; for(int i=c;i<N;i++) if(getb(S[i],c)){p=i;break;} if(p<0) return 0;
    uint64_t tmp[2*W]; memcpy(tmp,S[p],sizeof tmp); memcpy(S[p],S[c],sizeof tmp); memcpy(S[c],tmp,sizeof tmp);
    for(int i=0;i<N;i++) if(i!=c && getb(S[i],c)) for(int w=0;w<2*W;w++) S[i][w]^=S[c][w]; }
  // Sinv rows = S[i]+W. e = S D Sinv : e = sum over j<ni of img_j (column) * Sinv_row_j
  memset(E,0,sizeof *E);
  for(int j=0;j<ni;j++) for(int i=0;i<N;i++) if(getb(img[j],i)) for(int w=0;w<W;w++) E->r[i][w]^=S[j][W+w];
  return 1;}
static void rowvec_times(uint64_t*out,const uint64_t*v,const Mat*M){ // out = v*M
  uint64_t t[W]={0}; for(int k=0;k<N;k++) if(v[k>>6]>>(k&63)&1) for(int w=0;w<W;w++) t[w]^=M->r[k][w]; memcpy(out,t,sizeof t);}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); fscanf(f,"%d %d",&N,&n); char buf[512];
  memset(&T0,0,sizeof T0); memset(&T1,0,sizeof T1);
  for(int m=0;m<2;m++) for(int i=0;i<N;i++){ fscanf(f,"%s",buf); for(int j=0;j<N;j++) if(buf[j]=='1') {Mat*Mp=m?&T1:&T0; Mp->r[i][j>>6]|=1ULL<<(j&63);}}
  int amax=atoi(argv[2]);
  // E0 = T0^R with R large multiple: use idempotent of T0
  Mat E0; if(!idem(&T0,&E0)){printf("T0 idem fail\n");return 1;}
  // basis of column space of E0: columns = transpose rows
  static uint64_t cols[256][W]; int nb=0; static uint64_t basis[256][W]; int piv[256];
  for(int j=0;j<N;j++){ uint64_t c[W]={0}; for(int i=0;i<N;i++) if(E0.r[i][j>>6]>>(j&63)&1) c[i>>6]|=1ULL<<(i&63);
    // reduce
    for(int b=0;b<nb;b++) if(c[piv[b]>>6]>>(piv[b]&63)&1) for(int w=0;w<W;w++) c[w]^=basis[b][w];
    int p=-1; for(int i=0;i<N;i++) if(c[i>>6]>>(i&63)&1){p=i;break;}
    if(p>=0){ memcpy(basis[nb],c,sizeof c); piv[nb]=p; memcpy(cols[nb],c,sizeof c); nb++; } }
  {long pc=0,pt=0;for(int i=0;i<N;i++)for(int w=0;w<W;w++){pc+=__builtin_popcountll(E0.r[i][w]);pt+=__builtin_popcountll(T0.r[i][w]);} printf("pop T0 %ld E0 %ld\n",pt,pc);}
  int dimF=nb; printf("dim E %d dim F %d\n",N,dimF);
  // F basis vectors = cols[0..dimF) (reduced set still spans). readout functional r -> r·col_b for each b
  static uint64_t rb[512][W]; int rnb=0; int rpiv[512];
  uint64_t lam[W]={0}; lam[0]|=1ULL<<2; // f-coefficient y^0 at index 2
  int cnt=0, skipped=0;
  for(int a=-1;a<=amax;a++) for(int b=0;b<=amax;b++){
    Mat Mw; ident(&Mw);
    if(a>=0){ for(int t=0;t<a;t++) mul(&Mw,&T0,&Mw); mul(&Mw,&T1,&Mw); for(int t=0;t<b;t++) mul(&Mw,&T0,&Mw);}
    else if(b>0) continue;  // a=-1,b=0 : lam itself
    uint64_t row[W];
    if(a<0) memcpy(row,lam,sizeof row);
    else { Mat E; if(!idem(&Mw,&E)){skipped++;continue;} rowvec_times(row,lam,&E);}
    // restrict to F
    uint64_t v[W]={0}; for(int bb=0;bb<dimF;bb++){ int s=0; for(int w=0;w<W;w++) s^=__builtin_popcountll(row[w]&cols[bb][w])&1; if(s) v[bb>>6]|=1ULL<<(bb&63);}
    for(int q=0;q<rnb;q++) if(v[rpiv[q]>>6]>>(rpiv[q]&63)&1) for(int w=0;w<W;w++) v[w]^=rb[q][w];
    int p=-1; for(int i=0;i<dimF;i++) if(v[i>>6]>>(i&63)&1){p=i;break;}
    if(p>=0){ memcpy(rb[rnb],v,sizeof v); rpiv[rnb]=p; rnb++; }
    cnt++;
  }
  printf("single-1: readouts %d rank on F %d target %d\n",cnt,rnb,dimF-1);
  int Lmax=argc>3?atoi(argv[3]):0;
  for(int L=1;L<=Lmax&&rnb<dimF-1;L++){ for(long m=0;m<(1L<<L);m++){ Mat Mw; ident(&Mw);
      for(int t=0;t<L;t++){ if(m>>t&1) mul(&Mw,&T1,&Mw); else mul(&Mw,&T0,&Mw);} 
      Mat E; if(!idem(&Mw,&E)) continue; uint64_t row[W]; rowvec_times(row,lam,&E);
      uint64_t v[W]={0}; for(int bb=0;bb<dimF;bb++){ int s2=0; for(int w=0;w<W;w++) s2^=__builtin_popcountll(row[w]&cols[bb][w])&1; if(s2) v[bb>>6]|=1ULL<<(bb&63);}
      for(int q=0;q<rnb;q++) if(v[rpiv[q]>>6]>>(rpiv[q]&63)&1) for(int w=0;w<W;w++) v[w]^=rb[q][w];
      int p=-1; for(int i=0;i<dimF;i++) if(v[i>>6]>>(i&63)&1){p=i;break;}
      if(p>=0){ memcpy(rb[rnb],v,sizeof v); rpiv[rnb]=p; rnb++; } }
    printf(" all words |w|<=%d: rank on F %d target %d\n",L,rnb,dimF-1); fflush(stdout);}
  return 0;}
