// Ray-Cartier closure for a(d)=XOR_c [y^{r d+e_c} z^d] P_c/Q over F2, product + Moore minimization.
// stdin: r nz  Qrows[nz] (hex u64) ; ncomp ; for each: e rows[nz] (hex)
// stdout: nstates ; then lines "t0 t1 out" for minimized automaton (state 0 = start)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128;
#define NZ 6
int r,nz; uint64_t Q[NZ];
typedef struct { uint64_t row[NZ]; int e; } St;
static u128 clmul(uint64_t a,uint64_t b){u128 x=0,A=a;while(b){if(b&1)x^=A;A<<=1;b>>=1;}return x;}
static uint64_t evenbits(u128 x,int eps){x>>=eps;uint64_t r=0;int i=0;while(x){if(x&1)r|=1ULL<<i;x>>=2;i++;}return r;}
static St step(const St*s,int beta){
  u128 PQ[2*NZ];memset(PQ,0,sizeof PQ);
  for(int a=0;a<nz;a++)if(s->row[a])for(int b=0;b<nz;b++)if(Q[b])PQ[a+b]^=clmul(s->row[a],Q[b]);
  int E=r*beta+s->e,eps=E&1;St t;memset(&t,0,sizeof t);
  for(int z=beta,k=0;z<2*nz;z+=2,k++){ if(k<NZ) t.row[k]=evenbits(PQ[z],eps); else if(PQ[z]){fprintf(stderr,"zdeg overflow\n");exit(2);} }
  t.e=(E-eps)/2;return t;}
// hash table
typedef struct { St *s; int n,cap; int *tab; int tcap; } Set;
static uint64_t hs(const St*s){uint64_t h=1469598103934665603ULL^s->e;for(int i=0;i<NZ;i++){h^=s->row[i];h*=1099511628211ULL;h^=h>>29;}return h;}
static int eq(const St*a,const St*b){return a->e==b->e&&!memcmp(a->row,b->row,sizeof a->row);}
static int find_or_add(Set*S,const St*s,int*isnew){
  if(S->n*2>=S->tcap){int nc=S->tcap?S->tcap*2:1<<16;int*nt=malloc(sizeof(int)*nc);for(int i=0;i<nc;i++)nt[i]=-1;
    for(int i=0;i<S->n;i++){uint64_t h=hs(&S->s[i])&(nc-1);while(nt[h]>=0)h=(h+1)&(nc-1);nt[h]=i;} free(S->tab);S->tab=nt;S->tcap=nc;}
  uint64_t h=hs(s)&(S->tcap-1);
  while(S->tab[h]>=0){if(eq(&S->s[S->tab[h]],s)){*isnew=0;return S->tab[h];}h=(h+1)&(S->tcap-1);}
  if(S->n==S->cap){S->cap=S->cap?S->cap*2:1<<16;S->s=realloc(S->s,sizeof(St)*S->cap);}
  S->s[S->n]=*s;S->tab[h]=S->n;*isnew=1;return S->n++;}
int main(){
  if(scanf("%d %d",&r,&nz)!=2)return 1;
  for(int i=0;i<nz;i++)if(scanf("%lx",&Q[i])!=1)return 1;
  int nc; if(scanf("%d",&nc)!=1)return 1;
  int **T=malloc(sizeof(int*)*nc),**O=malloc(sizeof(int*)*nc),*N=malloc(sizeof(int)*nc);
  long LIMIT=20000000;
  for(int c=0;c<nc;c++){
    St s;memset(&s,0,sizeof s);if(scanf("%d",&s.e)!=1)return 1;for(int i=0;i<nz;i++)if(scanf("%lx",&s.row[i])!=1)return 1;
    Set S;memset(&S,0,sizeof S);int nw;find_or_add(&S,&s,&nw);
    int cap=1<<16;int*tr=malloc(sizeof(int)*2*cap);
    for(int k=0;k<S.n;k++){
      if(S.n>LIMIT){fprintf(stderr,"limit\n");return 3;}
      if(2*S.n>=2*cap){cap*=2;tr=realloc(tr,sizeof(int)*2*cap);}
      St cur=S.s[k];
      for(int b=0;b<2;b++){St t=step(&cur,b);int id=find_or_add(&S,&t,&nw);if(2*S.n>=2*cap){cap*=2;tr=realloc(tr,sizeof(int)*2*cap);}tr[2*k+b]=id;}
    }
    N[c]=S.n;T[c]=tr;O[c]=malloc(sizeof(int)*S.n);
    for(int k=0;k<S.n;k++)O[c][k]=(S.s[k].row[0]>>S.s[k].e)&1;
    fprintf(stderr,"component %d: %d states\n",c,S.n);free(S.s);free(S.tab);
  }
  // product BFS over tuples
  int pcap=1<<16,pn=0;int*tup=malloc(sizeof(int)*nc*pcap);int*ptr=malloc(sizeof(int)*2*pcap);
  // simple hash for tuples
  int tcap=1<<20;int*tab=malloc(sizeof(int)*tcap);for(int i=0;i<tcap;i++)tab[i]=-1;
  #define TH(t) ({uint64_t h=1469598103934665603ULL;for(int q=0;q<nc;q++){h^=(uint64_t)(t)[q]+0x9e37;h*=1099511628211ULL;}h;})
  int start[64];for(int c=0;c<nc;c++)start[c]=0;
  memcpy(tup,start,sizeof(int)*nc);pn=1;{uint64_t h=TH(start)&(tcap-1);tab[h]=0;}
  for(int k=0;k<pn;k++){
    for(int b=0;b<2;b++){
      int nt[64];for(int c=0;c<nc;c++)nt[c]=T[c][2*tup[k*nc+c]+b];
      if(pn*2>=tcap){ /* rehash */ int ncap=tcap*2;int*nt2=malloc(sizeof(int)*ncap);for(int i=0;i<ncap;i++)nt2[i]=-1;
        for(int i=0;i<pn;i++){uint64_t h=TH(&tup[i*nc])&(ncap-1);while(nt2[h]>=0)h=(h+1)&(ncap-1);nt2[h]=i;} free(tab);tab=nt2;tcap=ncap;}
      uint64_t h=TH(nt)&(tcap-1);int id=-1;
      while(tab[h]>=0){if(!memcmp(&tup[tab[h]*nc],nt,sizeof(int)*nc)){id=tab[h];break;}h=(h+1)&(tcap-1);}
      if(id<0){if(pn==pcap){pcap*=2;tup=realloc(tup,sizeof(int)*nc*pcap);ptr=realloc(ptr,sizeof(int)*2*pcap);}memcpy(&tup[pn*nc],nt,sizeof(int)*nc);tab[h]=pn;id=pn++;}
      ptr[2*k+b]=id;
    }
  }
  int*out=malloc(sizeof(int)*pn);for(int k=0;k<pn;k++){int o=0;for(int c=0;c<nc;c++)o^=O[c][tup[k*nc+c]];out[k]=o;}
  fprintf(stderr,"product: %d states\n",pn);
  // Moore minimization
  int*cls=malloc(sizeof(int)*pn),*nclsv=malloc(sizeof(int)*pn);for(int k=0;k<pn;k++)cls[k]=out[k];int ncl=2;
  uint64_t*sig=malloc(sizeof(uint64_t)*pn);
  for(int it=0;it<10000;it++){
    // signature = (cls, cls[t0], cls[t1]) -> renumber via hashing
    int hcap=1;while(hcap<4*pn)hcap<<=1;int*ht=malloc(sizeof(int)*hcap);int*hk=malloc(sizeof(int)*hcap*3);for(int i=0;i<hcap;i++)ht[i]=-1;int nn=0;
    for(int k=0;k<pn;k++){int a=cls[k],b=cls[ptr[2*k]],c=cls[ptr[2*k+1]];uint64_t h=((uint64_t)a*1000003ULL^(uint64_t)b*998244353ULL^(uint64_t)c*1000000007ULL)&(hcap-1);
      while(ht[h]>=0){int j=ht[h];if(hk[3*j]==a&&hk[3*j+1]==b&&hk[3*j+2]==c)break;h=(h+1)&(hcap-1);}
      if(ht[h]<0){ht[h]=nn;hk[3*nn]=a;hk[3*nn+1]=b;hk[3*nn+2]=c;nn++;} nclsv[k]=ht[h];}
    free(ht);free(hk);
    int same=(nn==ncl);memcpy(cls,nclsv,sizeof(int)*pn);ncl=nn;if(same)break;
  }
  // renumber so start (state 0) is class 0
  int*ren=malloc(sizeof(int)*ncl);for(int i=0;i<ncl;i++)ren[i]=-1;int nr=0;ren[cls[0]]=nr++;
  for(int k=0;k<pn;k++)if(ren[cls[k]]<0)ren[cls[k]]=nr++;
  int*mt=malloc(sizeof(int)*2*ncl),*mo=malloc(sizeof(int)*ncl);
  for(int k=0;k<pn;k++){int c=ren[cls[k]];mt[2*c]=ren[cls[ptr[2*k]]];mt[2*c+1]=ren[cls[ptr[2*k+1]]];mo[c]=out[k];}
  printf("%d\n",ncl);for(int c=0;c<ncl;c++)printf("%d %d %d\n",mt[2*c],mt[2*c+1],mo[c]);
  return 0;
}
