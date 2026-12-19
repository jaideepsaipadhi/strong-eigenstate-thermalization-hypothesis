#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define T 1024
#define W (2*T+64)
static int Fm[4][4],Mm[4][4],Em[4][4];
static unsigned char cur[W][4],nxt[W][4];static char ct[T+1];
static void ld(unsigned h,int M[4][4]){for(int i=0;i<4;i++)for(int j=0;j<4;j++)M[i][j]=(h>>(4*i+j))&1;}
static int om(unsigned char*a,unsigned char*b){return (a[0]&b[1])^(a[1]&b[0])^(a[2]&b[3])^(a[3]&b[2]);}
static void orbit(int n,int*pos,unsigned char v[][4]){memset(cur,0,sizeof cur);int O=W/2;
 for(int k=0;k<n;k++)for(int c=0;c<4;c++)cur[O+pos[k]][c]^=v[k][c];
 int lo=O-1,hi=O+8;
 for(int t=1;t<=T;t++){memset(nxt,0,sizeof nxt);
  for(int j=lo-1;j<=hi+1;j++)for(int a=0;a<4;a++){int s=0;for(int b=0;b<4;b++)s^=(Fm[a][b]&cur[j+1][b])^(Mm[a][b]&cur[j][b])^(Em[a][b]&cur[j-1][b]);nxt[j][a]=s;}
  memcpy(cur,nxt,sizeof cur);lo--;hi++;
  int s=0;for(int k=0;k<n;k++)s^=om(v[k],cur[O+pos[k]]);ct[t]=s;}}
static int wall(){for(int d=1;d<=64;d++){int z=1;for(int k=1;k*d<=T;k++)if(ct[k*d]){z=0;break;}if(z)return d;}return 0;}
static int indep(int TT){static int in[4096];int n=0;for(int t=0;t<TT;t++){int ok=1;for(int i=0;i<n;i++)if(ct[t-in[i]]){ok=0;break;}if(ok)in[n++]=t;}return n;}
int main(){unsigned f,m,e;while(scanf(" F=%x M0=%x E=%x",&f,&m,&e)==3){ld(f,Fm);ld(m,Mm);ld(e,Em);
 int bad=0,worst=0;unsigned char v[2][4];int pos[2];
 for(int a=0;a<=4&&!bad;a++)for(int m1=1;m1<16&&!bad;m1++)for(int m2=(a?1:0);m2<(a?16:1)&&!bad;m2++){
  pos[0]=0;pos[1]=a;for(int c=0;c<4;c++){v[0][c]=(m1>>c)&1;v[1][c]=(m2>>c)&1;}
  orbit(a?2:1,pos,v);int w=wall();if(w)bad=w;else{int i=indep(T);if(i>worst)worst=i;}}
 printf("F=%04x M0=%04x E=%04x  %s %d\n",f,m,e,bad?"WALL d=":"ok maxindep",bad?bad:worst);}}
