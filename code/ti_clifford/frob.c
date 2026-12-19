// Find M(x)=F x^-1 + M0 + E x over F2, 4x4 (q=2), with M^2 = M(x^2) and Laurent-symplectic.
#include <stdio.h>
#include <stdint.h>
typedef uint16_t m4; // row-major 4x4 bits: bit (4*i+j)
static int g(m4 a,int i,int j){return (a>>(4*i+j))&1;}
static m4 mul(m4 a,m4 b){m4 r=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++){int s=0;for(int k=0;k<4;k++)s^=g(a,i,k)&g(b,k,j);if(s)r|=1<<(4*i+j);}return r;}
static m4 tr(m4 a){m4 r=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(g(a,i,j))r|=1<<(4*j+i);return r;}
static m4 J;
static m4 TJ(m4 a,m4 b){return mul(mul(tr(a),J),b);} // a^T J b
int main(){ // J = diag blocks [[0,1],[1,0]] on (x0,z0),(x1,z1)
 J=(1<<(0*4+1))|(1<<(1*4+0))|(1<<(2*4+3))|(1<<(3*4+2));m4 I=1|(1<<5)|(1<<10)|(1<<15);
 static m4 idem[65536];int ni=0;for(int a=0;a<65536;a++)if(mul(a,a)==a)idem[ni++]=a;
 fprintf(stderr,"idempotents %d\n",ni);
 static m4 sq[65536];for(int a=0;a<65536;a++)sq[a]=mul(a,a)^a; // M0^2+M0
 long cnt=0;
 for(int e=0;e<ni;e++)for(int f=0;f<ni;f++){m4 E=idem[e],F=idem[f];
  if(E==0&&F==0)continue;
  if(TJ(F,E)!=0||TJ(E,F)!=0)continue;
  m4 rhs=mul(E,F)^mul(F,E);
  for(int z=0;z<65536;z++){ if(sq[z]!=rhs)continue; m4 M0=z;
   if(mul(M0,E)!=mul(E,M0)||mul(M0,F)!=mul(F,M0))continue;
   if((TJ(F,M0)^TJ(M0,E))!=0)continue; if((TJ(M0,F)^TJ(E,M0))!=0)continue;
   if((TJ(F,F)^TJ(M0,M0)^TJ(E,E))!=J)continue;
   cnt++; printf("F=%04x M0=%04x E=%04x\n",F,M0,E);}}
 fprintf(stderr,"solutions %ld\n",cnt);}
