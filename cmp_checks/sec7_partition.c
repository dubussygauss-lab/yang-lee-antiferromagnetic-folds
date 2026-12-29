// exact F(a,z)=sum a^{agree} z^{up}; C_N x P_L ; site-by-site
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
int main(int c,char**v){int L=atoi(v[1]),N=atoi(v[2]),S=1<<L,E=(2*L-1)*N,M=L*N,D=(E+1)*(M+1);
 ll*tot=calloc(D,8),*x=malloc(8L*S*D),*y=malloc(8L*S*D);
 #define P(b,s,e,m) b[(long)(s)*D+(e)*(M+1)+(m)]
 for(int s0=0;s0<S;s0++){memset(x,0,8L*S*D);int in=0;for(int j=0;j+1<L;j++)in+=((s0>>j)&1)==((s0>>(j+1))&1);
  P(x,s0,in,__builtin_popcount(s0))=1;
  for(int r=1;r<N;r++)for(int j=0;j<L;j++){memset(y,0,8L*S*D);
   for(int s=0;s<S;s++)for(int b=0;b<2;b++){int k=((s>>j)&1)==b;if(j)k+=((s>>(j-1))&1)==b;int t=(s&~(1<<j))|(b<<j);
    for(int e=0;e+k<=E;e++){ll*p=&P(x,s,e,0),*q=&P(y,t,e+k,b);for(int m=0;m+b<=M;m++)q[m]+=p[m];}}
   ll*w=x;x=y;y=w;}
  for(int s=0;s<S;s++){int k=L-__builtin_popcount(s^s0);for(int e=0;e+k<=E;e++)for(int m=0;m<=M;m++)tot[(e+k)*(M+1)+m]+=P(x,s,e,m);}}
 for(int e=0;e<=E;e++)for(int m=0;m<=M;m++)if(tot[e*(M+1)+m])printf("%d %d %lld\n",e,m,tot[e*(M+1)+m]);}
