// uniformized simulation of killed open chain on [-L,L]: entry a, exit beta, sink kappa at 0
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t s[2]={0x12345678abcdefULL,0x9876543210fedcbULL};
static inline uint64_t nx(void){uint64_t s1=s[0];const uint64_t s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static inline double U(void){return (nx()>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){int L=atoi(argv[1]);double a=atof(argv[2]),beta=atof(argv[3]),k=atof(argv[4]),T=atof(argv[5]);
 int n=2*L+1; char*e=calloc(n,1); double*acc=calloc(n,sizeof(double));
 // events: n-1 bonds rate1, entry a, exit beta, kill k ; total R
 double R=(n-1)+a+beta+k; double t=0,burn=0.1*T; double jp=0,jm=0;
 while(t<T){ double dt=-log(U())/R; // need math
   t+=dt; double r=U()*R; int on = t>burn;
   if(on){ /* accumulate occupation*dt approx: use sampling at events */ }
   if(r<n-1){int x=(int)r; if(e[x]&&!e[x+1]){e[x]=0;e[x+1]=1; if(on){if(x==L) jp++; if(x==L-1) jm++;}}}
   else if(r<n-1+a){ if(!e[0]) e[0]=1;}
   else if(r<n-1+a+beta){ if(e[n-1]) e[n-1]=0;}
   else { if(e[L]) e[L]=0; }
   if(on) for(int i=0;i<n;i++) acc[i]+=e[i]*dt; }
 double tt=T-burn; printf("J- %.5f J+ %.5f\n",jm/tt,jp/tt);
 for(int i=0;i<n;i++) printf("%d %.4f\n",i-L,acc[i]/tt);
}
