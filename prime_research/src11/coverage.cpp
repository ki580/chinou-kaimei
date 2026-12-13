#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
using namespace std;
constexpr int MX=18;
double high=.505, vmin=.365;
double lo[1<<MX],hi[1<<MX],s[1<<MX];
int cov[1<<MX];
double hb(double q,double f) {
    return min({1-high-q+f, (4-4*high-5*q-f)/3, (4-4.5*high-4*q)/3});
}
double hc(double q,double f) {
    return min(1-high-q+f,2-2.5*high-2.5*q-.5*f);
}
int main(int argc, char **argv){
    int n=argc<2?50000:atoi(argv[1]);
    if(argc>=3)high=atof(argv[2]); if(argc>=4)vmin=atof(argv[3]);
    double minp=argc>=5?atof(argv[4]):high-.4998, maxp=argc>=6?atof(argv[5]):.17;
    int mode=argc>=7?atoi(argv[6]):3;
    mt19937_64 gen(142857);
    uniform_real_distribution<double> u(0.,1.);
    long long cnt[MX+2]={}; int all=0;
    for(int rep=0;rep<n;++rep){
        double x=.5+(high-.5)*u(gen); int len=0;
        for(;x>minp;){
            double p=x*u(gen); x-=p;
            if(minp<p&&p<maxp&&len<MX)s[1<<len++]=p;
        }
        if(len<2){cnt[0]++;continue;}
        all++;
        for(int mask=1;mask<(1<<len);mask++){
            if(mask&(mask-1))s[mask]=s[mask&(mask-1)]+s[mask&(-mask)];
            double q=s[mask];
            lo[mask]=high-q+.0001;
            hi[mask]=min((4-4*high-8*q)/3,(4-4.5*high-3.5*q)/3);
            if(q<.2&&q>.0001)for(int j=mask;j;j=(j-1)&mask){
                double f=s[j];
                if(mode&1)hi[mask]=max(hi[mask],hb(q,f));
                if(mode&2)hi[mask]=max(hi[mask],hc(q,f));
            }
            hi[mask]-=.0001;
        }
        int cc=MX+1;
        for(int set=(1<<len)-1;set>0;--set){
            int sz=__popcnt(set); if(sz>=cc) continue;
            double top=.500001;
            while(top>vmin){
                double b=top;
                for(int j=set;j;j=(j-1)&set)if(hi[j]>=top)b=min(b,lo[j]);
                if(b==top)break;
                top=b;
            }
            if(top<=vmin)cc=sz;
            if(set==(1<<len)-1&&cc>MX)break;
        }
        if(cc<=MX)cnt[cc]++;else cnt[0]++;
    }
    printf("High %.5f vmin %.5f p [%.4f,%.4f], mode %d, n=%d any %.6f (gain %.8f)",high,vmin,minp,maxp,mode,n,1.-cnt[0]*1./n,(high-.5)*(1.-cnt[0]*1./n));
    for(int i=1;i<=MX;i++)if(cnt[i])printf(" [%d]=%.5f",i,cnt[i]*1./n); puts("");
}
