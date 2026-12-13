/* Run after knotprep.py. C++17. All bound checks required.
   Output last column is an upper bound in units of 1e-9. */
#include <cstdio>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <algorithm>
#include <fstream>
using U=std::uint64_t;
using I=std::int64_t;
constexpr U BASE=100000000, MAXN=2400, MAXK=14, DEN=100000;
static void validate(bool x,int line) { if(!x){std::fprintf(stderr,"failed check line %d\n",line);std::abort();} }
#define check(x) validate((x),__LINE__)
static U up(U x,U d){return x/d+(x%d!=0);}
struct Row{ I b,u,e; };
static Row tbl[MAXK][2][MAXN+1];
static int k,r,l,n,s[MAXK],cnt[1<<MAXK],last[1<<MAXK],J[1<<MAXK];
static I cur[MAXK];
static U v,tot,trial;
void study(){
    I b=k*r*DEN,e=0;
    std::fill(cur,cur+k,0);
    int small=(1<<k)-1;
    while(small && s[last[small]]>=3*r)small^=1<<last[small];
    for(int mask=1;mask<(1<<k)-1;++mask){
        int i=last[mask],a=mask^(1<<i);
        J[mask]=J[a]+s[i];
        const Row &t=tbl[cnt[mask]][(mask&small)!=0][J[mask]];
        b+=t.b;e+=t.e;
        if(t.u){
            for(int q=mask;q;q&=q-1)cur[last[q&-q]]+=t.u;
        }
    }
    check(std::abs(b)<(I(1)<<31));
    I g=0;
    U g2=0;
    for(int i=0;i<k;++i){
        check(std::abs(cur[i])<(I(1)<<27));
        g+=cur[i];
        g2+=cur[i]*cur[i];
    }
    U vr=k*g2-g*g;
    U B=b*b+(vr/BASE)*v+up((vr%BASE)*v,BASE);
    // sqrt only seeds an integer candidate. Recheck by multiplication.
    check(B<(U(1)<<63));
    U h=U(std::sqrt(double(B)));
    check(h<(U(1)<<32));
    if(h*h<B)++h;
    check(h<(U(1)<<32) && h*h>=B);
    I c=I(h)-b+2*e;
    ++trial;
    if(!c)return;
    check(c>0 && U(c)<(U(1)<<34));
    U z=U(c)*1000000000;
    int rep=1;
    for(int i=0;i<k;++i){
        if(i && s[i]==s[i-1])++rep;
        else rep=1;
        z=up(z,(s[i]+int(i>=k-l))*rep);
    }
    check(tot+z>=tot);tot+=z;
}
void visit(int i,int a,int rem){
    if(i==k-1){
        s[i]=rem; study();return;
    }
    for(int j=a;j<=rem/(k-i);++j){
        s[i]=j;visit(i+1,j,rem-j);
    }
}
U fact(int m){U z=1;for(int j=2;j<=m;++j)z*=j;return z;}
U volnum(int k,int l){
    // Eulerian number A(k-1,l-1)
    U a[MAXK]={0,1};
    for(int i=2;i<k;++i)
        for(int j=i;j>0;--j)
            a[j]=j*a[j]+(i-j+1)*a[j-1];
    return a[l];
}
int main(int argc,char**argv){
    for(int j=1;j<(1<<MAXK);++j){
        cnt[j]=cnt[j/2]+j%2;
        last[j]=(j==1?0:1+last[j/2]);
    }
    std::ifstream in(argc>1?argv[1]:"checks/knots.dat");
    int K=0;in>>K;check(in && K>0);
    U upper=0;
    while(K--){
        in>>k>>r;n=24*r;
        check(in && k>=2 && k<=MAXK && r>=1 && n<=MAXN);
        U subtotal=0;
        for(l=1;l<k;++l){
            in>>v;check(in && v<=BASE/4);
            for(int i=1;i<k;++i)for(int g=0;g<2;++g){
                int lo=0,hi=0;in>>lo>>hi;
                check(in && lo>=0 && lo<=hi && hi<=n);
                std::fill(tbl[i][g],tbl[i][g]+n+1,Row{0,0,0});
                for(int j=lo;j<hi;++j){
                    Row&t=tbl[i][g][j];in>>t.b>>t.u>>t.e;
                    check(in && std::abs(t.b)<1e9 && std::abs(t.u)<1e9 && t.e>=0 && t.e<1e9);
                }
            }
            trial=tot=0;
            visit(0,r,n-l);
            U z=volnum(k,l);
            check(z>0 && tot<=UINT64_MAX/(12*z));
            U term=up(tot*12*z,fact(k-1)*k*DEN);
            check(term<=1000000000);
            std::printf("cell %d %d %d %llu %llu %llu\n",k,r,l,(unsigned long long)trial,(unsigned long long)tot,(unsigned long long)term);
            subtotal+=term;
        }
        upper+=subtotal;
        std::printf("subtotal %d %d %llu\n",k,r,(unsigned long long)subtotal);
        std::fflush(stdout);
    }
    std::printf("N upper (enumerated part) x1e9 %llu\n",(unsigned long long)upper);
}
