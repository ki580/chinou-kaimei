// Sums over ordered, distinct inner points with fixed endpoints at 0,2k.
// Units of 2. All primes above 7 use normalized factors (p-nu)/(p-R).
#include <algorithm>
#include <cstdint>
#include <vector>
#include <array>
#include <cmath>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif

template<int R>
struct Moments {
    int K;
    std::vector<std::vector<int>> pf;
    std::vector<double> G, corr;
    std::vector<int> used;
    std::vector<std::array<int,3>> m;
    int t[R]{};
    int stamp=0;
    Moments(int hi):K(hi),pf(K+1),G(K+1,1.),corr(K+1),used(K+1),m(K+1) {
        for(int p=2;p<=K;++p) {
            if(!pf[p].empty()) continue;
            for(int j=p;j<=K;j+=p){
                pf[j].push_back(p);
                if(p>7) G[j]*=1.+1./(p-R);
            }
        }
        for(int j=0;j<=K;++j) m[j]={1<<(j%3),1<<(j%5),1<<(j%7)};
    }
    static int pc(int n) {
        n=(n&0x55)+((n>>1)&0x55);
        n=(n&0x33)+((n>>2)&0x33);
        return (n+(n>>4))&15;
    }
    double finish(int lo,int hi,int v3,int v5,int v7){
        // At p<=7 multiply p-nu upon adding the final point.
        const int u3=2-pc(v3),u5=4-pc(v5),u7=6-pc(v7);
        for(int j=lo;j<hi;++j){
            corr[j]=(u3+int(bool(v3&m[j][0])))*(u5+int(bool(v5&m[j][1])))*(u7+int(bool(v7&m[j][2])));
        }
        double base=1.;
        if(++stamp>=2000000000){stamp=1;std::fill(used.begin(),used.end(),0);}
        for(int i=1;i<R-1;++i)
        for(int l=0;l<i;++l){
            for(int p:pf[std::abs(t[i]-t[l])]){
                if(p<=7 || used[p]==stamp) continue;
                used[p]=stamp;
                // A repeated residue among the first R-1 points.
                int rem[R-1],mul[R-1],nu=0;
                for(int a=0;a<R-1;++a){
                    int r=t[a]%p,b=0;
                    while(b<nu && rem[b]!=r) ++b;
                    if(b==nu){rem[nu]=r;mul[nu++]=1;}
                    else ++mul[b];
                }
                base*=1.+(R-1-nu)/double(p-R);
                for(int b=0;b<nu;++b){
                    double f=1.+1./(p-nu-1);
                    for(int h=0;h<mul[b];++h)f*=(p-R)/double(p-R+1);
                    int j0=lo+(rem[b]-lo%p+p)%p;
                    for(int j=j0;j<hi;j+=p)corr[j]*=f;
                }
            }
        }
        double acc[4]{};
        for(int j=lo;j<hi;++j) {
            double c=corr[j]*G[j]*G[hi-j];
            for(int a=2;a<R-1;++a)c*=G[j-t[a]];
            acc[j&3]+=c;
        }
        return base*((acc[0]+acc[1])+(acc[2]+acc[3]));
    }
    template<int I>
    double extend(int lo,int hi,int v3,int v5,int v7){
        if constexpr(I==R-1) return finish(lo,hi,v3,v5,v7);
        else {
            double sum=0.,e=0.;
            for(int i=lo;i<=hi-(R-I);++i){
                int a=v3|m[i][0],b=v5|m[i][1],c=v7|m[i][2];
                if(a==7||b==31||c==127)continue;
                t[I]=i;
                double v=extend<I+1>(i+1,hi,a,b,c);
                double d=v-e, u=sum+d;
                e=(u-sum)-d;
                sum=u;
            }
            return sum;
        }
    }
    double eval(int k){
        t[0]=0;t[1]=k;
        if(k<R-1)return 0.;
        return extend<2>(1,k,m[k][0]|1,m[k][1]|1,m[k][2]|1);
    }
};
template<int R>
void run(int hi,int n,const int* ks,double* out){
    Moments<R> M(hi);
    for(int i=0;i<n;++i) out[i]=M.eval(ks[i]);
}
EXPORT int moment30(int R,int n,const int*ks,double*out) {
    if(n<=0||*std::min_element(ks,ks+n)<1)return 1;
    int hi=*std::max_element(ks,ks+n);
    if(hi>1000000)return 2;
    switch(R){
#define CASE(K) case K:run<K>(hi,n,ks,out);break;
        CASE(3) CASE(4) CASE(5) CASE(6) CASE(7) CASE(8) CASE(9) CASE(10)
#undef CASE
        default:return 3;
    }
    return 0;
}
