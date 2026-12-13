// Exact finite part of A3(h)/Sigma(h), up to binary64 rounding.
// All indexing in units of two. The infinite product B comes from Python.
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdint>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif

EXPORT int ratios25(const int *hs, int n, double B, double *out) {
    if(n<1) return 1;
    for(int a=0; a<n; ++a) if(hs[a]<2 || (hs[a]&1) || hs[a]>500000000) return 2;
    int K=*std::max_element(hs,hs+n)/2;
    std::vector<double> G(K+1,1.0), corr(K/2+1);
    std::vector<int> pr;
    for(int p=5;p<=K;p+=2) {
        if(p%3==0 || G[p]!=1) continue;
        double f=(p-2.)/(p-3.);
        for(int j=p;j<=K;j+=p) G[j]*=f;
        if(int64_t(p)*p<=K) pr.push_back(p);
    }
    for(int a=0;a<n;++a) {
        int k=hs[a]/2, x=k, m=k/2;
        double scale=2*B;
        while(!(x&1)) x>>=1;
        while(x%3==0) x/=3;
        bool triple=(k%3==0);
        scale*=triple? .75:1.5;
        std::fill(corr.begin(),corr.begin()+m+1,1.);
        auto factor=[&](int p){
            double q=p;
            scale*=(q-2)*(q-2)/((q-1)*(q-3));
            double f=(q-1)*(q-3)*(q-3)/((q-2)*(q-2)*(q-2));
            for(int j=p;j<=m;j+=p) corr[j]*=f;
        };
        for(int p:pr) {
            if(p*p>x) break;
            if(x%p==0) {factor(p); while(x%p==0) x/=p;}
        }
        if(x!=1) factor(x);
        if(k%2==0) corr[m]*=.5;
        double sum=0., res=0.;
        for(int j=1;j<=m;++j) {
            if(!triple && j%3!=0 && (k-j)%3!=0) continue;
            double u=G[j]*G[k-j]*corr[j];
            if(triple && j%3==0) u*=2.;
            double add=u-res;
            double a1=sum+add;
            res=(a1-sum)-add;
            sum=a1;
        }
        out[a]=scale*(sum*2.);
    }
    return 0;
}
