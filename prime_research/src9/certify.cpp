// Deterministic fixed-point upper bounds for failure in Chapter 130.
// cl /O2 /std:c++17 /EHsc /openmp /arch:AVX2 src9\certify.cpp
// g++ -O3 -std=c++17 -fopenmp -mavx2 src9/certify.cpp -o certify
// ./certify data/v9/cert.txt data/v9/upper.tsv
// Omit AVX2 and define SCALAR to check the same integer sums directly.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <stdexcept>
#ifndef SCALAR
#include <immintrin.h>
#endif
using namespace std;
using U=uint32_t;
using T=uint64_t;
using V=vector<U>;
constexpr U S=1u<<31;
void check(bool c){if(!c)throw runtime_error("bad certificate parameters");}
struct Kernel{int R,rem,den; V a,b; vector<int> idx;};
static inline T dot(const U* l,const U* r,const U* a,const U* b,int n){
    int j=0;
    T sum=0;
#ifndef SCALAR
    __m256i acc=_mm256_setzero_si256();
    for(; j+8<=n; j+=8){
        auto L=_mm256_loadu_si256((const __m256i*)(l+j));
        auto R=_mm256_loadu_si256((const __m256i*)(r+j));
        auto A=_mm256_loadu_si256((const __m256i*)(a+j));
        auto B=_mm256_loadu_si256((const __m256i*)(b+j));
        auto e=_mm256_add_epi64(_mm256_mul_epu32(L,A),_mm256_mul_epu32(R,B));
        auto o=_mm256_add_epi64(
            _mm256_mul_epu32(_mm256_srli_epi64(L,32),_mm256_srli_epi64(A,32)),
            _mm256_mul_epu32(_mm256_srli_epi64(R,32),_mm256_srli_epi64(B,32)));
        acc=_mm256_add_epi64(acc,_mm256_add_epi64(e,o));
    }
    alignas(32) T v[4];
    _mm256_storeu_si256((__m256i*)v,acc);
    sum=v[0]+v[1]+v[2]+v[3];
#endif
    for(;j<n;++j)sum+=T(l[j])*a[j]+T(r[j])*b[j];
    return sum;
}
static int index_floor(int i,int n,int d){
    const T a=T(abs(i))*abs(i)*n;
    T b=T(sqrt(double(a)/d));
    while((b+1)*(b+1)*d<=a)++b;
    while(b*b*d>a)--b;
    if(i>=0)return int(b);
    return -(int(b)+(b*b*d!=a));
}
int main(int argc,char**argv){
    check(argc==3);
    ifstream in(argv[1]);ofstream out(argv[2]);check(bool(in)&&bool(out));
    int q,C,Y,m,k; U scale;
    in>>scale>>q>>C>>Y>>m>>k;
    check(scale==S&&q>=24&&q<=512&&m>0&&m<=200&&k>=2&&k<=30);
    check(4*Y==7*q&&2*C==7*q);
    V F(2*Y+1),base(2*(C+Y)+1);
    for(auto &z:F){in>>z;check(z<=S);}
    for(auto &z:base){in>>z;check(z<=S);}
    vector<Kernel> K(m);
    for(auto &ker:K){
        in>>ker.R>>ker.rem>>ker.den;
        check(ker.R>0&&ker.R<=10*q&&ker.rem>0&&ker.den<=1000000&&ker.rem*4>=ker.den);
        ker.a.resize(2*ker.R);ker.b.resize(2*ker.R);
        T tot=0;
        for(auto &z:ker.a){in>>z;tot+=z;}
        for(auto &z:ker.b){in>>z;tot+=z;}
        check(bool(in)&&10*tot<11*T(S));
        ker.idx.resize(2*(C+Y)+1);
        for(int a=-C-Y;a<=C+Y;++a)
            ker.idx[C+Y+a]=min(2*Y,index_floor(a,ker.den,ker.rem)+Y);
    }
    string extra;check(!(in>>extra));
    auto save=[&](int level){
        for(int y=-Y;y<=Y;++y)
            out<<level<<"\t"<<y<<"\t"<<F[Y+y]<<"\n";
        cout<<level<<" "<<F[Y]<<" / "<<S<<"  "<<fixed<<setprecision(12)
            <<1.0-double(F[Y])/S<<endl;
    };
    save(1);
    for(int level=2;level<=k;++level){
        V next(2*Y+1,S);
        #pragma omp parallel for schedule(static)
        for(int y=-Y;y<=Y;++y){
            V H(2*C+1);
            V left(2*C+20*q,S),right(2*C+20*q,S);
            for(int t=m-1;t>=0;--t){
                const Kernel& ker=K[t];
                const int R=ker.R;
                // Only the 2*C interior cells have an optimized decision.
                // Every exterior cell has failure bounded by one.
                U *L=left.data()+10*q, *P=right.data()+10*q;
                for(int i=0;i<2*C;++i){
                    int id=ker.idx[y+Y+i];
                    U stop=id<0?S:F[id];
                    if(t==m-1){
                        L[i]=P[i]=min(stop,base[Y-y+i+1]);
                    }else if(T(2)*stop<=T(H[i])+H[i+1]){
                        L[i]=P[i]=stop;
                    }else{
                        L[i]=H[i]; P[i]=H[i+1];
                    }
                }
                for(int i=(t?0:C);i<=(t?2*C:C);++i){
                    T sum=dot(L+i-R,P+i-R,ker.a.data(),ker.b.data(),2*R);
                    H[i]=U(min<T>(S,((sum+(S-1))>>31)+1));
                }
            }
            next[y+Y]=H[C];
        }
        for(int i=1;i<=2*Y;++i) next[i]=min(next[i],next[i-1]);
        F.swap(next);
        save(level);
    }
    check(bool(out));
    return 0;
}
