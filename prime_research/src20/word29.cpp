#include <primesieve/iterator.hpp>
#include <cstdint>
#include <array>
#include <cmath>
#include <vector>
#include <algorithm>
#if defined(_WIN32)
#define EXP __declspec(dllexport)
#else
#define EXP
#endif
using std::uint64_t;
static constexpr unsigned step=16+16+256+1296+1296+10000;
template<unsigned Q,unsigned M> struct Words {
    unsigned code=0;
    std::array<unsigned,Q> ranks{};
    void init(const uint64_t* p){
        unsigned t=0;
        for(unsigned i=1;i<Q;i++)
            if((Q==4 && i%2==1) || (Q==9 && i%3) || (Q!=4 && Q!=9))
                ranks[i]=t++;
        for(unsigned i=0;i<3;i++) code=M*code+ranks[p[i]%Q];
    }
    void store(uint64_t p, double* h, double e1,double e2,double e3) {
        unsigned id=code*M+ranks[p%Q];
        code=id%(M*M*M);
        h[id]+=1.;h[step+id]+=e1;h[2*step+id]+=e2;h[3*step+id]+=e3;
    }
};
extern "C" EXP int word29(uint64_t lo,uint64_t hi,double ell,double* out,uint64_t* gaps) {
    if(lo<12 || hi<=lo || hi>UINT64_MAX-32768 || ell<1) return -2;
    try {
        primesieve::iterator it(lo,hi+8192);
        uint64_t p[]={it.next_prime(),it.next_prime(),it.next_prime()};
        Words<3,2> a; Words<4,2> b; Words<5,4> c; Words<7,6> d; Words<9,6> f; Words<11,10> g;
        a.init(p);b.init(p);c.init(p);d.init(p);f.init(p);g.init(p);
        std::array<double,4097> t{};
        for(int i=0;i<=4096;i++) t[i]=std::exp(-double(i)/ell);
        while(p[0]<hi){
            uint64_t u=it.next_prime();
            if(u-p[0]>8192) return -3;
            unsigned gap0=(p[1]-p[0])>>1, gap1=(p[2]-p[0])>>1, gap2=(u-p[0])>>1;
            ++gaps[gap0];++gaps[4097+gap1];++gaps[8194+gap2];
            double e1=t[gap2]*t[gap2];                     // s=(1,1,1)
            double v=t[gap2-gap1]*t[gap2-gap1];
            double e2=t[gap0]*v*v;                        // s=(0.5,0,2)
            double e3=t[gap0]*t[gap0];                    // s=(1,0,0)
            a.store(u,out,e1,e2,e3);
            b.store(u,out+16,e1,e2,e3);
            c.store(u,out+32,e1,e2,e3);
            d.store(u,out+288,e1,e2,e3);
            f.store(u,out+1584,e1,e2,e3);
            g.store(u,out+2880,e1,e2,e3);
            p[0]=p[1];p[1]=p[2];p[2]=u;
        }
    } catch(...) {return -1;}
    return 0;
}
// Conditional expectation over a periodic wheel, then independent thinning.
// 'pos' contains the surviving positions during one period. 'dig' is the letter at each.
extern "C" EXP int wheel29(unsigned n,unsigned period,unsigned M,const unsigned* pos,
                   const unsigned* dig,double ell,double const* s,double* out) {
    const double z=period/(ell*n);
    if(z>1. || n<2 || M<2) return -1;
    try {
        std::vector<double> v(n,1.),a,carry,tail(n);
        unsigned width=1;
        for(int j=2;j>=0;--j){
            const unsigned neww=width*M;
            a.assign(n*neww,0.); carry.assign(neww,0.);
            for(unsigned i=0;i<n;i++){
                unsigned k=(i+1==n ? 0 : i+1);
                tail[i]=std::exp(-s[j]*(pos[k]+(k==0 ? period:0)-pos[i])/ell);
            }
            double close=-std::expm1(n*std::log1p(-z)-s[j]*period/ell);
            // The affine recurrence in one circuit has scalar linear part 1-close.
            for(unsigned pass=0;pass<2;pass++){
                for(int i=int(n)-1;i>=0;i--){
                    unsigned k=(unsigned(i)+1==n ? 0 : i+1);
                    double t=tail[i]*(1.-z), h=tail[i]*z;
                    for(unsigned l=0;l<neww;l++) carry[l]*=t;
                    for(unsigned l=0;l<width;l++) carry[dig[k]*width+l]+=h*v[k*width+l];
                    if(pass) std::copy(carry.begin(),carry.end(),a.data()+i*neww);
                }
                if(!pass) for(auto &x:carry) x/=close;
            }
            width=neww; v.swap(a);
        }
        for(unsigned i=0;i<n;i++)
            for(unsigned l=0;l<width;l++) out[dig[i]*width+l]+=v[i*width+l]/n;
    }catch(...){return -2;}
    return 0;
}
