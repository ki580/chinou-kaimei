// Independent verification of simultaneous sieve hits. An output value t
// is positive, at most end, and avoids every supplied row of forbidden residues.
// All h_i must be strictly larger than the sieve primes.
#include <cstdint>
#include <vector>
#include <algorithm>
#include <limits>
#ifdef _MSC_VER
#include <intrin.h>
#define API extern "C" __declspec(dllexport)
static int popindex(uint64_t v) {
    unsigned long b;
    _BitScanForward64(&b,v);
    return int(b);
}
#else
#define API extern "C"
static int popindex(uint64_t v) { return __builtin_ctzll(v); }
#endif
using U=uint64_t;
using I=uint32_t;
using std::vector;
static I inverse(I d,I p) {
    // binexp using Fermat, for p <= 65535.
    I x=1;
    for(I m=p-2; m; m>>=1,d=d*d%p) if (m&1) x=x*d%p;
    return x;
}
struct Pattern {
    I p, inv, step;
    vector<U> mask;
    Pattern(I p_,I w,const I* forbidden, I k):
        p(p_), inv(inverse(w%p,p)), step(64%p), mask(p) {
        vector<int> allowed(p,1);
        for(I a=0;a<k;++a) allowed[(forbidden[a]*inv)%p]=0;
        // Bit i of mask[j] says that W*(j+i) avoids forbidden (mod p).
        U v=0;
        for(I i=63;i>0;--i) v=(v<<1)+allowed[(p+i-1)%p];
        for(I j=p;j-->0;) {
            v=(v<<1)+allowed[j]; mask[j]=v;
        }
    }
};
// Return total count even on overflow (the caller retries with a larger buffer).
// Input is trusted: primes are sorted increasing, forbidden in [0,p), no duplicates
// required. Uses no global data and is safe to call in independent worker processes.
API U wheel7(U end,I n,const I *ps,I k,const I* forbidden,U *out,U cap) {
    if(!end) return 0;
    I w=1, m=0;
    while(m<n && U(w)*ps[m]<=std::min<U>(end/128,223092870)) {
        w*=ps[m]; ++m;
    }
    vector<I> starts(1,0);
    I base=1;
    for(I j=0;j<m;++j) {
        I p=ps[j];
        vector<I> next,legal;
        for(I a=0;a<p;++a) {
            bool ok=true;
            for(I b=0;b<k;++b) if(a==forbidden[j*k+b]) ok=false;
            if(ok) legal.push_back(a);
        }
        if(legal.empty()) return 0;
        next.reserve(starts.size()*legal.size());
        I inv=inverse(base%p,p);
        for(I r:starts) {
            I d=p-r%p;
            for(I a:legal) next.push_back(r+base*(((d+a)*inv)%p));
        }
        starts.swap(next);base*=p;
    }
    vector<Pattern> filters;
    filters.reserve(n-m);
    for(I j=m;j<n;++j) filters.emplace_back(ps[j],w,forbidden+j*k,k);
    U total=0;
    vector<U> active;
    for(I r:starts) {
        if(r>end) continue;
        U qmax=(end-r)/w;
        if(qmax>U(1)<<30) return std::numeric_limits<U>::max();
        I words=I(qmax/64+1);
        active.assign(words,~U(0));
        if(!r) active[0] &= ~U(1);
        active.back() &= ~U(0)>>(63-(qmax&63));
        for(const auto& pat:filters) {
            I p=pat.p;
            I off=((r%p)*pat.inv)%p;
            U any=0;
            for(I i=0;i<words;++i) {
                any|=(active[i]&=pat.mask[off]);
                off+=pat.step;
                if(off>=p) off-=p;
            }
            if(!any) break;
        }
        for(I i=0;i<words;++i) {
            U b=active[i];
            while(b) {
                int bit=popindex(b);
                if(total<cap) out[total]=r+(U(i)*64+bit)*w;
                ++total;
                b &= b-1;
            }
        }
    }
    return total;
}
