#include <cstdint>
#include <cstring>
#ifdef _WIN32
#include <intrin.h>
#define PUBLIC extern "C" __declspec(dllexport)
static inline unsigned int pop(std::uint64_t a) { return (unsigned int)__popcnt64(a); }
#else
#define PUBLIC extern "C"
static inline unsigned int pop(std::uint64_t a) { return __builtin_popcountll(a); }
#endif

// Little-endian CPU; inputs padded by 16 bytes and packed low bit first.
static inline std::uint64_t word(const unsigned char* a, unsigned int s) {
    std::uint64_t l;
    std::memcpy(&l,a,8);
    return s==0?l:(l>>s)|(std::uint64_t(a[8])<<(64-s));
}
// Count both-prime incidences for j=1,...,m at every requested window length.
// m even and <= 2^20. Window widths 128*n are given in ascending order.
PUBLIC void countpairs(const unsigned char* minus,const unsigned char* plus,
                       const std::uint32_t* lengths, std::uint32_t n,
                       std::uint32_t m, std::uint32_t* out) {
    for (std::uint32_t j=1;j<=m;++j){
        std::uint32_t a=(j+1)/2;
        std::uint32_t b=m/2-j/2;
        auto A=minus+(a>>3);
        auto B=plus+(b>>3);
        unsigned int s=a&7, t=b&7;
        std::uint32_t cnt=0, i=0;
        for(std::uint32_t v=0;v<n;++v) {
            for(;i<lengths[v];++i,A+=8,B+=8)
                cnt+=pop(word(A,s)&word(B,t));
            out[v*m+j-1]=cnt;
        }
    }
}
