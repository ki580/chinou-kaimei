#include <cstdint>
#include <cstring>
#ifdef _WIN32
#define PUBLIC extern "C" __declspec(dllexport)
#else
#define PUBLIC extern "C"
#endif
// Only requested odd integers lo,lo+2,...,lo+2*(length-1) are ever marked.
// The primes are in increasing order and include all odd primes <=sqrt(end).
PUBLIC void odds(std::uint64_t lo, std::uint64_t length, unsigned char* out,
                 const std::uint32_t* primes, std::uint32_t size) {
    std::memset(out,1,length);
    if(!length) return;
    if(lo==1) out[0]=0;
    std::uint64_t end=lo+2*(length-1);
    for(std::uint32_t j=0;j<size;++j) {
        std::uint64_t p=primes[j];
        if(p*p>end) break;
        std::uint64_t i=((lo+p-1)/p)*p;
        if(i<p*p) i=p*p;
        if(!(i&1)) i+=p;
        i=(i-lo)/2;
        for(;i<length;i+=p) out[i]=0;
    }
}
