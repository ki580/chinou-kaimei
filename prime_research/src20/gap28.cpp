#include <primesieve/iterator.hpp>
#include <cstdint>
#include <array>
#if defined(_WIN32)
#define EXP __declspec(dllexport)
#else
#define EXP
#endif
using std::uint64_t;
static constexpr int jumps[]={1,2,3,4,6,9,13,21,32};
extern "C" EXP int gap28(uint64_t lo, uint64_t hi, uint64_t* out) {
    if(lo<3 || hi<=lo || hi>UINT64_MAX-32768) return -2;
    try {
        primesieve::iterator it(lo, hi+8192);
        std::array<uint64_t,64> buf{};
        for(int k=0;k<32;k++) buf[k]=it.next_prime();
        for(unsigned k=0;buf[k]<hi;k=(k+1)&63) {
            const uint64_t p=buf[k], q=it.next_prime();
            buf[(k+32)&63]=q;
            if(q-p>8192) return -3;
            for(int j=0;j<9;j++){
                uint64_t d=(buf[(k+jumps[j])&63]-p)>>1;
                ++out[4097*j+d];
            }
        }
    } catch(...) { return -1; }
    return 0;
}
