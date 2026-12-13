// Finite verification of (1706). X=2^L up to 2^38, not an implementation
// of the asymptotic packed sieve or of the fast uniform Fourier circuit.
#include <algorithm>
#include <cstdint>
#include <vector>
#include <array>
#include <cmath>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
using i64=int64_t;
using u32=uint32_t;
struct Row {
  i64 n;
  int k[3];
  i64 t[2];
  u32 p[14];
  unsigned np;
};
using Triple=std::array<int,3>;
static void add(const Row& z, int D, const int* R, const int* H, i64 value, int sign, int i, int a, int b, Triple& q) {
  q[0]-=sign;
  int s[2]={a,b};
  for(int j=0;j<2;j++){
    i64 r=value/s[j];
    if(r*H[j]>D && z.n/z.t[j]/r<=D/4 && z.t[j]/s[j]<=H[j]) q[j+1]-=sign;
  }
  for(int j=i;j<int(z.np);j++) {
    int p=z.p[j];
    if(value*p>D) break;
    add(z,D,R,H,value*p,-sign,j+1,p<=R[0]?a*p:a,p<=R[1]?b*p:b,q);
  }
}
API int corrections(i64 y,int L,int P,const int* primes,int count,const int* data,
          const int *M, const int *Y, const int *R, const int *H,i64* out){
  // data has K_i(p) for each small prime, three rows with count entries.
  if (L>38 || L<16 || M[0]<L+2 || H[0]>P || H[1]>P || y<=(i64)4*P) return -1;
  if (R[0]<=R[1] || R[1]<2) return -2;
  for(int i=0;i<20;i++) out[i]=0;
  const int Z=16384;
  std::vector<Row> a(Z);
  i64 end=y+(y*(L+1)+M[0]-1)/M[0];
  out[0]=end-y;
  for(i64 first=y+1;first<=end;first+=Z){
    int t=int(std::min<i64>(end-first+1,Z));
    for(int j=0;j<t;j++) a[j]={first+j,{0,0,0},{1,1},{},0};
    for(int i=0;i<count;i++){
      int p=primes[i];
      for(int j=int((p-first%p)%p);j<t;j+=p) {
        auto& z=a[j];
        if(z.np>=14) return -3;
        z.p[z.np++]=p;
        do{
          z.n/=p;
          for(int l=0;l<3;l++) z.k[l]+=data[l*count+i];
          for(int l=0;l<2;l++) if(p<=R[l]){
            z.t[l]*=p;
          }
        }while(z.n%p==0);
      }
    }
    for(int j=0;j<t;j++){
      Row& z=a[j];
      if(z.n!=1) continue;
      out[1]++;
      int B[3]={-(z.k[0]<=Y[0]),-(z.k[1]<=Y[1]),-(z.k[2]<=Y[2])};
      if(!B[0]&&!B[1]&&!B[2]) continue;
      out[2]++;
      z.n=first+j;
      Triple q={0,0,0}; add(z,4*P,R,H,1,1,0,1,1,q);
      for(int i=0;i<2;i++) if(z.t[i]>1 && z.t[i]<=H[i] && q[i+1]!=q[0]) return -5;
      out[3]+=B[0]*q[0];
      for(int i=0;i<3;i++){
        int e=B[i]*(q[i]-(i+1<3?q[i+1]:0));
        out[4+i]+=e;
        out[7+i]+=(e!=0);
      }
      for(int i=0;i<2;i++){
        out[10+i]+=(B[i]-B[i+1])*q[i+1];
        out[12+i]+=(z.t[i]>H[i]);
        if(z.t[0]>H[0]||z.t[1]>H[1]) out[14+i]+=B[i]*(q[i]-q[i+1]);
      }
      out[16]+=(B[0]*q[0]!=0);
      out[17]+=(q[0]!=q[1] && z.t[0]==1);
      out[18]+=(q[1]!=q[2] && z.t[1]==1);
    }
  }
  return 0;
}
