#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <vector>
#ifdef _WIN32
# define API extern "C" __declspec(dllexport)
#else
# define API extern "C"
#endif
using U = std::uint8_t;
using std::vector;
// ar[j]=alpha^j. M(a,b)=multiply in the byte field.
struct Row21 { int r; std::array<U,256> val; };
static vector<Row21> group21(int D, int J, int lo, int hi, int n, const int *a, const U *pw) {
    vector<int> A;
    for(int k=0;k<n;k++) if(lo<=a[k] && a[k]<hi) A.push_back(a[k]);
    std::sort(A.begin(),A.end(),[D](int a, int b){return a%D < b%D;});
    vector<Row21> out;
    for(auto x:A){
        if(out.empty() || out.back().r!=x%D) out.push_back({x%D,{}});
        auto &z=out.back();
        for(int j=0;j<J;j++) z.val[j]^=pw[(x/D)*J+j];
    }
    return out;
}
API long long fold21(int D,int B,int K,int J,int na,const int *a,int nb,const int *b,
                     const U *pw,const U *M,U *out,U *bad,U *ref) {
    int N=D*B, H=N/K;
    long long count=0;
    for(int i=0;i<K;i++){
        auto A=group21(D,J,i*H,(i+1)*H,na,a,pw);
        auto C=group21(D,J,0,N-i*H,nb,b,pw);
        for(const auto &u:A)for(const auto &w:C){
            int r=u.r+w.r, carry=r>=D;
            if(carry) r-=D;
            for(int j=0;j<J;j++){
                U p=M[256*u.val[j]+w.val[j]];
                bad[J*r+j]^=p;
                out[J*r+j]^=carry?M[256*p+pw[J+j]]:p;
            }
        }
        count+=(long long)A.size()*C.size();
    }
    // independent unfurled reference coefficients by direct pairs.
    for(int i=0;i<na;i++){
        int lim=N-(a[i]/H)*H;
        for(int j=0;j<nb;j++) if(b[j]<lim) ref[a[i]+b[j]]^=1;
    }
    return count;
}
// Berlekamp--Massey followed by checking every moment, including j=0.
API void decode21(int D,int width,int stride,int J,const U *mom,const U *pw,
                  const U *M,const U *inv,U *ok,U *answer) {
    const int maxdeg=J/2;
    for(int r=0;r<D;r++){
        auto s=&mom[r*stride];
        std::array<U,257> C{},B{};
        C[0]=B[0]=1;
        int L=0, step=1; U last=1;
        for(int n=0;n<J;n++){
            U dis=s[n];
            for(int i=1;i<=L;i++) dis^=M[256*C[i]+s[n-i]];
            if(dis==0){step++;continue;}
            auto T=C;
            U c=M[256*dis+inv[last]];
            for(int j=0;j+step<=J;j++) C[j+step]^=M[256*c+B[j]];
            if(2*L<=n){L=n+1-L;B=T;last=dis;step=1;}
            else step++;
            if(L>maxdeg) break;
        }
        if(L>maxdeg) continue;
        std::array<U,256> val{};
        int nr=0;
        for(int b=0;b<width && L>nr;b++){
            U x=inv[pw[b*stride+1]], y=C[L];
            for(int j=L;j-->0;) y=M[256*y+x]^C[j];
            if(y) continue;
            answer[b*D+r]=1; nr++;
            for(int j=0;j<J;j++)val[j]^=pw[b*stride+j];
        }
        if(nr==L && std::equal(val.data(),val.data()+J,s)) ok[r]=1;
    }
}
