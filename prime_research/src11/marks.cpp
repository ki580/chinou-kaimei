// Search and certificate for the nonnegative marking polynomial in Ch. 232.
// Build cl /O2 /std:c++20 /EHsc marks.cpp  or g++ -O3 -std=c++20 marks.cpp
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>
#if defined(_MSC_VER)
#include <intrin.h>
#endif
using namespace std;
constexpr int L=1000000, MAXK=6, MX=1<<MAXK;
constexpr int step=5;
constexpr int POW=1<<16;
using Q=uint64_t;
constexpr Q Z=Q{1}<<40;
static Q add_checked(Q a,Q b) {
    if(a>UINT64_MAX-b)abort();
    return a+b;
}
static Q mul(Q a,Q b,bool up) {
    Q lo,hi;
#if defined(_MSC_VER)
    lo=_umul128(a,b,&hi);
#else
    __uint128_t res=(__uint128_t)a*b;
    lo=(Q)res;hi=(Q)(res>>64);
#endif
    if(hi>=Z)abort();
    return add_checked((hi<<24)|(lo>>40),up&&((lo&(Z-1))!=0));
}
static Q logq(int b,int a,bool up){
    if(a<=0||b<a||b>2*a||b>L)abort();
    Q x=(Z*(b-a)+(up?b+a-1:0))/(b+a);
    Q z=mul(x,x,up),y=x,res=0;
    for(int i=1;i<=39;i+=2){
        res=add_checked(res,2*((y+(up?i-1:0))/i));
        y=mul(y,z,up);
    }
    return add_checked(res,up); // at most 2*(1/3)^41/(1-1/9) tail
}
using Key=uint64_t;
struct Bin { int l,h; double nu; Q low,high; };
vector<Bin> grid;
struct Point { int a[MAXK]{},k=0; };
struct Row { double mu=0, y=0; };
struct Link { int row; double b; };
struct Mark {int start,end; double norm,scale; Key key;};
vector<Link> table;
vector<Row> rows;
vector<Mark> marks;
unordered_map<Key,int> id;
int x,del,kmax;
int v0, l[MX],u[MX], lo[MX], hi[MX];
int below(int n,int d=1) {return n/d-step;}
bool good(const Point& p) {
    int n=1<<p.k;
    bool bb=false;
    for(int j=0;j<p.k;j++){
        auto b=grid[p.a[j]];
        for(int i=0;i<1<<j;i++){l[i+(1<<j)]=l[i]+b.l;u[i+(1<<j)]=u[i]+b.h;}
    }
    if(u[n-1]>460000)return false;
    int bottom=L;
    for(int s=1;s<n;s++){
        int b=u[s],a=l[s];
        if(a>max(0,2*x-L)+2*del+step && b<=135000)bb=true;
        if(a<=max(0,x-L/2+del/2)+2*del+step || b>210000){lo[s]=L;hi[s]=0;continue;}
        lo[s]=x-a+2*del+step;
        bottom=min(bottom,lo[s]);
    }
    if(!bb||bottom>v0)return false;
    for(int s=1;s<n;s++)if(lo[s]<L){
        int b=u[s];
        int limit=below(9*L-8*x-10*b-16*del,9);
        int ha=min({below(L-x+l[s]-4*del),below(4*L-4*x-8*b-8*del,3),below(8*L-9*x-7*b-16*del,6),limit});
        hi[s]=ha;
        for(int f=s;f;f=(f-1)&s){
            int w=u[f],maxv=below(L-x-u[s^f]-4*del);
            int hb=min({maxv,below(4*L-4*x-5*b-w-8*del,3),below(8*L-9*x-8*b-16*del,6),limit});
            hi[s]=max(hi[s],hb);
        }
    }
    int v=L/2;
    while(v>v0){
        int w=v;
        for(int s=1;s<n;s++)if(hi[s]>=v)w=min(w,lo[s]);
        if(v==w)return false;
        v=w;
    }
    return true;
}
pair<Key,double> load(const Point&p,int mask){
    Key key=0;
    double mu=1; int repeat=0,prev=-1;
    for(int i=0;i<p.k;i++)if(mask>>i&1){
        int a=p.a[i]; key=key*1024+a+1;
        repeat=(a==prev?repeat+1:1);prev=a;
        mu*=grid[a].nu/repeat;
    }
    return {key,mu};
}
void add(const Point&p) {
    int z=(1<<p.k)-1;
    auto [key,w]=load(p,z);
    Mark mark{(int)table.size(),0,0.0,0.0,key};
    for(int m=0;m<=z;m++){
        bool ok=true;
        for(int j=1;j<p.k;j++)if(p.a[j]==p.a[j-1] && (m>>j&1) && !(m>>(j-1)&1)){ok=false;break;}
        if(!ok)continue;
        auto [a,y]=load(p,m);
        auto [b,t]=load(p,z^m);
        auto it=id.try_emplace(a,(int)rows.size());
        if(it.second)rows.push_back(Row{y,0});
        int row=it.first->second;
        table.push_back(Link{row,t});
        mark.norm+=y*t*t;
    }
    mark.end=(int)table.size();
    marks.push_back(mark);
}
void generate(Point &p,int first,int mass) {
    if(p.k&&good(p)) add(p);
    if(p.k==kmax || mass>460000)return;
    for(int j=first;j<(int)grid.size();j++){
        if(mass+grid[j].h>460000)break;
        p.a[p.k++]=j;
        generate(p,j,mass+grid[j].h);
        --p.k;
    }
}
double optimize(int iters) {
    if(rows.empty())return 0;
    for(int i=0;i<iters;i++){
        auto turn=[&](Mark&m){
            double r=table[m.start].b;
            for(int a=m.start;a<m.end;a++) {
                auto &t=table[a];auto &u=rows[t.row];
                r-=t.b*u.mu*u.y;
            }
            double z=max(0.,m.scale+r/m.norm),d=z-m.scale; m.scale=z;
            if(d!=0)for(int a=m.start;a<m.end;a++)rows[table[a].row].y+=d*table[a].b;
        };
        if(i%2) for(auto j=marks.rbegin();j!=marks.rend();++j)turn(*j);
        else for(auto &m:marks)turn(m);
    }
    double r=2*rows[0].y;
    for(auto &a:rows) r-=a.y*a.y*a.mu;
    return r;
}
Point decode(Key key){
    Point p;
    while(key){p.a[p.k++]=(key&1023)-1;key>>=10;}
    reverse(p.a,p.a+p.k);return p;
}
Q weight(const Point&p,int mask,bool up) {
    Q value=Z;
    int prev=-1,rep=0;
    for(int i=0;i<p.k;i++)if(mask>>i&1){
        int a=p.a[i];rep=(a==prev?rep+1:1);prev=a;
        value=(mul(value,up?grid[a].high:grid[a].low,up)+(up?rep-1:0))/rep;
    }
    return value;
}
Q certify(){
    vector<Q> y(rows.size(),0);
    Q u=0;
    for(auto&m:marks){
        Point p=decode(m.key);
        if(!good(p))abort();
        if(!(m.scale>=0&&m.scale<16.)) abort();
        Q coef=(Q)round(POW*m.scale)*(Z/POW);
        if(!coef)continue;
        int z=(1<<p.k)-1;
        u=add_checked(u,mul(coef,weight(p,z,false),false));
        for(int a=0;a<=z;a++){
            bool ok=true;
            for(int j=1;j<p.k;j++)if(p.a[j]==p.a[j-1] && (a>>j&1) && !(a>>(j-1)&1)){ok=false;break;}
            if(!ok)continue;
            int idx=id.at(load(p,a).first);
            y[idx]=add_checked(y[idx],mul(coef,weight(p,z^a,true),true));
        }
    }
    Q norm=0;
    for(auto [key,r]:id)if(y[r]){
        Point p=decode(key);
        norm=add_checked(norm,mul(weight(p,(1<<p.k)-1,true),mul(y[r],y[r],true),true));
    }
    return add_checked(u,u)>norm?2*u-norm:0;
}
int main(int argc, char **argv){
    if(argc<7){puts("marks <delta x1 x2 dx order grid> [rounds]");return 0;}
    del=atoi(argv[1]);int x1=atoi(argv[2]),x2=atoi(argv[3]),dx=atoi(argv[4]);
    kmax=atoi(argv[5]); int num=atoi(argv[6]); int iters=argc>7?atoi(argv[7]):12;
    if(!(kmax>=1 && kmax<=MAXK && 2<=num && num<1024 && x2<=515000 && x1-dx>=L/2-del/2 && dx>=1 && x2>=x1 && del>0 && del<=5000 && del%2==0))return 1;
    Q total=0;
    for(x=x1;x<=x2;x+=dx){
        grid.clear();id.clear();rows.clear();marks.clear();table.clear();
        v0=L-(5*x+3)/4-del-2*step;
        int s0=max(1000,2*x-L+2*del+step);
        int s1=200000;
        for(int i=0;i<num;i++){
            int a=(int)round(s0*pow(double(s1)/s0,double(i)/num)),b=(int)round(s0*pow(double(s1)/s0,double(i+1)/num));
            if(!(a>=1000&&b>a&&(i==0||grid.back().h==a)))abort();
            grid.push_back({a,b,log(double(b)/a),logq(b,a,false),logq(b,a,true)});
        }
        Point p;generate(p,0,0);
        double v=optimize(iters);
        Q val=certify();
        if(val>Z)abort();
        total=add_checked(total,dx*val);
        printf("%d %d %d %.8f %llu %llu\n",x,(int)marks.size(),(int)rows.size(),v,(unsigned long long)val,(unsigned long long)total);fflush(stdout);
    }
}
