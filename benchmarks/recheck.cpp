#include "data_structure/range_chmin_chmax_add_sum.hpp"
#include "convolution/convolution_ring.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <cstdint>
using U=uint32_t;
using Clock=std::chrono::steady_clock;
struct M { U v[4]; M(U x=0):v{x,0,0,x}{} M& operator+=(M b){for(int i=0;i<4;++i)v[i]+=b.v[i];return *this;} M& operator-=(M b){for(int i=0;i<4;++i)v[i]-=b.v[i];return *this;} M operator*(M b)const {M c;for(int i=0;i<2;++i)for(int j=0;j<2;++j)c.v[2*i+j]=v[2*i]*b.v[j]+v[2*i+1]*b.v[2+j];return c;} bool operator==(const M&) const=default;};

template<class T> void product(int n,int m,int reps,unsigned seed){
 std::mt19937 rng(seed);
 std::vector<T>a(n),b(m);
 for(auto *v:{&a,&b})for(auto &x:*v){if constexpr(std::is_same_v<T,U>)x=rng();else for(auto &y:x.v)y=rng();}
 uint64_t hash=0;long long elapsed=0;
 for(int i=-1;i<reps;++i){auto t=Clock::now();auto c=convolution_ring(a,b);auto end=Clock::now();if(i>=0)elapsed+=std::chrono::duration_cast<std::chrono::nanoseconds>(end-t).count();
 for(auto x:c){if constexpr(std::is_same_v<T,U>)hash=hash*31+x;else for(auto y:x.v)hash=hash*31+y;}}
 printf("%lld %llu\n",elapsed/reps,(unsigned long long)hash);}
int main(int argc,char**argv){
 int id=std::atoi(argv[1]);unsigned seed=std::atoi(argv[2]);std::mt19937 rng(seed);
 if(id>=3){int sizes[][3]={{64,65536,3},{65536,64,3},{1024,1024,20},{1024,2047,10},{1024,2048,10},{32,1024,100},{33,1024,60},{256,256,25},{256,512,16},{4096,4096,4}};auto s=sizes[id-3];if(id==10||id==11)product<M>(s[0],s[1],s[2],seed);else product<U>(s[0],s[1],s[2],seed);return 0;}
 int n=200000;using S=RangeChminChmaxAddSum<>;std::vector<long long>a(n);for(auto&v:a)v=int(rng()%20001)-10000;
 int ops=id?200000:0;struct Q{int op,l,r,x;};std::vector<Q>qs(ops);for(auto &q:qs){int l=rng()%n,r=rng()%n;if(l>r)std::swap(l,r);q={int(rng()%4),l,r+1,int(rng()%20001)-10000};}
 uint64_t hash=0;long long elapsed=0;int reps=id?2:15;
 for(int i=-1;i<reps;i++){auto t=Clock::now();{S seg=id==2?S(a):S(n,47);asm volatile(""::"g"(&seg):"memory");for(auto q:qs){if(!q.op)seg.chmin(q.l,q.r,q.x);else if(q.op==1)seg.chmax(q.l,q.r,q.x);else if(q.op==2)seg.add(q.l,q.r,q.x);else hash=31*hash+seg.sum(q.l,q.r);}hash=31*hash+seg.all_sum();}if(i>=0)elapsed+=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();}
 printf("%lld %llu\n",elapsed/reps,(unsigned long long)hash);
}