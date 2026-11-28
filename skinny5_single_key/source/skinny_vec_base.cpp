// Five-round SKINNY-64/TK3 single-key scalar-entry events.
// Differential targets are transcribed from archived c=1 and c=4 scalar MILP results.
// Both computations use SAME master tweakey per plaintext pair (not related TK).
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
using State=std::array<uint8_t,16>;using Key=std::array<State,3>;
static const uint8_t S[16]={12,6,9,0,1,10,2,11,3,8,5,13,4,14,7,15};
static const int P[16]={0,1,2,3,7,4,5,6,10,11,8,9,13,14,15,12};
static const int Q[16]={9,15,8,13,10,14,12,11,0,1,2,3,4,5,6,7};
static const uint8_t RC[40]={1,3,7,15,31,62,61,59,55,47,30,60,57,51,39,14,29,58,53,43,22,44,24,48,33,2,5,11,23,46,28,56,49,35,6,13,27,54,45,26};
static const int ACTIVE[2][4]={{6,9,12,15},{5,8,14,15}};
static const uint8_t A[2][4]={{1,1,1,1},{4,4,4,4}};
static const uint8_t TARGET[2][5][16]={
 {{0,0,8,0,0,0,0,0,0,0,0,0,0,0,0,8},
  {0,0,0,0,0,0,4,0,0,0,0,0,0,0,4,0},
  {0,2,0,0,0,0,0,0,0,0,0,2,0,0,0,0},
  {0,0,0,0,0,1,0,0,0,1,0,0,0,0,0,0},
  {0,0,0,8,0,0,0,0,0,0,8,8,0,0,0,8}},
 {{0,10,0,0,0,0,0,0,0,0,0,0,0,0,10,0},
  {0,0,0,0,0,5,0,0,0,0,0,0,0,5,0,0},
  {2,0,0,0,0,0,0,0,0,0,2,0,0,0,0,0},
  {0,0,0,0,1,0,0,0,1,0,0,0,0,0,0,0},
  {0,0,8,0,0,0,0,0,0,8,8,0,0,0,8,0}}
};
static inline uint8_t l2(uint8_t x){return ((x<<1)^((x>>3)&1)^((x>>2)&1))&15;}
static inline uint8_t l3(uint8_t x){return ((x>>1)^(((x&1)^((x>>3)&1))<<3))&15;}
static inline uint8_t mul(uint8_t a,uint8_t b){int r=0;for(int j=0;j<4;j++){if(b&1)r^=a;b>>=1;a<<=1;if(a&16)a^=0x13;a&=15;}return r;}
static inline State lin(const State &x){State z{};for(int i=0;i<16;i++)z[i]=x[P[i]];for(int j=0;j<4;j++){z[4+j]^=z[8+j];z[8+j]^=z[j];z[12+j]^=z[8+j];uint8_t tmp=z[12+j];z[12+j]=z[8+j];z[8+j]=z[4+j];z[4+j]=z[j];z[j]=tmp;}return z;}
static inline Key next_key(const Key &key){Key y{};for(int t=0;t<3;t++)for(int i=0;i<16;i++){uint8_t a=key[t][Q[i]];if(i<8&&t==1)a=l2(a);if(i<8&&t==2)a=l3(a);y[t][i]=a;}return y;}
static inline State roundfn(State x,const Key&key,int r){
 for(int i=0;i<16;i++)x[i]=S[x[i]];
 x[0]^=RC[r]&15;x[4]^=(RC[r]>>4)&3;x[8]^=2;
 for(int i=0;i<8;i++)x[i]^=key[0][i]^key[1][i]^key[2][i];return lin(x);
}
static uint64_t rngstate=0x47f0b48f0a881233ULL;
static inline uint64_t rng(){uint64_t z=(rngstate+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
static inline bool eqdiff(const State&a,const State&b,const uint8_t t[16]){for(int i=0;i<16;i++)if((a[i]^b[i])!=t[i])return false;return true;}
int main(int argc,char**argv){
 unsigned long long samples=argc>1?std::strtoull(argv[1],nullptr,10):500000;
 unsigned keys=argc>2?std::strtoul(argv[2],nullptr,10):8;
 unsigned long long seed=argc>3?std::strtoull(argv[3],nullptr,0):0x47f0b48f0a881233ULL;
 std::puts("relation,key_index,pairs,round,full_output_matches,stem_matches");
 for(int mode=0;mode<2;mode++)for(unsigned ki=0;ki<keys;ki++){
  rngstate=seed^((uint64_t)ki*0x4b7a09ee98c0f29bULL);
  Key k{};for(int t=0;t<3;t++)for(int i=0;i<16;i++)k[t][i]=rng()&15;
  Key rk[5];for(int r=0;r<5;r++){rk[r]=k;k=next_key(k);}
  unsigned long long event[5]={},stem[5]={};
  for(unsigned long long rep=0;rep<samples;rep++){
   State x{},y{};uint64_t z=rng();for(int i=0;i<16;i++)x[i]=(z>>(4*(15-i)))&15;
   y=x;for(int j=0;j<4;j++){int i=ACTIVE[mode][j];y[i]=mode==0?(x[i]^A[mode][j]):(mul(4,x[i])^A[mode][j]);}
   bool prefix=true;
   for(int r=0;r<5;r++){
    x=roundfn(x,rk[r],r);y=roundfn(y,rk[r],r);
    bool hit=eqdiff(x,y,TARGET[mode][r]);if(hit)event[r]++;prefix=prefix&&hit;if(prefix)stem[r]++;
   }
  }
  for(int r=0;r<5;r++)std::printf("%s,%u,%llu,%d,%llu,%llu\n",mode==0?"xor":"inner_c4",ki,samples,r+1,event[r],stem[r]);std::fflush(stdout);
 }
}
