#include <bits/stdc++.h>
using namespace std;
using u64=uint64_t;
static const uint8_t S[16]={1,10,4,12,6,15,3,9,2,13,11,7,5,0,8,14};
static const uint8_t P[64]={
0,17,34,51,48,1,18,35,32,49,2,19,16,33,50,3,
4,21,38,55,52,5,22,39,36,53,6,23,20,37,54,7,
8,25,42,59,56,9,26,43,40,57,10,27,24,41,58,11,
12,29,46,63,60,13,30,47,44,61,14,31,28,45,62,15};
static const uint8_t RC[5]={1,3,7,15,31};
struct Keys {u64 rk[5];};
static inline uint8_t mul(uint8_t a,uint8_t b){uint8_t r=0;for(int z=0;z<4;z++){if(b&1)r^=a;b>>=1;a<<=1;if(a&16)a^=0x13;a&=31;}return r&15;}
static u64 PLOOKUP[16][16];
static void init_perm(){for(int j=0;j<16;j++)for(int z=0;z<16;z++){u64 a=0;for(int k=0;k<4;k++)a|=(u64)((z>>k)&1) << P[4*j+k];PLOOKUP[j][z]=a;}}
static inline u64 perm(u64 x){u64 y=0;for(int j=0;j<16;j++)y |= PLOOKUP[j][(x>>(4*j))&15];return y;}
static inline u64 sbox(u64 x){u64 y=0;for(int j=0;j<16;j++)y|=(u64)S[(x>>(4*j))&15]<<(4*j);return y;}
static inline uint8_t gf_nib(u64 x,int high_index){return (x>>(4*(15-high_index)))&15;}
static inline void set_nib(u64 &x,int high_index,uint8_t v){const int sh=4*(15-high_index);x=(x & ~(15ULL<<sh)) | ((u64)v<<sh);}
static inline u64 enc(u64 x,const Keys& keys,int rounds){for(int r=0;r<rounds;r++){x=sbox(x);x=perm(x);x^=keys.rk[r];}return x;}
static inline Keys makekeys(array<uint8_t,32> k){Keys ks{};for(int r=0;r<5;r++){
  u64 rk=0;
  for(int i=0;i<16;i++){
    int bitlo=(k[i/4]>>(i%4))&1;
    int bithi=(k[(i+16)/4]>>((i+16)%4))&1;
    rk |= (u64)bitlo<<(4*i);
    rk |= (u64)bithi<<(4*i+1);
  }
  rk^=(u64)(RC[r]&1)<<3;
  rk^=(u64)((RC[r]>>1)&1)<<7;
  rk^=(u64)((RC[r]>>2)&1)<<11;
  rk^=(u64)((RC[r]>>3)&1)<<15;
  rk^=(u64)((RC[r]>>4)&1)<<19;
  rk^=(u64)((RC[r]>>5)&1)<<23;
  rk^=1ULL<<63;
  ks.rk[r]=rk;
  array<uint8_t,32> tmp;
  for(int i=0;i<32;i++)tmp[i]=k[(i+8)%32];
  for(int i=0;i<24;i++)k[i]=tmp[i];
  k[24]=tmp[27];k[25]=tmp[24];k[26]=tmp[25];k[27]=tmp[26];
  for(int i=28;i<32;i++) k[i]=((tmp[i]&12)>>2)^((tmp[i==31?28:i+1]&3)<<2);
  }
  return ks;
}
struct Relation{int c;array<uint8_t,16> a,b0,lastb;u64 target=0;u64 target_round[5]{};};
static Relation relation(int c,const vector<int>& aa, const vector<int>& bb,const vector<int>& last){Relation t; t.c=c;for(int j=0;j<16;j++){t.a[j]=aa[j];t.b0[j]=bb[j];t.lastb[j]=last[j];}
 u64 output_before_perm=0;for(int j=0;j<16;j++)set_nib(output_before_perm,j,t.lastb[j]);t.target=perm(output_before_perm);return t;}
static inline u64 paired(u64 x,const Relation& t){u64 y=x;for(int j=0;j<16;j++)if(t.b0[j]){auto v=mul(t.c,gf_nib(x,j))^t.a[j];set_nib(y,j,v);}return y;}
static void verify_pair_diff(const Relation& t){
 for(int z=0;z<10000;z++){u64 x=(u64)z*0x9e3779b97f4a7c15ULL;u64 y=paired(x,t);for(int j=0;j<16;j++)if(!t.b0[j] && gf_nib(x,j)!=gf_nib(y,j))throw runtime_error("inactive mismatch");}}
int main(int argc,char **argv){if(argc<4){cerr<<"usage: bin pairs keys seed\n";return 1;}u64 pairs=stoull(argv[1]),nkeys=stoull(argv[2]),seed=stoull(argv[3],nullptr,0);init_perm();mt19937_64 rng(seed);
 Relation C1=relation(1,{1,0,6,0,0,0,0,0,0,0,0,0,0,0,0,0},{8,0,2,0,0,0,0,0,0,0,0,0,0,0,0,0},{5,0,0,0,0,0,0,0,0,0,0,0,5,0,0,0});
 Relation C2=relation(2,{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},{0,0,0,0,0,0,0,0,2,0,8,0,0,0,0,0},{0,0,0,0,0,0,5,0,0,0,5,0,0,0,0,0});C2.a[10]=7;
 C1.target_round[0]=0x000000000000a000ULL;
 C1.target_round[1]=0x0000000000010000ULL;
 C1.target_round[2]=0x0080000000000000ULL;
 C1.target_round[3]=0x1000000000002000ULL;
 C1.target_round[4]=0x4004000010010000ULL;
 C2.target_round[0]=0x000000a000000000ULL;
 C2.target_round[1]=0x0100000000000000ULL;
 C2.target_round[2]=0x0000000080000000ULL;
 C2.target_round[3]=0x0000002000100000ULL;
 C2.target_round[4]=0x0110000004400000ULL;
 vector<Relation> conditions={C1,C2};for(auto &x:conditions)verify_pair_diff(x);
 for(auto &t:conditions)if(t.target!=t.target_round[4]) {cerr<<"target discrepancy c="<<t.c<<" computed="<<hex<<t.target<<" scripted="<<t.target_round[4]<<dec<<"\n"; throw runtime_error("last-round diff target mismatch");}
 cout<<"key_index,condition,round,pairs,matches,first_round_stem,seed\n";
 for(int z=0;z<(int)nkeys;z++){
 array<uint8_t,32> arr{};for(auto &a:arr)a=rng()&15; Keys keys=makekeys(arr);
 u64 counts[2][5]={};u64 stems[2]={};
 for(u64 i=0;i<pairs;i++){u64 p=rng();for(int l=0;l<2;l++){auto &rel=conditions[l];u64 q=paired(p,rel);u64 a=p,b=q;
 for(int r=0;r<5;r++){
   if(r==0){u64 xa=sbox(a),xb=sbox(b),delta=xa^xb;bool stem=true;for(int j=0;j<16;j++)if(gf_nib(delta,j)!=rel.b0[j]){stem=false;break;}stems[l]+=stem;}
   a=sbox(a);b=sbox(b);a=perm(a);b=perm(b);a^=keys.rk[r];b^=keys.rk[r];
   if((a^b)==rel.target_round[r])counts[l][r]++;
 }
 }}
 for(int l=0;l<2;l++) for(int r=0;r<5;r++)cout<<z<<","<<conditions[l].c<<","<<(r+1)<<","<<pairs<<","<<counts[l][r]<<","<<stems[l]<<","<<hex<<seed<<dec<<"\n";
 }
 return 0;
}
