// Real two-encryption SKINNY-64 pair-trail Monte Carlo. Same base TK values,
// partner tweakey = base XOR the *published, schedule-consistent* master differences.
// The only effect counted is the complete named characteristic transcript.
#include <array>
#include <vector>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <string>
#include <random>
#include <cmath>
#include <fstream>
#include <filesystem>
#include <cassert>
#include "trail_cases.hpp"
using State=std::array<uint8_t,16>;
static constexpr uint8_t S[16]={12,6,9,0,1,10,2,11,3,8,5,13,4,14,7,15};
static constexpr int P[16]={0,1,2,3,7,4,5,6,10,11,8,9,13,14,15,12};
static constexpr int Q[16]={9,15,8,13,10,14,12,11,0,1,2,3,4,5,6,7};
static constexpr uint8_t RC[]={1,3,7,15,31,62,61,59,55,47,30,60,57,51,39,14,29,58,53,43,22,44,24,48,33,2,5,11,23,46,28,56,49,35,6,13,27,54,45,26};
static uint8_t lfsr2(uint8_t x){return ((x<<1)^((x>>3)&1)^((x>>2)&1))&15;}
static uint8_t lfsr3(uint8_t x){return ((x>>1)^(((x&1)^((x>>3)&1))<<3))&15;}
static uint8_t gf(uint8_t a,uint8_t b){int res=0;while(b){if(b&1)res^=a; b>>=1;a<<=1;if(a&16)a^=0x13;}return res&15;}
static State linear(const State &st){State z;for(int i=0;i<16;i++)z[i]=st[P[i]];for(int j=0;j<4;j++){
 z[4+j]^=z[8+j];z[8+j]^=z[j];z[12+j]^=z[8+j];
 uint8_t tmp=z[12+j];z[12+j]=z[8+j];z[8+j]=z[4+j];z[4+j]=z[j];z[j]=tmp;
 } return z;}
static std::vector<State> schedule(std::array<State,3> tk, int n, int rounds){
 std::vector<State> out;
 for(int r=0;r<rounds;r++){
  State z{};for(int j=0;j<8;j++)for(int k=0;k<n;k++)z[j]^=tk[k][j];out.push_back(z);
  for(int k=0;k<n;k++){State zz;for(int i=0;i<16;i++)zz[i]=tk[k][Q[i]];
   if(k==1)for(int j=0;j<8;j++)zz[j]=lfsr2(zz[j]);
   if(k==2)for(int j=0;j<8;j++)zz[j]=lfsr3(zz[j]);
   tk[k]=zz;}
 }return out;}
static std::string hex(State x){std::string a;for(auto v:x)a+="0123456789abcdef"[v];return a;}
static State unhex(const std::string &x){assert(x.size()==16);State s{};for(int i=0;i<16;i++){auto v=x[i];s[i]=(v>='0'&&v<='9')?v-'0':v-'a'+10;}return s;}
static State encrypt(State st,std::vector<State> &rtk,int rounds){for(int r=0;r<rounds;r++){
 for(auto &n:st)n=S[n];st[0]^=RC[r]&15;st[4]^=(RC[r]>>4)&3;st[8]^=2;
 for(int j=0;j<8;j++)st[j]^=rtk[r][j];st=linear(st);
 }return st;}
static bool official_test(){
 auto pt=unhex("cf16cfe8fd0f98aa");
 std::array<State,3> k={unhex("9eb93640d088da63"),unhex("76a39d1c8bea71e1"),{}};
 auto ks=schedule(k,2,36);if(hex(encrypt(pt,ks,36))!="6ceda1f43de92b9e")return false;
 k={unhex("ed00c85b120d6861"),unhex("8753e24bfd908f60"),unhex("b2dbb41b422dfcd0")};pt=unhex("530c61d35e8663c3");
 ks=schedule(k,3,40);return hex(encrypt(pt,ks,40))=="dd2cf1a8f330303c";
}
static uint64_t trial(const Case &c,State x, const std::vector<State>&k0,const std::vector<State>&k1,int *reject_round=nullptr){
 State x2=x;for(int i=0;i<16;i++)x2[i]=gf(c.cc[i],x[i])^c.aa[i];
 for(int r=0;r<c.rounds;r++){
  if(r>0){for(int i=0;i<16;i++)if((x[i]^x2[i])!=c.X[r][i]){if(reject_round)*reject_round=r;return 0;}}
  for(int i=0;i<16;i++){x[i]=S[x[i]];x2[i]=S[x2[i]];if((x[i]^x2[i])!=c.Y[r][i]){if(reject_round)*reject_round=r;return 0;}}
  x[0]^=RC[r]&15;x2[0]^=RC[r]&15;
  x[4]^=(RC[r]>>4)&3;x2[4]^=(RC[r]>>4)&3;
  x[8]^=2;x2[8]^=2;
  for(int j=0;j<8;j++){x[j]^=k0[r][j];x2[j]^=k1[r][j];}
  x=linear(x);x2=linear(x2);
 }
 if(reject_round)*reject_round=c.rounds;
 return 1;
}
int main(int argc,char **argv){
 if(!official_test()){std::cerr<<"FAIL: official test vectors\n";return 2;}
 uint64_t samples=argc>=2?std::stoull(argv[1]):1000000ULL;
 int key_count=argc>=3?std::stoi(argv[2]):8;
 uint64_t seed=argc>=4?std::stoull(argv[3]):20261027ULL;
 std::ofstream witnesses("paired_exact_witnesses.tsv");
 witnesses<<"case\tkey_index\tbase_TK1\tbase_TK2\tbase_TK3\tpartner_TK1\tpartner_TK2\tpartner_TK3\tplaintext_1\tplaintext_2\tciphertext_1\tciphertext_2\n";
 std::cout<<"case,key_index,attempts,hits,empirical_probability,product_probability,seed\n";
 for(auto &c:get_cases()){
  std::mt19937_64 rng(seed); // matched master keys and base plaintexts in each ordinary/inner pair
  for(int it=0;it<key_count;it++){
   std::array<State,3> base{};for(int k=0;k<c.tkN;k++)for(auto &x:base[k])x=rng()&15;
   auto partner=base;for(int k=0;k<c.tkN;k++)for(int j=0;j<16;j++)partner[k][j]^=c.delta[k][j];
   auto k0=schedule(base,c.tkN,c.rounds),k1=schedule(partner,c.tkN,c.rounds);
   for(int r=0;r<c.rounds;r++){auto diff=k0[r];for(int j=0;j<16;j++)diff[j]^=k1[r][j];}
   uint64_t hits=0; std::array<uint64_t,16> reject{};bool witness_saved=false;
   for(uint64_t n=0;n<samples;n++){
    State x;for(auto &e:x)e=rng()&15;
    int at=-1;auto good=trial(c,x,k0,k1,&at);hits+=good;if(at>=0 && at<c.rounds)reject[at]++;
    if(good&&!witness_saved){
     State y=x;for(int j=0;j<16;j++)y[j]=gf(c.cc[j],x[j])^c.aa[j];
     auto kt0=k0,kt1=k1;auto ct0=encrypt(x,kt0,c.rounds),ct1=encrypt(y,kt1,c.rounds);
     witnesses<<c.name<<"\t"<<it;
     for(int k=0;k<3;k++)witnesses<<"\t"<<hex(base[k]);
     for(int k=0;k<3;k++)witnesses<<"\t"<<hex(partner[k]);
     witnesses<<"\t"<<hex(x)<<"\t"<<hex(y)<<"\t"<<hex(ct0)<<"\t"<<hex(ct1)<<"\n";
     witness_saved=true;
    }
   }
   std::cout<<c.name<<","<<it<<","<<samples<<","<<hits<<","<<std::setprecision(14)<<double(hits)/samples<<","<<std::pow(2,-c.weight)<<","<<seed<<"\n";
   if(it==0){std::cerr<<"reject "<<c.name<<": ";for(int r=0;r<c.rounds;r++)std::cerr<<r<<"="<<reject[r]<<" ";std::cerr<<"hits="<<hits<<"\n";}
  }
 }
}
