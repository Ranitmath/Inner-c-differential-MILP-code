#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <tuple>
#include <vector>
using namespace std;
static const int S[16]={1,10,4,12,6,15,3,9,2,13,11,7,5,0,8,14};
static const int P64[64]={0,17,34,51,48,1,18,35,32,49,2,19,16,33,50,3,4,21,38,55,52,5,22,39,36,53,6,23,20,37,54,7,8,25,42,59,56,9,26,43,40,57,10,27,24,41,58,11,12,29,46,63,60,13,30,47,44,61,14,31,28,45,62,15};
static const int P128[128]={0,33,66,99,96,1,34,67,64,97,2,35,32,65,98,3,4,37,70,103,100,5,38,71,68,101,6,39,36,69,102,7,8,41,74,107,104,9,42,75,72,105,10,43,40,73,106,11,12,45,78,111,108,13,46,79,76,109,14,47,44,77,110,15,16,49,82,115,112,17,50,83,80,113,18,51,48,81,114,19,20,53,86,119,116,21,54,87,84,117,22,55,52,85,118,23,24,57,90,123,120,25,58,91,88,121,26,59,56,89,122,27,28,61,94,127,124,29,62,95,92,125,30,63,60,93,126,31};
int parity4(int a){a ^= a>>2;a^=a>>1;return a&1;}
int map_val(int key,int x){int v=0;for(int i=0;i<4;i++)v|=parity4(((key>>(4*i))&15)&x)<<i;return v;}
int gf_mul(int a,int b,int p){int y=0;for(int i=0;i<4;i++){if(b&1)y^=a;b>>=1;a<<=1;if(a&16)a^=p;a&=15;}return y;}
int matrix_for_c(int c,int p){int k=0;for(int bit=0;bit<4;bit++){int v=gf_mul(c,1<<bit,p);for(int r=0;r<4;r++)if((v>>r)&1)k|=1<<(4*r+bit);}return k;}
array<array<int,16>,16> DDT{};
void setup_ddt(){for(int a=0;a<16;a++)for(int x=0;x<16;x++)DDT[a][S[x^a]^S[x]]++;}
vector<array<double,16>> suffix(int n){
  const int *P=(n==64?P64:P128);vector<array<double,16>> ans(n/4);
  for(int j=0;j<n/4;j++)for(int b=1;b<16;b++){
    int out[32]={0};
    for(int bit=0;bit<4;bit++)if((b>>(3-bit))&1){int src=4*j+bit;int dest=n-1-P[n-1-src];out[dest/4] ^= 1<<(3-dest%4);}
    double w=0;for(int x=0;x<n/4;x++)if(out[x]){
      int c=0;for(int q=0;q<16;q++)c=max(c,DDT[out[x]][q]);w+=4-log2(double(c));
    }
    ans[j][b]=w;
  }
  return ans;
}
int main(int argc,char**argv){if(argc!=2){cerr<<"usage: ./gl4_sensitivity output.csv\n";return 1;}
  setup_ddt();auto suf64=suffix(64),suf128=suffix(128);
  set<int> field;for(int p:{0x13,0x19,0x1f})for(int c=1;c<16;c++)field.insert(matrix_for_c(c,p));
  ofstream f(argv[1]);f<<"matrix_hex,is_field_multiplier,max_active_output_multiplicity,one_active_2r_GIFT64,one_active_2r_GIFT128";
  for(int b=1;b<16;b++)f<<",m"<<b;f<<"\n";
  int total=0,fieldCount=0;map<int,int> histAll,histField;int maxMAll=0,maxMField=0;
  double best64=1e99,best128=1e99,bestField64=1e99,bestField128=1e99;
  int better2r64=0,betterField2r64=0;
  for(int key=0;key<65536;key++){
    int images[16],seen=0;for(int x=0;x<16;x++){images[x]=map_val(key,x);seen|=1<<images[x];}
    if(seen!=0xFFFF)continue;
    total++;bool isfield=field.count(key);fieldCount+=isfield;
    int count[16][16]={};for(int a=0;a<16;a++)for(int x=0;x<16;x++)count[a][S[images[x]^a]^S[x]]++;
    int maxes[16]={},mx=0;
    for(int b=1;b<16;b++){for(int a=0;a<16;a++)maxes[b]=max(maxes[b],count[a][b]);mx=max(mx,maxes[b]);}
    double v64=1e99,v128=1e99;
    for(int b=1;b<16;b++)for(int j=0;j<16;j++)v64=min(v64,4-log2(double(maxes[b]))+suf64[j][b]);
    for(int b=1;b<16;b++)for(int j=0;j<32;j++)v128=min(v128,4-log2(double(maxes[b]))+suf128[j][b]);
    best64=min(best64,v64);best128=min(best128,v128);
    if(isfield){bestField64=min(bestField64,v64);bestField128=min(bestField128,v128);}
    if(v64<3.41503749928-1e-7)better2r64++;
    if(isfield && v64<3.41503749928-1e-7)betterField2r64++;
    histAll[mx]++;if(isfield)histField[mx]++;
    maxMAll=max(maxMAll,mx);if(isfield)maxMField=max(maxMField,mx);
    f<<hex<<setw(4)<<setfill('0')<<key<<dec<<','<<int(isfield)<<','<<mx<<','<<setprecision(14)<<v64<<','<<v128;
    for(int b=1;b<16;b++)f<<','<<maxes[b];f<<'\n';
  }
  cerr<<"total_GL4="<<total<<" field_maps_unique="<<fieldCount<<" field_potential="<<field.size()<<"\n";
  cerr<<"maxMultiplicity GL4="<<maxMAll<<" field="<<maxMField<<"\n";
  cerr<<"oneActive2R GIFT64 min GL4="<<best64<<" field="<<bestField64<<"\n";
  cerr<<"oneActive2R GIFT128 min GL4="<<best128<<" field="<<bestField128<<"\n";
  cerr<<"GL4 maps better than XOR 2R one-active="<<better2r64<<" among field="<<betterField2r64<<"\n";
  cerr<<"distribution max_m GL4:";for(auto [k,v]:histAll)cerr<<' '<<k<<':'<<v;cerr<<"\n";
  cerr<<"distribution max_m Field:";for(auto [k,v]:histField)cerr<<' '<<k<<':'<<v;cerr<<"\n";
  if(total!=20160||fieldCount!=int(field.size()))return 2;
}
