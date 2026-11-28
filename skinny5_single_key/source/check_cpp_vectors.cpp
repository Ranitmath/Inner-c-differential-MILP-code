#define main original_hidden_main
#include "skinny_vec_base.cpp"
#undef main
#include <iostream>
static State parse16(const char *s){State z{};for(int i=0;i<16;i++){char c=s[i];z[i]=(c>='0'&&c<='9')?c-'0':c-'a'+10;}return z;}
static void one(const char *k0,const char *k1,const char *k2,const char *pt,int rounds,const char *expect){Key k{};k[0]=parse16(k0);k[1]=parse16(k1);if(k2)k[2]=parse16(k2);State s=parse16(pt);for(int r=0;r<rounds;r++){s=roundfn(s,k,r);k=next_key(k);}std::string got;for(auto x:s){char tmp[2];std::snprintf(tmp,2,"%x",x);got+=tmp;}std::cout<<rounds<<":"<<got<<":"<<(got==expect?"PASS":"FAIL")<<"\n";}
int main(){one("9eb93640d088da63","76a39d1c8bea71e1",nullptr,"cf16cfe8fd0f98aa",36,"6ceda1f43de92b9e");one("ed00c85b120d6861","8753e24bfd908f60","b2dbb41b422dfcd0","530c61d35e8663c3",40,"dd2cf1a8f330303c");}
