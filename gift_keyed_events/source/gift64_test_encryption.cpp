#define main main_not_used
#include "gift64_reference_keyed_pairs.cpp"
#undef main
int main(){init_perm();string h,k;while(cin>>h>>k){u64 p=stoull(h,nullptr,16);array<uint8_t,32> key{}; for(int i=0;i<32;i++)key[i]=stoi(k.substr(31-i,1),nullptr,16); auto rk=makekeys(key); cout<<hex<<setw(16)<<setfill('0')<<enc(p,rk,5)<<"\n";}}
