/* Exact Cartesian check of both identities in the review packet.
 * Each known homogeneous degree is <= 12. Each byte is 16*X + Y for
 * monomial exponents X,Y in the three coordinates. Z = degree - X - Y.
 * The first six bytes describe the normals, the next the sphere variable.
 * Powers are added without carries. Arbitrary-size signed coefficients.
 */
#include <gmpxx.h>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <string>
#include <stdexcept>
#include <climits>
static_assert(INT_MAX >= 531441, "Tally needs to hold at least 3^12");
#include <unordered_map>
using namespace std;
using Key = uint64_t;
using Poly = unordered_map<Key,mpz_class>;
using Tally = unordered_map<Key,int>;
Key slot(int i){ return Key(1)<<(8*i); }
int coord(Key m,int i){ return int((m>>(8*i))&255); }
constexpr Key lower6=(Key(1)<<48)-1;

// Sorted monomials stand for averages over all permutations of the
// indicated labels, regardless of repeated exponents. Each raw monomial
// contributes its unmodified coefficient to this average.
Key average(Key m,int count){
    int a[6];
    for(int i=0;i<count;i++) a[i]=coord(m,i);
    sort(a,a+count);
    Key out = m & ~(slot(count)-1); // keep unpermuted trailing bytes
    for(int i=0;i<count;i++) out += Key(a[i])*slot(i);
    return out;
}
// At most 3^12 = 531441 paths per term. A local tally fits in int.
void expand(Key m,const char* s,Tally& out){
    if(!*s){ ++out[average(m,6)]; return; }
    Key u=slot(s[0]-'0')+slot(s[1]-'0');
    expand(m+16*u,s+2,out);       // X_i X_j
    expand(m+u,s+2,out);          // Y_i Y_j
    expand(m,s+2,out);            // Z_i Z_j
}
void addterm(Poly& p, mpz_class c,const string& s){
    Tally tmp;
    expand(0,s.c_str(),tmp);
    for(auto& t:tmp) p[t.first]+=c*t.second;
}
// 13!! times the normalized Cartesian twelfth moment. Zero by
// reflection for odd exponents; otherwise use the product of three
// univariate Gaussian moments divided by the radial factor 13!!.
int moment(int code){
    int v=1;
    for(int n : {code/16,code%16,12-code/16-code%16}){
        if(n<0) throw logic_error("bad exponent");
        if(n%2) return 0;
        for(int i=n-1;i>0;i-=2) v*=i;
    }
    return v;
}
// Multiply by the six factors of L directly, no pairing recursion.
void integrate(Key m,const mpz_class& c,int i,Poly& p){
    if(i==6){
        int w=moment(coord(m,6));
        if(w) p[average(m&lower6,6)]+=c*w;
        return;
    }
    Key u=slot(i)+slot(6);
    integrate(m+16*u,c,i+1,p);
    integrate(m+u,c,i+1,p);
    integrate(m,c,i+1,p);
}
size_t nonzero(const Poly& p){
    return count_if(p.begin(),p.end(),[](const auto& t){return t.second!=0;});
}
int main(){
    mpz_class c;
    string s;
    Poly q,pole,mean;
    for(int i=0;i<158;i++){
        if(!(cin>>c>>s)) throw logic_error("missing test");
        addterm(q,c,s);
    }
    cout<<"Cartesian averages in dQ, nonzero "<<nonzero(q)<<endl;
    for(auto& term:q){
        Key m=term.first;
        if(term.second==0) continue;
        // 6 dQ(n5), taking each original normal into the marked slot
        // once and averaging over the remaining five. The marked normal
        // has degree 3 + 6 = 9; each other normal has degree 3.
        for(int j=0;j<6;j++){
            Key k=0;
            int count=0;
            for(int i=0;i<6;i++) if(i!=j) k+=slot(count++)*coord(m,i);
            k+=slot(5)*(coord(m,j)+coord(m,6));
            pole[average(k,5)]+=term.second;
        }
        integrate(m,term.second,0,mean);
    }
    cout<<"Pole averages reached "<<pole.size()<<", residuals "<<nonzero(pole)<<endl;
    cout<<"Mean before subtraction, nonzero "<<nonzero(mean)<<endl;
    int terms=0;
    while(cin>>c>>s){ addterm(mean,-c,s); terms++; }
    if(!terms || !cin.eof()) throw logic_error("invalid right side");
    cout<<"Mean averages reached "<<mean.size()<<", residuals "<<nonzero(mean)<<endl;
    if(nonzero(pole)||nonzero(mean)){ cout<<"REJECT"<<endl; return 1; }
    cout<<"PASS"<<endl;
}
